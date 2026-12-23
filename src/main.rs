use std::io::Write;
use std::process::exit;

use anyhow::{anyhow, Result};
use clap::Parser;
use log::{log_enabled, Level};
use logging_timer::timer;
use raxtax::io::{self, ResultsToPrint};
use raxtax::parser::{open_cbq_file, open_reference_cbq_file, QueryBatchReader};
use raxtax::raxtax::{raxtax, RaxtaxSettings};
use raxtax::tree::Tree;
use raxtax::utils::{self, discover_cpus, setup_threadpool_pinned, KMerEncodingData};

fn main() {
    // Parse args, initialize logger, then load checkpoint/output files
    let args = io::Args::parse();
    let mut log_output = args.open_log_file().unwrap_or_else(|e| {
        if args.verbosity.log_level_filter() >= Level::Error {
            eprintln!("\x1b[31m[ERROR]\x1b[0m {e}");
        }
        exit(exitcode::CANTCREAT);
    });
    if let Err(e) = io::write_build_info(&mut log_output) {
        eprintln!("\x1b[31m[ERROR]\x1b[0m {e}");
    }
    env_logger::Builder::new()
        .target(env_logger::Target::Pipe(log_output))
        .filter_level(args.verbosity.log_level_filter())
        .format_timestamp_secs()
        .format_target(false)
        .init();
    let total_tmr = timer!(Level::Info; "Total Runtime");

    let (
        io::OutputWriters {
            primary: mut output,
            tsv: mut tsv_output,
            binning: mut binning_output,
            progress: mut progress_output,
        },
        checkpoint,
    ) = args.get_output().unwrap_or_else(|e| {
        utils::report_error(e, "Failed to initialize output files");
        exit(exitcode::CANTCREAT);
    });

    if args.pin {
        if let Err(e) = discover_cpus().and_then(|_| setup_threadpool_pinned(args.threads)) {
            utils::report_error(e, "Failed to set up thread pinning! Continuing without");
            if let Err(e) = rayon::ThreadPoolBuilder::new()
                .num_threads(args.threads)
                .build_global()
            {
                utils::report_error(anyhow::Error::from(e), "Failed to set up Multithreading");
                exit(exitcode::OSERR);
            }
        };
    } else if let Err(e) = rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global()
    {
        utils::report_error(anyhow::Error::from(e), "Failed to set up Multithreading");
        exit(exitcode::OSERR);
    };
    let threads = rayon::current_num_threads();

    let encoding_data = KMerEncodingData::new(args.kmer_size).unwrap_or_else(|e| {
        utils::report_error(e, "Please provide a valid k-mer size.");
        exit(exitcode::USAGE);
    });

    let ref_reader = open_reference_cbq_file(&args.database_path).unwrap_or_else(|e| {
        utils::report_error(
            e,
            format!("Failed to open {}", args.database_path.display()),
        );
        exit(exitcode::NOINPUT);
    });
    let query_file = &args.query_file;
    let query_reader = open_cbq_file(query_file).unwrap_or_else(|e| {
        utils::report_error(e, format!("Failed to open {}", query_file.display()));
        exit(exitcode::NOINPUT);
    });

    let tree = Tree::from_parallel_reader(&ref_reader, &args.database_path, threads)
        .unwrap_or_else(|e| {
            utils::report_error(
                e,
                format!("Failed to parse {}", args.database_path.display()),
            );
            exit(exitcode::NOINPUT);
        });

    checkpoint.save().unwrap_or_else(|e| {
        utils::report_error(e, "Failed to write checkpoint! Continuing without...")
    });

    let settings = RaxtaxSettings::from_args(&args);

    let n_queries = query_reader.num_records();
    let n_queries_remaining = n_queries.saturating_sub(checkpoint.processed_queries.len());

    let (sender, receiver) = crossbeam::channel::unbounded::<ResultsToPrint>();
    let writer_handle = std::thread::spawn(move || -> Result<()> {
        for ResultsToPrint {
            query,
            primary,
            tsv,
            binning,
        } in receiver
        {
            if let Some(ref mut tsv_output) = tsv_output {
                writeln!(tsv_output, "{}", tsv.unwrap())?;
            }
            if let Some(ref mut binning_output) = binning_output {
                writeln!(binning_output, "{}\t{}", query, binning.unwrap())?;
            }
            writeln!(output, "{}", primary)?;
            writeln!(progress_output, "{}", query)?;
        }
        Ok(())
    });

    let mut query_reader = QueryBatchReader::new(
        query_reader,
        args.query_batch_size as usize,
        &encoding_data,
        threads,
        Some(&checkpoint.processed_queries),
    );

    if let Err(e) = raxtax(
        &mut query_reader,
        &tree,
        &ref_reader,
        threads,
        &sender,
        settings,
        n_queries_remaining,
    ) {
        if e.is::<crossbeam::channel::SendError<ResultsToPrint>>() {
            utils::report_error(
                e,
                "Error while sending results to IO-thread!\n
                        Rerun raxtax to continue from the last checkpoint.\n
                        If the problem persists, please report this issue at: https://github.com/noahares/raxtax/issues",
            );
            exit(exitcode::TEMPFAIL);
        }
        utils::report_error(e, "Classification failed");
        exit(exitcode::NOINPUT);
    }

    let join_tmr = timer!(Level::Debug; "Joining IO-thread");
    drop(sender);
    if writer_handle.join().is_err() {
        utils::report_error(
            anyhow!("IO-thread could not be joined. Check if results are complete!"),
            "",
        );
    };
    drop(join_tmr);

    if args.clean {
        checkpoint.cleanup().unwrap_or_else(|e| {
            utils::report_error(
                e,
                "Removing checkpoint files failed! Please delete them manually.",
            )
        });
    }

    // a small print to console
    if log_enabled!(Level::Info) {
        let msg = if let Some(ref total_tmr) = total_tmr {
            format!(
                "[INFO ] Finished computation. Results written to Folder `{}`. Elapsed time: {:.2?}.",
                args.prefix.display(),
                total_tmr.elapsed()
            )
        } else {
            format!(
                "[INFO ] Finished computation. Results written to Folder `{}`.",
                args.prefix.display(),
            )
        };
        eprintln!("{msg}");
    }
}
