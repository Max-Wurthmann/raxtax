use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::time::{Duration, Instant};

use anyhow::{ensure, Context, Result};
use binseq::{cbq, BinseqRecord, ParallelProcessor, ParallelReader};
use indicatif::{HumanBytes, MultiProgress, ProgressBar, ProgressStyle};
use log::{debug, info, log_enabled, Level};
use logging_timer::time;
use rayon::prelude::*;

use crate::io::{Args, ResultsToPrint};
use crate::lineage;
use crate::parser::{QueryBatch, QueryBatchReader, QueryRecord};
use crate::tree::{KMerMap, Tree};
use crate::utils::{DisjointMutRows, KMerEncodingData};
use crate::{prob, utils};

const MAX_QUERY_TILE: usize = 16;
const MAX_TILE_BYTES: usize = 16 * 1024 * 1024;
const REF_TRANSPOSE_BLOCK: usize = 64;

#[derive(Debug, Clone, Copy)]
pub struct RaxtaxSettings {
    tsv: bool,
    binning: bool,
}

impl RaxtaxSettings {
    pub fn new(tsv: bool, binning: bool) -> Self {
        Self { tsv, binning }
    }

    pub fn from_args(args: &Args) -> RaxtaxSettings {
        RaxtaxSettings {
            tsv: args.tsv,
            binning: args.binning,
        }
    }
}

#[derive(Clone)]
struct RefIntersectProcessor<'a> {
    tree: &'a Tree,
    encoding_data: &'a KMerEncodingData,
    kmer_map: &'a KMerMap,
    processed_count: &'a AtomicUsize,
    ref_pb: &'a ProgressBar,
    intersect_buffer: DisjointMutRows<'a, u32>,
    needs_zero: bool,
    // Local buffer to store k-mers of the current reference
    local_kmers: Vec<u32>,
    local_refs_processed: usize,
    // Option is thread_local, None if no pinning is required (anymore). Some if pinning is enabled, and the AtomicUsize is used to assign a unique thread ID to each thread.
    next_tid: Option<&'a AtomicUsize>,
}

impl ParallelProcessor for RefIntersectProcessor<'_> {
    fn process_record<R: BinseqRecord>(&mut self, record: R) -> binseq::Result<()> {
        if let Some(next_tid) = self.next_tid.take() {
            // called once per thread if pin is enabled, not at all otherwise
            utils::pin_current_thread(next_tid.fetch_add(1, Ordering::Relaxed));
        }
        let file_idx = record.index() as usize;
        let &sorted_ref_idx = self.tree.sorted_idx.get(file_idx).with_context(|| {
            format!(
                "Reference record index {file_idx} exceeds taxonomy size {}",
                self.tree.num_tips
            )
        })?;

        #[allow(clippy::unnecessary_cast)]
        let row = self
            .intersect_buffer
            .claim_row_mut(sorted_ref_idx as usize)?;

        if self.needs_zero {
            row.fill(0);
        }

        utils::record_to_unique_minenc_canon_kmers_into(
            &record,
            self.encoding_data,
            &mut self.local_kmers,
        );
        for &kmer in &self.local_kmers {
            for &query_idx in self.kmer_map.kmer_row(kmer as usize) {
                // SAFETY: `query_idx` was inserted by `KMerMap::rebuild(queries)`, so
                // `query_idx < batch_len == row.len()`.
                unsafe {
                    *row.get_unchecked_mut(query_idx as usize) += 1;
                }
            }
        }

        self.local_refs_processed += 1;
        Ok(())
    }

    fn on_batch_complete(&mut self) -> binseq::Result<()> {
        if self.local_refs_processed > 0 {
            self.processed_count
                .fetch_add(self.local_refs_processed, Ordering::Relaxed);
            self.ref_pb.inc(self.local_refs_processed as u64);
            self.local_refs_processed = 0;
        }
        Ok(())
    }

    fn on_thread_complete(&mut self) -> binseq::Result<()> {
        if self.local_refs_processed > 0 {
            self.processed_count
                .fetch_add(self.local_refs_processed, Ordering::Relaxed);
            self.ref_pb.inc(self.local_refs_processed as u64);
            self.local_refs_processed = 0;
        }
        debug!(
            "Thread local k-mer buffer: {}",
            HumanBytes((self.local_kmers.capacity() * size_of::<u32>()) as u64)
        );
        Ok(())
    }
}

/// Classifies queries batch by batch. For each query batch a CSR [`KMerMap`] is built over the
/// batch's queries and the memory-mapped reference `.cbq` file is streamed in parallel, writing
/// per-reference intersection counts into a reused reference-major `intersections` buffer. Hit
/// probabilities and lineages for the batch are then evaluated in parallel and sent to the writer
/// thread.
#[time("debug")]
pub fn raxtax(
    query_reader: &mut QueryBatchReader<'_>,
    tree: &Tree,
    ref_reader: &cbq::MmapReader,
    threads: usize,
    sender: &crossbeam::channel::Sender<ResultsToPrint>,
    settings: RaxtaxSettings,
    n_queries: usize,
) -> Result<()> {
    let n_references = tree.num_tips;
    ensure!(
        n_references > 0,
        "Reference taxonomy contains no reference sequences"
    );
    ensure!(
        ref_reader.num_records() == n_references,
        "Reference CBQ record count ({}) does not match taxonomy tip count ({n_references}). \
         Was the reference file modified during the run?",
        ref_reader.num_records()
    );

    let encoding_data = query_reader.encoding_data;
    let mut kmer_map = KMerMap::new(encoding_data);
    let mut query_batch = QueryBatch::with_capacity(query_reader.batch_size);

    // Reference-major intersection matrix (n_references * batch_len):
    // lineage-sorted reference `r` owns `intersections[r * batch_len..(r + 1) * batch_len]`.
    let mut intersections: Vec<u32> = Vec::new();
    let mut ref_claimed: Vec<AtomicBool> =
        (0..n_references).map(|_| AtomicBool::new(false)).collect();

    let multi_pb = if cfg!(test) {
        MultiProgress::with_draw_target(indicatif::ProgressDrawTarget::hidden())
    } else {
        MultiProgress::new()
    };
    let pb = if cfg!(test) {
        ProgressBar::hidden()
    } else {
        ProgressBar::new(n_queries as u64)
            .with_style(
                ProgressStyle::with_template(
                    "[{elapsed_precise}] {bar:80.cyan/blue} {pos:>7}/{len:7}[ETA:{eta}] {msg}",
                )
                .unwrap()
                .progress_chars("##-"),
            )
            .with_message("Running Queries...")
    };
    let pb = multi_pb.add(pb);
    pb.enable_steady_tick(Duration::from_millis(100));

    let total_batches = n_queries.div_ceil(query_reader.batch_size.max(1));
    let mut batch_idx = 0_usize;
    loop {
        let batch_start = Instant::now();
        if !query_reader.next_batch(&mut query_batch)? {
            break;
        }
        batch_idx += 1;
        let queries = query_batch.as_slice();
        let batch_len = queries.len();

        if log_enabled!(Level::Debug) {
            let mem = query_batch.memory_usage();
            debug!(
                "size of query batch: {} total, {} of records, {} of labels ({} allocated), {} of kmers ({} allocated)",
                HumanBytes(mem.total_allocated() as u64),
                HumanBytes(mem.records_allocated as u64),
                HumanBytes(mem.labels_used as u64),
                HumanBytes(mem.labels_allocated as u64),
                HumanBytes(mem.kmers_used as u64),
                HumanBytes(mem.kmers_allocated as u64),
            );
        }

        kmer_map.rebuild(queries);

        let needed_len = n_references
            .checked_mul(batch_len)
            .context("Intersection buffer size overflow")?;

        // `intersections` is a large buffer. Reuse where possible.
        // If reused, zeroing it is deligated to the parallel execution of  `RefIntersectProcessor`
        let needs_zero = if intersections.capacity() < needed_len {
            // Drop any smaller previous buffer before allocating so peak memory never doubles.
            drop(std::mem::take(&mut intersections));
            intersections = vec![0_u32; needed_len];
            debug!(
                "Intersection buffer size: {} ({} references x {} queries)",
                HumanBytes((needed_len * size_of::<u32>()) as u64),
                n_references,
                batch_len
            );
            false
        } else {
            if intersections.len() < needed_len {
                intersections.resize(needed_len, 0);
            }
            true
        };

        let ref_pb = if cfg!(test) {
            ProgressBar::hidden()
        } else {
            ProgressBar::new(n_references as u64)
                .with_style(
                    ProgressStyle::with_template(
                        "[{elapsed_precise}] {bar:80.cyan/blue} {pos:>7}/{len:7}[ETA:{eta}] {msg}",
                    )
                    .unwrap()
                    .progress_chars("##-"),
                )
                .with_message("Intersecting with references...")
        };
        let ref_pb = multi_pb.add(ref_pb);
        ref_pb.enable_steady_tick(Duration::from_millis(100));

        intersect_references(
            ref_reader,
            tree,
            encoding_data,
            &kmer_map,
            &mut intersections[..needed_len],
            batch_len,
            needs_zero,
            &mut ref_claimed,
            threads,
            &ref_pb,
        )?;
        ref_pb.finish_and_clear();

        evaluate_query_batch(
            queries,
            &intersections[..needed_len],
            n_references,
            tree,
            settings,
            sender,
            &pb,
        )?;

        info!(
            "Finished query batch {batch_idx} / {total_batches}, Elapsed={:.4?}",
            batch_start.elapsed()
        );
        debug!(
            "Writer queue len after batch {batch_idx} / {total_batches}: {}",
            sender.len()
        );
    }

    pb.finish();
    Ok(())
}

/// Streams all reference records in parallel from `ref_reader` and writes their k-mer
/// intersection counts with the current query batch (`kmer_map`) into `intersections`
/// (`n_references` rows of length `batch_len`).
#[allow(clippy::too_many_arguments)]
#[time("debug")]
fn intersect_references(
    ref_reader: &cbq::MmapReader,
    tree: &Tree,
    encoding_data: &KMerEncodingData,
    kmer_map: &KMerMap,
    intersections: &mut [u32],
    batch_len: usize,
    needs_zero: bool,
    ref_claimed: &mut [AtomicBool],
    threads: usize,
    ref_pb: &ProgressBar,
) -> Result<()> {
    let n_references = tree.num_tips;
    let processed_count = AtomicUsize::new(0);
    let next_tid = AtomicUsize::new(0);
    {
        let rows = DisjointMutRows::new(intersections, n_references, batch_len, ref_claimed);
        let processor = RefIntersectProcessor {
            tree,
            encoding_data,
            kmer_map,
            intersect_buffer: rows,
            needs_zero,
            processed_count: &processed_count,
            ref_pb,
            local_kmers: Vec::new(),
            local_refs_processed: 0,
            next_tid: utils::pinning_enabled().then_some(&next_tid),
        };
        ref_reader.clone().process_parallel(processor, threads)?;
    }
    let total_processed = processed_count.into_inner();
    ensure!(
        total_processed == n_references,
        "Processed {total_processed} reference records, expected {n_references}. \
         Was the reference file modified during the run?"
    );
    Ok(())
}

/// Evaluates hit probabilities and taxonomic lineages for `queries` in parallel from the
/// reference-major `intersections` buffer (`n_references * queries.len()`), sending formatted
/// results to `sender`.
#[time("debug")]
fn evaluate_query_batch(
    queries: &[QueryRecord],
    intersections: &[u32],
    n_references: usize,
    tree: &Tree,
    settings: RaxtaxSettings,
    sender: &crossbeam::channel::Sender<ResultsToPrint>,
    pb: &ProgressBar,
) -> Result<()> {
    let batch_len = queries.len();
    if batch_len == 0 {
        return Ok(());
    }

    let num_threads = rayon::current_num_threads().max(1);
    let max_by_parallelism = batch_len.div_ceil(num_threads * 4);
    let max_by_mem = MAX_TILE_BYTES / (n_references * size_of::<u32>()).max(1);
    let tile = max_by_parallelism
        .min(max_by_mem.max(1))
        .clamp(1, MAX_QUERY_TILE);

    queries.par_chunks(tile).enumerate().try_for_each_init(
        || vec![0_u32; tile * n_references],
        |tile_buf, (chunk_idx, query_chunk)| -> Result<()> {
            let q_start = chunk_idx * tile;
            let w = query_chunk.len();
            transpose_query_slab(
                intersections,
                n_references,
                batch_len,
                q_start,
                w,
                &mut tile_buf[..w * n_references],
            );

            for (q_local, query) in query_chunk.iter().enumerate() {
                let intersect_buffer =
                    &tile_buf[q_local * n_references..(q_local + 1) * n_references];
                let highest_hit_probs = prob::highest_hit_prob_per_reference(
                    query.kmers.len() as u32,
                    query.kmers.len() / 2,
                    intersect_buffer,
                );
                let (eval_res, bin_res) =
                    lineage::Lineage::new(&query.label, tree, highest_hit_probs, settings.binning)
                        .evaluate();
                assert!(!eval_res.is_empty());
                let primary_results = utils::get_results(&eval_res);
                let tsv_results = if settings.tsv {
                    Some(utils::get_results_tsv(&eval_res))
                } else {
                    None
                };
                let binning_result = if settings.binning {
                    Some(utils::get_results_binning(bin_res))
                } else {
                    None
                };
                sender.send(ResultsToPrint::new(
                    query.label.clone(),
                    primary_results,
                    tsv_results,
                    binning_result,
                ))?;
                pb.inc(1);
            }
            Ok(())
        },
    )
}

/// Cache-blocked transpose of columns `q_start..q_start + w` of the `n_references x batch_len`
/// matrix `intersections` into the `w x n_references` buffer `dst`.
fn transpose_query_slab(
    intersections: &[u32],
    n_references: usize,
    batch_len: usize,
    q_start: usize,
    w: usize,
    dst: &mut [u32],
) {
    debug_assert_eq!(intersections.len(), n_references * batch_len);
    debug_assert_eq!(dst.len(), w * n_references);
    debug_assert!(q_start + w <= batch_len);

    for r_start in (0..n_references).step_by(REF_TRANSPOSE_BLOCK) {
        let r_end = (r_start + REF_TRANSPOSE_BLOCK).min(n_references);
        for r in r_start..r_end {
            let src_row = &intersections[r * batch_len + q_start..r * batch_len + q_start + w];
            for (q_local, &val) in src_row.iter().enumerate() {
                dst[q_local * n_references + r] = val;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::AtomicBool;

    use ahash::{HashSet, HashSetExt};
    use indicatif::ProgressBar;
    use itertools::Itertools;

    use super::{intersect_references, raxtax, transpose_query_slab, RaxtaxSettings};
    use crate::io::ResultsToPrint;
    use crate::parser::tests::{write_paired_cbq, write_unpaired_cbq};
    use crate::parser::{open_reference_cbq_file, QueryBatch, QueryBatchReader};
    use crate::tree::{KMerMap, Tree};
    use crate::utils::{seq_to_unique_minenc_canon_kmers, KMerEncodingData};

    #[test]
    fn test_batched_query_intersections_and_end_to_end_match_single_batch() {
        let dir = std::env::temp_dir();
        let ref_path = dir.join("raxtax_test_batched_query_ref.cbq");
        let query_path = dir.join("raxtax_test_batched_query_queries.cbq");

        // Lineages deliberately not in sorted order, spanning multiple small CBQ blocks, with bins
        let references: &[(&str, &[u8])] = &[
            ("r0;tax=p:B,c:B2;BIN_B2", b"ACGTTGCAAGCTTAGC"),
            ("r1;tax=p:A,c:A1;BIN_A1", b"ACGTTGCAAGGTTAGA"),
            ("r2;tax=p:C,c:C1;BIN_C1", b"TTTTGGGGCCCCAAAA"),
            ("r3;tax=p:A,c:A1;BIN_A1", b"ACGTACGTACGTACGT"),
            ("r4;tax=p:B,c:B1;BIN_B1", b"GCTAAGCTTGCAACGT"),
        ];
        // Includes normal queries, a 1-k-mer query, and a 0-k-mer query (all Ns)
        let queries: &[(&str, &[u8])] = &[
            ("q0", b"ACGTTGCAAGCTTAGC"),
            ("q1", b"TTTTGGGGCCCCAAAT"),
            ("q2", b"ACGTACGTACGAACGT"),
            ("q3_one_kmer", b"ACGTT"),
            ("q4_no_kmers", b"NNNNNNNN"),
        ];

        write_unpaired_cbq(&ref_path, references, true, 64);
        write_unpaired_cbq(&query_path, queries, true, 64);

        let ref_reader = open_reference_cbq_file(&ref_path).unwrap();
        let encoding_data = KMerEncodingData::new(5).unwrap();
        let tree = Tree::from_parallel_reader(&ref_reader, &ref_path, 2).unwrap();
        let num_tips = tree.num_tips;
        let kmers = |sequence: &[u8]| seq_to_unique_minenc_canon_kmers(sequence, &encoding_data);

        let query_kmers = queries.iter().map(|&(_, s)| kmers(s)).collect_vec();
        // Brute-force expected intersections (query-major: query_idx * num_tips + sorted_ref_idx)
        let mut expected = vec![0_u32; queries.len() * num_tips];
        for (file_idx, &(_, ref_seq)) in references.iter().enumerate() {
            let ref_kmer_set: HashSet<u32> = kmers(ref_seq).into_iter().collect();
            for (query_idx, q) in query_kmers.iter().enumerate() {
                expected[query_idx * num_tips + tree.sorted_idx[file_idx] as usize] =
                    q.iter().filter(|k| ref_kmer_set.contains(k)).count() as u32;
            }
        }
        assert!(expected.iter().any(|&c| c > 0));

        // Verify batched intersection + buffer reuse across query batch sizes
        for batch_size in [5, 1, 2, 3, 4] {
            let mut q_reader =
                QueryBatchReader::from_file(&query_path, batch_size, &encoding_data, 2, None)
                    .unwrap();
            let mut batch = QueryBatch::new();
            let mut kmer_map = KMerMap::new(&encoding_data);
            let mut intersections: Vec<u32> = Vec::new();
            let mut claimed: Vec<AtomicBool> =
                (0..num_tips).map(|_| AtomicBool::new(false)).collect();
            let mut actual_query_major = Vec::new();

            while q_reader.next_batch(&mut batch).unwrap() {
                let batch_len = batch.len();
                let needed_len = num_tips * batch_len;
                let needs_zero = if intersections.capacity() < needed_len {
                    intersections = vec![0_u32; needed_len];
                    false
                } else {
                    if intersections.len() < needed_len {
                        intersections.resize(needed_len, 0);
                    }
                    true
                };

                kmer_map.rebuild(batch.as_slice());
                intersect_references(
                    &ref_reader,
                    &tree,
                    &encoding_data,
                    &kmer_map,
                    &mut intersections[..needed_len],
                    batch_len,
                    needs_zero,
                    &mut claimed,
                    2,
                    &ProgressBar::hidden(),
                )
                .unwrap();

                let mut transposed = vec![0_u32; needed_len];
                transpose_query_slab(
                    &intersections[..needed_len],
                    num_tips,
                    batch_len,
                    0,
                    batch_len,
                    &mut transposed,
                );
                actual_query_major.extend_from_slice(&transposed);
            }

            assert_eq!(
                actual_query_major, expected,
                "intersections mismatch for query batch size {batch_size}"
            );
        }

        // End-to-end `raxtax()` across batch sizes and thread counts (with TSV and binning)
        let run_e2e = |batch_size: usize,
                       threads: usize|
         -> Vec<(String, String, String, String)> {
            let mut q_reader =
                QueryBatchReader::from_file(&query_path, batch_size, &encoding_data, threads, None)
                    .unwrap();
            let (sender, receiver) = crossbeam::channel::unbounded::<ResultsToPrint>();
            raxtax(
                &mut q_reader,
                &tree,
                &ref_reader,
                threads,
                &sender,
                RaxtaxSettings::new(true, true),
                queries.len(),
            )
            .unwrap();
            drop(sender);
            let mut results: Vec<_> = receiver
                .into_iter()
                .map(|r| {
                    (
                        r.query,
                        r.primary,
                        r.tsv.expect("tsv enabled"),
                        r.binning.expect("binning enabled"),
                    )
                })
                .collect();
            results.sort_by(|a, b| a.0.cmp(&b.0));
            results
        };

        let baseline = run_e2e(0, 1);
        assert_eq!(baseline.len(), queries.len());
        // TSV output must NOT append raw query sequence at the end
        assert!(!baseline[0].2.ends_with("ACGTTGCAAGCTTAGC"));
        for (batch_size, threads) in [(1, 1), (2, 2), (3, 4), (5, 2)] {
            assert_eq!(
                run_e2e(batch_size, threads),
                baseline,
                "e2e mismatch for batch_size={batch_size}, threads={threads}"
            );
        }

        std::fs::remove_file(&ref_path).unwrap();
        std::fs::remove_file(&query_path).unwrap();
    }

    #[test]
    fn test_paired_end_classification_matches_n_concatenation() {
        let dir = std::env::temp_dir();
        let ref_path = dir.join("raxtax_test_pe_ref.cbq");
        let pe_query_path = dir.join("raxtax_test_pe_queries.cbq");
        let se_query_path = dir.join("raxtax_test_se_concat_queries.cbq");

        let references: &[(&str, &[u8])] = &[
            ("r0;tax=p:A,g:G1;", b"ACGTACGTTTTTGGGGCCCCAAAA"),
            ("r1;tax=p:B,g:G2;", b"TTAACCGGTTAACCGGTTAACCGG"),
        ];
        write_unpaired_cbq(&ref_path, references, true, 1 << 16);
        write_paired_cbq(
            &pe_query_path,
            &[("pair_q", b"ACGTACGTTTTT", b"GGGGCCCCAAAA")],
            1 << 16,
        );
        write_unpaired_cbq(
            &se_query_path,
            &[("pair_q", b"ACGTACGTTTTTNGGGGCCCCAAAA")],
            true,
            1 << 16,
        );

        let ref_reader = open_reference_cbq_file(&ref_path).unwrap();
        let encoding_data = KMerEncodingData::new(6).unwrap();
        let tree = Tree::from_parallel_reader(&ref_reader, &ref_path, 2).unwrap();

        let classify = |q_path: &std::path::Path| -> Vec<String> {
            let mut q_reader =
                QueryBatchReader::from_file(q_path, 4, &encoding_data, 2, None).unwrap();
            let (sender, receiver) = crossbeam::channel::unbounded::<ResultsToPrint>();
            raxtax(
                &mut q_reader,
                &tree,
                &ref_reader,
                2,
                &sender,
                RaxtaxSettings::new(false, false),
                1,
            )
            .unwrap();
            drop(sender);
            receiver.into_iter().map(|r| r.primary).collect()
        };

        assert_eq!(classify(&pe_query_path), classify(&se_query_path));

        std::fs::remove_file(&ref_path).unwrap();
        std::fs::remove_file(&pe_query_path).unwrap();
        std::fs::remove_file(&se_query_path).unwrap();
    }

    #[test]
    fn test_checkpoint_skip_in_raxtax_emits_only_unprocessed_queries() {
        let dir = std::env::temp_dir();
        let ref_path = dir.join("raxtax_test_ckp_ref.cbq");
        let query_path = dir.join("raxtax_test_ckp_queries.cbq");

        write_unpaired_cbq(
            &ref_path,
            &[
                ("r0;tax=p:A,g:G1;", b"ACGTTGCAAGCTTAGC"),
                ("r1;tax=p:B,g:G2;", b"TTTTGGGGCCCCAAAA"),
            ],
            true,
            64,
        );
        write_unpaired_cbq(
            &query_path,
            &[
                ("q0", b"ACGTTGCAAGCTTAGC"),
                ("q1", b"TTTTGGGGCCCCAAAA"),
                ("q2", b"ACGTTGCAAGCTTAGT"),
            ],
            true,
            64,
        );

        let ref_reader = open_reference_cbq_file(&ref_path).unwrap();
        let encoding_data = KMerEncodingData::new(5).unwrap();
        let tree = Tree::from_parallel_reader(&ref_reader, &ref_path, 2).unwrap();

        let mut skip = HashSet::new();
        skip.insert("q1".to_string());

        let mut q_reader =
            QueryBatchReader::from_file(&query_path, 1, &encoding_data, 2, Some(&skip)).unwrap();
        let (sender, receiver) = crossbeam::channel::unbounded::<ResultsToPrint>();
        raxtax(
            &mut q_reader,
            &tree,
            &ref_reader,
            2,
            &sender,
            RaxtaxSettings::new(false, false),
            2,
        )
        .unwrap();
        drop(sender);

        let mut labels: Vec<String> = receiver.into_iter().map(|r| r.query).collect();
        labels.sort();
        assert_eq!(labels, vec!["q0".to_string(), "q2".to_string()]);

        std::fs::remove_file(&ref_path).unwrap();
        std::fs::remove_file(&query_path).unwrap();
    }

    #[test]
    fn test_paired_end_reference_cbq_with_distinct_mate_headers() {
        use binseq::cbq::{ColumnarBlockWriter, FileHeaderBuilder};
        use binseq::SequencingRecordBuilder;

        let dir = std::env::temp_dir();
        let pe_ref_path = dir.join("raxtax_test_pe_ref_db.cbq");
        let se_ref_path = dir.join("raxtax_test_se_ref_db.cbq");
        let query_path = dir.join("raxtax_test_pe_ref_queries.cbq");

        let header = FileHeaderBuilder::new()
            .paired(true)
            .headers(true)
            .qualities(false)
            .flags(false)
            .block_size(128)
            .build();
        let file = std::fs::File::create(&pe_ref_path).unwrap();
        let mut writer = ColumnarBlockWriter::new(file, header).unwrap();
        for (s_hdr, x_hdr, s_seq, x_seq) in [
            (
                &b"r0/1;tax=p:A,g:G1;BIN1"[..],
                &b"r0/2 mate2_without_tax"[..],
                &b"ACGTACGTTTTT"[..],
                &b"GGGGCCCCAAAA"[..],
            ),
            (
                &b"r1/1;tax=p:B,g:G2;BIN2"[..],
                &b"r1/2 mate2_without_tax"[..],
                &b"TTAACCGGTTAA"[..],
                &b"CCGGTTAACCGG"[..],
            ),
        ] {
            writer
                .push(
                    SequencingRecordBuilder::default()
                        .s_header(s_hdr)
                        .x_header(x_hdr)
                        .s_seq(s_seq)
                        .x_seq(x_seq)
                        .build()
                        .unwrap(),
                )
                .unwrap();
        }
        writer.finish().unwrap();

        write_unpaired_cbq(
            &se_ref_path,
            &[
                ("r0/1;tax=p:A,g:G1;BIN1", b"ACGTACGTTTTTNGGGGCCCCAAAA"),
                ("r1/1;tax=p:B,g:G2;BIN2", b"TTAACCGGTTAANCCGGTTAACCGG"),
            ],
            true,
            128,
        );
        write_unpaired_cbq(
            &query_path,
            &[
                ("q_mate2_hit", b"GGGGCCCCAAAA"),
                ("q_r1_hit", b"TTAACCGGTTAA"),
            ],
            true,
            128,
        );

        let encoding_data = KMerEncodingData::new(6).unwrap();
        let run = |r_path: &std::path::Path| -> Vec<(String, String, String)> {
            let r_reader = open_reference_cbq_file(r_path).unwrap();
            let tree = Tree::from_parallel_reader(&r_reader, r_path, 2).unwrap();
            let mut q_reader =
                QueryBatchReader::from_file(&query_path, 2, &encoding_data, 2, None).unwrap();
            let (sender, receiver) = crossbeam::channel::unbounded::<ResultsToPrint>();
            raxtax(
                &mut q_reader,
                &tree,
                &r_reader,
                2,
                &sender,
                RaxtaxSettings::new(false, true),
                2,
            )
            .unwrap();
            drop(sender);
            let mut out: Vec<_> = receiver
                .into_iter()
                .map(|r| (r.query, r.primary, r.binning.unwrap()))
                .collect();
            out.sort_by(|a, b| a.0.cmp(&b.0));
            out
        };

        assert_eq!(run(&pe_ref_path), run(&se_ref_path));

        std::fs::remove_file(&pe_ref_path).unwrap();
        std::fs::remove_file(&se_ref_path).unwrap();
        std::fs::remove_file(&query_path).unwrap();
    }
}
