use std::path::PathBuf;

use criterion::{criterion_group, criterion_main, Criterion};
use raxtax::parser::open_cbq_file;

/// Benchmarks opening a `.cbq` file and reading its record count via its memory-mapped index
/// against a file named by the `COUNT_SEQ_BENCH_FILE` env var (falling back to the bundled
/// example reference `.cbq` database), and prints the resulting count.
fn bench_count_sequences(c: &mut Criterion) {
    let path = std::env::var("COUNT_SEQ_BENCH_FILE")
        .map(PathBuf::from)
        .unwrap_or_else(|_| {
            println!(
                "The path of the .cbq file to count sequences in can be overridden using COUNT_SEQ_BENCH_FILE=/path/to/file.cbq"
            );
            println!("No env var set, falling back to example/diptera_references.cbq");
            PathBuf::from("example/diptera_references.cbq")
        });

    c.bench_function("open_cbq_file_num_records", |b| {
        b.iter(|| {
            open_cbq_file(std::hint::black_box(&path))
                .unwrap()
                .num_records()
        });
    });

    let count = open_cbq_file(&path).unwrap().num_records();
    println!("Number of Sequences in ({}) = {count}", path.display());
}

criterion_group!(benches, bench_count_sequences);
criterion_main!(benches);
