use std::path::{Path, PathBuf};

use criterion::{criterion_group, criterion_main, Criterion};
use raxtax::parser::{
    open_reference_cbq_file, parse_reference_taxonomy, QueryBatch, QueryBatchReader,
};
use raxtax::tree::{KMerMap, Tree};
use raxtax::utils::KMerEncodingData;

/// Parses the taxonomy of the reference `.cbq` file in parallel.
fn parse_reference_file(path: &Path, k: u32, threads: usize) -> Tree {
    let reader = open_reference_cbq_file(path).unwrap();
    parse_reference_taxonomy(&reader, path, KMerEncodingData::new(k).unwrap(), threads).unwrap()
}

/// Reads all queries from a query `.cbq` file in parallel and builds the query-side [`KMerMap`].
fn build_query_kmer_map(path: &Path, k: u32, threads: usize) -> (usize, KMerMap) {
    let encoding_data = KMerEncodingData::new(k).unwrap();
    let mut reader = QueryBatchReader::from_file(path, 0, &encoding_data, threads, None).unwrap();
    let mut batch = QueryBatch::new();
    let _ = reader.next_batch(&mut batch).unwrap();
    let mut kmer_map = KMerMap::new(&encoding_data);
    kmer_map.rebuild(batch.as_slice());
    (batch.len(), kmer_map)
}

/// Benchmarks parsing the taxonomy of a reference `.cbq` file (`PARSE_REF_BENCH_FILE`,
/// default `example/diptera_references.cbq`) and building the query-side k-mer map for a query
/// `.cbq` file (`PARSE_QUERY_BENCH_FILE`, default `example/diptera_queries.cbq`) at k-mer size
/// `PARSE_REF_BENCH_K` (default 11) and thread count `PARSE_REF_BENCH_THREADS` (default 0 = all).
fn bench_parse_reference_file(c: &mut Criterion) {
    let ref_path = std::env::var("PARSE_REF_BENCH_FILE")
        .map(PathBuf::from)
        .unwrap_or_else(|_| {
            println!(
                "The path of the reference .cbq file can be overridden using PARSE_REF_BENCH_FILE=/path/to/refs.cbq"
            );
            println!("No env var set, falling back to example/diptera_references.cbq");
            PathBuf::from("example/diptera_references.cbq")
        });
    let query_path = std::env::var("PARSE_QUERY_BENCH_FILE")
        .map(PathBuf::from)
        .unwrap_or_else(|_| {
            println!(
                "The path of the query .cbq file can be overridden using PARSE_QUERY_BENCH_FILE=/path/to/queries.cbq"
            );
            println!("No env var set, falling back to example/diptera_queries.cbq");
            PathBuf::from("example/diptera_queries.cbq")
        });
    let k: u32 = std::env::var("PARSE_REF_BENCH_K")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or_else(|| {
            println!("The k-mer size can be overridden using PARSE_REF_BENCH_K=<1-16>");
            println!("No env var set, falling back to k=11");
            11
        });
    let threads: usize = std::env::var("PARSE_REF_BENCH_THREADS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0);

    c.bench_function("parse_reference_taxonomy_cbq", |b| {
        b.iter(|| {
            parse_reference_file(
                std::hint::black_box(&ref_path),
                std::hint::black_box(k),
                std::hint::black_box(threads),
            )
        });
    });

    c.bench_function("build_query_kmer_map_cbq", |b| {
        b.iter(|| {
            build_query_kmer_map(
                std::hint::black_box(&query_path),
                std::hint::black_box(k),
                std::hint::black_box(threads),
            )
        });
    });

    let tree = parse_reference_file(&ref_path, k, threads);
    let (n_queries, _) = build_query_kmer_map(&query_path, k, threads);
    println!(
        "Parsed {} references from {} and built KMerMap for {} queries from {} at k={k}",
        tree.num_tips,
        ref_path.display(),
        n_queries,
        query_path.display()
    );
}

criterion_group!(benches, bench_parse_reference_file);
criterion_main!(benches);
