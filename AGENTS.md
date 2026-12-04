# AGENTS

This file provides guidance to coding agents when working with code in this repository.

## Commands

- Build (dev): `cargo build`
- Build (max performance, matches release/dist builds): `cargo build --profile=ultra`
- Build for databases with more than 2^32 reference sequences: add `--features huge_db` (switches `IndexType` from `u32` to `usize`)
- Run all tests: `cargo test`
- Run a single test: `cargo test <test_name>` (e.g. `cargo test test_query_batch_reader_batches_and_skips`), or scope to a module with `cargo test --lib parser::`
- Run the example regression test (marked `#[ignore]` as slow; skipped by plain `cargo test`): `cargo test --release --test example_regression -- --ignored`
  - Defined in `tests/example_regression.rs`; runs `raxtax` (`-k 7`) on `example/diptera_*.cbq` and compares `raxtax.out` against `tests/data/example_k7.out.gz`. Per-query confidences and signals must match exactly, while lineage-only differences from non-deterministic tie-breaking are reported and tolerated.
  - To update the baseline after an intentional change, run with `RAXTAX_BLESS=1`. Do not bless a new baseline without asking.
- Check benchmarks compile: `cargo check --benches`
- Format check: `cargo fmt --check` (apply with `cargo fmt`)
- Lint (must be warning-free): `cargo clippy --all-targets -- -D warnings`
- Example run from source: `cargo run --profile=ultra -- -k 7 -d example/diptera_references.cbq -i example/diptera_queries.cbq -o example/example_run`

Before finishing any change: `cargo fmt --check` and `cargo clippy --all-targets -- -D warnings` must both pass clean.

## Architecture

`raxtax` is a k-mer-based non-Bayesian taxonomic classifier (SINTAX-style) operating exclusively on BINSEQ columnar block-compressed (`.cbq`) sequence files via the `binseq` crate. Pipeline, driven from `src/main.rs`:

1. Parse CLI args (`io::Args`, clap-based), open output/log files, load or initialize the checkpoint, and configure the `rayon` thread pool (with optional core pinning via `--pin`).
2. Open and validate the reference and query `.cbq` files as memory-mapped `binseq::cbq::MmapReader`s (`parser::open_reference_cbq_file`, `parser::open_cbq_file`), rejecting non-CBQ inputs with an error pointing to `ArcInstitute/bqtools`. Parse the reference headers in parallel into a taxonomy `tree::Tree` (`parser::parse_reference_taxonomy`). Reference headers are expected to contain `tax=<lineage>;` (with an optional trailing bin ID, `tax=<lineage>;<bin>`) where `<lineage>` is a comma-separated taxonomy path.
3. Read the query count from the `.cbq` block index and open the query file as a `parser::QueryBatchReader` (sized by `--query-batch-size`, default 4096; `0` = all remaining queries), extracting sorted, deduplicated canonical k-mers in parallel (uniting both mates for paired-end `.cbq` records) and skipping queries already recorded in the checkpoint.
4. `raxtax::raxtax()` consumes batches of `parser::QueryRecord`s (`parser::QueryBatch`), builds a reusable query-side `tree::KMerMap` over each query batch, and streams the memory-mapped reference `.cbq` file in parallel to accumulate k-mer intersections into a reused reference-major `intersections: Vec<u32>` buffer (`n_references * batch_len`). It then evaluates hit probabilities and lineages in parallel with `rayon` and sends formatted results over a `crossbeam` channel to a dedicated writer thread that owns all output files.

Module responsibilities:

- **`parser.rs`** — BINSEQ `.cbq` validation, parallel reference taxonomy parsing, and batched parallel query reading.
  - `open_cbq_file` / `open_reference_cbq_file`: validate `.cbq` magic bytes and headers (requiring headers and `> 0` records for references) and return a `binseq::cbq::MmapReader`, or a descriptive error pointing to `ArcInstitute/bqtools` when given FASTA/FASTQ/BQ/VBQ/other files.
  - `parse_reference_taxonomy`: decodes reference `.cbq` headers in parallel via `binseq::ParallelProcessor`, extracts `tax=<lineage>;<bin>?` annotations in record-index order, and builds a `Tree`.
  - `QueryRecord` / `QueryBatch` / `QueryBatchReader<'a>`: reads ranges of a query `.cbq` file in parallel via `process_parallel_range`, skips labels in the checkpoint's processed-query `HashSet<String>`, extracts unique canonical k-mers directly from `BinseqRecord`s (both mates for paired-end `.cbq`), and reuses `QueryRecord` allocations across batches.

- **`tree.rs`** — taxonomy tree and query-side CSR k-mer index.
  - `Tree`: the reference taxonomy without sequences or k-mers — a multi-furcating `Node` tree built in lineage-sorted order (splitting each lineage on `,`) so each `Node::confidence_range` is a contiguous slice of reference indices, plus `sorted_idx: Vec<IndexType>` mapping reference file record index to lineage-sorted index, and optional bin mappings.
  - `KMerMap`: CSR-layout inverted index (`offsets: Vec<usize>`, `data: Vec<u32>`) mapping each minimally-encoded canonical k-mer to the ascending batch indices of queries in the current query batch that contain it. `KMerMap::rebuild(&[QueryRecord])` performs a two-pass count + fill while reusing `offsets` and `data` across batches.

- **`utils.rs`** — ASCII DNA ↔ k-mer encoding (`KMerEncodingData`, `map_ascii_to_two_bit_repr`, `encode`/`canonicalize`/`reverse_complement`, `seq_to_minenc_canon_kmer_iter`, `seq_to_unique_minenc_canon_kmers*`, `record_to_unique_minenc_canon_kmers_into` using Wittler's minimal canonical k-mer encoding), lock-free disjoint slice/row helpers (`DisjointMutSlice`, `DisjointMutRows`) for `binseq` parallel processors, output-string formatting for the three result formats (`get_results*`; `--tsv` does not include raw query sequences), distance/norm helpers, and pinned thread-pool setup (`setup_threadpool_pinned`).

- **`prob.rs`** — the statistical core: given per-reference k-mer intersection counts, computes the probability each reference sequence has the highest intersection (log-space PMF/CMF over binomial coefficients, à la SINTAX, falling back to a uniform distribution when a query yields zero valid k-mers).

- **`lineage.rs`** — `Lineage::evaluate()` walks the `Tree` from the root (using a prefix sum over sorted per-reference probabilities), aggregating hit probabilities up the taxonomy into per-level confidence values (`EvaluationResult`), and optionally determines the best taxonomic bin match.

- **`raxtax.rs`** — `raxtax()` drives classification across all query batches: rebuilds the query-side `KMerMap` per batch, runs `intersect_references()` (`RefIntersectProcessor` over `cbq::MmapReader::process_parallel`) so each reference claims its own L1-friendly row of the reused `n_references * batch_len` `intersections` buffer, and runs `evaluate_query_batch()` in parallel with `rayon` (using cache-blocked `transpose_query_slab()` into per-worker tile buffers before `prob::highest_hit_prob_per_reference` → `lineage::Lineage::evaluate()` → `utils::get_results*` → channel send).

- **`io.rs`** — CLI arg definitions (`Args`), output file management, and the checkpoint/resume system (`Checkpoint`, `FileFingerprint`). An interrupted run can be resumed: already-processed query labels are tracked in `raxtax.ckp`, truncated/incomplete output lines are reconciled, and processed labels are fed into `QueryBatchReader` as the skip set. A checkpoint is invalidated if the database file's fingerprint (path + size + mtime), `-k`/`--kmer-size`, or `--tsv` flag differ from what's recorded.

- **`build.rs`** — embeds git commit hash, build profile, rustflags and build date as env vars, surfaced at startup via `io::write_build_info`.

Notable constraints: inputs must be BINSEQ `.cbq` files; k-mer size must satisfy `1 <= k <= 16` (odd k allow a more compact canonical k-mer representation); default `IndexType` (`u32`) caps the reference database at ~4 billion sequences unless built with `--features huge_db`, while query batch indices are always `u32`.

# Rust conventions

- Prefer the standard library over new dependencies; ask before adding a crate.
- No speculative abstractions (extra traits, generics, config knobs) beyond
  what the current task needs.
- Match existing patterns in the codebase rather than introducing new ones.
- Avoid unnecessary clone(), unwrap(), or Box<dyn Trait> when a simpler form works.
- Keep diffs minimal — don't refactor unrelated code.
- Before finishing: cargo fmt --check and cargo clippy --all-targets -- -D warnings
