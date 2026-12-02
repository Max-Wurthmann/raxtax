# AGENTS

This file provides guidance to coding agents when working with code in this repository.

## Commands

- Build (dev): `cargo build`
- Build (max performance, matches release/dist builds): `cargo build --profile=ultra`
- Build for databases with more than 2^32 reference sequences: add `--features huge_db` (switches `IndexType` from `u32` to `usize`)
- Run all tests: `cargo test`
- Run a single test: `cargo test <test_name>` (e.g. `cargo test test_query_batch_reader_batches_and_skips`), or scope to a module with `cargo test --lib parser::`
- Run the example regression test (marked `#[ignore]` as slow; skipped by plain `cargo test`): `cargo test --release --test example_regression -- --ignored`
  - Defined in `tests/example_regression.rs`; runs `raxtax` (`-k 7`) on `example/diptera_*.fasta` and compares `raxtax.out` against `tests/data/example_k7.out.gz`. Per-query confidences and signals must match exactly, while lineage-only differences from non-deterministic tie-breaking are reported and tolerated.
  - To update the baseline after an intentional change, run with `RAXTAX_BLESS=1`. Do not bless a new baseline without asking.
- Format check: `cargo fmt --check` (apply with `cargo fmt`)
- Lint (must be warning-free): `cargo clippy --all-targets -- -D warnings`
- Example run from source: `cargo run --profile=ultra -- -k 7 -d example/diptera_references.fasta -i example/diptera_queries.fasta -o example/example_run`

Before finishing any change: `cargo fmt --check` and `cargo clippy --all-targets -- -D warnings` must both pass clean.

## Architecture

`raxtax` is a k-mer-based non-Bayesian taxonomic classifier (SINTAX-style). Pipeline, driven from `src/main.rs`:

1. Parse CLI args (`io::Args`, clap-based), open output/log files, load or initialize the checkpoint, and configure the `rayon` thread pool (with optional core pinning via `--pin`).
2. Count reference sequences (`parser::count_sequences_in_file`) and parse only the reference labels (FASTA or FASTQ, plain or `.gz`/`.gzip`) into a taxonomy `tree::Tree` (`parser::parse_reference_taxonomy`). Reference sequences are discarded during this pass and streamed later during classification; there is no on-disk database cache. Labels are expected as `tax=<lineage>;` (with an optional trailing bin ID, `tax=<lineage>;<bin>`) where `<lineage>` is a comma-separated taxonomy path.
3. Count query sequences and open the query file as a `parser::BatchedSequenceReader` (sized by `--query-batch-size`, default 4096; `0` = all remaining queries), skipping queries already recorded in the checkpoint.
4. `raxtax::raxtax()` consumes the query batches and streams the reference file in batches of `--reference-batch-size` (`0` = all at once) to build a reusable `tree::KMerMap` and accumulate k-mer intersections, then evaluates probabilities/lineages and sends results over a `crossbeam` channel to a dedicated writer thread that owns all output files.

Module responsibilities:

- **`parser.rs`** — FASTA/FASTQ parsing and sequence counting.
  - `parse_reference_taxonomy`: streams a reference FASTA/FASTQ file via `SequenceReader::from_file`, extracts `tax=<lineage>;<bin>?` annotations, discards sequences, and builds a `Tree`.
  - `FastaSequenceReader` / `FastqSequenceReader`: streaming `Iterator<Item = Result<LabeledSequence>>` over a `Box<dyn BufRead + Send>` — one record (label, 4-bit-encoded sequence) at a time.
  - `SequenceReader`: static-dispatch enum over `FastaSequenceReader` and `FastqSequenceReader`; `SequenceReader::from_file` picks format by extension and transparently decompresses `.gz`/`.gzip` files.
  - `BatchedSequenceReader<'a>`: wraps `SequenceReader` and yields `Vec<LabeledSequence>` batches, optionally skipping labels in a provided `HashSet<String>` (used for queries with the checkpoint's processed-query set, and for references with `None`).
  - `count_sequences_in_file`: SIMD-accelerated (`bytecount`) sequence count for FASTA/FASTQ (parallelized over byte chunks for uncompressed files, sequential for gzipped files).

- **`tree.rs`** — taxonomy tree and CSR k-mer index.
  - `Tree`: the reference taxonomy without sequences or k-mers — a multi-furcating `Node` tree built in lineage-sorted order (splitting each lineage on `,`) so each `Node::confidence_range` is a contiguous slice of reference indices, plus `sorted_idx: Vec<IndexType>` mapping reference file order to lineage-sorted index, and optional bin mappings.
  - `KMerMap`: CSR-layout inverted index (`offsets: Vec<usize>`, `data: Vec<IndexType>`) mapping each minimally-encoded canonical k-mer to the lineage-sorted indices of reference sequences in one reference batch. `KMerMap::rebuild()` does a two-pass count + fill (in sorted-index order so every row is ascending) while reusing buffers across batches.

- **`utils.rs`** — DNA ↔ k-mer encoding (`KMerEncodingData`, `encode`/`canonicalize`/`reverse_complement`, `seq_to_minenc_canon_kmer_iter` and `seq_to_unique_minenc_canon_kmers*` using Wittler's minimal canonical k-mer encoding, `decompress_sequence`), output-string formatting for the three result formats (`get_results*`), distance/norm helpers, and pinned thread-pool setup (`setup_threadpool_pinned`).

- **`prob.rs`** — the statistical core: given per-reference k-mer intersection counts, computes the probability each reference sequence has the highest intersection (log-space PMF/CMF over binomial coefficients, à la SINTAX).

- **`lineage.rs`** — `Lineage::evaluate()` walks the `Tree` from the root (using a prefix sum over sorted per-reference probabilities), aggregating hit probabilities up the taxonomy into per-level confidence values (`EvaluationResult`), and optionally determines the best taxonomic bin match.

- **`raxtax.rs`** — `raxtax()` drives classification across all query batches. If the whole reference fits in one batch (`reference_batch_size == 0` or `>= n_references`), `KMerMap` is built once upfront; otherwise `for_each_reference_batch()` streams the reference file once per query batch, rebuilding `KMerMap` and accumulating into a reused flat `intersections: Vec<u32>` buffer (`query_batch.len() * n_references`) via `accumulate_intersections()`. Once a query batch's intersections are complete, per-query `prob::highest_hit_prob_per_reference` → `lineage::Lineage::evaluate()` → `utils::get_results*` → channel send run in parallel with `rayon`.

- **`io.rs`** — CLI arg definitions (`Args`), output file management, and the checkpoint/resume system (`Checkpoint`, `FileFingerprint`). An interrupted run can be resumed: already-processed query labels are tracked in `raxtax.ckp`, truncated/incomplete output lines are reconciled, and processed labels are fed into `BatchedSequenceReader` as the skip set. A checkpoint is invalidated if the database file's fingerprint (path + size + mtime), `-k`/`--kmer-size`, or `--tsv` flag differ from what's recorded.

- **`build.rs`** — embeds git commit hash, build profile, rustflags and build date as env vars, surfaced at startup via `io::write_build_info`.

Notable constraints: k-mer size must satisfy `1 <= k <= 16` (odd k allow a more compact canonical k-mer representation); default `IndexType` (`u32`) caps the reference database at ~4 billion sequences unless built with `--features huge_db`.

# Rust conventions

- Prefer the standard library over new dependencies; ask before adding a crate.
- No speculative abstractions (extra traits, generics, config knobs) beyond
  what the current task needs.
- Match existing patterns in the codebase rather than introducing new ones.
- Avoid unnecessary clone(), unwrap(), or Box<dyn Trait> when a simpler form works.
- Keep diffs minimal — don't refactor unrelated code.
- Before finishing: cargo fmt --check and cargo clippy --all-targets -- -D warnings
