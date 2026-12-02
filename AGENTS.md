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
2. Count reference sequences (`parser::count_sequences_in_file`) and load the reference database (FASTA or FASTQ, plain or `.gz`/`.gzip`, or a cached `.bin` bincode file) into a `tree::Tree` (`parser::parse_reference_file`) held in memory. Labels are expected as `tax=<lineage>;` (with an optional trailing bin ID, `tax=<lineage>;<bin>`) where `<lineage>` is a comma-separated taxonomy path. Unless `--skip-db` is set (or loaded from `.bin`), the built `Tree` is serialized to a `.bin` file in the output directory and recorded in the checkpoint (`--only-db` exits after this step).
3. Count query sequences and open the query file as a `parser::BatchedSequenceReader`, skipping queries already recorded in the checkpoint so the query file never has to fit in memory at once.
4. `raxtax::raxtax()` consumes the query batches in parallel via `rayon`'s `par_bridge()` and sends results over a `crossbeam` channel to a dedicated writer thread that owns all output files.

Module responsibilities:

- **`parser.rs`** — FASTA/FASTQ parsing and sequence counting.
  - `parse_reference_file`: one-shot parse of a reference FASTA/FASTQ file into a `Tree`, or deserialization of a cached `.bin` `Tree` (validating that `k` matches).
  - `FastaSequenceReader` / `FastqSequenceReader`: streaming `Iterator<Item = Result<LabeledSequence>>` over a `Box<dyn BufRead + Send>` — one record (label, 4-bit-encoded sequence) at a time.
  - `SequenceReader`: static-dispatch enum over `FastaSequenceReader` and `FastqSequenceReader`; `SequenceReader::from_file` picks format by extension (rejecting `.bin`) and transparently decompresses `.gz`/`.gzip` files.
  - `BatchedSequenceReader<'a>`: wraps `SequenceReader` and yields `Vec<LabeledSequence>` batches, filtering out labels already present in the checkpoint's processed-query set.
  - `count_sequences_in_file`: SIMD-accelerated (`bytecount`) sequence count for FASTA/FASTQ (parallelized over byte chunks for uncompressed files, sequential for gzipped files; returns `0` for `.bin`).

- **`tree.rs`** — the loaded reference database: a multi-furcating taxonomy `Node` tree (built in lineage-sorted order, splitting each lineage on `,`, so each `Node::confidence_range` is a contiguous slice of reference indices) plus a CSR-layout k-mer index (`k_mer_map_offsets: Vec<usize>`, `k_mer_map_data: Vec<IndexType>`, accessed via `Tree::kmer_row()`), mapping each minimally-encoded canonical k-mer to the sorted reference sequence indices that contain it. `Tree` is (de)serializable via `bincode` and cached to a `.bin` file in the output directory (see `--skip-db`/`--only-db`).

- **`utils.rs`** — DNA ↔ k-mer encoding (`KMerEncodingData`, `encode`/`canonicalize`/`reverse_complement`, `seq_to_minenc_canon_kmer_iter` / `seq_to_unique_minenc_canon_kmers` using Wittler's minimal canonical k-mer encoding, `decompress_sequence`), output-string formatting for the three result formats (`get_results*`), distance/norm helpers, and pinned thread-pool setup (`setup_threadpool_pinned`).

- **`prob.rs`** — the statistical core: given per-reference k-mer intersection counts, computes the probability each reference sequence has the highest intersection (log-space PMF/CMF over binomial coefficients, à la SINTAX).

- **`lineage.rs`** — `Lineage::evaluate()` walks the `Tree` from the root (using a prefix sum over sorted per-reference probabilities), aggregating hit probabilities up the taxonomy into per-level confidence values (`EvaluationResult`), and optionally determines the best taxonomic bin match.

- **`raxtax.rs`** — `raxtax()` consumes the batched query iterator in parallel via `rayon`'s `par_bridge().try_for_each_init(...)` with a reusable per-thread intersection buffer. For each query: unique canonical k-mers → intersect against `tree.kmer_row()` → `prob::highest_hit_prob_per_reference` → `lineage::Lineage::evaluate()` → format results (`utils::get_results*`) → send over the channel.

- **`io.rs`** — CLI arg definitions (`Args`), output file management, and the checkpoint/resume system (`Checkpoint`, `FileFingerprint`). An interrupted run can be resumed: already-processed query labels are tracked in `raxtax.ckp`, incomplete output lines are reconciled, and processed labels are fed into `BatchedSequenceReader` as the skip set. A checkpoint is invalidated (and the reference db reparsed) if the database file's fingerprint (path + size + mtime), `-k`/`--kmer-size`, or `--tsv` flag differ from what's recorded.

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
