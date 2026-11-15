# RAxTax - `raxtax` Accelerates Taxonomic Classification

This is a work-in-progress fork of the original `raxtax` project, go check it out: [github](https://github.com/noahares/raxtax/), [paper](https://academic.oup.com/bioinformatics/article/41/12/btaf620/8328298)

`raxtax` is a fast and efficient k-mer-based non-Bayesian taxonomic classifier for DNA sequences.
The manuscript is available at [Bioinformatics](https://doi.org/10.1093/bioinformatics/btaf620).
This project is heavily inspired by the SINTAX algorithm [[1]](#1).
K-mers are encoded using a minimal encoding scheme for canonical k-mers [[2]](#2).

## Installation

<!-- ### Precompiled Binaries -->
<!---->
<!-- Precompiled binaries are available from the [Github Release page](https://github.com/noahares/raxtax/releases/) for Linux, Windows and macOS (Intel and Apple Silicon). -->
<!---->
<!-- ### Bioconda (only 64-bit Linux and 64-bit macOS) -->
<!---->
<!-- `raxtax` can be installed via: -->
<!---->
<!-- ```sh -->
<!-- conda install bioconda::raxtax -->
<!-- ``` -->
<!---->
<!-- ### [crates.io](https://crates.io/crates/raxtax) -->
<!---->
<!-- `raxtax` can be installed via: -->
<!---->
<!-- ```sh -->
<!-- cargo install raxtax -->
<!-- ``` -->

This is a work-in-progress and experimental project. Precompiled binaries are not yet available, but you can install from source:

```sh
git clone https://github.com/Max-Wurthmann/raxtax
cd raxtax
cargo build --profile=ultra
```

<!-- ### Galaxy -->
<!---->
<!-- `raxtax` is available through the Galaxy toolshed. If you want to use it there, ask your Galaxy administrator to install it. -->

## Usage

### Example

See [`example/`](https://github.com/noahares/raxtax/tree/main/example) for example data to run `raxrax`.

The files `example/diptera_references.fasta` and `example/diptera_queries.fasta` contain *Diptera* sequences for a quick example run of `raxtax`.
If you did not clone this repository to acquire the `raxtax` executable, you may have to download these files from GitHub manually.

From the project root (otherwise adjust the paths) run:

```sh
# with raxtax installed
<path/to/raxtax> -k 11 -d example/diptera_references.fasta -i example/diptera_queries.fasta -o example/example_run

# from source
cargo run --profile=ultra -- -k 11 -d example/diptera_references.fasta -i example/diptera_queries.fasta -o example/example_run
```

This creates a new folder `example/example_run` with the taxonomic assignments and confidence values for each query in `raxtax.out` and various log messages in `raxtax.log`.

### Option Overview

```text
Options:
  -d, --database-path <DATABASE_PATH>
          Path to the database fasta or fastq file
  -i, --query-file <QUERY_FILE>
          Path to the query file
  -k, --kmer-size <KMER_SIZE>
          k-mer size must satisfy 1 <= k <= 16
  -t, --threads <THREADS>
          Number of threads
          If 0, uses all available threads [default: 0]
      --query-batch-size <QUERY_BATCH_SIZE>
          Number of queries to read and process per batch.
          The intersection sizes of a whole batch are kept in memory,
          which takes about 4 bytes * batch size * number of reference sequences.
          Lower values reduce memory usage, but every batch takes one pass over the reference.
          Passing 0 is equivalent to passing the total number of queries in the query file. [default: 4096]
      --reference-batch-size <REFERENCE_BATCH_SIZE>
          Number of reference sequences to read and turn into a k-mer map per batch.
          Lower values reduce memory usage, but unless the whole reference fits into one batch,
          the reference file is read once per query batch.
          Passing 0 is equivalent to passing the total number of sequences in the reference file. [default: 0]
      --tsv
          Output primary result file in tsv format
      --binning
          Output best taxonomic bin for each query
  -c, --clean
          Remove checkpoint files after a successful run
  -o, --prefix <PREFIX>
          Output prefix [default: raxtax]
      --redo
          Force override of existing output files
      --pin
          Use thread pinning
  -v, --verbose...
          Increase logging verbosity
  -q, --quiet...
          Decrease logging verbosity
  -h, --help
          Print help
  -V, --version
          Print version
```

### Input Database (`-d`)

The database can be provided in FASTA or FASTQ format.
It is possible to provide the file as a Gzip archive (`.gzip` or `.gz`).

Sequence identifier should have the form `tax=<lineage>;`.
Everything after `tax=` is parsed as a comma-separated list of lineage nodes and is terminated by a semicolon.
Lineages may have different depth, the only requirement is that they can be parsed into a multi-furcating tree.
We use phylum to sequence for the examples in this README to aid readability.
For example, an entry may look like this:

```sh
# example FASTA
>metadata;tax=Arthropoda,Insecta,Diptera,Muscidae,Musca,Musca_domestica;
ACTCGATAC
```

### Input Query (`-i`)

The queries can also be provided in FASTA or FASTQ format (optionally gzipped).
For FASTA files, the sequence label should not contain the `>` character, as this will throw off the counter for the number of queries, which can throw off the progress bar.

```sh
# example FASTA
>query1
ACTCGATAC
```

### Output (`-o`)

`raxtax` will produce 2 primary output files under the prefix specified with `-o` (defaults to `raxtax/`).

1. `<PREFIX>/raxtax.out` is the full result of the analysis. It contains for each query sequence a line for each database sequence where the confidence value is above 0.01 (confidence values are between 0 and 1).
**If no database sequence fulfills this criterion, a single line containing the best match is printed**.
In this case, values are rounded up to 0.01.
The format is (tab separated):

```sh
query1    Arthropoda,Insecta,Diptera,Muscidae,Musca,Musca_domestica    1.0,1.0,0.8,0.68,0.52,0.31  0.67456  0.71234
```

The first part is simply the query label.
The second part is the taxonomic lineage of the respective database sequence.
The third part contains the confidence values for each level of the taxonomic lineage.
**It is important to understand that these values are always relative to the sequences in the database and therefore should be interpreted carefully.**
To this end, we include a fourth and fifth value indicating the confidence in the reported lineage (local signal) and confidence in the confidence values themselves on sequence level (global signal).
These are again between 0 and 1, where 1 indicates high confidence.
For more information, see the manuscript.

1. `<PREFIX>/raxtax.log` is the log file where more or less useful information accumulates.
With the default command line parameters, only warnings and errors will be collected.
With `-v` additional information about runtime and the size of the database are printed.
With `-vv` debug messages are also included.
Generally, if a warning or error occurs, the program will inform you through `stderr` and refer you to the log file if needed.

2. (*optional* via `--tsv`) `<PREFIX>/raxtax.tsv` is pretty much the same as the first output file but slightly more convenient for viewing in your favorite spreadsheet editor.
In this file, the taxonomic lineage and confidence values are interleaved, and the query sequence is also printed at the end:

```sh
query1  Arthropoda  1.0 Insecta 1.0 Diptera 0.8 Muscidae    0.68    Musca   0.52    Musca_domestica 0.31    0.67456 0.71234 ACTCGATAC
```

### K-mer Size (-k)

`-k` is a required option. It determines the length of the k-mers that are used to compare the queries to the references.
K must be between 1 and 16 (inclusive).
Choosing large k (k >= 15) significantly increase the memory footprint of `raxtax` and is not recommended for most use cases.
Choosing small k (k <= 5) will make the analysis less accurate.
As a rule of thumb, we recommend k=11 for most use cases.
If you have very long sequences (>= 1Mbp) then k>=13 might be a good choice.
Also note that odd k allow for slightly more efficient representation of the k-mers in memory [[2]](#2).

### Other Options

`--query-batch-size` controls how many queries are read from the query file and processed at once (default `4096`, `0` means all queries at once).
For every query in a batch, the number of k-mers it shares with every reference sequence is kept until the batch is finished, which takes about `4 bytes * batch size * number of reference sequences`.
For large reference databases, reduce this value to lower the memory usage.

`--reference-batch-size` controls how many reference sequences are read and turned into a k-mer map at once (default `0`, meaning the whole reference database).
By default, the k-mer map of the whole reference database is built once and kept in memory for the whole run.
If that does not fit into memory, a smaller value streams the reference database in batches, so only the k-mer map of one batch is in memory at a time.
In that case, the reference file is read once per query batch, so the runtime grows with the number of query batches: increase `--query-batch-size` as far as memory allows.

`--clean` will remove the checkpoint files (`raxtax.json` and `raxtax.ckp`) after a successful run.

`--threads` may be omitted most of the time and `raxtax` will use as many cores as your system has available. Because the analysis is *embarrassingly parallel*, this is a sensible default.
However, if you experience problems due to hyper-threading, you might want to reduce the number of threads, to increase parallel efficiency.

`--redo` will enable overwriting of existing output files. **Use at your own risk!**

`--pin` enables thread-pinning. On Linux, this will try to avoid hyper-threading and crossing sockets whenever possible. On other platforms, threads will still be pinned but in order of their IDs **which might affect performance negatively.**

## Important Implementation Details

We suggest a threshold of 0.01 for confidence values to be considered (`F64_OUTPUT_ACCURACY` also in `src/utils.rs`).
For technical reasons this is the number of digits after the decimal point, so currently this is 2.

If the database contains duplicate sequences that have different lineages above the lowest taxonomic level a warning will be emitted.

## Gigantic Databases

Per default, `raxtax` uses 32-bit indices for indexing reference sequences.
This makes things a lot faster, but trying to run it with more than $2^{32}$ (~4 Billion) reference sequences will fail.
In this case, compile it with `--features huge_db` to use 64-bit indices (on 64-bit systems).
An error message will be displayed if too many reference sequences are used with the 32-bit indices version.

## Checkpointing

Since v.1.3.0 `raxtax` comes with default checkpointing to prevent data loss in case of unforeseen crashes (i.e. terminated by the OS scheduler). Every time a query batch finishes, its results will be written to the output files.
To restart from the latest checkpoint, run `raxtax` with the same options for `-d <path> -k <value> --tsv <bool> --prefix <path>`.
The checkpoint is only used if the database file is unchanged (same path, size and modification time).
The log file and result files will be appended to in subsequent runs.

**Caution**: Running with `--redo` will override any checkpoints!

**Advanced usage**: Checkpoint information is saved in `<prefix>/raxtax.json` in JSON format and therefore can be manually adjusted to make the checkpoint cooperate if e.g. the database file was moved.
The list of already processed queries is kept in `<prefix>/raxtax.ckp` and can be adjusted if some queries need to be re-run.
**Do this at your own risk!**

## References

<a id="1">[1]</a>
Edgar, Robert C. "SINTAX: A Simple Non-Bayesian Taxonomy Classifier for 16S and ITS Sequences." bioRxiv, 2016, p. 074161. <https://doi.org/10.1101/074161>.

<a id="2">[2]</a>
Wittler, Roland. "General Encoding of Canonical k-mers." Peer Community Journal, vol. 3, 2023, p. e87. <https://doi.org/10.24072/pcjournal.323>.

## Copyright

Up until **v1.4.1** this work was licensed under CC BY-NC-SA 4.0.

Since **v1.5.0** `raxtax` is licensed under GNU Affero General Public License v3.0 (GNU AGPLv3).
To view a copy of this license, visit <https://www.gnu.org/licenses/>.

If you would like to use `raxtax` but can't comply with the license terms (e.g. closed source commercial use) contact Alexandros Stamatakis via <stamatak@ics.forth.gr> for a commercial license.
