use std::fs::File;
use std::io::Read;
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

use ahash::HashSet;
use anyhow::{bail, ensure, Context, Result};
use binseq::{cbq, BinseqRecord, ParallelProcessor, ParallelReader};

use crate::utils::{record_to_unique_minenc_canon_kmers_into, DisjointMutSlice, KMerEncodingData};

const MIN_CBQ_FILE_LEN: usize =
    size_of::<cbq::FileHeader>() + size_of::<cbq::IndexHeader>() + size_of::<cbq::IndexFooter>();

fn non_cbq_error_message(path: &Path) -> String {
    format!(
        "Input file '{}' is not in BINSEQ CBQ (.cbq) format. \
         raxtax requires .cbq input files; please convert your files using \
         ArcInstitute/bqtools (https://github.com/ArcInstitute/bqtools), \
         e.g. `bqtools encode <input> -o <output.cbq>`.",
        path.display()
    )
}

/// Opens and validates a `.cbq` file as a memory-mapped [`cbq::MmapReader`].
/// Returns a descriptive error pointing to `ArcInstitute/bqtools` if non-CBQ input is detected.
pub fn open_cbq_file(path: &Path) -> Result<cbq::MmapReader> {
    let mut file =
        File::open(path).with_context(|| format!("Failed to open '{}'", path.display()))?;
    let metadata = file
        .metadata()
        .with_context(|| format!("Failed to read metadata of '{}'", path.display()))?;
    if !metadata.is_file() {
        bail!("'{}' is not a regular file", path.display());
    }

    let mut magic = [0_u8; cbq::FILE_MAGIC.len()];
    match file.read_exact(&mut magic) {
        Ok(()) if &magic == cbq::FILE_MAGIC => {}
        Ok(()) => bail!("{}", non_cbq_error_message(path)),
        Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => {
            bail!("{}", non_cbq_error_message(path));
        }
        Err(e) => return Err(e).with_context(|| format!("Failed to read '{}'", path.display())),
    }

    let file_len = metadata.len();
    if file_len < MIN_CBQ_FILE_LEN as u64 {
        bail!("Truncated or corrupted CBQ file '{}'", path.display());
    }

    cbq::MmapReader::new(path)
        .with_context(|| format!("Failed to read CBQ file '{}'", path.display()))
}

/// Opens a reference database `.cbq` file and verifies that it is non-empty and stores sequence
/// headers (required for `tax=<lineage>;` annotations).
pub fn open_reference_cbq_file(path: &Path) -> Result<cbq::MmapReader> {
    let reader = open_cbq_file(path)?;
    ensure!(
        reader.num_records() > 0,
        "Reference CBQ file '{}' contains no sequences",
        path.display()
    );
    ensure!(
        reader.header().has_headers(),
        "Reference CBQ file '{}' was encoded without sequence headers, which are required for \
         'tax=<lineage>;' annotations. Re-encode with headers enabled using ArcInstitute/bqtools \
         (https://github.com/ArcInstitute/bqtools).",
        path.display()
    );
    Ok(reader)
}

/// A query record in the current batch: its label and its sorted, deduplicated canonical k-mers.
#[derive(Debug, Default, PartialEq, Eq)]
pub struct QueryRecord {
    pub label: String,
    pub kmers: Vec<u32>,
    kept: bool,
}

impl QueryRecord {
    pub fn new(label: String, kmers: Vec<u32>) -> Self {
        Self {
            label,
            kmers,
            kept: true,
        }
    }
}

/// Heap memory usage breakdown for a [`QueryBatch`], in bytes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct QueryBatchMemory {
    pub records_allocated: usize,
    pub labels_used: usize,
    pub labels_allocated: usize,
    pub kmers_used: usize,
    pub kmers_allocated: usize,
}

impl QueryBatchMemory {
    pub fn total_allocated(&self) -> usize {
        self.records_allocated + self.labels_allocated + self.kmers_allocated
    }
}

/// Reusable buffer of query records for one query batch. Inner `String` and `Vec<u32>` capacities
/// are retained across [`QueryBatchReader::next_batch`] calls to avoid reallocations.
#[derive(Debug, Default)]
pub struct QueryBatch {
    records: Vec<QueryRecord>,
    len: usize,
}

impl QueryBatch {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_capacity(cap: usize) -> Self {
        Self {
            records: Vec::with_capacity(cap),
            len: 0,
        }
    }

    pub fn as_slice(&self) -> &[QueryRecord] {
        &self.records[..self.len]
    }

    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Computes heap bytes used by active records and total heap bytes allocated
    /// (including retained capacity in inactive slots from earlier batches).
    pub fn memory_usage(&self) -> QueryBatchMemory {
        let records_allocated = self.records.capacity() * size_of::<QueryRecord>();
        let mut labels_used = 0_usize;
        let mut labels_allocated = 0_usize;
        let mut kmers_used = 0_usize;
        let mut kmers_allocated = 0_usize;

        for record in &self.records[..self.len] {
            labels_used += record.label.len();
            labels_allocated += record.label.capacity();
            kmers_used += record.kmers.len() * size_of::<u32>();
            kmers_allocated += record.kmers.capacity() * size_of::<u32>();
        }
        for record in &self.records[self.len..] {
            labels_allocated += record.label.capacity();
            kmers_allocated += record.kmers.capacity() * size_of::<u32>();
        }

        QueryBatchMemory {
            records_allocated,
            labels_used,
            labels_allocated,
            kmers_used,
            kmers_allocated,
        }
    }
}

#[derive(Clone)]
struct QueryBatchProcessor<'a> {
    range_start: usize,
    encoding_data: &'a KMerEncodingData,
    seq_to_skip: Option<&'a HashSet<String>>,
    slots: DisjointMutSlice<'a, QueryRecord>,
    // Option is thread_local, None if no pinning is required (anymore). Some if pinning is enabled, and the AtomicUsize is used to assign a unique thread ID to each thread.
    next_tid: Option<&'a AtomicUsize>,
}

impl ParallelProcessor for QueryBatchProcessor<'_> {
    fn process_record<R: BinseqRecord>(&mut self, record: R) -> binseq::Result<()> {
        if let Some(next_tid) = self.next_tid.take() {
            // called once per thread if pin is enabled, not at all otherwise
            crate::utils::pin_current_thread(next_tid.fetch_add(1, Ordering::Relaxed));
        }
        let global_idx = record.index() as usize;
        let local_idx = global_idx.checked_sub(self.range_start).with_context(|| {
            format!(
                "CBQ record index {global_idx} precedes requested range start {}",
                self.range_start
            )
        })?;
        let label = std::str::from_utf8(record.sheader())?.trim();

        let slot = self.slots.claim_mut(local_idx)?;
        if self
            .seq_to_skip
            .is_some_and(|skip| !skip.is_empty() && skip.contains(label))
        {
            slot.kept = false;
            return Ok(());
        }

        slot.kept = true;
        slot.label.clear();
        slot.label.push_str(label);
        record_to_unique_minenc_canon_kmers_into(&record, self.encoding_data, &mut slot.kmers);
        Ok(())
    }
}

/// Streams batches of queries from a `.cbq` file in parallel, extracting unique canonical k-mers
/// directly from `binseq` records (uniting both mates for paired-end `.cbq` files) and skipping
/// any labels present in `seq_to_skip`.
pub struct QueryBatchReader<'a> {
    reader: cbq::MmapReader,
    total_records: usize,
    pub batch_size: usize,
    cursor: usize,
    pub encoding_data: &'a KMerEncodingData,
    claimed: Vec<AtomicBool>,
    threads: usize,
    seq_to_skip: Option<&'a HashSet<String>>,
}

impl<'a> QueryBatchReader<'a> {
    pub fn new(
        reader: cbq::MmapReader,
        batch_size: usize,
        encoding_data: &'a KMerEncodingData,
        threads: usize,
        seq_to_skip: Option<&'a HashSet<String>>,
    ) -> Self {
        let num_queries = reader.num_records();
        let effective_batch_size = if batch_size == 0 {
            // interpret batch_size=0 as batch_size=total_queries
            num_queries.clamp(1, u32::MAX as usize)
        } else {
            batch_size.min(num_queries.max(1)).min(u32::MAX as usize)
        };
        Self {
            reader,
            total_records: num_queries,
            cursor: 0,
            batch_size: effective_batch_size,
            encoding_data,
            threads,
            seq_to_skip,
            claimed: Vec::new(),
        }
    }

    pub fn from_file(
        path: &Path,
        batch_size: usize,
        encoding_data: &'a KMerEncodingData,
        threads: usize,
        seq_to_skip: Option<&'a HashSet<String>>,
    ) -> Result<Self> {
        let reader = open_cbq_file(path)?;
        Ok(Self::new(
            reader,
            batch_size,
            encoding_data,
            threads,
            seq_to_skip,
        ))
    }

    /// Populates `batch` with up to `self.batch_size` unprocessed queries, reusing `batch`'s
    /// allocations. Returns `Ok(true)` if at least one query was read, or `Ok(false)` at EOF.
    pub fn next_batch(&mut self, batch: &mut QueryBatch) -> Result<bool> {
        let mut filled = 0_usize;
        let has_skip = self.seq_to_skip.is_some_and(|skip| !skip.is_empty());

        while filled < self.batch_size && self.cursor < self.total_records {
            let needed = self.batch_size - filled;
            let chunk_start = self.cursor;
            let chunk_end = (chunk_start + needed).min(self.total_records);
            let chunk_len = chunk_end - chunk_start;

            if batch.records.len() < filled + chunk_len {
                batch
                    .records
                    .resize_with(filled + chunk_len, QueryRecord::default);
            }
            if self.claimed.len() < chunk_len {
                self.claimed
                    .resize_with(chunk_len, || AtomicBool::new(false));
            }

            {
                let target_slice = &mut batch.records[filled..filled + chunk_len];
                let slots = DisjointMutSlice::new(target_slice, &mut self.claimed);
                let next_tid = AtomicUsize::new(0);
                let processor = QueryBatchProcessor {
                    range_start: chunk_start,
                    encoding_data: self.encoding_data,
                    seq_to_skip: self.seq_to_skip,
                    slots,
                    next_tid: crate::utils::pinning_enabled().then_some(&next_tid),
                };
                self.reader.clone().process_parallel_range(
                    processor,
                    self.threads,
                    chunk_start..chunk_end,
                )?;
            }

            if let Some(missing_offset) = self.claimed[..chunk_len]
                .iter_mut()
                .position(|flag| !*flag.get_mut())
            {
                bail!(
                    "Corrupted CBQ file: missing record at index {}",
                    chunk_start + missing_offset
                );
            }

            self.cursor = chunk_end;

            if has_skip {
                let filled_before = filled;
                for i in 0..chunk_len {
                    let src_idx = filled_before + i;
                    if batch.records[src_idx].kept {
                        if filled != src_idx {
                            batch.records.swap(filled, src_idx);
                        }
                        filled += 1;
                    }
                }
            } else {
                filled += chunk_len;
            }
        }

        batch.len = filled;
        Ok(filled > 0)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use std::path::Path;

    use ahash::{HashSet, HashSetExt};
    use binseq::cbq::{ColumnarBlockWriter, FileHeaderBuilder};
    use binseq::write::{BinseqWriterBuilder, Format};
    use binseq::SequencingRecordBuilder;
    use itertools::Itertools;

    use super::{
        open_cbq_file, open_reference_cbq_file, QueryBatch, QueryBatchReader, QueryRecord,
    };
    use crate::tree::{KMerMap, Tree};
    use crate::utils::{
        encode, reverse_complement, seq_to_unique_minenc_canon_kmers, KMerEncodingData,
    };

    pub(crate) fn write_unpaired_cbq(
        path: &Path,
        records: &[(&str, &[u8])],
        with_headers: bool,
        block_size: usize,
    ) {
        let header = FileHeaderBuilder::new()
            .paired(false)
            .headers(with_headers)
            .qualities(false)
            .flags(false)
            .block_size(block_size)
            .build();
        let file = std::fs::File::create(path).unwrap();
        let mut writer = ColumnarBlockWriter::new(file, header).unwrap();
        for &(label, seq) in records {
            let mut builder = SequencingRecordBuilder::default().s_seq(seq);
            if with_headers {
                builder = builder.s_header(label.as_bytes());
            }
            writer.push(builder.build().unwrap()).unwrap();
        }
        writer.finish().unwrap();
    }

    pub(crate) fn write_paired_cbq(
        path: &Path,
        records: &[(&str, &[u8], &[u8])],
        block_size: usize,
    ) {
        let header = FileHeaderBuilder::new()
            .paired(true)
            .headers(true)
            .qualities(false)
            .flags(false)
            .block_size(block_size)
            .build();
        let file = std::fs::File::create(path).unwrap();
        let mut writer = ColumnarBlockWriter::new(file, header).unwrap();
        for &(label, sseq, xseq) in records {
            let rec = SequencingRecordBuilder::default()
                .s_header(label.as_bytes())
                .x_header(label.as_bytes())
                .s_seq(sseq)
                .x_seq(xseq)
                .build()
                .unwrap();
            writer.push(rec).unwrap();
        }
        writer.finish().unwrap();
    }

    fn tree_and_query_kmer_map(records: &[(&str, &[u8])], k: u32, path: &Path) -> (Tree, KMerMap) {
        write_unpaired_cbq(path, records, true, 1 << 16);
        let reader = open_reference_cbq_file(path).unwrap();
        let encoding_data = KMerEncodingData::new(k).unwrap();
        let tree = Tree::from_parallel_reader(&reader, path, 2).unwrap();
        let query_records = records
            .iter()
            .map(|&(label, seq)| {
                QueryRecord::new(
                    label.to_string(),
                    seq_to_unique_minenc_canon_kmers(seq, &encoding_data),
                )
            })
            .collect_vec();
        let mut kmer_map = KMerMap::new(&encoding_data);
        kmer_map.rebuild(&query_records);
        (tree, kmer_map)
    }

    #[test]
    fn test_cbq_taxonomy_and_kmer_map() {
        let minenc_8mer = |kmer| {
            encode(
                kmer,
                reverse_complement(kmer, 8),
                &KMerEncodingData::new(8).unwrap(),
            ) as usize
        };
        let records: &[(&str, &[u8])] = &[
            (
                "Badabing|Badabum;tax=p:Phylum1,c:Class1,o:Order1,f:Family1,g:Genus1,s:Species1;",
                b"AAACCCTTTGGGA",
            ),
            (
                "Badabing|Badabum;tax=p:Phylum1,c:Class1,o:Order1,f:Family1,g:Genus1,s:Species2;",
                b"ATACGCTTTGGGA",
            ),
            (
                "Badabing|Badabum;tax=p:Phylum1,c:Class1,o:Order4,f:Family5,g:Genus2,s:Species3;",
                b"ATCCGCTATGGGA",
            ),
            (
                "Badabing|Badabum;tax=p:Phylum1,c:Class2,o:Order2,f:Family3,g:Genus3,s:Species6;",
                b"ATACGCTTTGCGT",
            ),
            (
                "Badabing|Badabum;tax=p:Phylum1,c:Class1,o:Order1,f:Family1,g:Genus1,s:Species2;",
                b"GTGCGCTATGCGA",
            ),
            (
                "Badabing|Badabum;tax=p:Phylum2,c:Class3,o:Order3,f:Family4,g:Genus4,s:Species5;",
                b"ATACGCTTTGCGT",
            ),
        ];

        let path = std::env::temp_dir().join("raxtax_test_cbq_taxonomy_and_kmer_map.cbq");
        let (tree, kmer_map) = tree_and_query_kmer_map(records, 8, &path);
        std::fs::remove_file(&path).unwrap();

        // KMerMap now indexes query batch positions (0..6 in input order)
        assert_eq!(
            kmer_map
                .kmer_row(minenc_8mer(0b0001_0101_1111_1110))
                .iter()
                .collect_vec(),
            &[&0]
        );
        assert_eq!(
            kmer_map
                .kmer_row(minenc_8mer(0b0000_1001_1011_0011))
                .iter()
                .collect_vec(),
            &[&1, &3, &5]
        );
        assert_eq!(
            kmer_map
                .kmer_row(minenc_8mer(0b0101_0011_0010_0110))
                .iter()
                .collect_vec(),
            &[&2]
        );
        assert_eq!(tree.num_tips, 6);
        assert_eq!(
            tree.lineages,
            vec![
                String::from("p:Phylum1,c:Class1,o:Order1,f:Family1,g:Genus1,s:Species1"),
                "p:Phylum1,c:Class1,o:Order1,f:Family1,g:Genus1,s:Species2".into(),
                "p:Phylum1,c:Class1,o:Order1,f:Family1,g:Genus1,s:Species2".into(),
                "p:Phylum1,c:Class1,o:Order4,f:Family5,g:Genus2,s:Species3".into(),
                "p:Phylum1,c:Class2,o:Order2,f:Family3,g:Genus3,s:Species6".into(),
                "p:Phylum2,c:Class3,o:Order3,f:Family4,g:Genus4,s:Species5".into(),
            ]
        );
    }

    #[test]
    fn test_kmers() {
        let minenc_8mer = |kmer| {
            encode(
                kmer,
                reverse_complement(kmer, 8),
                &KMerEncodingData::new(8).unwrap(),
            ) as usize
        };
        let records: &[(&str, &[u8])] = &[
            (
                "Badabing|Badabum;tax=p:Phylum1,c:Class1,o:Order1,f:Family1,g:Genus1,s:Species1;",
                b"AAACCCCGT",
            ),
            (
                "Badabing|Badabum;tax=p:Phylum1,c:Class1,o:Order1,f:Family1,g:Genus1,s:Species1;",
                b"TAACCCCGG",
            ),
            (
                "Badabing|Badabum;tax=p:Phylum1,c:Class1,o:Order1,f:Family1,g:Genus2,s:Species3;",
                b"TTTAAAACC",
            ),
            (
                "Badabing|Badabum;tax=p:Phylum1,c:Class1,o:Order1,f:Family1,g:Genus2,s:Species3;",
                b"TTTAAAACA",
            ),
            (
                "Badabing|Badabum;tax=p:Phylum1,c:Class2,o:Order2,f:Family2,g:Genus3,s:Species4;",
                b"AAACCCCGG",
            ),
        ];

        let path = std::env::temp_dir().join("raxtax_test_cbq_kmers.cbq");
        let (_, kmer_map) = tree_and_query_kmer_map(records, 8, &path);
        std::fs::remove_file(&path).unwrap();

        assert_eq!(
            // AAACCCCG
            kmer_map
                .kmer_row(minenc_8mer(0b01_0101_0110))
                .iter()
                .collect_vec(),
            &[&0, &4]
        );
        assert_eq!(
            // AACCCCGG
            kmer_map
                .kmer_row(minenc_8mer(0b0101_0101_1010))
                .iter()
                .collect_vec(),
            &[&1, &4]
        );
        assert_eq!(
            // AACCCCGT
            kmer_map
                .kmer_row(minenc_8mer(0b101_0101_1011))
                .iter()
                .collect_vec(),
            &[&0]
        );
        assert_eq!(
            // CGGGGTTA
            kmer_map
                .kmer_row(minenc_8mer(0b0110_1010_1011_1100))
                .iter()
                .collect_vec(),
            &[&1]
        );
        assert_eq!(
            // GGTTTTAA
            kmer_map
                .kmer_row(minenc_8mer(0b1010_1111_1111_0000))
                .iter()
                .collect_vec(),
            &[&2]
        );
        assert_eq!(
            // GTTTTAAA
            kmer_map
                .kmer_row(minenc_8mer(0b1011_1111_1100_0000))
                .iter()
                .collect_vec(),
            &[&2, &3]
        );
    }

    #[test]
    fn test_non_cbq_files_rejected_with_bqtools_hint() {
        let dir = std::env::temp_dir();

        // Plain FASTA
        let fasta_path = dir.join("raxtax_test_reject.fasta");
        std::fs::write(&fasta_path, ">q1\nACGTACGT\n").unwrap();
        let err = open_cbq_file(&fasta_path).err().unwrap().to_string();
        assert!(err.contains("ArcInstitute/bqtools"), "got: {err}");
        std::fs::remove_file(&fasta_path).unwrap();

        // Fake .cbq containing FASTQ text
        let fake_cbq_path = dir.join("raxtax_test_fake.cbq");
        std::fs::write(&fake_cbq_path, "@q1\nACGTACGT\n+\nIIIIIIII\n").unwrap();
        let err = open_cbq_file(&fake_cbq_path).err().unwrap().to_string();
        assert!(err.contains("ArcInstitute/bqtools"), "got: {err}");
        std::fs::remove_file(&fake_cbq_path).unwrap();

        // Empty 0-byte file
        let empty_path = dir.join("raxtax_test_zero_bytes.cbq");
        std::fs::write(&empty_path, b"").unwrap();
        let err = open_cbq_file(&empty_path).err().unwrap().to_string();
        assert!(err.contains("ArcInstitute/bqtools"), "got: {err}");
        std::fs::remove_file(&empty_path).unwrap();

        // VBQ file (valid BINSEQ, but not CBQ)
        let vbq_path = dir.join("raxtax_test_reject.vbq");
        {
            let file = std::fs::File::create(&vbq_path).unwrap();
            let mut writer = BinseqWriterBuilder::new(Format::Vbq)
                .headers(true)
                .build(file)
                .unwrap();
            let rec = SequencingRecordBuilder::default()
                .s_header(b"q1")
                .s_seq(b"ACGTACGT")
                .build()
                .unwrap();
            writer.push(rec).unwrap();
            writer.finish().unwrap();
        }
        let err = open_cbq_file(&vbq_path).err().unwrap().to_string();
        assert!(err.contains("ArcInstitute/bqtools"), "got: {err}");
        std::fs::remove_file(&vbq_path).unwrap();
    }

    #[test]
    fn test_reference_cbq_validation_edge_cases() {
        let dir = std::env::temp_dir();

        // Headerless CBQ rejected for references
        let no_hdr_path = dir.join("raxtax_test_ref_no_headers.cbq");
        write_unpaired_cbq(&no_hdr_path, &[("ignored", b"ACGTACGT")], false, 1 << 16);
        let err = open_reference_cbq_file(&no_hdr_path)
            .err()
            .unwrap()
            .to_string();
        assert!(err.contains("without sequence headers"), "got: {err}");
        std::fs::remove_file(&no_hdr_path).unwrap();

        // Valid 0-record CBQ rejected for references
        let empty_cbq_path = dir.join("raxtax_test_ref_empty_records.cbq");
        write_unpaired_cbq(&empty_cbq_path, &[], true, 1 << 16);
        let err = open_reference_cbq_file(&empty_cbq_path)
            .err()
            .unwrap()
            .to_string();
        assert!(err.contains("contains no sequences"), "got: {err}");
        std::fs::remove_file(&empty_cbq_path).unwrap();
    }

    #[test]
    fn test_multiblock_reference_taxonomy_with_bins() {
        let dir = std::env::temp_dir();
        let path = dir.join("raxtax_test_multiblock_ref.cbq");
        let records: Vec<(String, Vec<u8>)> = (0..20)
            .map(|i| {
                let label = format!("rec{i};tax=p:Phylum{},g:Genus{};BIN{}", i % 3, i % 5, i % 2);
                let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGT".to_vec();
                (label, seq)
            })
            .collect();
        let refs: Vec<(&str, &[u8])> = records
            .iter()
            .map(|(l, s)| (l.as_str(), s.as_slice()))
            .collect();
        // Small block size so records span multiple CBQ blocks across worker threads
        write_unpaired_cbq(&path, &refs, true, 128);

        let reader = open_reference_cbq_file(&path).unwrap();
        assert!(reader.num_blocks() > 1);
        let tree = Tree::from_parallel_reader(&reader, &path, 4).unwrap();
        std::fs::remove_file(&path).unwrap();

        assert_eq!(tree.num_tips, 20);
        assert_eq!(tree.bins, vec!["BIN0".to_string(), "BIN1".to_string()]);
    }

    #[test]
    fn test_query_batch_reader_batches_and_skips() {
        let dir = std::env::temp_dir();
        let path = dir.join("raxtax_test_query_batches.cbq");
        let records: &[(&str, &[u8])] = &[
            ("q1", b"AAAAACGT"),
            ("q2", b"CCCCACGT"),
            ("q3", b"GGGGACGT"),
            ("q4", b"TTTTACGT"),
            ("q5", b"ACGTACGT"),
        ];
        write_unpaired_cbq(&path, records, true, 64);

        let mut skip = HashSet::new();
        skip.insert("q2".to_string());
        skip.insert("q4".to_string());

        let encoding_data = KMerEncodingData::new(4).unwrap();
        let mut reader =
            QueryBatchReader::from_file(&path, 2, &encoding_data, 2, Some(&skip)).unwrap();
        let mut batch = QueryBatch::new();

        assert!(reader.next_batch(&mut batch).unwrap());
        assert_eq!(
            batch
                .as_slice()
                .iter()
                .map(|r| r.label.as_str())
                .collect_vec(),
            vec!["q1", "q3"]
        );

        assert!(reader.next_batch(&mut batch).unwrap());
        assert_eq!(
            batch
                .as_slice()
                .iter()
                .map(|r| r.label.as_str())
                .collect_vec(),
            vec!["q5"]
        );

        assert!(!reader.next_batch(&mut batch).unwrap());
        assert!(batch.is_empty());

        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn test_query_batch_reader_paired_end_cbq() {
        let dir = std::env::temp_dir();
        let path = dir.join("raxtax_test_paired_queries.cbq");
        let sseq = b"ACGTACGTAAAA";
        let xseq = b"CCCCGGTACCAA";
        write_paired_cbq(&path, &[("pair1", sseq, xseq)], 1 << 16);

        let encoding_data = KMerEncodingData::new(6).unwrap();
        let mut reader = QueryBatchReader::from_file(&path, 10, &encoding_data, 2, None).unwrap();
        let mut batch = QueryBatch::new();
        assert!(reader.next_batch(&mut batch).unwrap());
        assert_eq!(batch.len(), 1);
        assert_eq!(batch.as_slice()[0].label, "pair1");

        let expected =
            seq_to_unique_minenc_canon_kmers(b"ACGTACGTAAAANCCCCGGTACCAA", &encoding_data);
        assert_eq!(batch.as_slice()[0].kmers, expected);

        assert!(!reader.next_batch(&mut batch).unwrap());
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn test_query_batch_reader_empty_all_skipped_and_headerless() {
        let dir = std::env::temp_dir();
        let encoding_data = KMerEncodingData::new(4).unwrap();

        // 0-record CBQ query file
        let empty_path = dir.join("raxtax_test_empty_queries.cbq");
        write_unpaired_cbq(&empty_path, &[], true, 1 << 16);
        let mut empty_reader =
            QueryBatchReader::from_file(&empty_path, 16, &encoding_data, 2, None).unwrap();
        let mut batch = QueryBatch::new();
        assert!(!empty_reader.next_batch(&mut batch).unwrap());
        assert!(batch.is_empty());
        std::fs::remove_file(&empty_path).unwrap();

        // All records skipped via checkpoint set
        let all_skip_path = dir.join("raxtax_test_all_skipped_queries.cbq");
        write_unpaired_cbq(
            &all_skip_path,
            &[("q1", b"ACGTACGT"), ("q2", b"TTTTAAAA")],
            true,
            64,
        );
        let mut skip = HashSet::new();
        skip.insert("q1".to_string());
        skip.insert("q2".to_string());
        let mut skip_reader =
            QueryBatchReader::from_file(&all_skip_path, 16, &encoding_data, 2, Some(&skip))
                .unwrap();
        assert!(!skip_reader.next_batch(&mut batch).unwrap());
        assert!(batch.is_empty());
        std::fs::remove_file(&all_skip_path).unwrap();

        // Headerless CBQ query file synthesizes numeric record IDs ("0", "1", ...)
        let no_hdr_path = dir.join("raxtax_test_headerless_queries.cbq");
        write_unpaired_cbq(
            &no_hdr_path,
            &[("ignored0", b"ACGTACGT"), ("ignored1", b"GGGGCCCC")],
            false,
            64,
        );
        let mut no_hdr_reader =
            QueryBatchReader::from_file(&no_hdr_path, 16, &encoding_data, 2, None).unwrap();
        assert!(no_hdr_reader.next_batch(&mut batch).unwrap());
        assert_eq!(
            batch
                .as_slice()
                .iter()
                .map(|r| r.label.as_str())
                .collect_vec(),
            vec!["0", "1"]
        );
        assert_eq!(
            batch.as_slice()[0].kmers,
            seq_to_unique_minenc_canon_kmers(b"ACGTACGT", &encoding_data)
        );
        std::fs::remove_file(&no_hdr_path).unwrap();
    }

    #[test]
    fn test_truncated_and_corrupted_cbq_rejected() {
        let dir = std::env::temp_dir();

        // Starts with valid CBQ magic bytes, but truncated before minimum header+footer length
        let trunc_path = dir.join("raxtax_test_truncated_magic.cbq");
        let mut trunc_bytes = binseq::cbq::FILE_MAGIC.to_vec();
        trunc_bytes.extend_from_slice(&[0_u8; 8]);
        std::fs::write(&trunc_path, &trunc_bytes).unwrap();
        let err = open_cbq_file(&trunc_path).err().unwrap().to_string();
        assert!(
            err.contains("Truncated or corrupted CBQ file"),
            "got: {err}"
        );
        std::fs::remove_file(&trunc_path).unwrap();

        // Starts with valid CBQ magic bytes and >= MIN_CBQ_FILE_LEN, but garbage payload
        let corrupt_path = dir.join("raxtax_test_corrupt_payload.cbq");
        let mut corrupt_bytes = binseq::cbq::FILE_MAGIC.to_vec();
        corrupt_bytes.resize(256, 0xFF);
        std::fs::write(&corrupt_path, &corrupt_bytes).unwrap();
        assert!(open_cbq_file(&corrupt_path).is_err());
        std::fs::remove_file(&corrupt_path).unwrap();
    }

    #[test]
    fn test_query_batch_reader_exact_block_boundaries() {
        let dir = std::env::temp_dir();
        let path = dir.join("raxtax_test_exact_block_boundaries.cbq");
        let records_owned: Vec<(String, Vec<u8>)> = (0..24)
            .map(|i| {
                (
                    format!("query_{i:02}"),
                    b"ACGTACGTACGTACGTACGTACGTACGT".to_vec(),
                )
            })
            .collect();
        let records: Vec<(&str, &[u8])> = records_owned
            .iter()
            .map(|(l, s)| (l.as_str(), s.as_slice()))
            .collect();
        // Force multiple small blocks (~2 records per block) and step across exact boundaries
        write_unpaired_cbq(&path, &records, true, 64);
        let probe = open_cbq_file(&path).unwrap();
        assert!(probe.num_blocks() >= 4);

        let enc = KMerEncodingData::new(5).unwrap();
        for batch_size in [1, 2, 3, 4, 6] {
            let mut reader = QueryBatchReader::from_file(&path, batch_size, &enc, 3, None).unwrap();
            let mut batch = QueryBatch::new();
            let mut seen = Vec::new();
            while reader.next_batch(&mut batch).unwrap() {
                assert!(batch.len() <= batch_size);
                seen.extend(batch.as_slice().iter().map(|r| r.label.clone()));
            }
            assert_eq!(
                seen,
                records_owned.iter().map(|(l, _)| l.clone()).collect_vec()
            );
        }
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn test_query_batch_memory_usage() {
        let empty = QueryBatch::new();
        let mem = empty.memory_usage();
        assert_eq!(mem.records_allocated, 0);
        assert_eq!(mem.labels_used, 0);
        assert_eq!(mem.labels_allocated, 0);
        assert_eq!(mem.kmers_used, 0);
        assert_eq!(mem.kmers_allocated, 0);
        assert_eq!(mem.total_allocated(), 0);

        let prealloc = QueryBatch::with_capacity(4);
        let mem = prealloc.memory_usage();
        assert_eq!(mem.records_allocated, 4 * size_of::<QueryRecord>());
        assert_eq!(mem.labels_used, 0);
        assert_eq!(mem.labels_allocated, 0);
        assert_eq!(mem.kmers_used, 0);
        assert_eq!(mem.kmers_allocated, 0);
        assert_eq!(mem.total_allocated(), 4 * size_of::<QueryRecord>());

        let dir = std::env::temp_dir();
        let path = dir.join("raxtax_test_query_batch_memory_usage.cbq");
        let records: &[(&str, &[u8])] = &[
            ("query_one", b"ACGTACGTACGT"),
            ("query_two_longer", b"TTTTGGGGCCCCAAAA"),
            ("q3", b"ACGTACGT"),
        ];
        write_unpaired_cbq(&path, records, true, 64);

        let enc = KMerEncodingData::new(4).unwrap();
        let mut reader = QueryBatchReader::from_file(&path, 2, &enc, 2, None).unwrap();
        let mut batch = QueryBatch::with_capacity(2);

        // Batch 1: 2 records
        assert!(reader.next_batch(&mut batch).unwrap());
        let mem1 = batch.memory_usage();
        let expected_labels_1: usize = batch.as_slice().iter().map(|r| r.label.len()).sum();
        let expected_kmers_1: usize = batch
            .as_slice()
            .iter()
            .map(|r| r.kmers.len() * size_of::<u32>())
            .sum();
        assert!(mem1.records_allocated >= 2 * size_of::<QueryRecord>());
        assert_eq!(mem1.labels_used, expected_labels_1);
        assert!(mem1.labels_allocated >= mem1.labels_used);
        assert_eq!(mem1.kmers_used, expected_kmers_1);
        assert!(mem1.kmers_allocated >= mem1.kmers_used);
        assert_eq!(
            mem1.total_allocated(),
            mem1.records_allocated + mem1.labels_allocated + mem1.kmers_allocated
        );

        // Batch 2: 1 record (slot 1 is inactive but retains its allocated capacity)
        assert!(reader.next_batch(&mut batch).unwrap());
        assert_eq!(batch.len(), 1);
        let mem2 = batch.memory_usage();
        let expected_labels_2 = batch.as_slice()[0].label.len();
        let expected_kmers_2 = batch.as_slice()[0].kmers.len() * size_of::<u32>();
        assert_eq!(mem2.labels_used, expected_labels_2);
        assert_eq!(mem2.kmers_used, expected_kmers_2);
        assert!(mem2.labels_allocated >= mem1.labels_allocated);
        assert!(mem2.kmers_allocated >= mem1.kmers_allocated);
        assert!(mem2.labels_allocated > mem2.labels_used);
        assert!(mem2.kmers_allocated > mem2.kmers_used);

        // EOF: 0 active records, retained capacity still accounted for
        assert!(!reader.next_batch(&mut batch).unwrap());
        let mem_eof = batch.memory_usage();
        assert_eq!(mem_eof.labels_used, 0);
        assert_eq!(mem_eof.kmers_used, 0);
        assert_eq!(mem_eof.labels_allocated, mem2.labels_allocated);
        assert_eq!(mem_eof.kmers_allocated, mem2.kmers_allocated);
        assert_eq!(mem_eof.records_allocated, mem2.records_allocated);

        std::fs::remove_file(&path).unwrap();
    }
}
