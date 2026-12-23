use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::OnceLock;
use std::time::Duration;

use anyhow::{anyhow, ensure, Context, Result};
use binseq::{cbq, BinseqRecord, ParallelProcessor, ParallelReader};
use indicatif::{HumanBytes, ProgressBar, ProgressStyle};
use itertools::Itertools;
use log::{debug, log_enabled, Level};
use logging_timer::{time, timer};
use regex::Regex;

use crate::{
    parser::QueryRecord,
    utils::{pin_current_thread, KMerEncodingData},
};

pub type LineageBinPair = (String, Option<String>);

#[cfg(feature = "huge_db")]
pub type IndexType = usize;

#[cfg(not(feature = "huge_db"))]
pub type IndexType = u32;

#[cfg(not(feature = "huge_db"))]
fn check_lineage_size(db_size: usize) {
    assert!(
        u32::try_from(db_size).is_ok(),
        "Too many database sequences to run with 32-bit indices!\n
            Re-compile raxtax with '--features huge_db' to enable usize indices."
    );
}

#[cfg(feature = "huge_db")]
fn check_lineage_size(_: usize) {}

/// The taxonomy of the reference database. Reference sequences are indexed in
/// lineage-sorted order, so that every `Node::confidence_range` covers a contiguous
/// range of them.
#[derive(Debug, Eq, PartialEq)]
pub struct Tree {
    pub root: Node,
    pub lineages: Vec<String>,
    pub bins: Vec<String>,

    // maps a reference sequence's position in the reference file to its (lineage-sorted) index
    pub sorted_idx: Vec<IndexType>,

    pub bin_idx_to_lineage_idxs: Vec<Vec<usize>>,
    pub lineage_idx_to_bin_idx: Vec<Option<usize>>,
    pub num_tips: usize,
}

#[derive(Clone)]
struct RefTaxonomyProcessor<'a> {
    regex: Regex,
    slots: &'a [OnceLock<LineageBinPair>],
    pb: &'a ProgressBar,
    local_refs_processed: u64,
    // Option is thread_local, None if no pinning is required (anymore). Some if pinning is enabled, and the AtomicUsize is used to assign a unique thread ID to each thread.
    next_tid: Option<&'a AtomicUsize>,
}

impl ParallelProcessor for RefTaxonomyProcessor<'_> {
    fn process_record<R: BinseqRecord>(&mut self, record: R) -> binseq::Result<()> {
        if let Some(next_tid) = self.next_tid.take() {
            // called once per thread if pin is enabled, not at all otherwise
            pin_current_thread(next_tid.fetch_add(1, Ordering::Relaxed));
        }
        let idx = record.index() as usize;
        let label = std::str::from_utf8(record.sheader())?.trim();
        let caps = self.regex.captures(label).with_context(|| {
            format!("Unexpected taxonomical annotation detected in label {label}")
        })?;
        let lineage = caps
            .get(1)
            .with_context(|| format!("No taxonomic string found in label {label}"))?
            .as_str()
            .to_owned();
        let bin = caps.get(2).map(|bin| bin.as_str().to_owned());

        let slot = self.slots.get(idx).with_context(|| {
            format!(
                "CBQ record index {idx} out of bounds (expected < {})",
                self.slots.len()
            )
        })?;
        slot.set((lineage, bin))
            .map_err(|_| anyhow!("Corrupted CBQ file: duplicate record index {idx}"))?;
        self.local_refs_processed += 1;
        Ok(())
    }

    fn on_batch_complete(&mut self) -> binseq::Result<()> {
        if self.local_refs_processed > 0 {
            self.pb.inc(self.local_refs_processed);
            self.local_refs_processed = 0;
        }
        Ok(())
    }

    fn on_thread_complete(&mut self) -> binseq::Result<()> {
        if self.local_refs_processed > 0 {
            self.pb.inc(self.local_refs_processed);
            self.local_refs_processed = 0;
        }
        Ok(())
    }
}

impl Tree {
    /// Parses the headers of a reference `.cbq` file in parallel into the taxonomy [`Tree`].
    #[time("info", "Parsed Reference Lineage Tree")]
    pub fn from_parallel_reader(
        reader: &cbq::MmapReader,
        sequence_path: &Path,
        threads: usize,
    ) -> Result<Self> {
        let n_references = reader.num_records();
        ensure!(
            n_references > 0,
            "Reference CBQ file '{}' contains no sequences",
            sequence_path.display()
        );
        ensure!(
            reader.header().has_headers(),
            "Reference CBQ file '{}' was encoded without sequence headers, which are required for \
             'tax=<lineage>;' annotations. Re-encode with headers enabled using ArcInstitute/bqtools \
             (https://github.com/ArcInstitute/bqtools).",
            sequence_path.display()
        );

        let regex = Regex::new(r"tax=([^;]+);([^;]+)*")?;
        let pb = if cfg!(test) {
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
                .with_message("Parsing Reference Lineage Tree...")
        };
        pb.enable_steady_tick(Duration::from_millis(100));

        let header_tmr = timer!(Level::Debug; "Parsed Reference Headers");
        let slots: Vec<OnceLock<LineageBinPair>> =
            (0..n_references).map(|_| OnceLock::new()).collect();
        let next_tid = AtomicUsize::new(0);
        let processor = RefTaxonomyProcessor {
            regex,
            slots: &slots,
            pb: &pb,
            local_refs_processed: 0,
            next_tid: crate::utils::pinning_enabled().then_some(&next_tid),
        };
        reader.clone().process_parallel(processor, threads)?;
        pb.finish_and_clear();

        let labels: Vec<LineageBinPair> = slots
            .into_iter()
            .enumerate()
            .map(|(i, slot)| {
                slot.into_inner().ok_or_else(|| {
                    anyhow!(
                        "Missing reference record at index {i} in '{}'",
                        sequence_path.display()
                    )
                })
            })
            .collect::<Result<_>>()?;
        drop(header_tmr);

        Self::new(labels)
    }

    /// Builds the taxonomy from the reference labels, given in reference file order.
    #[time("debug", "Tree::{}")]
    pub fn new(mut labels: Vec<LineageBinPair>) -> Result<Self> {
        check_lineage_size(labels.len());
        let mut root = Node::new(String::from("root"), 0, NodeType::Inner);

        // stable sort of the file positions by label, so the sequences can be streamed in file
        // order later and mapped to their sorted index via `sorted_idx`
        let mut order = (0..labels.len()).collect_vec();
        order.sort_by(|&a, &b| labels[a].cmp(&labels[b]));
        let mut sorted_idx = vec![IndexType::default(); labels.len()];
        for (idx, &file_idx) in order.iter().enumerate() {
            sorted_idx[file_idx] = idx as IndexType;
        }
        let sorted_lineages = order
            .into_iter()
            .map(|file_idx| std::mem::take(&mut labels[file_idx]))
            .collect_vec();

        let mut confidence_idx = 0_usize;
        for (lineage, _) in &sorted_lineages {
            let levels = lineage.split(',').collect_vec();
            let last_level_idx = levels.len() - 1;
            let mut current_node = &mut root;
            for (level, label) in levels.into_iter().enumerate() {
                let node_type = if level == last_level_idx {
                    NodeType::Taxon
                } else {
                    NodeType::Inner
                };
                match &current_node.get_last_child_label() {
                    Some(name) => {
                        if name.as_str() != label {
                            current_node.add_child(Node::new(
                                label.to_string(),
                                confidence_idx,
                                node_type,
                            ));
                        }
                        current_node.confidence_range.1 = confidence_idx + 1;
                    }
                    None => {
                        current_node.add_child(Node::new(
                            label.to_string(),
                            confidence_idx,
                            node_type,
                        ));
                        current_node.confidence_range.1 = confidence_idx + 1;
                    }
                };
                if level == last_level_idx {
                    confidence_idx += 1;
                }
                current_node = current_node.children.last_mut().unwrap();
            }
            current_node.add_child(Node::new(
                current_node.label.clone(),
                confidence_idx - 1,
                NodeType::Sequence,
            ));
            current_node.confidence_range.1 = confidence_idx;
        }
        root.confidence_range.1 = confidence_idx;

        let mut bin_idx_to_lineage_idxs: Vec<Vec<usize>> = Vec::new();
        let bin_id_idx_pairs = sorted_lineages
            .iter()
            .enumerate()
            .flat_map(|(idx, (_, bin_id))| bin_id.clone().map(|b| (b, idx)))
            .sorted()
            .collect_vec();
        let mut lineage_idx_to_bin_idx: Vec<Option<usize>> = vec![None; confidence_idx];
        if let Some(pair) = bin_id_idx_pairs.first() {
            let mut current_bin = &pair.0;
            let mut current_idxs = Vec::new();
            let mut bin_idx = 0_usize;
            for (bin, idx) in bin_id_idx_pairs.iter() {
                if *bin != *current_bin {
                    bin_idx_to_lineage_idxs.push(current_idxs.clone());
                    current_bin = bin;
                    bin_idx += 1;
                    current_idxs.clear();
                }
                current_idxs.push(*idx);
                lineage_idx_to_bin_idx[*idx] = Some(bin_idx);
            }
            bin_idx_to_lineage_idxs.push(current_idxs);
        };
        let (bins, _): (Vec<String>, Vec<usize>) = bin_id_idx_pairs.into_iter().unzip();
        let (lineages, _): (Vec<String>, Vec<Option<String>>) = sorted_lineages.into_iter().unzip();

        Ok(Self {
            root,
            lineages,
            bins: bins.into_iter().unique().collect_vec(),
            sorted_idx,
            bin_idx_to_lineage_idxs,
            lineage_idx_to_bin_idx,
            num_tips: confidence_idx,
        })
    }

    pub fn print(&self) {
        self.root.print(0);
    }

    pub fn is_inner_taxon_node(&self, node: &Node) -> bool {
        node.node_type == NodeType::Inner
    }

    pub fn is_taxon_leaf(&self, node: &Node) -> bool {
        node.node_type == NodeType::Taxon
    }
}

/// Maps each minimally-encoded canonical k-mer to the indices of the queries in the current
/// query batch that contain it.
///
/// CSR layout: for k-mer `k`, the batch query indices containing it are
/// `data[offsets[k]..offsets[k + 1]]` in ascending order (see [`KMerMap::kmer_row`]).
pub struct KMerMap {
    pub offsets: Vec<usize>,
    pub data: Vec<u32>,
}

impl KMerMap {
    pub fn new(encoding_data: &KMerEncodingData) -> Self {
        Self {
            offsets: vec![0_usize; encoding_data.n_unique_codes as usize + 1],
            data: Vec::new(),
        }
    }

    /// Rebuilds the CSR inverted index for a batch of queries whose unique canonical k-mers
    /// have already been extracted into [`QueryRecord::kmers`]. Reuses both `offsets` and `data`
    /// allocations across batches; a single `offsets` vector serves for counting, the prefix sum,
    /// and the fill cursor.
    #[time("debug", "KMerMap::{}")]
    pub fn rebuild(&mut self, queries: &[QueryRecord]) {
        assert!(
            u32::try_from(queries.len()).is_ok(),
            "Query batch size ({}) exceeds u32::MAX; use a smaller --query-batch-size.",
            queries.len()
        );
        let n = self.offsets.len() - 1;
        let offsets = &mut self.offsets;
        offsets.fill(0);

        // pass 1: count unique (k-mer, query) occurrences per k-mer, shifted one slot
        // to the right (offsets[k + 1] holds the count for k-mer k)
        for query in queries {
            for &k_mer in &query.kmers {
                offsets[k_mer as usize + 1] += 1;
            }
        }

        // prefix sum in place -> offsets[k] is now the CSR row start for k-mer k
        for i in 0..n {
            offsets[i + 1] += offsets[i];
        }

        let total_entries = offsets[n];
        if self.data.capacity() < total_entries {
            self.data.reserve_exact(total_entries - self.data.len());
        }
        self.data.resize(total_entries, 0);

        // pass 2: fill data in ascending query index order so every row ends up ascending,
        // temporarily reusing offsets[0..n] as a per-k-mer write cursor
        // (destructive: offsets[k] ends up equal to its own former row-end)
        for (query_idx, query) in queries.iter().enumerate() {
            let idx = query_idx as u32;
            for &k_mer in &query.kmers {
                let pos = &mut offsets[k_mer as usize];
                self.data[*pos] = idx;
                *pos += 1;
            }
        }

        // undo the shift from pass 2 to restore correct row-start offsets
        for i in (0..n).rev() {
            offsets[i + 1] = offsets[i];
        }
        offsets[0] = 0;

        if log_enabled!(Level::Debug) {
            let offsets_size = self.offsets.capacity() * size_of::<usize>();
            let data_len = self.data.len() * size_of::<u32>();
            let data_cap = self.data.capacity() * size_of::<u32>();

            debug!(
                "size of k-mer map: {} of offsets, {} of data ({} allocated), {} total",
                HumanBytes(offsets_size as u64),
                HumanBytes(data_len as u64),
                HumanBytes(data_cap as u64),
                HumanBytes((offsets_size + data_cap) as u64)
            );
        }
    }

    pub fn kmer_row(&self, kmer: usize) -> &[u32] {
        &self.data[self.offsets[kmer]..self.offsets[kmer + 1]]
    }
}

#[derive(PartialEq, Eq, Debug)]
enum NodeType {
    Inner,
    Taxon,
    Sequence,
}

#[derive(Debug, Eq, PartialEq)]
pub struct Node {
    pub label: String,
    pub confidence_range: (usize, usize),
    pub children: Vec<Node>,
    node_type: NodeType,
}

impl Node {
    fn new(label: String, confidence_idx: usize, node_type: NodeType) -> Self {
        Self {
            label,
            confidence_range: (confidence_idx, confidence_idx + 1),
            children: vec![],
            node_type,
        }
    }

    fn add_child(&mut self, child: Node) {
        self.children.push(child);
    }

    fn get_last_child_label(&self) -> Option<&String> {
        match &self.children.last() {
            Some(c) => Some(&c.label),
            None => None,
        }
    }

    fn print(&self, depth: usize) {
        println!(
            "{}{} {:?}",
            "  ".repeat(depth),
            self.label,
            self.confidence_range
        );
        for child in &self.children {
            child.print(depth + 1);
        }
    }
}
