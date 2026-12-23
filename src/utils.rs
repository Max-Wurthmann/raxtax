use std::collections::BTreeMap;
use std::fs;
use std::marker::PhantomData;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::OnceLock;

use anyhow::{bail, ensure, Result};
use binseq::BinseqRecord;
use itertools::Itertools;
use log::{debug, info, log_enabled, warn};
use serde::{Deserialize, Serialize};

use crate::lineage;

pub const F64_OUTPUT_ACCURACY: u32 = 2;

const ASCII_TO_TWO_BIT_LUT: [u8; 256] = {
    let mut lut = [0xFF; 256];
    lut[b'A' as usize] = 0b00;
    lut[b'a' as usize] = 0b00;
    lut[b'C' as usize] = 0b01;
    lut[b'c' as usize] = 0b01;
    lut[b'G' as usize] = 0b10;
    lut[b'g' as usize] = 0b10;
    lut[b'T' as usize] = 0b11;
    lut[b't' as usize] = 0b11;
    lut
};

#[inline]
pub fn map_ascii_to_two_bit_repr(c: u8) -> Option<u8> {
    let v = ASCII_TO_TWO_BIT_LUT[c as usize];
    if v < 4 {
        Some(v)
    } else {
        None
    }
}

// replace patterns for specifieng pair
const REPLACE: [u8; 16] = [
    0x06, 0x05, 0x04, 0x00, 0x08, 0x07, 0x00, 0x04, 0x09, 0x00, 0x07, 0x05, 0x00, 0x09, 0x08, 0x06,
];
// Markers to check if we need to encode the forward or the reverse complement.
const REVERSE: [bool; 16] = [
    false, false, false, false, false, false, false, true, false, false, true, true, false, true,
    true, true,
];

#[derive(Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct KMerEncodingData {
    pub k: u8,
    pub n_unique_codes: u32,
    unused_bits_mask: u32,
    four_to_the_k_half_plus_one: u32,
    twice_four_to_the_k_half: u32,
    remaindermasks: [u32; 19],
}

impl KMerEncodingData {
    pub fn new(k: u32) -> Result<Self> {
        if !(1..=16).contains(&k) {
            bail!("k-mer size k must satisfy 1 <= k <= 16.");
        }

        // size 19 as k + 2 is largest index we need
        // k <= 16 implies k + 2 < 19
        let mut remaindermasks = [0u32; 19];

        remaindermasks[0] = u32::MAX;
        for i in 1..=k {
            let zero_shift = 32 - 2 * k + i;
            let zeromask = u32::MAX >> zero_shift;
            let onemask = u32::MAX << i;
            remaindermasks[i as usize] = zeromask & onemask;
        }

        let n_unique_codes = if k % 2 == 1 {
            // 4u32.pow(k) / 2
            1 << (2 * k - 1)
        } else {
            // (4u64.pow(k) / 2 + 4u64.pow(k / 2) / 2) as u32
            (1 << (2 * k - 1)) + (1 << (k - 1))
        };

        Ok(Self {
            k: k as u8,
            n_unique_codes,
            unused_bits_mask: u32::MAX >> (32 - 2 * k),
            four_to_the_k_half_plus_one: 1 << ((k / 2) * 2 + 2),
            twice_four_to_the_k_half: 1 << ((k / 2) * 2 + 1),
            remaindermasks,
        })
    }
}

/// Encodes the canonical k-mer specified by the given k-mer and its reverse complement
/// Canonical k-mers are mapped to the range [0, 1/2 * 4^k).
/// Uses the encoding scheme described in
/// (Wittler R. General encoding of canonical k-mers. Peer Community Journal. 2023.0)
pub fn encode(kmer: u32, rev_compl_kmer: u32, encoding_data: &KMerEncodingData) -> u32 {
    let k = encoding_data.k;
    // number of common bits rounded down to nearest even number
    let common_prefix_length = ((kmer ^ rev_compl_kmer).trailing_zeros() / 2 * 2) as u8;

    let mut kmer_code = if common_prefix_length > k {
        // is p palindrome
        debug_assert!(k.is_multiple_of(2), "palindrome can not occur with odd k");
        debug_assert!(
            common_prefix_length == 32,
            "palindrome should have common prefix length of 32"
        );
        // use k as common prefix length as actual common prefix length is 32 > k
        encode_prime(kmer, k, encoding_data)
    } else if common_prefix_length < k - 1 {
        // specifieing pair

        // determine which k-mer is lexicographically smaller
        // via a lookup of the specifieng pair
        let mut pattern = 0u8;
        pattern |= (kmer >> (2 * k - common_prefix_length - 4)) as u8 & 0x0C;
        pattern |= (kmer >> common_prefix_length) as u8 & 0x03;

        debug_assert!(pattern < 16);

        let mut kmer_code = if REVERSE[pattern as usize] {
            encode_prime(rev_compl_kmer, common_prefix_length, encoding_data)
        } else {
            encode_prime(kmer, common_prefix_length, encoding_data)
        };

        // insert replace pattern
        kmer_code |= (REPLACE[pattern as usize] as u32) << (2 * k - common_prefix_length - 4);
        kmer_code
    } else {
        // common_prefix_length == k - 1 as
        // - !common_prefix_length < k - 1 and
        // - !common_prefix_length >= k (as this would be a palindrome, see first case)
        debug_assert!(common_prefix_length == k - 1);

        // only differs in middle char
        // look at two bits of middle char, located at positions k and k-1 (0-indexed from the right)
        // Use these bits to encode A/T -> 0 and C/G -> 1:
        let mut kmer_code = encode_prime(kmer, common_prefix_length, encoding_data);

        let bit1 = (kmer & (1 << k)) >> 1;
        let bit2 = kmer & (1 << (k - 1));

        kmer_code |= bit1 ^ bit2;
        kmer_code
    };

    // subtract gaps
    // 2*(k//2-common_prefix_length-1) ones followed by k-2 zeros
    if k >= 4 && common_prefix_length <= k - 4 {
        let gaps = u32::MAX >> (32 - (k / 2 * 2 - common_prefix_length - 2));

        if k % 2 == 1 {
            kmer_code -= gaps << k;
        } else {
            kmer_code -= gaps << (k - 1);
        }
    }

    // subtract gap in code due to specifying middle position
    if k % 2 == 1 && kmer_code >= encoding_data.four_to_the_k_half_plus_one {
        kmer_code -= encoding_data.twice_four_to_the_k_half;
    }

    kmer_code
}

/// encodes a given canonical k-mer which has the given common prefix length with its reverse complement
/// does not subtract gaps
/// is used as a subroutine of `encode`
fn encode_prime(kmer: u32, common_prefix_length: u8, encoding_data: &KMerEncodingData) -> u32 {
    let k = encoding_data.k;

    // This uses a mask of the form 0..01..1 (common_prefix_length trailing ones), to extract
    // the relevant bits on the right, and invert (complement) them.
    let zeromask = u32::MAX.unbounded_shr(32 - common_prefix_length as u32);
    let right = (kmer & zeromask) ^ zeromask;

    // Assert that the values are as expected.
    debug_assert!(common_prefix_length <= k);
    debug_assert!(common_prefix_length.is_multiple_of(2));

    // Use the remainder mask (consisting of ones in the middle) to extract the bits
    // in between the specifying pair, then shift the remainder to the correct position.
    // The mask contains 0 after index k, so that if we have l+2 >= k (no remainder),
    // we just get a zero here, which does nothing to our result.
    let remainder = (kmer & encoding_data.remaindermasks[common_prefix_length as usize + 2]) >> 2;
    right | remainder
}

/// Extracts canonical k-mers from the given ASCII DNA sequence (`A`/`C`/`G`/`T`, case-insensitive),
/// where `1 <= k <= 16`.
/// Invalid or ambiguous characters (such as `N`) are ignored; any k-mer window containing one is skipped.
/// Canonical k-mers are encoded using a minimal encoding scheme.
/// (see Wittler R. General encoding of canonical k-mers. Peer Community Journal. 2023)
/// May yield duplicate k-mers; use [`seq_to_unique_minenc_canon_kmers`] to get unique sorted k-mers.
pub fn seq_to_minenc_canon_kmer_iter<'a, 'b>(
    sequence: &'a [u8],
    encoding_data: &'b KMerEncodingData,
) -> impl Iterator<Item = u32> + use<'a, 'b> {
    let mut seq_iter = sequence.iter();
    let mut kmer = 0_u32;
    let mut rev_compl_kmer = 0_u32;
    let mut filled_bases = 0_u8; // Tracks how many consecutive valid bases we have processed

    std::iter::from_fn(move || {
        for &byte in seq_iter.by_ref() {
            if let Some(repr) = map_ascii_to_two_bit_repr(byte) {
                // Add repr to the end of kmer
                kmer = (kmer << 2) | repr as u32;
                // Clear any bits that exceed our k-mer size
                kmer &= encoding_data.unused_bits_mask;

                // A <-> T and C <-> G
                let complement_repr = repr as u32 ^ 0b11;
                // Add complement_repr to the start of rev_compl_kmer
                rev_compl_kmer =
                    (rev_compl_kmer >> 2) | (complement_repr << (encoding_data.k * 2 - 2));

                filled_bases += 1;
                if filled_bases >= encoding_data.k {
                    return Some(encode(kmer, rev_compl_kmer, encoding_data));
                }
            } else {
                // Invalid/ambiguous char encountered
                // We completely flush and reset our window state.
                kmer = 0;
                rev_compl_kmer = 0;
                filled_bases = 0;
            }
        }
        // No more characters left in the sequence
        None
    })
}

/// Extracts all unique sorted canonical k-mers from the given ASCII DNA sequence (`1 <= k <= 16`).
/// Invalid or ambiguous characters are ignored; any k-mer containing one is skipped.
/// Canonical k-mers are encoded using Wittler's minimal encoding scheme.
pub fn seq_to_unique_minenc_canon_kmers(
    sequence: &[u8],
    encoding_data: &KMerEncodingData,
) -> Vec<u32> {
    let mut kmers = Vec::new();
    seq_to_unique_minenc_canon_kmers_into(sequence, encoding_data, &mut kmers);

    kmers
}

/// Like [`seq_to_unique_minenc_canon_kmers`], but writes into `kmers` (cleared first),
/// reusing its allocation.
pub fn seq_to_unique_minenc_canon_kmers_into(
    sequence: &[u8],
    encoding_data: &KMerEncodingData,
    kmers: &mut Vec<u32>,
) {
    kmers.clear();
    kmers.extend(seq_to_minenc_canon_kmer_iter(sequence, encoding_data));
    kmers.sort_unstable();
    kmers.dedup();
}

/// Extracts all unique sorted canonical k-mers from a [`BinseqRecord`] into `kmers` (cleared first),
/// reusing its allocation. For paired-end records, unites the k-mer sets of both mates without
/// spanning the mate boundary (equivalent to concatenating `sseq`, `N`, and `xseq`).
pub fn record_to_unique_minenc_canon_kmers_into<R: BinseqRecord>(
    record: &R,
    encoding_data: &KMerEncodingData,
    kmers: &mut Vec<u32>,
) {
    kmers.clear();
    kmers.extend(seq_to_minenc_canon_kmer_iter(record.sseq(), encoding_data));
    if record.is_paired() {
        kmers.extend(seq_to_minenc_canon_kmer_iter(record.xseq(), encoding_data));
    }
    kmers.sort_unstable();
    kmers.dedup();
}

pub fn get_results(results: &[lineage::EvaluationResult<'_, '_>]) -> String {
    results
        .iter()
        .map(lineage::EvaluationResult::get_output_string)
        .collect_vec()
        .join("\n")
}

/// Compute the reverse complement of a given k-mer using 32-bit parallel bit-hacks.
/// Expects a 2-bit encoded k-mer where (A=00, C=01, G=10, T=11).
/// adapted from https://github.com/gi-bielefeld/MinEncCanKmer/blob/main/canonical.c
pub fn reverse_complement(kmer: u32, k: u8) -> u32 {
    let mut value = kmer;

    // Reverse bit order
    // Swap adjacent 2-bit pairs
    value = ((value & 0xCCCCCCCC) >> 2) | ((value & 0x33333333) << 2);
    // Swap 4-bit nibbles
    value = ((value & 0xF0F0F0F0) >> 4) | ((value & 0x0F0F0F0F) << 4);
    // Swap 8-bit bytes
    value = ((value & 0xFF00FF00) >> 8) | ((value & 0x00FF00FF) << 8);
    // Swap 16-bit halves
    value = ((value & 0xFFFF0000) >> 16) | ((value & 0x0000FFFF) << 16);

    // Complement the bases (A <-> T, C <-> G) and shift down.
    let bitwidth = 32_u8;
    // Shift right to discard the unneeded high-order padding bits,
    // ensuring the resulting k-mer is correctly aligned to the right.
    value = (!value) >> (bitwidth - 2 * k);

    value
}

/// Computes the canonical form of a given k-mer by comparing it to its reverse complement and returning the lexicographically smaller one.
pub fn canonicalize(kmer: u32, k: u8) -> u32 {
    let rev_compl = reverse_complement(kmer, k);
    std::cmp::min(kmer, rev_compl)
}

pub fn get_results_tsv(results: &[lineage::EvaluationResult<'_, '_>]) -> String {
    results
        .iter()
        .map(lineage::EvaluationResult::get_tsv_string)
        .collect_vec()
        .join("\n")
}

/// Allows worker threads to claim exclusive `&mut T` access to distinct elements of a slice
/// without locks, enforcing at runtime via `claimed` that every index is claimed at most once.
pub(crate) struct DisjointMutSlice<'a, T> {
    rows: DisjointMutRows<'a, T>,
}

impl<T> Clone for DisjointMutSlice<'_, T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T> Copy for DisjointMutSlice<'_, T> {}

impl<'a, T> DisjointMutSlice<'a, T> {
    pub(crate) fn new(slice: &'a mut [T], claimed: &'a mut [AtomicBool]) -> Self {
        let len = slice.len();
        Self {
            rows: DisjointMutRows::new(slice, len, 1, claimed),
        }
    }

    #[inline]
    pub(crate) fn claim_mut(&self, idx: usize) -> Result<&'a mut T> {
        let row = self.rows.claim_row_mut(idx)?;
        Ok(&mut row[0])
    }
}

/// Allows worker threads to claim exclusive `&mut [T]` access to distinct fixed-length rows of a
/// flat `n_rows * row_len` buffer without locks, enforcing row uniqueness at runtime via `claimed`.
pub(crate) struct DisjointMutRows<'a, T> {
    ptr: *mut T,
    n_rows: usize,
    row_len: usize,
    claimed: &'a [AtomicBool],
    _marker: PhantomData<&'a mut [T]>, // 0-bytes at compiletime, ensures `'a` lifetime on T
}

impl<T> Clone for DisjointMutRows<'_, T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T> Copy for DisjointMutRows<'_, T> {}

// SAFETY: Each `row < n_rows` can be claimed at most once (`claimed[row].swap(true, ...)`),
// so returned row slices `[row * row_len .. (row + 1) * row_len]` are disjoint across threads.
unsafe impl<T: Send> Send for DisjointMutRows<'_, T> {}
unsafe impl<T: Send> Sync for DisjointMutRows<'_, T> {}

impl<'a, T> DisjointMutRows<'a, T> {
    pub(crate) fn new(
        slice: &'a mut [T],
        n_rows: usize,
        row_len: usize,
        claimed: &'a mut [AtomicBool],
    ) -> Self {
        assert_eq!(Some(slice.len()), n_rows.checked_mul(row_len));
        assert!(claimed.len() >= n_rows);
        for flag in &mut claimed[..n_rows] {
            *flag.get_mut() = false;
        }
        let ptr = slice.as_mut_ptr();
        Self {
            ptr,
            n_rows,
            row_len,
            claimed: &claimed[..n_rows],
            _marker: PhantomData,
        }
    }

    #[inline]
    #[allow(clippy::mut_from_ref)]
    pub(crate) fn claim_row_mut(&self, row: usize) -> Result<&'a mut [T]> {
        ensure!(
            row < self.n_rows,
            "CBQ record index {row} out of bounds (expected < {})",
            self.n_rows
        );
        ensure!(
            !self.claimed[row].swap(true, Ordering::Relaxed),
            "Corrupted CBQ file: duplicate record index {row}"
        );
        // SAFETY: `row < self.n_rows`, `self.ptr` is valid for `self.n_rows * self.row_len`
        // initialized `T` elements for `'a`, and `row` is claimed at most once across all threads.
        Ok(unsafe {
            std::slice::from_raw_parts_mut(self.ptr.add(row * self.row_len), self.row_len)
        })
    }
}

pub fn get_results_binning(result: Option<(String, f64)>) -> String {
    match result {
        Some((bin, conf)) => format!("{}\t{:.5}", bin, conf),
        None => String::from("NO_BIN\t0.0"),
    }
}

pub fn euclidean_distance_l1(a: &[f64], b: &[f64]) -> f64 {
    assert!(a.len() == b.len());
    if a.is_empty() {
        return 0.0;
    };
    let a_sum = a.iter().sum::<f64>();
    let b_sum = b.iter().sum::<f64>();
    assert!(a_sum > 0.0);
    assert!(b_sum > 0.0);
    a.iter()
        .zip(b)
        .map(|(x, y)| (x / a_sum - y / b_sum).powi(2))
        .sum::<f64>()
        .sqrt()
}

pub fn euclidean_norm<I, T>(v: I) -> f64
where
    I: IntoIterator<Item = T>,
    T: std::borrow::Borrow<f64>,
{
    v.into_iter()
        .map(|x| x.borrow() * x.borrow())
        .sum::<f64>()
        .sqrt()
}

pub fn cosine_similarity(vec_a: &[f64], vec_b: &[f64]) -> f64 {
    let norm_a = euclidean_norm(vec_a.iter());
    let norm_b = euclidean_norm(vec_b.iter());
    assert!(norm_a > 0.0);
    assert!(norm_b > 0.0);
    vec_a
        .iter()
        .zip(vec_b.iter())
        .map(|(a, b)| a * b)
        .sum::<f64>()
        / (norm_a * norm_b)
}

pub fn report_error(e: anyhow::Error, message: impl std::fmt::Display) {
    let prefix = "\x1b[31m[ERROR]\x1b[0m";
    log::error!("{}: {}", message, e);
    if log::log_enabled!(log::Level::Error) {
        eprintln!("{prefix} {message}: {e}");
    }
}

pub fn setup_threadpool_pinned(num_threads: usize) -> Result<()> {
    let (cpus, n_physical) = PINNED_CPUS
        .get()
        .ok_or_else(|| anyhow::anyhow!("CPU topology not discovered yet"))?;
    ensure!(
        !cpus.is_empty(),
        "No CPU cores available for thread pinning!"
    );

    if num_threads > cpus.len() {
        let msg = format!(
            "Requested {} threads, but only {} logical cores are available; capping to {}.",
            num_threads,
            cpus.len(),
            cpus.len()
        );
        warn!("{msg}");
        if log_enabled!(log::Level::Warn) {
            eprintln!("\x1b[33m[WARN ]\x1b[0m {msg}");
        }
    }

    let max_num_threads = if num_threads == 0 {
        cpus.len()
    } else {
        num_threads.min(cpus.len())
    };

    if let Some(n_phys) = *n_physical {
        if max_num_threads > n_phys {
            let msg = format!(
                "Only {n_phys} physical cores are available; pinning {max_num_threads} threads across {n_phys} physical cores and {} SMT sibling(s).",
                max_num_threads - n_phys
            );
            info!("{msg}");
            if log_enabled!(log::Level::Info) {
                eprintln!("[INFO ] {msg}");
            }
        }
    }

    rayon::ThreadPoolBuilder::new()
        .num_threads(max_num_threads)
        .start_handler(move |index| {
            if !core_affinity::set_for_current(cpus[index]) {
                warn!(
                    "Failed to pin rayon thread {index} to CPU {}",
                    cpus[index].id
                );
            }
        })
        .build_global()?;
    Ok(())
}

static PINNED_CPUS: OnceLock<(Vec<core_affinity::CoreId>, Option<usize>)> = OnceLock::new();

pub(crate) fn pinning_enabled() -> bool {
    PINNED_CPUS.get().is_some()
}

#[cold]
pub(crate) fn pin_current_thread(tid: usize) {
    if let Some((cpus, _)) = PINNED_CPUS.get() {
        let core_id = cpus[tid % cpus.len()];
        if !core_affinity::set_for_current(core_id) {
            warn!("Failed to pin worker thread {tid} to CPU {}", core_id.id);
        }
    }
}

pub fn discover_cpus() -> Result<()> {
    let (ids, n_physical) = {
        if cfg!(target_os = "linux") {
            if let Ok((ids, n_physical)) = get_cores_physical_first_linux() {
                debug!(
                    "Discovered cores: {:?}, of which the first {} are physical cores",
                    ids, n_physical
                );
                (ids, Some(n_physical))
            } else {
                let msg = "Failed to discover cpu topology. Threads will be pinned to logical cores instead of physical cores.";
                info!("{msg}");
                if log_enabled!(log::Level::Info) {
                    eprintln!("\x1b[34m[INFO ]\x1b[0m {msg}");
                }
                (get_cores()?, None)
            }
        } else {
            let msg = "Unable to discover cpu topology on non-linux systems. Threads will be pinned to logical cores instead of physical cores.";
            info!("{msg}");
            if log_enabled!(log::Level::Info) {
                eprintln!("\x1b[34m[INFO ]\x1b[0m {msg}");
            }
            (get_cores()?, None)
        }
    };
    ensure!(
        !ids.is_empty(),
        "No CPU cores available for thread pinning!"
    );

    PINNED_CPUS
        .set((
            ids.into_iter()
                .map(|id| core_affinity::CoreId { id })
                .collect(),
            n_physical,
        ))
        .map_err(|_| anyhow::anyhow!("Failed to set pinned CPUs"))?;

    Ok(())
}

fn get_cores() -> Result<Vec<usize>> {
    let cores =
        core_affinity::get_core_ids().ok_or_else(|| anyhow::anyhow!("Failed to get core IDs"))?;
    ensure!(!cores.is_empty(), "Failed to get core IDs");
    Ok(cores.into_iter().map(|c| c.id).sorted().collect_vec())
}

fn get_cores_physical_first_linux() -> Result<(Vec<usize>, usize)> {
    let read_usize =
        |path: &str| -> Result<usize> { Ok(fs::read_to_string(path)?.trim().parse::<usize>()?) };

    let allowed_cores =
        core_affinity::get_core_ids().ok_or_else(|| anyhow::anyhow!("Failed to get core IDs"))?;
    ensure!(!allowed_cores.is_empty(), "Failed to get core IDs");
    let mut by_physical: BTreeMap<(usize, usize, usize), Vec<usize>> = BTreeMap::new();

    for core in allowed_cores {
        let id = core.id;

        let pkg = read_usize(&format!(
            "/sys/devices/system/cpu/cpu{id}/topology/physical_package_id"
        ))?;
        let die =
            read_usize(&format!("/sys/devices/system/cpu/cpu{id}/topology/die_id")).unwrap_or(0);
        let core_id = read_usize(&format!("/sys/devices/system/cpu/cpu{id}/topology/core_id"))?;

        by_physical.entry((pkg, die, core_id)).or_default().push(id);
    }

    let mut physical_first = Vec::new();
    let mut smt_siblings = Vec::new();

    for (_, mut logical_ids) in by_physical {
        logical_ids.sort_unstable();
        if let Some((&first, rest)) = logical_ids.split_first() {
            physical_first.push(first);
            smt_siblings.extend_from_slice(rest);
        }
    }
    let n_physical = physical_first.len();

    physical_first.extend(smt_siblings);
    Ok((physical_first, n_physical))
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::AtomicBool;

    use binseq::{BinseqRecord, BitSize};
    use itertools::assert_equal;
    use statrs::assert_almost_eq;

    use crate::lineage::EvaluationResult;
    use crate::utils::{
        cosine_similarity, encode, euclidean_distance_l1, euclidean_norm, get_results_tsv,
        map_ascii_to_two_bit_repr, record_to_unique_minenc_canon_kmers_into, reverse_complement,
        seq_to_minenc_canon_kmer_iter, seq_to_unique_minenc_canon_kmers, DisjointMutRows,
        DisjointMutSlice, KMerEncodingData,
    };

    struct MockPairedRecord<'a> {
        sseq: &'a [u8],
        xseq: Option<&'a [u8]>,
    }

    impl BinseqRecord for MockPairedRecord<'_> {
        fn bitsize(&self) -> BitSize {
            BitSize::Two
        }
        fn index(&self) -> u64 {
            0
        }
        fn flag(&self) -> Option<u64> {
            None
        }
        fn sheader(&self) -> &[u8] {
            b"q"
        }
        fn xheader(&self) -> &[u8] {
            b""
        }
        fn slen(&self) -> u64 {
            self.sseq.len() as u64
        }
        fn xlen(&self) -> u64 {
            self.xseq.map_or(0, <[u8]>::len) as u64
        }
        fn sbuf(&self) -> &[u64] {
            &[]
        }
        fn xbuf(&self) -> &[u64] {
            &[]
        }
        fn sseq(&self) -> &[u8] {
            self.sseq
        }
        fn xseq(&self) -> &[u8] {
            self.xseq.unwrap_or(&[])
        }
        fn is_paired(&self) -> bool {
            self.xseq.is_some()
        }
    }

    #[test]
    fn test_euclidean_norm() {
        let v = [1.0, 2.0, 3.0, 4.0];
        assert_almost_eq!(euclidean_norm(v.iter()), 30_f64.sqrt(), 1e-7);
        let w = [0.5, 0.5, 0.25, 0.2];
        assert_almost_eq!(euclidean_norm(w.iter()), 0.6025_f64.sqrt(), 1e-7);
    }

    #[test]
    fn test_euclidean_distance() {
        let v = [1.0, 0.0, 0.0];
        let w = [0.0, 1.0, 0.0];
        assert_almost_eq!(euclidean_distance_l1(&v, &w), 2_f64.sqrt(), 1e-7);
        let x = [0.5, 0.1, 0.1];
        let y = [1.0, 1.0, 0.5];
        assert_almost_eq!(euclidean_distance_l1(&x, &y), 0.410_077_145_554_494_9, 1e-7);
    }

    #[test]
    fn test_cosine_similarity() {
        let v = [1.0, 0.0, 0.0];
        let w = [0.0, 1.0, 0.0];
        assert_almost_eq!(cosine_similarity(&v, &w), 0.0, 1e-7);
        let x = [0.5, 0.5];
        let y = [0.5, 0.5];
        assert_almost_eq!(cosine_similarity(&x, &y), 1.0, 1e-7);
    }

    #[test]
    fn test_map() {
        assert_equal(map_ascii_to_two_bit_repr(b'A'), Some(0));
        assert_equal(map_ascii_to_two_bit_repr(b'a'), Some(0));
        assert_equal(map_ascii_to_two_bit_repr(b'C'), Some(1));
        assert_equal(map_ascii_to_two_bit_repr(b'c'), Some(1));
        assert_equal(map_ascii_to_two_bit_repr(b'G'), Some(2));
        assert_equal(map_ascii_to_two_bit_repr(b'g'), Some(2));
        assert_equal(map_ascii_to_two_bit_repr(b'T'), Some(3));
        assert_equal(map_ascii_to_two_bit_repr(b't'), Some(3));
        assert!(map_ascii_to_two_bit_repr(b'N').is_none());
        assert!(map_ascii_to_two_bit_repr(b'Y').is_none());
    }

    #[test]
    fn test_seq_to_unique_canon_kmers() {
        let encoding_data = KMerEncodingData::new(8).unwrap();
        let minenc = |kmer: u32| encode(kmer, reverse_complement(kmer, 8), &encoding_data);

        let check_output = |input_seq: &[u8], mut kmers_expected: Vec<u32>| {
            kmers_expected.sort_unstable();
            let output = seq_to_unique_minenc_canon_kmers(input_seq, &encoding_data);
            assert!(output.windows(2).all(|w| w[0] <= w[1]));
            assert_equal(output, kmers_expected);
        };

        // no invalid chars
        let seq1 = b"ACAGTCTGAGTCTGAG";
        let expected1 = vec![
            minenc(0b0001_0010_1101_1110),
            minenc(0b0001_1101_0010_0001),
            minenc(0b0010_0001_1101_0010),
            minenc(0b0010_1101_1110_0010),
            minenc(0b0100_1000_0111_0100),
            minenc(0b0100_1011_0111_1000),
            minenc(0b1000_0111_0100_1000),
            minenc(0b1000_1011_0111_1000),
        ];
        let expected2 = expected1.clone();
        check_output(seq1, expected1);

        // seq2 has invalid chars at front and end
        let seq2 = b"NNACAGTCTGAGTCTGAGNM";
        check_output(seq2, expected2);

        let seq3 = b"AACCGGTTNNAACCGGTT";
        let expected3 = vec![minenc(0b0000_0101_1010_1111)];
        check_output(seq3, expected3);
    }

    #[test]
    fn test_seq_to_kmers() {
        let encoding_data = KMerEncodingData::new(8).unwrap();
        let minenc = |kmer: u32| encode(kmer, reverse_complement(kmer, 8), &encoding_data);

        // Two consecutive, distinct 8-mer windows must be yielded in encounter order,
        // with duplicates preserved (unlike `seq_to_unique_minenc_canon_kmers`, which
        // deduplicates and sorts).
        let seq = b"AAAAAAAAC"; // AAAAAAAA, then AAAAAAAC
        let output: Vec<u32> = seq_to_minenc_canon_kmer_iter(seq, &encoding_data).collect();
        assert_eq!(output, vec![minenc(0), minenc(1)]);

        // An invalid/ambiguous character resets the sliding window: no k-mer is
        // yielded until 8 consecutive valid bases have accumulated again.
        let seq_with_gap = b"AAAAAAANAAAAAAA";
        assert!(
            seq_to_minenc_canon_kmer_iter(seq_with_gap, &encoding_data)
                .next()
                .is_none(),
            "only 7 consecutive valid bases follow the reset; no 8-mer should be produced"
        );

        let seq_after_gap = b"AAAAAAANAAAAAAAA"; // 8 consecutive valid bases after the gap
        let output_after_gap: Vec<u32> =
            seq_to_minenc_canon_kmer_iter(seq_after_gap, &encoding_data).collect();
        assert_eq!(output_after_gap, vec![minenc(0)]);
    }

    #[test]
    fn test_paired_record_kmers_match_n_concatenation() {
        let encoding_data = KMerEncodingData::new(8).unwrap();
        let sseq = b"ACAGTCTGAAAA";
        let xseq = b"CCCCAGTCTGAG";
        let rec = MockPairedRecord {
            sseq,
            xseq: Some(xseq),
        };
        let mut paired_kmers = Vec::new();
        record_to_unique_minenc_canon_kmers_into(&rec, &encoding_data, &mut paired_kmers);

        let mut concat_with_n = Vec::new();
        concat_with_n.extend_from_slice(sseq);
        concat_with_n.push(b'N');
        concat_with_n.extend_from_slice(xseq);
        let expected = seq_to_unique_minenc_canon_kmers(&concat_with_n, &encoding_data);
        assert_eq!(paired_kmers, expected);

        // Ensure junction k-mer AAAACCCC was NOT falsely created across mate boundary
        let junction_kmer = encode(
            0b0000_0000_0101_0101,
            reverse_complement(0b0000_0000_0101_0101, 8),
            &encoding_data,
        );
        assert!(!paired_kmers.contains(&junction_kmer));
    }

    #[test]
    fn test_get_results_tsv_omits_sequence() {
        let query = String::from("q1");
        let lineage = String::from("Arthropoda,Insecta,Diptera");
        let res = vec![EvaluationResult {
            query_label: &query,
            lineage: &lineage,
            confidence_values: vec![1.0, 0.85, 0.5],
            local_signal: 0.67456,
            global_signal: 0.71234,
        }];
        assert_eq!(
            get_results_tsv(&res),
            "q1\tArthropoda\t1.00\tInsecta\t0.85\tDiptera\t0.50\t0.67456\t0.71234"
        );
    }

    #[test]
    fn test_reverse_complement() {
        let mut k = 5;
        assert_eq!(reverse_complement(0b11_1111_1111, k), 0);
        assert_eq!(reverse_complement(0b10_1101_1110, k), 0b01_0010_0001);
        assert_eq!(reverse_complement(0b01_1101_0011, k), 0b00_1110_0010);
        assert_eq!(reverse_complement(0b01_1110_0010, k), 0b01_1101_0010);
        assert_eq!(reverse_complement(0, k), 0b11_1111_1111);

        k = 3;
        assert_eq!(reverse_complement(0b11_11_11, k), 0b00_00_00);
        assert_eq!(reverse_complement(0b00_10_01, k), 0b10_01_11);
        assert_eq!(reverse_complement(0b01_00_11, k), 0b00_11_10);
        assert_eq!(reverse_complement(0, k), 0b11_11_11);

        k = 16;
        assert_eq!(
            reverse_complement(0b11111111_11111111_11111111_11111111, k),
            0
        );
        assert_eq!(
            reverse_complement(0, k),
            0b11111111_11111111_11111111_11111111
        );
        // Alternating C and G: CGCGCGCGCGCGCGCG = 0b01100110_01100110_01100110_01100110
        // Is palindrome
        let alt_cg = 0x66666666;
        assert_eq!(reverse_complement(alt_cg, k), alt_cg);
        // AAAA_CCCC_GGGG_TTTT is also palindrom
        let mixed_kmer = 0b00000000_01010101_10101010_11111111;
        assert_eq!(reverse_complement(mixed_kmer, k), mixed_kmer);

        k = 1;
        assert_eq!(reverse_complement(0b00, k), 0b11); // A -> T
        assert_eq!(reverse_complement(0b01, k), 0b10); // C -> G
        assert_eq!(reverse_complement(0b10, k), 0b01); // G -> C
        assert_eq!(reverse_complement(0b11, k), 0b00); // T -> A
    }

    #[test]
    fn test_encode_is_bijective() {
        // has also been run for all k <= 16,
        // but takes too long to run every time (k=16 ~ 10 minutes)
        for k in 1..9 {
            let encoding_data = KMerEncodingData::new(k).unwrap();

            let mut counts = vec![0u8; encoding_data.n_unique_codes as usize];

            let max_kmer = (4u64.pow(k) - 1) as u32;

            for kmer in 0..=max_kmer {
                let rev_compl_kmer = reverse_complement(kmer, k as u8);
                let code = encode(kmer, rev_compl_kmer, &encoding_data);

                // Verify that the forward and reverse complement yield identical codes
                assert_eq!(
                    code,
                    encode(rev_compl_kmer, kmer, &encoding_data),
                    "Asymmetry found: k-mer {:b} and its RC do not produce the same code for k={}",
                    kmer,
                    k
                );

                // Verify that the code stays within the strict canonical bounds
                assert!(
                    code < encoding_data.n_unique_codes,
                    "Code {} out of bounds for k={}",
                    code,
                    k
                );

                counts[code as usize] += 1;
            }

            for (code, &count) in counts.iter().enumerate() {
                let expect = if k % 2 == 0 && code < 4usize.pow(k / 2) {
                    1 // palindrome
                } else {
                    2 // kmer and its reverse complement
                };
                assert_eq!(
                    count, expect,
                    "Slot {} was hit {} times instead of {} for k={}",
                    code, count, expect, k
                );
            }
        }
    }

    #[test]
    fn test_disjoint_mut_slice_and_rows() {
        // DisjointMutSlice with non-Copy elements, concurrent claims, error checks, and reuse
        let mut data: Vec<String> = vec![String::new(); 4];
        let mut claimed: Vec<AtomicBool> = (0..4).map(|_| AtomicBool::new(true)).collect();
        {
            let disjoint = DisjointMutSlice::new(&mut data, &mut claimed);
            std::thread::scope(|s| {
                for i in 0..4 {
                    s.spawn(move || {
                        let slot = disjoint.claim_mut(i).unwrap();
                        *slot = format!("val_{i}");
                    });
                }
            });
            assert!(disjoint.claim_mut(2).is_err());
            assert!(disjoint.claim_mut(4).is_err());
        }
        assert_eq!(data, vec!["val_0", "val_1", "val_2", "val_3"]);

        // Reusing `claimed` resets flags
        {
            let disjoint = DisjointMutSlice::new(&mut data, &mut claimed);
            *disjoint.claim_mut(2).unwrap() = String::from("reclaimed_2");
        }
        assert_eq!(data[2], "reclaimed_2");

        // DisjointMutRows across threads
        let mut matrix = vec![0_u32; 3 * 2];
        let mut row_claimed: Vec<AtomicBool> = (0..3).map(|_| AtomicBool::new(false)).collect();
        {
            let rows = DisjointMutRows::new(&mut matrix, 3, 2, &mut row_claimed);
            std::thread::scope(|s| {
                for r in 0..3 {
                    s.spawn(move || {
                        let row = rows.claim_row_mut(r).unwrap();
                        row[0] = (r as u32) * 10 + 1;
                        row[1] = (r as u32) * 10 + 2;
                    });
                }
            });
            assert!(rows.claim_row_mut(1).is_err());
            assert!(rows.claim_row_mut(3).is_err());
        }
        assert_eq!(matrix, vec![1, 2, 11, 12, 21, 22]);
    }
}
