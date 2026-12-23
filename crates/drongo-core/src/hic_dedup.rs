//! Bounded-RAM external k-way merge sort, `O(1)` bucketed `±wobble` bp non-transitive greedy 2D
//! deduplication, and 4 MiB batched parallel BGZF 4DN `.pairs.gz` streaming writer for Hi-C,
//! Micro-C, Omni-C, and HiChIP / PLAC-seq.
//!
//! Design guarantees:
//! - **Zero-padding 24-byte `HicContact` (`Pod`, `size_of == 24`):** packs 2D anchors, MAPQs,
//!   `PairType`, strands, optional WASP allele tags, 32-bit UMI hash, and deterministic tie-breaker.
//! - **Exact 4DN v1.0.0 + `pairix` + `cooler` + `pairtools merge` interop:** flips anchors into
//!   upper-triangular `#chromsize:` order (reversing `PairType` `RU <-> UR`, `MU <-> UM` on flip)
//!   and sorts by `(lex_rank[chrom1], lex_rank[chrom2], pos1, pos2, ...)` with a strict total order.
//! - **Flat `~6.5 GB` RAM even on 1B-pair Micro-C:** spills sorted runs into a unique RAII temp
//!   directory next to `--out-prefix` (never `/tmp` `tmpfs`) and performs bounded-fan-in (`<= 64`
//!   open FDs per pass) k-way merge sort, producing **bit-for-bit identical** output to in-memory sort.

use crate::bgzf::{compress_bgzf_block, BgzfWriter, BGZF_EOF_BLOCK, BGZF_MAX_BLOCK_SIZE};
use crate::{DrongoError, Result};
use bytemuck::{Pod, Zeroable};
use drongo_align::PairType;
use drongo_index::MmapDidx;
use flate2::Compression;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use smallvec::SmallVec;
use std::cmp::{Ordering, Reverse};
use std::collections::{BTreeMap, BinaryHeap, VecDeque};
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use tempfile::TempDir;

/// Maximum open temporary run files per k-way merge pass (well below macOS `RLIMIT_NOFILE = 256`).
const MAX_MERGE_FANIN: usize = 64;
/// Maximum spill runs kept before parallel `3 * lex_rank[chrom1] + {0, 1, 2}` sharded Phase 2 merge.
const MAX_SHARD_RUNS: usize = 8;
/// Buffer size per reader during k-way merge (`128 KiB * 64 = 8 MiB`).
const MERGE_READ_BUF_BYTES: usize = 128 * 1024;
/// Batch size for parallel BGZF `.pairs.gz` compression (`4 MiB`).
const PAIRS_BGZF_BATCH_BYTES: usize = 4 * 1024 * 1024;

/// 2-bit allele code stored inside `HicContact::flags`.
pub const ALLELE_NONE: u8 = 0; // `.`
pub const ALLELE_REF: u8 = 1; // `R`
pub const ALLELE_ALT: u8 = 2; // `A`
pub const ALLELE_CONFLICT: u8 = 3; // `.` (multiple conflicting tracked SNPs on same anchor)

#[inline]
pub const fn allele_char(code: u8) -> char {
    match code & 3 {
        ALLELE_REF => 'R',
        ALLELE_ALT => 'A',
        _ => '.',
    }
}

/// Merge two allele observations on the same anchor (`None -> code`, same -> same, mismatch -> Conflict).
#[inline]
pub const fn merge_anchor_allele(cur: u8, is_alt: bool) -> u8 {
    let next = if is_alt { ALLELE_ALT } else { ALLELE_REF };
    if cur == ALLELE_NONE {
        next
    } else if cur == next {
        cur
    } else {
        ALLELE_CONFLICT
    }
}

/// Zero-padding 24-byte, 4-byte-aligned 2D contact record (`bytemuck::Pod`).
#[repr(C)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Pod, Zeroable)]
pub struct HicContact {
    /// 0-based `.didx` chrom ID of anchor 1 (canonicalized upper-triangular: `(chrom1, pos1) <= (chrom2, pos2)`).
    pub chrom1: u16,
    /// 0-based `.didx` chrom ID of anchor 2.
    pub chrom2: u16,
    /// 0-based outer-most aligned 5' coordinate of anchor 1 (emitted 1-based as `pos1 + 1`).
    pub pos1: u32,
    /// 0-based outer-most aligned 5' coordinate of anchor 2 (emitted 1-based as `pos2 + 1`).
    pub pos2: u32,
    /// Strict deterministic tie-breaker `(global_pair_idx << 2) | walk_sub_idx`.
    pub sort_tie: u32,
    /// Mixed 32-bit UMI hash (`0` when UMIs are disabled).
    pub umi_hash32: u32,
    pub mapq1: u8,
    pub mapq2: u8,
    /// `PairType as u8`.
    pub pair_type: u8,
    /// Bit layout:
    /// - bit 0: `strand1_is_rc` (`0` = `+`, `1` = `-`)
    /// - bit 1: `strand2_is_rc` (`0` = `+`, `1` = `-`)
    /// - bit 2: `is_short_fr` (unligated linear FR `<= 750 bp` molecule)
    /// - bits 4..=5: `allele1` (`0=., 1=R, 2=A, 3=conflict/.`)
    /// - bits 6..=7: `allele2` (`0=., 1=R, 2=A, 3=conflict/.`)
    pub flags: u8,
}

const _: () = assert!(std::mem::size_of::<HicContact>() == 24);

impl HicContact {
    /// Build a canonicalized upper-triangular `HicContact` (`#chromsize:` order: `chrom1 <= chrom2`;
    /// if `chrom1 == chrom2`, `pos1 <= pos2`; if `pos1 == pos2`, `strand1 <= strand2`).
    /// Properly flips `(chrom, pos, strand, mapq, allele)` **and** `PairType::flip()` when swapped!
    #[allow(clippy::too_many_arguments)]
    #[inline]
    pub fn new_canonical(
        chrom1: u16,
        pos1: u32,
        rc1: bool,
        mapq1: u8,
        allele1: u8,
        chrom2: u16,
        pos2: u32,
        rc2: bool,
        mapq2: u8,
        allele2: u8,
        pair_type: PairType,
        is_short_fr: bool,
        umi_hash64: u64,
        sort_tie: u32,
    ) -> Self {
        let needs_flip = (chrom1, pos1, rc1) > (chrom2, pos2, rc2);
        let (c1, p1, s1, q1, a1, c2, p2, s2, q2, a2, pt) = if needs_flip {
            (
                chrom2,
                pos2,
                rc2,
                mapq2,
                allele2,
                chrom1,
                pos1,
                rc1,
                mapq1,
                allele1,
                pair_type.flip(),
            )
        } else {
            (
                chrom1, pos1, rc1, mapq1, allele1, chrom2, pos2, rc2, mapq2, allele2, pair_type,
            )
        };
        let umi_hash32 = if umi_hash64 == 0 {
            0
        } else {
            ((umi_hash64 ^ (umi_hash64 >> 32)) as u32).max(1)
        };
        let flags = u8::from(s1)
            | (u8::from(s2) << 1)
            | (u8::from(is_short_fr) << 2)
            | ((a1 & 3) << 4)
            | ((a2 & 3) << 6);
        Self {
            chrom1: c1,
            chrom2: c2,
            pos1: p1,
            pos2: p2,
            sort_tie,
            umi_hash32,
            mapq1: q1,
            mapq2: q2,
            pair_type: pt as u8,
            flags,
        }
    }

    #[inline]
    pub const fn strand1_rc(&self) -> bool {
        (self.flags & 1) != 0
    }
    #[inline]
    pub const fn strand2_rc(&self) -> bool {
        (self.flags & 2) != 0
    }
    #[inline]
    pub const fn strands_2b(&self) -> u8 {
        self.flags & 3
    }
    #[inline]
    pub const fn is_short_fr(&self) -> bool {
        (self.flags & 4) != 0
    }
    #[inline]
    pub const fn allele1(&self) -> u8 {
        (self.flags >> 4) & 3
    }
    #[inline]
    pub const fn allele2(&self) -> u8 {
        (self.flags >> 6) & 3
    }
    #[inline]
    pub const fn pair_type_enum(&self) -> PairType {
        PairType::from_u8(self.pair_type)
    }
    #[inline]
    pub const fn is_cis(&self) -> bool {
        self.chrom1 == self.chrom2
    }
    #[inline]
    pub const fn cis_dist(&self) -> u32 {
        self.pos2.saturating_sub(self.pos1)
    }

    /// Strict total-order sort key matching 4DN `chr1-chr2-pos1-pos2` (ASCII-lex chrom order
    /// for `pairix`/`pairtools merge` interop) + deterministic `UU > UR/RU > WW` and MAPQ priority!
    #[inline]
    pub fn sort_key(&self, lex_rank: &[u16]) -> (u16, u16, u32, u32, u8, u32, u8, Reverse<u16>, u32, u8) {
        let r1 = lex_rank[self.chrom1 as usize];
        let r2 = lex_rank[self.chrom2 as usize];
        let pt_prio = self.pair_type_enum().dedup_priority();
        let mq_sum = (self.mapq1 as u16) + (self.mapq2 as u16);
        (
            r1,
            r2,
            self.pos1,
            self.pos2,
            self.strands_2b(),
            self.umi_hash32,
            pt_prio,
            Reverse(mq_sum),
            self.sort_tie,
            self.flags,
        )
    }
}

/// Precompute ASCII lexicographic rank for each `.didx` chromosome ID (for 4DN `pairix`/`pairtools` order).
pub fn build_chrom_lex_rank(didx: &MmapDidx) -> Vec<u16> {
    let chroms = didx.chroms();
    let mut order: Vec<(usize, &str)> = chroms
        .iter()
        .enumerate()
        .map(|(cid, c)| (cid, didx.get_str(c.name)))
        .collect();
    order.sort_unstable_by(|a, b| a.1.cmp(b.1).then_with(|| a.0.cmp(&b.0)));
    let mut rank = vec![0u16; chroms.len()];
    for (r, (cid, _)) in order.into_iter().enumerate() {
        rank[cid] = r as u16;
    }
    rank
}

/// Deterministic `(lex_rank[chrom1], cmp(lex_rank[chrom2], lex_rank[chrom1]))` shard ID that
/// strictly preserves global 4DN `(lex_rank[chrom1], lex_rank[chrom2], pos1, pos2)` sort order
/// even when `#chromsize:` `chrom_id` order (`chr2 < chr10`) differs from ASCII-lex order
/// (`"chr10" < "chr2"`): for fixed `r1 = lex_rank[chrom1]`, `r2 < r1` (`0`), `r2 == r1` (`1`),
/// and `r2 > r1` (`2`) are strictly monotonic and never share `(chrom1, chrom2)` across shards.
#[inline]
pub fn contact_shard_id(c: &HicContact, lex_rank: &[u16]) -> u32 {
    let r1 = lex_rank[c.chrom1 as usize] as u32;
    let r2 = lex_rank[c.chrom2 as usize] as u32;
    let sub = if r2 < r1 {
        0
    } else if r2 == r1 {
        1
    } else {
        2
    };
    r1 * 3 + sub
}

/// Bounded-RAM contact accumulator & external k-way merge sorter (RAII temp directory next to `-o`).
pub struct HicContactSorter {
    lex_rank: Vec<u16>,
    max_in_mem: usize,
    buf: Vec<HicContact>,
    spill_dir: Option<TempDir>,
    spill_parent: PathBuf,
    run_files: Vec<PathBuf>,
    /// Per-spill-run sorted `(shard_id, byte_offset, contact_count)` index for zero-copy
    /// parallel `3 * lex_rank[chrom1] + {0, 1, 2}` sharded Phase 2 merge.
    run_shard_ranges: Vec<Vec<(u32, u64, u64)>>,
    total_pushed: u64,
}

impl HicContactSorter {
    /// Create a sorter capping in-memory buffer to `max_mem_mb` MiB (or an explicit minimum record count).
    pub fn new(didx: &MmapDidx, out_prefix: &Path, max_mem_mb: usize) -> Self {
        let max_in_mem = ((max_mem_mb.max(1) * 1024 * 1024) / std::mem::size_of::<HicContact>())
            .max(1024);
        Self::with_max_records(didx, out_prefix, max_in_mem)
    }

    /// Constructor with explicit record cap (useful for testing forced multi-pass spilling!).
    pub fn with_max_records(didx: &MmapDidx, out_prefix: &Path, max_in_mem: usize) -> Self {
        let spill_parent = out_prefix
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .map(|p| p.to_path_buf())
            .unwrap_or_else(|| PathBuf::from("."));
        let init_cap = max_in_mem.min(262_144);
        Self {
            lex_rank: build_chrom_lex_rank(didx),
            max_in_mem: max_in_mem.max(16),
            buf: Vec::with_capacity(init_cap),
            spill_dir: None,
            spill_parent,
            run_files: Vec::new(),
            run_shard_ranges: Vec::new(),
            total_pushed: 0,
        }
    }

    /// Ensure the RAII temp directory next to `--out` exists and return its path.
    pub fn ensure_temp_dir(&mut self) -> Result<PathBuf> {
        Ok(self.ensure_spill_dir()?.to_path_buf())
    }

    #[inline]
    pub fn total_pushed(&self) -> u64 {
        self.total_pushed
    }

    #[inline]
    pub fn num_spill_runs(&self) -> usize {
        self.run_files.len()
    }

    #[inline]
    pub fn push(&mut self, c: HicContact) -> Result<()> {
        self.buf.push(c);
        self.total_pushed += 1;
        if self.buf.len() >= self.max_in_mem {
            self.flush_run()?;
        }
        Ok(())
    }

    fn ensure_spill_dir(&mut self) -> Result<&Path> {
        if self.spill_dir.is_none() {
            std::fs::create_dir_all(&self.spill_parent)?;
            let td = tempfile::Builder::new()
                .prefix(".drongo_hic_sort_")
                .tempdir_in(&self.spill_parent)?;
            self.spill_dir = Some(td);
        }
        Ok(self.spill_dir.as_ref().unwrap().path())
    }

    fn flush_run(&mut self) -> Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        let lex = &self.lex_rank;
        self.buf.par_sort_unstable_by_key(|c| c.sort_key(lex));
        let shard_slices = collect_sorted_shard_slices(&self.buf, lex);
        let rec_bytes = std::mem::size_of::<HicContact>() as u64;
        let shard_ranges: Vec<(u32, u64, u64)> = shard_slices
            .into_iter()
            .map(|(sid, s, e)| (sid, (s as u64) * rec_bytes, (e - s) as u64))
            .collect();
        let run_id = self.run_files.len();
        let dir = self.ensure_spill_dir()?.to_path_buf();
        let path = dir.join(format!("run_{run_id:05}.bin"));
        let f = File::create(&path).map_err(|e| DrongoError::io_path(&path, e))?;
        let mut w = BufWriter::with_capacity(256 * 1024, f);
        let raw_bytes: &[u8] = bytemuck::cast_slice(&self.buf);
        w.write_all(raw_bytes)?;
        w.flush()?;
        self.run_files.push(path);
        self.run_shard_ranges.push(shard_ranges);
        self.buf.clear();
        Ok(())
    }

    fn reduce_runs_to_max(&mut self, max_runs: usize) -> Result<()> {
        let mut pass_idx = 0usize;
        let rec_bytes = std::mem::size_of::<HicContact>() as u64;
        while self.run_files.len() > max_runs {
            let dir = self.ensure_spill_dir()?.to_path_buf();
            let mut next_runs = Vec::new();
            let mut next_ranges = Vec::new();
            let fanin = MAX_MERGE_FANIN.min(self.run_files.len().div_ceil(max_runs).max(2));
            let mut gi = 0usize;
            let mut off = 0usize;
            while off < self.run_files.len() {
                let end = (off + fanin).min(self.run_files.len());
                let chunk = &self.run_files[off..end];
                if chunk.len() == 1 {
                    next_runs.push(chunk[0].clone());
                    next_ranges.push(self.run_shard_ranges[off].clone());
                    off = end;
                    gi += 1;
                    continue;
                }
                let out_path = dir.join(format!("merge_p{pass_idx:02}_{gi:04}.bin"));
                let f = File::create(&out_path).map_err(|e| DrongoError::io_path(&out_path, e))?;
                let mut w = BufWriter::with_capacity(256 * 1024, f);
                let mut ranges: Vec<(u32, u64, u64)> = Vec::new();
                let mut cur_sid: Option<u32> = None;
                let mut cur_start: u64 = 0;
                let mut cur_cnt: u64 = 0;
                let mut total_emitted: u64 = 0;
                let lex = &self.lex_rank;
                merge_run_files(chunk, lex, |c| {
                    let sid = contact_shard_id(&c, lex);
                    if cur_sid != Some(sid) {
                        if let Some(prev) = cur_sid {
                            ranges.push((prev, cur_start * rec_bytes, cur_cnt));
                        }
                        cur_sid = Some(sid);
                        cur_start = total_emitted;
                        cur_cnt = 0;
                    }
                    w.write_all(bytemuck::bytes_of(&c))?;
                    cur_cnt += 1;
                    total_emitted += 1;
                    Ok(())
                })?;
                if let Some(prev) = cur_sid {
                    ranges.push((prev, cur_start * rec_bytes, cur_cnt));
                }
                w.flush()?;
                for old in chunk {
                    let _ = std::fs::remove_file(old);
                }
                next_runs.push(out_path);
                next_ranges.push(ranges);
                off = end;
                gi += 1;
            }
            self.run_files = next_runs;
            self.run_shard_ranges = next_ranges;
            pass_idx += 1;
        }
        Ok(())
    }

    /// Sort all accumulated contacts and stream them in exact deterministic order into `callback`.
    /// Uses pure in-memory sort when `run_files` is empty; otherwise performs bounded-fan-in
    /// (`<= 64` open files/pass) k-way external merge sort and automatically removes all temp files.
    pub fn finish_sorted_stream(
        mut self,
        mut on_contact: impl FnMut(HicContact) -> Result<()>,
    ) -> Result<()> {
        // Fast path: everything fits in memory -> 0 temp files!
        if self.run_files.is_empty() {
            let lex = &self.lex_rank;
            self.buf.par_sort_unstable_by_key(|c| c.sort_key(lex));
            for c in self.buf {
                on_contact(c)?;
            }
            return Ok(());
        }

        // Spill remaining tail buffer
        self.flush_run()?;

        // Multi-pass bounded fan-in reduction if `run_files.len() > MAX_MERGE_FANIN`
        self.reduce_runs_to_max(MAX_MERGE_FANIN)?;

        // Final streaming k-way merge (`<= 64` open files) directly into caller!
        merge_run_files(&self.run_files, &self.lex_rank, on_contact)?;
        Ok(())
    }

    /// Execute Phase 2 in parallel across strictly ordered, zero-cross-duplicate
    /// `3 * lex_rank[chrom1] + {0, 1, 2}` shards (ordering `r2 < r1`, `r2 == r1`, `r2 > r1`).
    /// Returns `(shard_id, R)` in exact ascending `shard_id` order — guaranteed 100% deterministic
    /// across `-t 1`..`-t 64` and identical between in-memory and forced multi-run spill modes.
    pub fn finish_sharded_parallel<R, F>(&mut self, process_shard: F) -> Result<Vec<(u32, R)>>
    where
        R: Send,
        F: Fn(u32, ShardContactStream<'_>) -> Result<R> + Sync,
    {
        // Fast path: everything fits in memory -> zero spill I/O!
        if self.run_files.is_empty() {
            if self.buf.is_empty() {
                return Ok(Vec::new());
            }
            let lex = &self.lex_rank;
            self.buf.par_sort_unstable_by_key(|c| c.sort_key(lex));
            let slices = collect_sorted_shard_slices(&self.buf, lex);
            let buf_ref: &[HicContact] = &self.buf;
            let out: Result<Vec<(u32, R)>> = slices
                .into_par_iter()
                .map(|(sid, s, e)| {
                    let r = process_shard(sid, ShardContactStream::Slice(&buf_ref[s..e]))?;
                    Ok((sid, r))
                })
                .collect();
            return out;
        }

        // Spill tail buffer and reduce runs to <= MAX_SHARD_RUNS so open FDs stay tightly bounded
        self.flush_run()?;
        self.reduce_runs_to_max(MAX_SHARD_RUNS)?;

        type ShardSpillRanges = Vec<(PathBuf, u64, u64)>;
        let mut by_shard: BTreeMap<u32, ShardSpillRanges> = BTreeMap::new();
        for (ri, ranges) in self.run_shard_ranges.iter().enumerate() {
            let path = &self.run_files[ri];
            for &(sid, off, cnt) in ranges {
                if cnt > 0 {
                    by_shard.entry(sid).or_default().push((path.clone(), off, cnt));
                }
            }
        }
        let shard_jobs: Vec<(u32, ShardSpillRanges)> = by_shard.into_iter().collect();
        let lex_ref: &[u16] = &self.lex_rank;
        // Keep simultaneous open FDs <= 128 across all parallel shard workers (macOS safe!)
        let fds_per_shard = self.run_files.len() + 2;
        let max_concurrent_shards = (128 / fds_per_shard).max(1);
        let mut results: Vec<(u32, R)> = Vec::with_capacity(shard_jobs.len());
        for batch in shard_jobs.chunks(max_concurrent_shards) {
            let batch_res: Result<Vec<(u32, R)>> = batch
                .par_iter()
                .map(|(sid, ranges)| {
                    let r = process_shard(
                        *sid,
                        ShardContactStream::SpillRanges {
                            ranges,
                            lex_rank: lex_ref,
                        },
                    )?;
                    Ok((*sid, r))
                })
                .collect();
            results.extend(batch_res?);
        }
        Ok(results)
    }
}

/// Find contiguous `(shard_id, start_idx, end_idx)` ranges inside a sorted `HicContact` slice
/// in `O(num_shards * log N)` via `partition_point`.
fn collect_sorted_shard_slices(buf: &[HicContact], lex_rank: &[u16]) -> Vec<(u32, usize, usize)> {
    let mut out = Vec::new();
    let mut pos = 0usize;
    while pos < buf.len() {
        let sid = contact_shard_id(&buf[pos], lex_rank);
        let rel = buf[pos..].partition_point(|c| contact_shard_id(c, lex_rank) == sid);
        let end = pos + rel;
        out.push((sid, pos, end));
        pos = end;
    }
    out
}

/// Ordered stream of all contacts belonging to one `3 * lex_rank[chrom1] + {0, 1, 2}` shard.
pub enum ShardContactStream<'a> {
    Slice(&'a [HicContact]),
    SpillRanges {
        ranges: &'a [(PathBuf, u64, u64)],
        lex_rank: &'a [u16],
    },
}

impl<'a> ShardContactStream<'a> {
    pub fn for_each_contact(
        self,
        mut on_contact: impl FnMut(HicContact) -> Result<()>,
    ) -> Result<()> {
        match self {
            ShardContactStream::Slice(sl) => {
                for &c in sl {
                    on_contact(c)?;
                }
                Ok(())
            }
            ShardContactStream::SpillRanges { ranges, lex_rank } => {
                merge_shard_ranges(ranges, lex_rank, on_contact)
            }
        }
    }
}

struct RangeRunReader {
    reader: BufReader<File>,
    remaining: u64,
}

impl RangeRunReader {
    fn open(path: &Path, byte_offset: u64, count: u64) -> Result<Self> {
        let mut f = File::open(path).map_err(|e| DrongoError::io_path(path, e))?;
        if byte_offset > 0 {
            f.seek(SeekFrom::Start(byte_offset))
                .map_err(|e| DrongoError::io_path(path, e))?;
        }
        Ok(Self {
            reader: BufReader::with_capacity(MERGE_READ_BUF_BYTES, f),
            remaining: count,
        })
    }

    fn next_contact(&mut self) -> Result<Option<HicContact>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        let mut raw = [0u8; std::mem::size_of::<HicContact>()];
        let mut filled = 0usize;
        while filled < raw.len() {
            let n = self.reader.read(&mut raw[filled..])?;
            if n == 0 {
                return Err(DrongoError::InvalidParam(
                    "truncated temporary Hi-C shard range".into(),
                ));
            }
            filled += n;
        }
        self.remaining -= 1;
        Ok(Some(*bytemuck::from_bytes::<HicContact>(&raw)))
    }
}

fn merge_shard_ranges(
    ranges: &[(PathBuf, u64, u64)],
    lex_rank: &[u16],
    mut emit: impl FnMut(HicContact) -> Result<()>,
) -> Result<()> {
    if ranges.len() == 1 {
        let (ref p, off, cnt) = ranges[0];
        let mut rr = RangeRunReader::open(p, off, cnt)?;
        while let Some(c) = rr.next_contact()? {
            emit(c)?;
        }
        return Ok(());
    }
    let mut readers: Vec<RangeRunReader> = Vec::with_capacity(ranges.len());
    let mut heap: BinaryHeap<HeapItem> = BinaryHeap::with_capacity(ranges.len());
    for (ri, (p, off, cnt)) in ranges.iter().enumerate() {
        let mut rr = RangeRunReader::open(p, *off, *cnt)?;
        if let Some(c) = rr.next_contact()? {
            let key = c.sort_key(lex_rank);
            heap.push(HeapItem {
                contact: c,
                run_idx: ri,
                key,
            });
        }
        readers.push(rr);
    }
    while let Some(top) = heap.pop() {
        emit(top.contact)?;
        if let Some(next_c) = readers[top.run_idx].next_contact()? {
            let key = next_c.sort_key(lex_rank);
            heap.push(HeapItem {
                contact: next_c,
                run_idx: top.run_idx,
                key,
            });
        }
    }
    Ok(())
}

struct RunReader {
    reader: BufReader<File>,
}

impl RunReader {
    fn open(path: &Path) -> Result<Self> {
        let f = File::open(path).map_err(|e| DrongoError::io_path(path, e))?;
        Ok(Self {
            reader: BufReader::with_capacity(MERGE_READ_BUF_BYTES, f),
        })
    }

    fn next_contact(&mut self) -> Result<Option<HicContact>> {
        let mut raw = [0u8; std::mem::size_of::<HicContact>()];
        let mut filled = 0usize;
        while filled < raw.len() {
            let n = self.reader.read(&mut raw[filled..])?;
            if n == 0 {
                if filled == 0 {
                    return Ok(None);
                }
                return Err(DrongoError::InvalidParam(
                    "truncated temporary Hi-C sort run file".into(),
                ));
            }
            filled += n;
        }
        Ok(Some(*bytemuck::from_bytes::<HicContact>(&raw)))
    }
}

struct HeapItem {
    contact: HicContact,
    run_idx: usize,
    key: (u16, u16, u32, u32, u8, u32, u8, Reverse<u16>, u32, u8),
}

impl PartialEq for HeapItem {
    fn eq(&self, other: &Self) -> bool {
        self.key == other.key
    }
}
impl Eq for HeapItem {}
impl PartialOrd for HeapItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for HeapItem {
    fn cmp(&self, other: &Self) -> Ordering {
        // Min-heap via reversed comparison!
        other.key.cmp(&self.key)
    }
}

fn merge_run_files(
    paths: &[PathBuf],
    lex_rank: &[u16],
    mut emit: impl FnMut(HicContact) -> Result<()>,
) -> Result<()> {
    let mut readers: Vec<RunReader> = Vec::with_capacity(paths.len());
    let mut heap: BinaryHeap<HeapItem> = BinaryHeap::with_capacity(paths.len());

    for (ri, p) in paths.iter().enumerate() {
        let mut rr = RunReader::open(p)?;
        if let Some(c) = rr.next_contact()? {
            let key = c.sort_key(lex_rank);
            heap.push(HeapItem {
                contact: c,
                run_idx: ri,
                key,
            });
        }
        readers.push(rr);
    }

    while let Some(top) = heap.pop() {
        emit(top.contact)?;
        if let Some(next_c) = readers[top.run_idx].next_contact()? {
            let key = next_c.sort_key(lex_rank);
            heap.push(HeapItem {
                contact: next_c,
                run_idx: top.run_idx,
                key,
            });
        }
    }
    Ok(())
}

type WobbleBucketKey = (u8, u32, u32);
type WobbleBucketEntries = SmallVec<[(u32, u32); 4]>;

/// `O(1)` bucketed `±wobble` bp non-transitive greedy 2D contact deduplicator
/// (matching `pairtools dedup --max-mismatch <wobble>` without transitive ladder collapse).
pub struct HicWobbleDeduper {
    wobble: u32,
    bucket_div: u32,
    cur_pair: Option<(u16, u16)>,
    /// FIFO eviction queue of active surviving contacts `(pos1, bucket_key, pos2)`.
    fifo: VecDeque<(u32, WobbleBucketKey, u32)>,
    /// Open-addressed index `(strands_2b, umi_hash32, pos2 / (wobble + 1)) -> SmallVec<[(pos1, pos2)]>`.
    buckets: FxHashMap<WobbleBucketKey, WobbleBucketEntries>,
    pub unique_contacts: u64,
    pub duplicate_contacts: u64,
}

impl HicWobbleDeduper {
    pub fn new(wobble: u32) -> Self {
        Self {
            wobble,
            bucket_div: wobble.saturating_add(1),
            cur_pair: None,
            fifo: VecDeque::with_capacity(1024),
            buckets: FxHashMap::default(),
            unique_contacts: 0,
            duplicate_contacts: 0,
        }
    }

    /// Test one contact arriving in strict sorted `(chrom1, chrom2, pos1, pos2)` order.
    /// Returns `true` if unique (keep), `false` if duplicate (`DD`).
    pub fn observe_sorted(&mut self, c: &HicContact) -> bool {
        let pair = (c.chrom1, c.chrom2);
        if self.cur_pair != Some(pair) {
            self.cur_pair = Some(pair);
            self.fifo.clear();
            self.buckets.clear();
        }

        // Evict expired contacts whose `pos1_prev + wobble < c.pos1`
        let cutoff = c.pos1.saturating_sub(self.wobble);
        while let Some(&(p1_old, bkey, p2_old)) = self.fifo.front() {
            if p1_old >= cutoff {
                break;
            }
            self.fifo.pop_front();
            if let Some(vec) = self.buckets.get_mut(&bkey) {
                if let Some(pos) = vec.iter().position(|&(x1, x2)| x1 == p1_old && x2 == p2_old) {
                    vec.swap_remove(pos);
                }
                if vec.is_empty() {
                    self.buckets.remove(&bkey);
                }
            }
        }

        let strands = c.strands_2b();
        let umi = c.umi_hash32;
        let b_mid = c.pos2 / self.bucket_div;
        let b_lo = b_mid.saturating_sub(1);
        let b_hi = b_mid.saturating_add(1);

        // Probe at most 3 neighboring buckets -> strictly O(1) even at ultra-deep loci!
        for b in b_lo..=b_hi {
            if let Some(entries) = self.buckets.get(&(strands, umi, b)) {
                for &(_p1_prev, p2_prev) in entries {
                    if c.pos2.abs_diff(p2_prev) <= self.wobble {
                        self.duplicate_contacts += 1;
                        return false;
                    }
                }
            }
        }

        // Unique surviving contact -> insert into active sliding window
        let bkey = (strands, umi, b_mid);
        self.fifo.push_back((c.pos1, bkey, c.pos2));
        self.buckets.entry(bkey).or_default().push((c.pos1, c.pos2));
        self.unique_contacts += 1;
        true
    }
}

/// 4 MiB batched parallel BGZF writer for 4DN `.pairs.gz` v1.0.0.
pub struct PairsGzWriter {
    bgzf: BgzfWriter<File>,
    buf: Vec<u8>,
    chrom_names: Vec<String>,
    emit_alleles: bool,
    pub written_contacts: u64,
}

impl PairsGzWriter {
    pub fn create(path: &Path, didx: &MmapDidx, emit_alleles: bool, keep_chrm: bool) -> Result<Self> {
        let f = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
        let mut bgzf = BgzfWriter::new(f, Compression::fast());
        let mut header = String::with_capacity(4096);
        header.push_str("## pairs format v1.0.0\n");
        header.push_str("#sorted: chr1-chr2-pos1-pos2\n");
        header.push_str("#shape: upper triangle\n");
        let mut chrom_names = Vec::with_capacity(didx.chroms().len());
        for c in didx.chroms() {
            let name = didx.get_str(c.name).to_owned();
            if !c.is_spikein() && (keep_chrm || !c.is_chrm()) {
                header.push_str(&format!("#chromsize: {name} {}\n", c.length));
            }
            chrom_names.push(name);
        }
        if emit_alleles {
            header.push_str(
                "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 pair_type mapq1 mapq2 allele1 allele2\n",
            );
        } else {
            header.push_str(
                "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 pair_type mapq1 mapq2\n",
            );
        }
        bgzf.write_all(header.as_bytes())?;

        Ok(Self {
            bgzf,
            buf: Vec::with_capacity(PAIRS_BGZF_BATCH_BYTES + 256),
            chrom_names,
            emit_alleles,
            written_contacts: 0,
        })
    }

    #[inline]
    fn push_u32_ascii(dst: &mut Vec<u8>, mut n: u32) {
        let mut tmp = [0u8; 10];
        let mut i = 10usize;
        loop {
            i -= 1;
            tmp[i] = b'0' + (n % 10) as u8;
            n /= 10;
            if n == 0 {
                break;
            }
        }
        dst.extend_from_slice(&tmp[i..]);
    }

    #[inline]
    pub fn format_contact_into(
        chrom_names: &[String],
        emit_alleles: bool,
        c: &HicContact,
        dst: &mut Vec<u8>,
    ) {
        let c1 = chrom_names[c.chrom1 as usize].as_bytes();
        let c2 = chrom_names[c.chrom2 as usize].as_bytes();
        let p1 = c.pos1.saturating_add(1); // 1-based 4DN `.pairs` coordinate!
        let p2 = c.pos2.saturating_add(1);
        let s1 = if c.strand1_rc() { b'-' } else { b'+' };
        let s2 = if c.strand2_rc() { b'-' } else { b'+' };
        let pt = c.pair_type_enum().as_str().as_bytes();

        dst.reserve(c1.len() + c2.len() + 48);
        dst.extend_from_slice(b".\t");
        dst.extend_from_slice(c1);
        dst.push(b'\t');
        Self::push_u32_ascii(dst, p1);
        dst.push(b'\t');
        dst.extend_from_slice(c2);
        dst.push(b'\t');
        Self::push_u32_ascii(dst, p2);
        dst.push(b'\t');
        dst.push(s1);
        dst.push(b'\t');
        dst.push(s2);
        dst.push(b'\t');
        dst.extend_from_slice(pt);
        dst.push(b'\t');
        Self::push_u32_ascii(dst, c.mapq1 as u32);
        dst.push(b'\t');
        Self::push_u32_ascii(dst, c.mapq2 as u32);
        if emit_alleles {
            dst.push(b'\t');
            dst.push(allele_char(c.allele1()) as u8);
            dst.push(b'\t');
            dst.push(allele_char(c.allele2()) as u8);
        }
        dst.push(b'\n');
    }

    pub fn write_contact(&mut self, c: &HicContact) -> Result<()> {
        Self::format_contact_into(&self.chrom_names, self.emit_alleles, c, &mut self.buf);
        self.written_contacts += 1;

        if self.buf.len() >= PAIRS_BGZF_BATCH_BYTES {
            self.bgzf.write_all_parallel(&self.buf)?;
            self.buf.clear();
        }
        Ok(())
    }

    pub fn finish(mut self) -> Result<u64> {
        if !self.buf.is_empty() {
            self.bgzf.write_all_parallel(&self.buf)?;
            self.buf.clear();
        }
        self.bgzf.finish()?;
        Ok(self.written_contacts)
    }

    /// Assemble a standard SAMv1 BGZF 4DN `.pairs.gz` from pre-compressed shard BGZF files
    /// (zero recompression; strictly concatenates header BGZF block + ordered shard blocks + EOF).
    pub fn assemble_from_bgzf_shards(
        out_path: &Path,
        didx: &MmapDidx,
        emit_alleles: bool,
        keep_chrm: bool,
        shard_paths: &[PathBuf],
    ) -> Result<()> {
        let mut header = String::with_capacity(4096);
        header.push_str("## pairs format v1.0.0\n");
        header.push_str("#sorted: chr1-chr2-pos1-pos2\n");
        header.push_str("#shape: upper triangle\n");
        for c in didx.chroms() {
            let name = didx.get_str(c.name);
            if !c.is_spikein() && (keep_chrm || !c.is_chrm()) {
                header.push_str(&format!("#chromsize: {name} {}\n", c.length));
            }
        }
        if emit_alleles {
            header.push_str(
                "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 pair_type mapq1 mapq2 allele1 allele2\n",
            );
        } else {
            header.push_str(
                "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 pair_type mapq1 mapq2\n",
            );
        }

        let f = File::create(out_path).map_err(|e| DrongoError::io_path(out_path, e))?;
        let mut out = BufWriter::with_capacity(1024 * 1024, f);
        for chunk in header.as_bytes().chunks(BGZF_MAX_BLOCK_SIZE) {
            let blk = compress_bgzf_block(chunk, Compression::fast())?;
            out.write_all(&blk)?;
        }
        for sp in shard_paths {
            let mut sf = File::open(sp).map_err(|e| DrongoError::io_path(sp, e))?;
            std::io::copy(&mut sf, &mut out)?;
        }
        out.write_all(&BGZF_EOF_BLOCK)?;
        out.flush()?;
        Ok(())
    }
}

/// Per-shard BGZF writer for parallel Phase 2: formats contacts zero-allocation and writes
/// raw SAMv1 BGZF blocks (without trailing EOF) directly to a temp file for zero-recompression concat.
pub struct PairsShardWriter<'a> {
    out: BufWriter<File>,
    buf: Vec<u8>,
    chrom_names: &'a [String],
    emit_alleles: bool,
    pub written_contacts: u64,
}

impl<'a> PairsShardWriter<'a> {
    pub fn create(path: &Path, chrom_names: &'a [String], emit_alleles: bool) -> Result<Self> {
        let f = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
        Ok(Self {
            out: BufWriter::with_capacity(256 * 1024, f),
            buf: Vec::with_capacity(BGZF_MAX_BLOCK_SIZE + 512),
            chrom_names,
            emit_alleles,
            written_contacts: 0,
        })
    }

    #[inline]
    pub fn write_contact(&mut self, c: &HicContact) -> Result<()> {
        PairsGzWriter::format_contact_into(self.chrom_names, self.emit_alleles, c, &mut self.buf);
        self.written_contacts += 1;
        if self.buf.len() >= BGZF_MAX_BLOCK_SIZE {
            let blk = compress_bgzf_block(&self.buf[..BGZF_MAX_BLOCK_SIZE], Compression::fast())?;
            self.out.write_all(&blk)?;
            let rem = self.buf.len() - BGZF_MAX_BLOCK_SIZE;
            if rem > 0 {
                self.buf.copy_within(BGZF_MAX_BLOCK_SIZE.., 0);
            }
            self.buf.truncate(rem);
        }
        Ok(())
    }

    pub fn finish(mut self) -> Result<u64> {
        if !self.buf.is_empty() {
            for chunk in self.buf.chunks(BGZF_MAX_BLOCK_SIZE) {
                let blk = compress_bgzf_block(chunk, Compression::fast())?;
                self.out.write_all(&blk)?;
            }
            self.buf.clear();
        }
        self.out.flush()?;
        Ok(self.written_contacts)
    }
}

/// Bounded-RAM Pass-1 exact-5' duplicate filter for gating Pass-1 `site_events`, `var_events`,
/// and `str_acc` before EOF wobble dedup runs.
/// Uses an exact 256-way sharded `FxHashSet<u64>` up to 16M unique pairs, seamlessly transitioning
/// to a fixed 64 MiB blocked Bloom filter on ultra-deep 500M–1B Micro-C libraries!
pub struct Pass1ExactPairGate {
    shards: Vec<FxHashSet<u64>>,
    bloom: Option<Vec<u64>>,
    exact_count: u64,
    max_exact: u64,
}

impl Pass1ExactPairGate {
    pub fn new() -> Self {
        Self::with_max_exact(16_000_000)
    }

    /// Create a gate with a custom exact-set spill threshold before transitioning to a
    /// fixed 64 MiB blocked Bloom filter.
    pub fn with_max_exact(max_exact: u64) -> Self {
        Self {
            shards: (0..256).map(|_| FxHashSet::default()).collect(),
            bloom: None,
            exact_count: 0,
            max_exact: max_exact.max(1),
        }
    }

    /// Returns `true` if `key` has NOT been seen yet, inserting it into the 256-way sharded
    /// exact set or fixed 64 MiB blocked Bloom filter after `max_exact` unique entries.
    pub fn check_and_insert_key(&mut self, key: u64) -> bool {
        let key = drongo_index::seq::mix64(key);
        if let Some(ref mut bl) = self.bloom {
            let mask_w = (bl.len() as u64) - 1;
            let idx = (key & mask_w) as usize;
            let probe = (1u64 << ((key >> 24) & 63))
                | (1u64 << ((key >> 30) & 63))
                | (1u64 << ((key >> 36) & 63))
                | (1u64 << ((key >> 42) & 63));
            if (bl[idx] & probe) == probe {
                return false;
            }
            bl[idx] |= probe;
            return true;
        }
        let sh = (key as usize) & 255;
        let is_new = self.shards[sh].insert(key);
        if is_new {
            self.exact_count += 1;
            if self.exact_count >= self.max_exact {
                // Transition smoothly to fixed 64 MiB blocked Bloom filter (`8M * u64`)
                let words = 8 * 1024 * 1024;
                let mask_w = (words as u64) - 1;
                let mut bl = vec![0u64; words];
                for shard in self.shards.drain(..) {
                    for k in shard {
                        let idx = (k & mask_w) as usize;
                        let probe = (1u64 << ((k >> 24) & 63))
                            | (1u64 << ((k >> 30) & 63))
                            | (1u64 << ((k >> 36) & 63))
                            | (1u64 << ((k >> 42) & 63));
                        bl[idx] |= probe;
                    }
                }
                self.bloom = Some(bl);
            }
        }
        is_new
    }

    /// Returns `true` if this exact 5' contact key has NOT been seen yet (keep Pass-1 base obs).
    pub fn check_and_insert(&mut self, c: &HicContact) -> bool {
        let raw_key = ((c.chrom1 as u64) << 48)
            ^ ((c.chrom2 as u64) << 32)
            ^ ((c.pos1 as u64) << 16)
            ^ (c.pos2 as u64)
            ^ ((c.strands_2b() as u64) << 62)
            ^ (c.umi_hash32 as u64);
        self.check_and_insert_key(raw_key)
    }
}

impl Default for Pass1ExactPairGate {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use drongo_index::seq::mix64;
    use drongo_index::{build_didx_from_files, IndexBuildConfig, MmapDidx};
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    #[test]
    fn test_external_spill_merge_identical_to_inmem_and_wobble_dedup() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("sort.fa");
        let didx_path = dir.path().join("sort.didx");
        {
            let mut f = File::create(&fa_path).unwrap();
            for cname in ["chr1", "chr2", "chr10"] {
                writeln!(f, ">{cname}").unwrap();
                writeln!(f, "{}", "ACGT".repeat(500)).unwrap();
            }
        }
        let icfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        // Generate 400 pseudo-random contacts including ±2 bp wobble duplicates and flipped RU/UR
        let mut raw = Vec::new();
        let mut st = 0xCAFE_1234_5678_9ABCu64;
        for i in 0..350u32 {
            st = mix64(st);
            let c1 = (st % 3) as u16;
            st = mix64(st);
            let c2 = (st % 3) as u16;
            let p1 = ((st >> 8) % 1500) as u32;
            let p2 = ((st >> 24) % 1500) as u32;
            let rc1 = (st & 1) != 0;
            let rc2 = (st & 2) != 0;
            let pt = if i % 5 == 0 { PairType::RU } else { PairType::UU };
            raw.push(HicContact::new_canonical(
                c1, p1, rc1, 60, ALLELE_REF, c2, p2, rc2, 55, ALLELE_ALT, pt, false, 0, i * 4,
            ));
        }
        // Add 50 wobble duplicates (±2 bp around first 50 contacts) with lower MAPQ -> must be dropped!
        for i in 0..50usize {
            let base = raw[i];
            raw.push(HicContact {
                pos1: base.pos1.saturating_add(2),
                pos2: base.pos2.saturating_sub(1),
                mapq1: 20,
                mapq2: 20,
                sort_tie: 10_000 + i as u32,
                ..base
            });
        }

        // 1. Pure in-memory sort + wobble dedup
        let out_inmem = dir.path().join("inmem");
        let mut s_mem = HicContactSorter::with_max_records(&didx, &out_inmem, 100_000);
        for &c in &raw {
            s_mem.push(c).unwrap();
        }
        assert_eq!(s_mem.num_spill_runs(), 0);
        let mut dedup_mem = HicWobbleDeduper::new(3);
        let mut kept_mem = Vec::new();
        s_mem
            .finish_sorted_stream(|c| {
                if dedup_mem.observe_sorted(&c) {
                    kept_mem.push(c);
                }
                Ok(())
            })
            .unwrap();

        // 2. Forced multi-pass disk-spilled external merge sort (`max_in_mem = 20` -> 20 runs!)
        let out_spill = dir.path().join("spill");
        let mut s_spill = HicContactSorter::with_max_records(&didx, &out_spill, 20);
        for &c in &raw {
            s_spill.push(c).unwrap();
        }
        assert!(s_spill.num_spill_runs() >= 15);
        let mut dedup_spill = HicWobbleDeduper::new(3);
        let mut kept_spill = Vec::new();
        s_spill
            .finish_sorted_stream(|c| {
                if dedup_spill.observe_sorted(&c) {
                    kept_spill.push(c);
                }
                Ok(())
            })
            .unwrap();

        // Bit-for-bit identical between in-memory and disk-spilled external merge sort!
        assert_eq!(kept_mem, kept_spill);
        assert_eq!(dedup_mem.duplicate_contacts, dedup_spill.duplicate_contacts);
        assert!(dedup_mem.duplicate_contacts >= 50, "expected >= 50 wobble dups dropped");

        // 3. Emit BGZF 4DN `.pairs.gz` with allele tags and verify header + ASCII-lex order
        let pairs_path = dir.path().join("test.pairs.gz");
        let mut pw = PairsGzWriter::create(&pairs_path, &didx, true, false).unwrap();
        for c in &kept_spill {
            pw.write_contact(c).unwrap();
        }
        let n_w = pw.finish().unwrap();
        assert_eq!(n_w as usize, kept_spill.len());

        let mut txt = String::new();
        MultiGzDecoder::new(File::open(&pairs_path).unwrap())
            .read_to_string(&mut txt)
            .unwrap();
        assert!(txt.contains("## pairs format v1.0.0"));
        assert!(txt.contains("#sorted: chr1-chr2-pos1-pos2"));
        assert!(txt.contains("#shape: upper triangle"));
        assert!(txt.contains("allele1 allele2"));
        // Verify strict ASCII-lex ordering of (chr1, chr2, pos1, pos2) across emitted lines
        let mut prev_key: Option<(String, String, u32, u32)> = None;
        for line in txt.lines() {
            if line.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 12);
            let k = (
                cols[1].to_owned(),
                cols[3].to_owned(),
                cols[2].parse::<u32>().unwrap(),
                cols[4].parse::<u32>().unwrap(),
            );
            if let Some(ref pk) = prev_key {
                assert!(k >= *pk, "out-of-order .pairs line: {k:?} < {pk:?}");
            }
            prev_key = Some(k);
        }

        // 4. Verify parallel `3 * lex_rank[chrom1] + {0, 1, 2}`-sharded Phase 2 (both in-memory and forced 20+ spill runs)
        //    produces 100% identical decompressed `.pairs` AND identical raw BGZF bytes across `-t 1` vs `-t 4`!
        let run_sharded = |name: &str, max_recs: usize, threads: usize| -> (Vec<u8>, String) {
            let mut s = HicContactSorter::with_max_records(&didx, &dir.path().join(name), max_recs);
            for &c in &raw {
                s.push(c).unwrap();
            }
            let sdir = s.ensure_temp_dir().unwrap();
            let cnames: Vec<String> = didx.chroms().iter().map(|c| didx.get_str(c.name).to_owned()).collect();
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            let res = pool
                .install(|| {
                    s.finish_sharded_parallel(|sid, stream| {
                        let mut d = HicWobbleDeduper::new(3);
                        let sp = sdir.join(format!("sh_{sid:05}.bgzf"));
                        let mut pw = PairsShardWriter::create(&sp, &cnames, true)?;
                        stream.for_each_contact(|c| {
                            if d.observe_sorted(&c) {
                                pw.write_contact(&c)?;
                            }
                            Ok(())
                        })?;
                        let w = pw.finish()?;
                        Ok(if w > 0 { Some(sp) } else { None })
                    })
                })
                .unwrap();
            let shard_paths: Vec<PathBuf> = res.into_iter().filter_map(|(_, p)| p).collect();
            let out_p = dir.path().join(format!("{name}.pairs.gz"));
            PairsGzWriter::assemble_from_bgzf_shards(&out_p, &didx, true, false, &shard_paths).unwrap();
            let raw_gz = std::fs::read(&out_p).unwrap();
            let mut dec = String::new();
            MultiGzDecoder::new(File::open(&out_p).unwrap())
                .read_to_string(&mut dec)
                .unwrap();
            (raw_gz, dec)
        };
        let (gz_mem1, dec_mem1) = run_sharded("sh_mem_t1", 100_000, 1);
        let (gz_mem4, dec_mem4) = run_sharded("sh_mem_t4", 100_000, 4);
        let (gz_sp1, dec_sp1) = run_sharded("sh_sp_t1", 60, 1);
        let (gz_sp4, dec_sp4) = run_sharded("sh_sp_t4", 60, 4);
        assert_eq!(dec_mem1, txt, "in-memory sharded Phase 2 must match serial .pairs byte-for-byte");
        assert_eq!(dec_sp1, txt, "forced-spill sharded Phase 2 must match serial .pairs byte-for-byte");
        assert_eq!(gz_mem1, gz_mem4, "in-memory sharded BGZF .pairs.gz must be bit-identical -t 1 vs -t 4");
        assert_eq!(gz_sp1, gz_sp4, "forced-spill sharded BGZF .pairs.gz must be bit-identical -t 1 vs -t 4");
        assert_eq!(gz_mem1, gz_sp1, "in-memory and forced-spill sharded BGZF .pairs.gz must be bit-identical");
        assert_eq!(dec_mem4, dec_sp4);
    }

    #[test]
    fn test_pass1_exact_pair_gate_check_and_insert_key_and_bloom_spill() {
        let mut gate = Pass1ExactPairGate::with_max_exact(64);
        assert!(gate.bloom.is_none());

        // Exact phase: first insertion succeeds, immediate duplicate rejected.
        for k in 0..63u64 {
            assert!(gate.check_and_insert_key(k), "key {k} should be new");
            assert!(!gate.check_and_insert_key(k), "key {k} should be deduped");
        }
        assert!(gate.bloom.is_none(), "should remain exact before threshold");

        // 64th distinct key triggers fixed-RAM Bloom spill and drains exact shards.
        assert!(gate.check_and_insert_key(63));
        assert!(gate.bloom.is_some(), "expected transition to Bloom filter");
        assert!(gate.shards.is_empty(), "exact shards should be drained on spill");

        // Zero false negatives for all pre-spill keys migrated into the Bloom filter.
        for k in 0..64u64 {
            assert!(
                !gate.check_and_insert_key(k),
                "migrated key {k} must still be detected as duplicate after spill"
            );
        }

        // Post-spill new keys are accepted once and rejected on repeat.
        for k in 1000..1128u64 {
            assert!(gate.check_and_insert_key(k), "post-spill key {k} should be new");
            assert!(
                !gate.check_and_insert_key(k),
                "post-spill key {k} should be deduped on repeat"
            );
        }
    }
}
