//! Whole-genome minimizer seeding, flat `global_pos` diagonal clustering (two-tier low-occ fast path),
//! paired-end concordant matching, local 11-mer mate rescue, outward-facing RF circularization
//! discordant detection, and calibrated MAPQ scoring on `.didx v1`.

use crate::gotoh::{
    compute_mapq, extend_banded_gotoh, extend_ungapped_ascii, min_valid_score, pack_query_2bit,
    try_tier1_ungapped_2bit, AlignConfig, CigarOp, GotohScratch, LinearHit,
};
use drongo_index::seq::{
    append_normalized, append_revcomp_normalized, base_to_2bit, for_each_minimizer, Minimizer,
};
use drongo_index::{DidxLookupView, MinimizerHits, MmapDidx};
use smallvec::SmallVec;

/// Diagonal bias for packing signed `gdiag` (`>= -4096`) into unsigned `u64` sort keys.
const RAW_HIT_DIAG_BIAS: i64 = 1i64 << 20;

#[inline(always)]
fn pack_raw_hit(is_rc: bool, gdiag: i64, weight: u32) -> u64 {
    let biased = (gdiag + RAW_HIT_DIAG_BIAS).max(0) as u64;
    ((is_rc as u64) << 63) | ((biased & 0x007F_FFFF_FFFF_FFFF) << 8) | (weight.min(255) as u64)
}

#[inline(always)]
fn unpack_raw_hit(packed: u64) -> (bool, i64, u32) {
    let is_rc = (packed >> 63) != 0;
    let biased = ((packed >> 8) & 0x007F_FFFF_FFFF_FFFF) as i64;
    let weight = (packed & 0xFF) as u32;
    (is_rc, biased - RAW_HIT_DIAG_BIAS, weight)
}

/// One clustered candidate genomic anchor for a read.
#[derive(Copy, Clone, Debug)]
struct SeedCluster {
    chrom_id: u32,
    /// Estimated 0-based chrom-local start (`local_pos - read_pos`, may be slightly negative if clipped).
    est_start: i64,
    is_rc: bool,
    hit_count: u16,
    /// Max minus min diagonal inside this cluster (detects `> 6 bp` indels before running Gotoh).
    diag_span: u16,
    weight: u32,
}

/// Summary of minimizer uniqueness / repeat truncation for MAPQ calibration.
#[derive(Copy, Clone, Debug)]
struct SeedSummary {
    total_mins: u16,
    truncated_mins: u16,
    /// Number of pairwise-disjoint (`pos >= last_end`) non-truncated minimizers.
    non_trunc_seeds: u16,
    /// Query 5' offset (`m.pos`) of the first non-truncated minimizer (`u16::MAX` if none).
    first_non_trunc_pos: u16,
    /// Query 5' offset (`m.pos`) of the first truncated minimizer (`u16::MAX` if none).
    first_trunc_pos: u16,
}

impl Default for SeedSummary {
    fn default() -> Self {
        Self {
            total_mins: 0,
            truncated_mins: 0,
            non_trunc_seeds: 0,
            first_non_trunc_pos: u16::MAX,
            first_trunc_pos: u16::MAX,
        }
    }
}

impl SeedSummary {
    #[inline]
    const fn is_trunc_dominated(self) -> bool {
        self.truncated_mins >= 3
            && (self.truncated_mins as u32) * 2 >= (self.total_mins as u32)
            && self.non_trunc_seeds <= 1
    }

    /// True when the mate's outer 5' flank carries a non-truncated unique seed strictly before
    /// any truncated repeat minimizer (e.g., paired mates flanking opposite sides of a CODIS STR).
    #[inline]
    const fn has_outer_unique_flank(self) -> bool {
        self.non_trunc_seeds >= 1 && self.first_non_trunc_pos < self.first_trunc_pos
    }
}

/// Reusable per-thread scratch space (zero per-read heap allocations).
pub struct AlignScratch {
    mins: Vec<Minimizer>,
    mins_r2: Vec<Minimizer>,
    /// 8-byte packed flat-coordinate seed hits: `(is_rc:1 | biased_gdiag:55 | weight:8)`.
    raw_hits_r1: Vec<u64>,
    raw_hits_r2: Vec<u64>,
    cands_r1: Vec<SeedCluster>,
    cands_r2: Vec<SeedCluster>,
    cands_merge_tmp: Vec<SeedCluster>,
    r1_fwd: Vec<u8>,
    r1_rc: Vec<u8>,
    r2_fwd: Vec<u8>,
    r2_rc: Vec<u8>,
    r1_fwd_2b: Vec<u64>,
    r1_rc_2b: Vec<u64>,
    r2_fwd_2b: Vec<u64>,
    r2_rc_2b: Vec<u64>,
    ref_buf: Vec<u8>,
    gotoh: GotohScratch,
}

impl AlignScratch {
    pub fn new() -> Self {
        Self {
            mins: Vec::with_capacity(64),
            mins_r2: Vec::with_capacity(64),
            raw_hits_r1: Vec::with_capacity(256),
            raw_hits_r2: Vec::with_capacity(256),
            cands_r1: Vec::with_capacity(32),
            cands_r2: Vec::with_capacity(32),
            cands_merge_tmp: Vec::with_capacity(32),
            r1_fwd: Vec::with_capacity(256),
            r1_rc: Vec::with_capacity(256),
            r2_fwd: Vec::with_capacity(256),
            r2_rc: Vec::with_capacity(256),
            r1_fwd_2b: Vec::with_capacity(8),
            r1_rc_2b: Vec::with_capacity(8),
            r2_fwd_2b: Vec::with_capacity(8),
            r2_rc_2b: Vec::with_capacity(8),
            ref_buf: Vec::with_capacity(2500),
            gotoh: GotohScratch::new(),
        }
    }
}

impl Default for AlignScratch {
    fn default() -> Self {
        Self::new()
    }
}

/// One aligned read mate in 0-based genomic coordinates.
#[derive(Clone, Debug)]
pub struct ReadAlignment {
    pub chrom_id: u32,
    pub pos_0based: u32,
    pub ref_len: u32,
    pub is_rc: bool,
    pub score: i32,
    pub second_best_score: i32,
    pub mapq: u8,
    pub mismatches: u16,
    pub indels: u16,
    pub left_clip: u16,
    pub right_clip: u16,
    pub cigar: SmallVec<[CigarOp; 8]>,
}

impl ReadAlignment {
    #[inline]
    pub const fn unclipped_5p(&self) -> u32 {
        if !self.is_rc {
            self.pos_0based.saturating_sub(self.left_clip as u32)
        } else {
            self.pos_0based
                .saturating_add(self.ref_len.saturating_sub(1))
                .saturating_add(self.right_clip as u32)
        }
    }

    #[inline]
    pub const fn end_0based(&self) -> u32 {
        self.pos_0based.saturating_add(self.ref_len)
    }
}

/// Outward-facing (`RF`, `50 kb..5 Mb`) circularization discordant pair for ecDNA confirmation.
#[derive(Copy, Clone, Debug)]
pub struct CircularDiscordantPair {
    pub chrom_id: u16,
    pub mapq: u8,
    pub left_pos: u32,
    pub right_pos: u32,
}

#[derive(Clone, Debug)]
pub enum SingleAlignOutcome {
    Mapped(ReadAlignment),
    Unmapped,
}

#[derive(Clone, Debug)]
pub enum PairedAlignOutcome {
    Concordant {
        r1: ReadAlignment,
        r2: ReadAlignment,
        pair_score: i32,
        pair_second_best: i32,
        pair_mapq: u8,
        frag_start: u32,
        frag_end: u32,
        is_f1r2: bool,
    },
    Discordant {
        r1: ReadAlignment,
        r2: ReadAlignment,
        circular_rf: Option<CircularDiscordantPair>,
    },
    SingleMapped {
        r1: Option<ReadAlignment>,
        r2: Option<ReadAlignment>,
    },
    Unmapped,
}

/// Check exact FR concordant orientation within tight `±8 bp` dovetail tolerance
/// (rejecting short outward-facing RF overlaps misclassified as FR).
#[inline]
fn is_concordant_fr(a1: &ReadAlignment, a2: &ReadAlignment, max_insert: u32) -> bool {
    const DOVETAIL_TOL: u32 = 8;
    if a1.chrom_id != a2.chrom_id || a1.is_rc == a2.is_rc {
        return false;
    }
    let (fwd, rev) = if !a1.is_rc { (a1, a2) } else { (a2, a1) };
    if rev.pos_0based.saturating_add(DOVETAIL_TOL) < fwd.pos_0based
        || rev.end_0based().saturating_add(DOVETAIL_TOL) < fwd.end_0based()
    {
        return false;
    }
    let fs = fwd.pos_0based.min(rev.pos_0based);
    let fe = fwd.end_0based().max(rev.end_0based());
    fe > fs && fe - fs <= max_insert
}

/// Merge `cands` into ascending `(chrom_id, est_start, is_rc)` order in `O(C)` when the two
/// strand halves emitted by `collect_seed_clusters_from_mins` are already individually sorted
/// (common case), falling back to `sort_unstable_by_key` if a contig boundary inverted two starts.
fn sort_cands_by_coord(cands: &mut Vec<SeedCluster>, tmp: &mut Vec<SeedCluster>) {
    let n = cands.len();
    if n <= 1 {
        return;
    }
    let split = cands.iter().position(|c| c.is_rc).unwrap_or(n);
    let left_ok = cands[..split]
        .windows(2)
        .all(|w| (w[0].chrom_id, w[0].est_start) <= (w[1].chrom_id, w[1].est_start));
    let right_ok = cands[split..]
        .windows(2)
        .all(|w| (w[0].chrom_id, w[0].est_start) <= (w[1].chrom_id, w[1].est_start));
    if left_ok && right_ok {
        if split == 0 || split == n {
            return;
        }
        tmp.clear();
        tmp.reserve(n);
        let mut i = 0usize;
        let mut j = split;
        while i < split && j < n {
            let a = cands[i];
            let b = cands[j];
            if (a.chrom_id, a.est_start, a.is_rc) <= (b.chrom_id, b.est_start, b.is_rc) {
                tmp.push(a);
                i += 1;
            } else {
                tmp.push(b);
                j += 1;
            }
        }
        tmp.extend_from_slice(&cands[i..split]);
        tmp.extend_from_slice(&cands[j..n]);
        std::mem::swap(cands, tmp);
    } else {
        cands.sort_unstable_by_key(|c| (c.chrom_id, c.est_start, c.is_rc));
    }
}

/// Two-tier minimizer seeding + flat `global_pos` diagonal clustering from pre-extracted minimizers:
/// - Reuses `cached_hits` when available so Tier-1 misses never probe `.didx` a second time.
/// - Pass A collects only low-occ seeds (`occ <= 32`) — resolves >92% of reads with ~15 hits.
/// - Pass B falls back to `occ <= max_seed_occ` only when `< 2` low-occ seeds hit.
/// - Packs hits into 8-byte `u64` keys for 3× faster sorting and records per-cluster `diag_span`.
#[allow(clippy::too_many_arguments)]
fn collect_seed_clusters_from_mins(
    didx: &MmapDidx,
    view: DidxLookupView<'_>,
    read_len_usize: usize,
    cfg: &AlignConfig,
    mins: &[Minimizer],
    cached_hits: Option<&[Option<MinimizerHits<'_>>]>,
    raw_hits: &mut Vec<u64>,
    out_cands: &mut Vec<SeedCluster>,
) -> SeedSummary {
    raw_hits.clear();
    out_cands.clear();
    let k = didx.minimizer_k();
    let w = didx.minimizer_w();
    // A single 1-bp SNP can perturb minimizer selection across a `(k + w - 1)`-bp window;
    // requiring spacing `>= k + w - 1` guarantees a single SNP produces at most 1 non-truncated seed.
    let disjoint_step = k + w.saturating_sub(1);
    if mins.is_empty() || read_len_usize < k {
        return SeedSummary::default();
    }
    let read_len = read_len_usize as i64;

    const FAST_OCC_CAP: usize = 32;
    let mut low_occ_seeds = 0usize;
    let mut non_trunc_seeds = 0u16;
    let mut last_non_trunc_end = 0usize;
    let mut truncated_mins = 0u16;
    let mut first_non_trunc_pos = u16::MAX;
    let mut first_trunc_pos = u16::MAX;
    let mut has_higher_occ = false;

    let mut local_cache: SmallVec<[Option<MinimizerHits<'_>>; 64]> = SmallVec::new();
    let hits_slice: &[Option<MinimizerHits<'_>>] = match cached_hits {
        Some(ch) if ch.len() == mins.len() => ch,
        _ => {
            let mut hashes: SmallVec<[u64; 64]> = SmallVec::with_capacity(mins.len());
            for m in mins {
                hashes.push(m.hash);
            }
            local_cache.resize(mins.len(), None);
            view.lookup_batch(&hashes, &mut local_cache);
            &local_cache
        }
    };

    for (idx, &m) in mins.iter().enumerate() {
        let Some(hits) = hits_slice[idx] else {
            continue;
        };
        if hits.is_truncated() {
            truncated_mins = truncated_mins.saturating_add(1);
            if first_trunc_pos == u16::MAX {
                first_trunc_pos = m.pos.min(u16::MAX as u32) as u16;
            }
            continue;
        }
        let occ = hits.len();
        if occ == 0 || occ > cfg.max_seed_occ {
            truncated_mins = truncated_mins.saturating_add(1);
            if first_trunc_pos == u16::MAX {
                first_trunc_pos = m.pos.min(u16::MAX as u32) as u16;
            }
            continue;
        }
        let qpos = m.pos as usize;
        if first_non_trunc_pos == u16::MAX {
            first_non_trunc_pos = m.pos.min(u16::MAX as u32) as u16;
        }
        if qpos >= last_non_trunc_end {
            non_trunc_seeds = non_trunc_seeds.saturating_add(1);
            last_non_trunc_end = qpos.saturating_add(disjoint_step);
        }
        if occ > FAST_OCC_CAP {
            has_higher_occ = true;
            continue;
        }
        low_occ_seeds += 1;
        let weight = if occ == 1 {
            16u32
        } else if occ <= 4 {
            8
        } else {
            4
        };
        let fwd_off = m.pos as i64;
        let rc_off = read_len - fwd_off - (k as i64);
        hits.for_each(|gpos, ref_is_rc| {
            let read_is_rc = m.is_rc != ref_is_rc;
            let gdiag = (gpos as i64) - if !read_is_rc { fwd_off } else { rc_off };
            raw_hits.push(pack_raw_hit(read_is_rc, gdiag, weight));
        });
    }

    // Fallback for repetitive reads with < 2 low-occ seeds: expand medium-occ seeds up to max_seed_occ
    if low_occ_seeds < 2 && has_higher_occ {
        for (idx, &m) in mins.iter().enumerate() {
            let Some(hits) = hits_slice[idx] else {
                continue;
            };
            let occ = hits.len();
            if hits.is_truncated() || occ <= FAST_OCC_CAP || occ > cfg.max_seed_occ {
                continue;
            }
            let fwd_off = m.pos as i64;
            let rc_off = read_len - fwd_off - (k as i64);
            hits.for_each(|gpos, ref_is_rc| {
                let read_is_rc = m.is_rc != ref_is_rc;
                let gdiag = (gpos as i64) - if !read_is_rc { fwd_off } else { rc_off };
                raw_hits.push(pack_raw_hit(read_is_rc, gdiag, 1));
            });
        }
    }

    let summary = SeedSummary {
        total_mins: mins.len().min(u16::MAX as usize) as u16,
        truncated_mins,
        non_trunc_seeds,
        first_non_trunc_pos,
        first_trunc_pos,
    };
    if raw_hits.is_empty() {
        return summary;
    }
    raw_hits.sort_unstable();

    // Cluster hits within ±16 bp flat global diagonal tolerance; resolve chrom_id ONCE per cluster!
    const DIAG_TOL: i64 = 16;
    let chroms = didx.chroms();
    let mut i = 0usize;
    let n = raw_hits.len();
    while i < n {
        let (is_rc, d0, w0) = unpack_raw_hit(raw_hits[i]);
        let mut cnt = 1u16;
        let mut wsum = w0;
        let mut best_d = d0;
        let mut prev_d = d0;
        let min_d = d0;
        i += 1;
        while i < n {
            let (rc_i, d_i, w_i) = unpack_raw_hit(raw_hits[i]);
            if rc_i != is_rc || d_i - prev_d > DIAG_TOL {
                break;
            }
            prev_d = d_i;
            cnt = cnt.saturating_add(1);
            wsum = wsum.saturating_add(w_i);
            if cnt == 2 {
                best_d = prev_d;
            }
            i += 1;
        }
        let diag_span = (prev_d - min_d).clamp(0, u16::MAX as i64) as u16;
        // Probe midpoint of the read inside the cluster to resolve (chrom_id, local_est_start)
        let probe_i = best_d + read_len / 2;
        if probe_i < 0 || probe_i > (u32::MAX as i64) {
            continue;
        }
        if let Some((cid, _)) = didx.resolve_global_pos(probe_i as u32) {
            let coff = chroms[cid as usize].global_offset as i64;
            let est_start = best_d - coff;
            out_cands.push(SeedCluster {
                chrom_id: cid,
                est_start,
                is_rc,
                hit_count: cnt,
                diag_span,
                weight: wsum,
            });
        }
    }
    summary
}

fn collect_seed_clusters(
    didx: &MmapDidx,
    read_seq: &[u8],
    cfg: &AlignConfig,
    mins: &mut Vec<Minimizer>,
    raw_hits: &mut Vec<u64>,
    out_cands: &mut Vec<SeedCluster>,
) -> SeedSummary {
    mins.clear();
    let k = didx.minimizer_k();
    let w = didx.minimizer_w();
    if read_seq.len() < k {
        raw_hits.clear();
        out_cands.clear();
        return SeedSummary::default();
    }
    for_each_minimizer(read_seq, k, w, didx.hash_bits(), |m| mins.push(m));
    let view = didx.lookup_view();
    collect_seed_clusters_from_mins(didx, view, read_seq.len(), cfg, mins, None, raw_hits, out_cands)
}

/// Verify that mismatches inside an aligned ungapped slice are well-dispersed (outer 12-bp ends
/// have `<= 1` mismatch and no 12-bp sliding window has `>= 3` mismatches), proving neither
/// soft-clipping nor a local indel can outscore ungapped alignment.
#[inline]
fn ungapped_mm_window_safe(q_aln: &[u8], r_aln: &[u8]) -> bool {
    let n = q_aln.len().min(r_aln.len());
    if n < 24 {
        return false;
    }
    let mut left12 = 0u32;
    for i in 0..12 {
        let qb = q_aln[i];
        let rb = r_aln[i];
        if qb == b'N' || rb == b'N' || qb != rb {
            left12 += 1;
            if left12 > 1 {
                return false;
            }
        }
    }
    let mut right12 = 0u32;
    for i in (n - 12)..n {
        let qb = q_aln[i];
        let rb = r_aln[i];
        if qb == b'N' || rb == b'N' || qb != rb {
            right12 += 1;
            if right12 > 1 {
                return false;
            }
        }
    }
    let mut win_mm = left12;
    for i in 12..n {
        let qb_in = q_aln[i];
        let rb_in = r_aln[i];
        if qb_in == b'N' || rb_in == b'N' || qb_in != rb_in {
            win_mm += 1;
        }
        let qb_out = q_aln[i - 12];
        let rb_out = r_aln[i - 12];
        if qb_out == b'N' || rb_out == b'N' || qb_out != rb_out {
            win_mm -= 1;
        }
        if win_mm >= 3 {
            return false;
        }
    }
    true
}

#[allow(clippy::too_many_arguments)]
fn align_at_candidate(
    didx: &MmapDidx,
    chrom_id: u32,
    est_start: i64,
    is_rc: bool,
    diag_span: u16,
    q_ascii: &[u8],
    q_2b: &[u64],
    q_has_n: bool,
    min_sc: i32,
    score_only_hint: bool,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    gotoh: &mut GotohScratch,
) -> Option<ReadAlignment> {
    let clen = didx.chroms()[chrom_id as usize].length;
    if clen == 0 || q_ascii.is_empty() {
        return None;
    }

    // Tier 1: Ultra-fast 2-bit XOR ungapped check (~15 ns/read, zero ref unpack!)
    if diag_span == 0 && est_start >= 0 && (est_start as u32) < clen {
        if let Some(hit) = try_tier1_ungapped_2bit(
            didx,
            chrom_id,
            est_start as u32,
            q_2b,
            q_ascii.len(),
            q_has_n,
            cfg,
        ) {
            if hit.score < min_sc {
                return None;
            }
            return Some(ReadAlignment {
                chrom_id,
                pos_0based: hit.ref_start as u32,
                ref_len: hit.ref_len as u32,
                is_rc,
                score: hit.score,
                second_best_score: 0,
                mapq: 0,
                mismatches: hit.mismatches,
                indels: 0,
                left_clip: 0,
                right_clip: 0,
                cigar: hit.cigar,
            });
        }
    }

    // Tier 2: Unpack local reference window -> ungapped XOR/Kadane -> gated Kogge-Stone Gotoh
    let pad = (cfg.band_width as i64).max(32);
    let win_start = (est_start - pad).max(0) as u32;
    let win_end = ((est_start + (q_ascii.len() as i64) + pad).min(clen as i64)).max(0) as u32;
    if win_end <= win_start {
        return None;
    }
    didx.unpack_chrom_seq_into(chrom_id, win_start, (win_end - win_start) as usize, ref_buf);
    let diag_in_win = (est_start - (win_start as i64)) as i32;

    let ug_hit = extend_ungapped_ascii(q_ascii, ref_buf, diag_in_win, cfg);
    let max_possible = (q_ascii.len() as i32) * cfg.match_score;

    let needs_wide_retry = |h: &LinearHit| -> bool {
        let nb_left = if win_start + (h.ref_start as u32) == 0 {
            0
        } else {
            h.left_clip
        };
        let nb_right = if win_start + ((h.ref_start + h.ref_len) as u32) >= clen {
            0
        } else {
            h.right_clip
        };
        if h.indels >= 6 || (h.mismatches >= 4 && h.score < max_possible - 24) {
            return true;
        }
        if nb_left >= 6 || nb_right >= 6 {
            if diag_span > 0 || h.indels > 0 {
                return true;
            }
            return clip_tail_may_have_wide_indel(q_ascii, ref_buf, h, nb_left, nb_right, cfg);
        }
        false
    };

    let hit: LinearHit = if let Some(ref u) = ug_hit {
        let left_at_contig = win_start + (u.ref_start as u32) == 0;
        let right_at_contig = win_start + ((u.ref_start + u.ref_len) as u32) >= clen;
        let boundary_only_clip =
            (u.left_clip == 0 || left_at_contig) && (u.right_clip == 0 || right_at_contig);

        // Guardrailed ungapped acceptance: <= 2 mm unclipped, OR 3..=6 dispersed mm with clean ends!
        let accept_ungapped = u.score >= min_sc
            && boundary_only_clip
            && diag_span == 0
            && (u.mismatches <= 2
                || (u.ref_len >= 40
                    && (u.mismatches as usize) <= (u.ref_len / 12).min(6)
                    && ungapped_mm_window_safe(
                        &q_ascii[u.left_clip as usize..q_ascii.len() - u.right_clip as usize],
                        &ref_buf[u.ref_start..u.ref_start + u.ref_len],
                    )));

        if accept_ungapped {
            u.clone()
        } else {
            // CRITICAL: pass `min_sc.max(...)` (never `.min()`) so low-scoring junk seeds prune immediately!
            let fast_min = if u.left_clip > 0 || u.right_clip > 0 {
                min_sc.max(u.score)
            } else {
                min_sc.max(u.score + 1)
            };
            let direct_wide = diag_span > 6 && !score_only_hint;
            if direct_wide {
                let mut best = u.clone();
                if let Some(wide_sc) = extend_banded_gotoh(
                    q_ascii,
                    ref_buf,
                    diag_in_win,
                    true,
                    true,
                    fast_min,
                    cfg,
                    gotoh,
                ) {
                    if wide_sc.score >= best.score {
                        if !wide_sc.cigar.is_empty() {
                            best = wide_sc;
                        } else if let Some(wide) = extend_banded_gotoh(
                            q_ascii,
                            ref_buf,
                            diag_in_win,
                            true,
                            false,
                            fast_min,
                            cfg,
                            gotoh,
                        ) {
                            if wide.score >= best.score {
                                best = wide;
                            }
                        }
                    }
                }
                best
            } else {
                let fast = extend_banded_gotoh(
                    q_ascii,
                    ref_buf,
                    diag_in_win,
                    false,
                    score_only_hint,
                    fast_min,
                    cfg,
                    gotoh,
                );
                let mut best = match fast {
                    Some(g) if g.score >= u.score => g,
                    _ => u.clone(),
                };
                if !score_only_hint && needs_wide_retry(&best) {
                    let wide_min = min_sc.max(best.score + 1);
                    if let Some(wide_sc) = extend_banded_gotoh(
                        q_ascii,
                        ref_buf,
                        diag_in_win,
                        true,
                        true,
                        wide_min,
                        cfg,
                        gotoh,
                    ) {
                        if wide_sc.score > best.score {
                            if !wide_sc.cigar.is_empty() {
                                best = wide_sc;
                            } else if let Some(wide) = extend_banded_gotoh(
                                q_ascii,
                                ref_buf,
                                diag_in_win,
                                true,
                                false,
                                wide_min,
                                cfg,
                                gotoh,
                            ) {
                                if wide.score > best.score {
                                    best = wide;
                                }
                            }
                        }
                    }
                }
                best
            }
        }
    } else if diag_span > 6 {
        // Large diagonal shift with no ungapped anchor: SCORE_ONLY wide pre-screen then TB if passing
        if score_only_hint {
            extend_banded_gotoh(q_ascii, ref_buf, diag_in_win, true, true, min_sc, cfg, gotoh)?
        } else {
            let wide_sc =
                extend_banded_gotoh(q_ascii, ref_buf, diag_in_win, true, true, min_sc, cfg, gotoh)?;
            if !wide_sc.cigar.is_empty() {
                wide_sc
            } else {
                extend_banded_gotoh(
                    q_ascii,
                    ref_buf,
                    diag_in_win,
                    true,
                    false,
                    min_sc,
                    cfg,
                    gotoh,
                )?
            }
        }
    } else {
        // No ungapped hit and small/zero diag_span: run tight BAND=8 first (never jump straight to BAND=24 TB!)
        let mut best = extend_banded_gotoh(
            q_ascii,
            ref_buf,
            diag_in_win,
            false,
            score_only_hint,
            min_sc,
            cfg,
            gotoh,
        )?;
        if !score_only_hint && needs_wide_retry(&best) {
            let wide_min = min_sc.max(best.score + 1);
            if let Some(wide_sc) = extend_banded_gotoh(
                q_ascii,
                ref_buf,
                diag_in_win,
                true,
                true,
                wide_min,
                cfg,
                gotoh,
            ) {
                if wide_sc.score > best.score {
                    if !wide_sc.cigar.is_empty() {
                        best = wide_sc;
                    } else if let Some(wide) = extend_banded_gotoh(
                        q_ascii,
                        ref_buf,
                        diag_in_win,
                        true,
                        false,
                        wide_min,
                        cfg,
                        gotoh,
                    ) {
                        if wide.score > best.score {
                            best = wide;
                        }
                    }
                }
            }
        }
        best
    };

    if hit.score < min_sc {
        return None;
    }

    Some(ReadAlignment {
        chrom_id,
        pos_0based: win_start + (hit.ref_start as u32),
        ref_len: hit.ref_len as u32,
        is_rc,
        score: hit.score,
        second_best_score: 0,
        mapq: 0,
        mismatches: hit.mismatches,
        indels: hit.indels,
        left_clip: hit.left_clip,
        right_clip: hit.right_clip,
        cigar: hit.cigar,
    })
}

#[allow(clippy::too_many_arguments)]
fn rescue_mate_local(
    didx: &MmapDidx,
    chrom_id: u32,
    anchor: &ReadAlignment,
    mate_q: &[u8],
    mate_is_rc: bool,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    gotoh: &mut GotohScratch,
) -> Option<ReadAlignment> {
    const K_LOCAL: usize = 11;
    if mate_q.len() < K_LOCAL + 4 {
        return None;
    }
    let clen = didx.chroms()[chrom_id as usize].length;
    let (win_start, win_end) = if !anchor.is_rc {
        let ws = anchor.pos_0based.saturating_sub(32);
        let we = anchor
            .pos_0based
            .saturating_add(cfg.max_insert_size)
            .saturating_add(64)
            .min(clen);
        (ws, we)
    } else {
        let we = anchor.end_0based().saturating_add(32).min(clen);
        let ws = anchor
            .end_0based()
            .saturating_sub(cfg.max_insert_size)
            .saturating_sub(64);
        (ws, we)
    };
    if win_end <= win_start + (K_LOCAL as u32) {
        return None;
    }
    didx.unpack_chrom_seq_into(chrom_id, win_start, (win_end - win_start) as usize, ref_buf);

    let mut seeds: SmallVec<[(u32, usize); 6]> = SmallVec::new();
    let step = ((mate_q.len() - K_LOCAL) / 5).max(1);
    let mut p = 0usize;
    while p + K_LOCAL <= mate_q.len() && seeds.len() < 6 {
        let mut code = 0u32;
        let mut ok = true;
        for &b in &mate_q[p..p + K_LOCAL] {
            let v = base_to_2bit(b);
            if v >= 4 {
                ok = false;
                break;
            }
            code = (code << 2) | (v as u32);
        }
        if ok {
            seeds.push((code, p));
        }
        p += step;
    }
    if seeds.is_empty() {
        return None;
    }

    const MASK11: u32 = (1u32 << (2 * K_LOCAL)) - 1;
    // `(diag, has_shifted_seed)` so a 10–16 bp indel deduplicated into `±16` still triggers BAND=24!
    let mut diags: SmallVec<[(i32, bool); 8]> = SmallVec::new();
    let mut cur = 0u32;
    let mut valid = 0usize;
    for (ri, &rb) in ref_buf.iter().enumerate() {
        let v = base_to_2bit(rb);
        if v >= 4 {
            cur = 0;
            valid = 0;
            continue;
        }
        cur = ((cur << 2) | (v as u32)) & MASK11;
        valid += 1;
        if valid >= K_LOCAL {
            let rpos = (ri + 1 - K_LOCAL) as i32;
            for &(sc, qp) in &seeds {
                if cur == sc {
                    let d = rpos - (qp as i32);
                    if let Some(existing) = diags.iter_mut().find(|(od, _)| (*od - d).abs() <= 16) {
                        if (existing.0 - d).abs() > 6 {
                            existing.1 = true;
                        }
                    } else if diags.len() < 8 {
                        diags.push((d, false));
                    }
                }
            }
        }
    }
    if diags.is_empty() {
        return None;
    }

    let min_sc = min_valid_score(mate_q.len(), cfg);
    let max_possible = (mate_q.len() as i32) * cfg.match_score;
    let mut best: Option<LinearHit> = None;
    for (d, has_shift) in diags {
        let cur_min = best.as_ref().map_or(min_sc, |b| b.score + 1);
        let ug = extend_ungapped_ascii(mate_q, ref_buf, d, cfg);
        let mut cand: Option<LinearHit> = None;
        if let Some(ref u) = ug {
            if !has_shift
                && u.left_clip == 0
                && u.right_clip == 0
                && u.mismatches <= 2
                && u.score >= cur_min
            {
                cand = Some(u.clone());
            }
        }
        if cand.is_none() {
            let need_wide_first = has_shift;
            if !need_wide_first {
                let fast_min = ug.as_ref().map_or(cur_min, |u| cur_min.max(u.score));
                let fast = extend_banded_gotoh(
                    mate_q, ref_buf, d, false, false, fast_min, cfg, gotoh,
                );
                cand = match (fast, ug) {
                    (Some(g), Some(u)) => Some(if g.score >= u.score { g } else { u }),
                    (Some(g), None) => Some(g),
                    (None, Some(u)) if u.score >= cur_min => Some(u),
                    _ => None,
                };
            }
            let try_wide = need_wide_first
                || cand.as_ref().is_some_and(|h| {
                    if h.indels >= 6 || (h.mismatches >= 4 && h.score < max_possible - 24) {
                        true
                    } else if h.left_clip >= 6 || h.right_clip >= 6 {
                        h.indels > 0
                            || clip_tail_may_have_wide_indel(
                                mate_q,
                                ref_buf,
                                h,
                                h.left_clip,
                                h.right_clip,
                                cfg,
                            )
                    } else {
                        false
                    }
                });
            if try_wide {
                let wmin = cand.as_ref().map_or(cur_min, |h| cur_min.max(h.score + 1));
                if let Some(wsc) =
                    extend_banded_gotoh(mate_q, ref_buf, d, true, true, wmin, cfg, gotoh)
                {
                    if !wsc.cigar.is_empty() {
                        cand = Some(wsc);
                    } else if let Some(wfull) =
                        extend_banded_gotoh(mate_q, ref_buf, d, true, false, wmin, cfg, gotoh)
                    {
                        if cand.as_ref().is_none_or(|h| wfull.score > h.score) {
                            cand = Some(wfull);
                        }
                    }
                }
            }
        }
        if let Some(hit) = cand {
            if hit.score >= cur_min && best.as_ref().is_none_or(|b| hit.score > b.score) {
                best = Some(hit);
            }
        }
    }
    let h = best?;
    let pos_0based = win_start + (h.ref_start as u32);
    let rescued = ReadAlignment {
        chrom_id,
        pos_0based,
        ref_len: h.ref_len as u32,
        is_rc: mate_is_rc,
        score: h.score,
        second_best_score: 0,
        mapq: 0,
        mismatches: h.mismatches,
        indels: h.indels,
        left_clip: h.left_clip,
        right_clip: h.right_clip,
        cigar: h.cigar,
    };
    if !is_concordant_fr(anchor, &rescued, cfg.max_insert_size) {
        return None;
    }
    Some(rescued)
}

/// Align a single-end read against `.didx v1`.
pub fn align_single_read(
    didx: &MmapDidx,
    raw_seq: &[u8],
    cfg: &AlignConfig,
    sc: &mut AlignScratch,
) -> SingleAlignOutcome {
    if raw_seq.len() < didx.minimizer_k().max(cfg.min_read_len) {
        return SingleAlignOutcome::Unmapped;
    }
    let seed_summary = collect_seed_clusters(
        didx,
        raw_seq,
        cfg,
        &mut sc.mins,
        &mut sc.raw_hits_r1,
        &mut sc.cands_r1,
    );
    if sc.cands_r1.is_empty() {
        return SingleAlignOutcome::Unmapped;
    }
    sc.cands_r1.sort_unstable_by(|a, b| {
        b.weight
            .cmp(&a.weight)
            .then_with(|| b.hit_count.cmp(&a.hit_count))
            .then_with(|| a.chrom_id.cmp(&b.chrom_id))
            .then_with(|| a.est_start.cmp(&b.est_start))
    });

    let mut fwd_ready = false;
    let mut rc_ready = false;
    let mut has_n = false;

    let min_sc = min_valid_score(raw_seq.len(), cfg);
    let max_possible = (raw_seq.len() as i32) * cfg.match_score;
    let mut best: Option<ReadAlignment> = None;
    let mut second_best = 0i32;
    let mut near_ties = 0u32;

    let n_eval = sc.cands_r1.len().min(cfg.max_candidates_per_mate);
    let top_cand_weight = sc.cands_r1[0].weight;
    let has_unexamined_strong = sc
        .cands_r1
        .get(n_eval)
        .is_some_and(|c| c.weight * 4 >= top_cand_weight * 3);
    for ci in 0..n_eval {
        let c = sc.cands_r1[ci];
        if let Some(ref b) = best {
            if b.score >= max_possible - 6 && c.hit_count < 2 && ci >= 2 {
                break;
            }
        }
        if !c.is_rc && !fwd_ready {
            sc.r1_fwd.clear();
            has_n = append_normalized(raw_seq, &mut sc.r1_fwd);
            if !has_n {
                pack_query_2bit(&sc.r1_fwd, &mut sc.r1_fwd_2b);
            }
            fwd_ready = true;
        } else if c.is_rc && !rc_ready {
            sc.r1_rc.clear();
            has_n = append_revcomp_normalized(raw_seq, &mut sc.r1_rc);
            if !has_n {
                pack_query_2bit(&sc.r1_rc, &mut sc.r1_rc_2b);
            }
            rc_ready = true;
        }
        let (q_ascii, q_2b): (&[u8], &[u64]) = if !c.is_rc {
            (&sc.r1_fwd, &sc.r1_fwd_2b)
        } else {
            (&sc.r1_rc, &sc.r1_rc_2b)
        };
        let is_runner_up = ci >= 1 && best.is_some();
        let eff_min_sc = if let Some(ref b) = best {
            let need = if second_best > 0 {
                (second_best + 1).min(b.score - 4)
            } else {
                b.score - 48
            };
            min_sc.max(need)
        } else {
            min_sc
        };
        if let Some(mut aln) = align_at_candidate(
            didx,
            c.chrom_id,
            c.est_start,
            c.is_rc,
            c.diag_span,
            q_ascii,
            q_2b,
            has_n,
            eff_min_sc,
            is_runner_up,
            cfg,
            &mut sc.ref_buf,
            &mut sc.gotoh,
        ) {
            if is_runner_up && best.as_ref().is_some_and(|b| aln.score > b.score) {
                let Some(full) = align_at_candidate(
                    didx,
                    c.chrom_id,
                    c.est_start,
                    c.is_rc,
                    c.diag_span,
                    q_ascii,
                    q_2b,
                    has_n,
                    min_sc,
                    false,
                    cfg,
                    &mut sc.ref_buf,
                    &mut sc.gotoh,
                ) else {
                    continue;
                };
                aln = full;
            }
            if let Some(ref cur_best) = best {
                if cur_best.chrom_id == aln.chrom_id
                    && cur_best.is_rc == aln.is_rc
                    && cur_best.pos_0based.abs_diff(aln.pos_0based) <= 24
                {
                    if aln.score > cur_best.score {
                        best = Some(aln);
                    }
                    continue;
                }
                if aln.score > cur_best.score {
                    let old_sc = cur_best.score;
                    near_ties = if aln.score - old_sc <= 4 {
                        near_ties.saturating_add(1)
                    } else {
                        1
                    };
                    second_best = old_sc;
                    best = Some(aln);
                } else {
                    if aln.score > second_best {
                        second_best = aln.score;
                    }
                    if cur_best.score - aln.score <= 4 {
                        near_ties = near_ties.saturating_add(1);
                    }
                }
            } else {
                near_ties = 1;
                best = Some(aln);
            }
        }
    }

    match best {
        Some(mut b) => {
            b.second_best_score = second_best;
            let mut mq = compute_mapq(b.score, second_best, max_possible, near_ties);
            if has_unexamined_strong || seed_summary.is_trunc_dominated() {
                mq = mq.min(3);
            }
            b.mapq = mq;
            SingleAlignOutcome::Mapped(b)
        }
        None => SingleAlignOutcome::Unmapped,
    }
}

/// 8-byte word-at-a-time ungapped verification returning `(mm, first_mm_pos, last_mm_pos)`
/// with early exit when `mm > max_mm`. Assumes both slices are uppercase ASCII without `N`.
#[inline]
fn verify_ungapped_ascii_bounds(q: &[u8], r: &[u8], max_mm: u32) -> (u32, usize, usize) {
    let n = q.len();
    let mut mm = 0u32;
    let mut first_mm = usize::MAX;
    let mut last_mm = 0usize;
    let mut i = 0usize;
    while i + 8 <= n {
        let qw = u64::from_le_bytes(q[i..i + 8].try_into().expect("8 bytes"));
        let rw = u64::from_le_bytes(r[i..i + 8].try_into().expect("8 bytes"));
        let mut diff = qw ^ rw;
        while diff != 0 {
            let lane = (diff.trailing_zeros() as usize) >> 3;
            let pos = i + lane;
            if mm == 0 {
                first_mm = pos;
            }
            last_mm = pos;
            mm += 1;
            if mm > max_mm {
                return (mm, first_mm, last_mm);
            }
            diff &= !(0xFFu64 << (lane * 8));
        }
        i += 8;
    }
    while i < n {
        if q[i] != r[i] {
            if mm == 0 {
                first_mm = i;
            }
            last_mm = i;
            mm += 1;
            if mm > max_mm {
                return (mm, first_mm, last_mm);
            }
        }
        i += 1;
    }
    (mm, first_mm, last_mm)
}

/// Fast (~15 ns) exact pigeonhole pre-check before triggering `BAND=24` wide Gotoh on a
/// `diag_span == 0 && indels == 0` terminal soft-clip tail (`nb_clip >= 6`).
///
/// For `BAND=24` to strictly beat `BAND=8` across a `d >= 9` bp indel under standard affine
/// penalties (`+2/-4`, `-6/-1`, clip `-5`), rescuing `c` clipped bases with `m` mismatches
/// requires `2*c - 6*m - 10 >= 1` (`m <= (2*c - 11)/6`), so the aligned portion of the clipped
/// tail MUST share at least one exact 4–5 bp tag with the `±24` bp shifted reference slice.
/// Adapter / poly-G / low-BQ junk tails fail immediately and skip `BAND=24` with zero loss of
/// true `9..24` bp indel recall.
#[inline]
fn clip_tail_may_have_wide_indel(
    q_ascii: &[u8],
    ref_buf: &[u8],
    h: &LinearHit,
    nb_left: u16,
    nb_right: u16,
    cfg: &AlignConfig,
) -> bool {
    if cfg.match_score != 2
        || cfg.mismatch_penalty != -4
        || cfg.gap_open != -6
        || cfg.gap_extend != -1
        || cfg.clip_penalty != -5
    {
        return true;
    }
    #[inline]
    fn contains_exact(hay: &[u8], needle: &[u8]) -> bool {
        let nlen = needle.len();
        if hay.len() < nlen {
            return false;
        }
        let end = hay.len() - nlen;
        let t4 = u32::from_le_bytes(needle[0..4].try_into().expect("4 bytes"));
        if nlen == 4 {
            for i in 0..=end {
                if u32::from_le_bytes(hay[i..i + 4].try_into().expect("4 bytes")) == t4 {
                    return true;
                }
            }
        } else {
            let b4 = needle[4];
            for i in 0..=end {
                if hay[i + 4] == b4
                    && u32::from_le_bytes(hay[i..i + 4].try_into().expect("4 bytes")) == t4
                {
                    return true;
                }
            }
        }
        false
    }
    #[inline]
    fn tail_has_shifted_anchor(tail: &[u8], win: &[u8], is_right: bool) -> bool {
        let c = tail.len();
        if c >= 24 {
            return true;
        }
        if c <= 8 {
            // m == 0 required; allow 1 bp breakpoint jitter by checking outer 5 bp
            let probe = if is_right { &tail[c - 5..c] } else { &tail[0..5] };
            contains_exact(win, probe)
        } else if c == 9 {
            // m <= 1 -> 2 disjoint 4-bp probes
            contains_exact(win, &tail[0..4]) || contains_exact(win, &tail[5..9])
        } else if c <= 11 {
            // m <= 1 -> 2 disjoint 5-bp probes
            contains_exact(win, &tail[0..5]) || contains_exact(win, &tail[c - 5..c])
        } else if c <= 14 {
            // m <= 2 -> 3 disjoint 4-bp probes
            contains_exact(win, &tail[0..4])
                || contains_exact(win, &tail[4..8])
                || contains_exact(win, &tail[c - 4..c])
        } else {
            // 15..=23: m <= 2 -> 3 disjoint 5-bp probes
            let mid = (c / 2).saturating_sub(2);
            contains_exact(win, &tail[0..5])
                || contains_exact(win, &tail[mid..mid + 5])
                || contains_exact(win, &tail[c - 5..c])
        }
    }

    if nb_right >= 6 {
        let c = nb_right as usize;
        if c >= 24 {
            return true;
        }
        let qlen = q_ascii.len();
        let ref_end = h.ref_start + h.ref_len;
        let ws = ref_end.saturating_sub(24);
        let we = (ref_end + c + 24).min(ref_buf.len());
        if tail_has_shifted_anchor(&q_ascii[qlen - c..qlen], &ref_buf[ws..we], true) {
            return true;
        }
    }
    if nb_left >= 6 {
        let c = nb_left as usize;
        if c >= 24 {
            return true;
        }
        let ws = h.ref_start.saturating_sub(c + 24);
        let we = (h.ref_start + 24).min(ref_buf.len());
        if tail_has_shifted_anchor(&q_ascii[0..c], &ref_buf[ws..we], false) {
            return true;
        }
    }
    false
}

/// Const-generic single-pass 16-lane NEON 4-byte-tag scanner (zero `FinderBuilder`, `N = 1/2/3`
/// pigeonhole probes). Scans `ref_win` once and returns `None` if `> 1` distinct valid placement
/// exists so repeats fall back cleanly to full seeding.
#[inline]
fn scan_probes_16<const N: usize>(
    ref_win: &[u8],
    q2: &[u8],
    probe_offs: [usize; N],
    max_allowed_mm: u32,
    cfg: &AlignConfig,
) -> Option<(usize, u32)> {
    let qlen = q2.len();
    let max_r_off = ref_win.len() - qlen;
    let scan_end = ref_win.len() - 3;

    let mut tags = [0u32; N];
    let mut tb = [[0u8; 4]; N];
    for p in 0..N {
        let po = probe_offs[p];
        tags[p] = u32::from_le_bytes(q2[po..po + 4].try_into().expect("4 bytes"));
        tb[p] = [q2[po], q2[po + 1], q2[po + 2], q2[po + 3]];
    }

    let mut seen_cands: SmallVec<[usize; 8]> = SmallVec::new();
    let mut winner: Option<(usize, u32)> = None;

    let mut check_cand = |r_off: usize| -> bool {
        if r_off > max_r_off || seen_cands.contains(&r_off) {
            return true;
        }
        if seen_cands.len() < 8 {
            seen_cands.push(r_off);
        }
        let (mm, first_mm, last_mm) =
            verify_ungapped_ascii_bounds(q2, &ref_win[r_off..r_off + qlen], max_allowed_mm);
        if mm > max_allowed_mm {
            return true;
        }
        if mm == 1 {
            if cfg.mismatch_penalty < cfg.clip_penalty && (first_mm == 0 || last_mm + 1 == qlen) {
                return false;
            }
        } else if mm == 2
            && (qlen < 40
                || first_mm < 5
                || last_mm + 5 >= qlen
                || 5 * cfg.match_score + 2 * cfg.mismatch_penalty <= cfg.clip_penalty)
        {
            return false;
        }
        if let Some((prev_off, _)) = winner {
            if prev_off != r_off {
                return false;
            }
        } else {
            winner = Some((r_off, mm));
        }
        true
    };

    let mut base = 0usize;
    while base + 16 <= scan_end {
        let s0 = &ref_win[base..base + 16];
        let s1 = &ref_win[base + 1..base + 17];
        let s2 = &ref_win[base + 2..base + 18];
        let s3 = &ref_win[base + 3..base + 19];
        let mut any = 0u8;
        for l in 0..16 {
            let mut m = false;
            for b in &tb {
                m |= (s0[l] == b[0]) & (s1[l] == b[1]) & (s2[l] == b[2]) & (s3[l] == b[3]);
            }
            any |= m as u8;
        }
        if any != 0 {
            for l in 0..16 {
                let pos = base + l;
                let w = u32::from_le_bytes(ref_win[pos..pos + 4].try_into().expect("4 bytes"));
                for p in 0..N {
                    let po = probe_offs[p];
                    if w == tags[p] && pos >= po && !check_cand(pos - po) {
                        return None;
                    }
                }
            }
        }
        base += 16;
    }
    while base < scan_end {
        let w = u32::from_le_bytes(ref_win[base..base + 4].try_into().expect("4 bytes"));
        for p in 0..N {
            let po = probe_offs[p];
            if w == tags[p] && base >= po && !check_cand(base - po) {
                return None;
            }
        }
        base += 1;
    }
    winner
}

/// Pigeonhole-tight anchored mate probe across the FULL `cfg.max_insert_size` window:
/// 1 probe (`max_allowed_mm == 0`), 2 probes (`== 1`), or 3 probes (`>= 2`) in a single NEON pass.
fn probe_anchored_mate_in_window(
    ref_win: &[u8],
    q2: &[u8],
    max_allowed_mm: u32,
    cfg: &AlignConfig,
) -> Option<(usize, u32)> {
    let qlen = q2.len();
    if qlen < 16 || ref_win.len() < qlen {
        return None;
    }
    match max_allowed_mm {
        0 => scan_probes_16::<1>(ref_win, q2, [0], 0, cfg),
        1 => scan_probes_16::<2>(ref_win, q2, [0, qlen - 4], 1, cfg),
        _ => scan_probes_16::<3>(
            ref_win,
            q2,
            [0, (qlen / 2).saturating_sub(2), qlen - 4],
            max_allowed_mm,
            cfg,
        ),
    }
}

/// Align a paired-end read pair `(r1, r2)` against `.didx v1` with provably paralog-safe
/// anchored mate fast-path, concordant FR pairing, local mate rescue, and RF circular detection.
pub fn align_paired_reads(
    didx: &MmapDidx,
    r1_raw: &[u8],
    r2_raw: &[u8],
    cfg: &AlignConfig,
    sc: &mut AlignScratch,
) -> PairedAlignOutcome {
    let min_len = didx.minimizer_k().max(cfg.min_read_len);
    if r1_raw.len() < min_len || r2_raw.len() < min_len {
        return PairedAlignOutcome::Unmapped;
    }

    let k = didx.minimizer_k();
    let w = didx.minimizer_w();
    let hash_bits = didx.hash_bits();
    let view = didx.lookup_view();

    // Extract ONLY R1 minimizers first so clean short chromatin pairs skip R2 minimizers + DRAM probes!
    sc.mins.clear();
    for_each_minimizer(r1_raw, k, w, hash_bits, |m| sc.mins.push(m));

    let mut r1_fwd_ready = false;
    let mut r1_rc_ready = false;
    let mut r2_fwd_ready = false;
    let mut r2_rc_ready = false;
    let mut r1_has_n = false;
    let mut r2_has_n = false;

    let l1 = r1_raw.len() as i64;
    let l2 = r2_raw.len() as i64;
    let k_i64 = k as i64;
    let k_u32 = k as u32;
    let max_pair_possible = ((r1_raw.len() + r2_raw.len()) as i32) * cfg.match_score;

    // Stage 0a: 2-Batch Strided MLP R1 `.didx` lookup (3-phase batched probing for DRAM parallelism!)
    // - Batch 1: probe 8 evenly strided R1 minimizers in ONE parallel `lookup_batch` wave.
    //   If `disjoint_r1 >= 5` (`3 + m1 + m2` for `m1 == 0, m2 <= 2`), skip Batch 2 completely!
    // - Batch 2 (fallback only): batch-probe all remaining unprobed R1 minimizers in parallel
    //   (zero duplicate probes, lossless exact tally over `0..n_mins` for downstream seeding).
    let n_r1_mins = sc.mins.len();
    let mut cached_r1: SmallVec<[Option<MinimizerHits<'_>>; 64]> = SmallVec::new();
    cached_r1.resize(n_r1_mins, None);
    let mut r1_probed_mask: u64 = 0;
    let mut r1_all_probed = false;

    let tally_r1_all = |mins: &[Minimizer],
                        hits: &[Option<MinimizerHits<'_>>]|
     -> Option<(bool, i64, u16)> {
        let mut slots: [(bool, i64, u32, u16); 4] = [(false, 0, 0, 0); 4];
        let mut used = 0usize;
        for (m, h_opt) in mins.iter().zip(hits.iter()) {
            if let Some(MinimizerHits::Inline { global_pos, is_rc }) = *h_opt {
                let read_is_rc = m.is_rc != is_rc;
                let fwd_off = m.pos as i64;
                let rc_off = l1 - fwd_off - k_i64;
                let d = (global_pos as i64) - if !read_is_rc { fwd_off } else { rc_off };
                let mut matched = false;
                for slot in slots.iter_mut().take(used) {
                    if slot.0 == read_is_rc && slot.1 == d {
                        if m.pos >= slot.2 {
                            slot.3 += 1;
                            slot.2 = m.pos.saturating_add(k_u32);
                        }
                        matched = true;
                        break;
                    }
                }
                if !matched && used < 4 {
                    slots[used] = (read_is_rc, d, m.pos.saturating_add(k_u32), 1);
                    used += 1;
                }
            }
        }
        let mut best: Option<(bool, i64, u16)> = None;
        for &(rc, d, _, dcnt) in slots.iter().take(used) {
            if dcnt >= 2 && best.is_none_or(|b| dcnt > b.2) {
                best = Some((rc, d, dcnt));
            }
        }
        best
    };

    #[inline]
    fn finish_r1_batch2<'a>(
        view: &DidxLookupView<'a>,
        mins: &[Minimizer],
        cached: &mut [Option<MinimizerHits<'a>>],
        probed_mask: u64,
    ) {
        let mut b2_idxs: [usize; 64] = [0; 64];
        let mut b2_hashes: [u64; 64] = [0; 64];
        let mut b2_len = 0usize;
        for (idx, m) in mins.iter().enumerate() {
            if (probed_mask & (1u64 << idx)) == 0 {
                b2_idxs[b2_len] = idx;
                b2_hashes[b2_len] = m.hash;
                b2_len += 1;
            }
        }
        if b2_len > 0 {
            let mut b2_hits: [Option<MinimizerHits<'a>>; 64] = [None; 64];
            view.lookup_batch(&b2_hashes[..b2_len], &mut b2_hits[..b2_len]);
            for j in 0..b2_len {
                cached[b2_idxs[j]] = b2_hits[j];
            }
        }
    }

    let mut best_r1_sing: Option<(bool, i64, u16)>;
    if n_r1_mins > 8 && n_r1_mins <= 64 {
        let mut b1_idxs = [0usize; 8];
        let mut b1_hashes = [0u64; 8];
        for j in 0..8 {
            let idx = (j * (n_r1_mins - 1)) / 7;
            b1_idxs[j] = idx;
            b1_hashes[j] = sc.mins[idx].hash;
            r1_probed_mask |= 1u64 << idx;
        }
        let mut b1_hits: [Option<MinimizerHits<'_>>; 8] = [None; 8];
        view.lookup_batch(&b1_hashes, &mut b1_hits);
        let mut r1_slots: [(bool, i64, u32, u16); 4] = [(false, 0, 0, 0); 4];
        let mut r1_used = 0usize;
        for j in 0..8 {
            let idx = b1_idxs[j];
            let h_opt = b1_hits[j];
            cached_r1[idx] = h_opt;
            if let Some(MinimizerHits::Inline { global_pos, is_rc }) = h_opt {
                let m = sc.mins[idx];
                let read_is_rc = m.is_rc != is_rc;
                let fwd_off = m.pos as i64;
                let rc_off = l1 - fwd_off - k_i64;
                let d = (global_pos as i64) - if !read_is_rc { fwd_off } else { rc_off };
                let mut matched = false;
                for slot in r1_slots.iter_mut().take(r1_used) {
                    if slot.0 == read_is_rc && slot.1 == d {
                        if m.pos >= slot.2 {
                            slot.3 += 1;
                            slot.2 = m.pos.saturating_add(k_u32);
                        }
                        matched = true;
                        break;
                    }
                }
                if !matched && r1_used < 4 {
                    r1_slots[r1_used] = (read_is_rc, d, m.pos.saturating_add(k_u32), 1);
                    r1_used += 1;
                }
            }
        }
        best_r1_sing = None;
        for &(rc, d, _, dcnt) in r1_slots.iter().take(r1_used) {
            if dcnt >= 2 && best_r1_sing.is_none_or(|b| dcnt > b.2) {
                best_r1_sing = Some((rc, d, dcnt));
            }
        }
        if best_r1_sing.is_none_or(|b| b.2 < 5) {
            finish_r1_batch2(&view, &sc.mins, &mut cached_r1, r1_probed_mask);
            r1_all_probed = true;
            best_r1_sing = tally_r1_all(&sc.mins, &cached_r1);
        }
    } else {
        if n_r1_mins > 0 {
            let mut hashes: SmallVec<[u64; 64]> = SmallVec::with_capacity(n_r1_mins);
            for m in &sc.mins {
                hashes.push(m.hash);
            }
            view.lookup_batch(&hashes, &mut cached_r1);
        }
        r1_all_probed = true;
        best_r1_sing = tally_r1_all(&sc.mins, &cached_r1);
    }

    // Stage 0b: Provably Paralog-Safe Anchored Mate Fast-Path (skips R2 minimizers & ALL R2 `.didx` probes!)
    // Exact pigeonhole bound: `disjoint_r1 >= 3 + m1 + m2` proves `margin >= 6 * 3 = 18` -> MAPQ 60
    // against ANY 2-copy segmental duplication (and preserves WASP paralog-flip detection on R2!).
    let mut r1_tier1_cache: Option<(u32, u32, bool, LinearHit)> = None;
    if let Some((rc1, d1, mut disjoint_r1)) = best_r1_sing {
        if d1 >= 0 && d1 <= (u32::MAX as i64) {
            if let Some((cid1, loc1)) = didx.resolve_global_pos(d1 as u32) {
                if !rc1 {
                    sc.r1_fwd.clear();
                    r1_has_n = append_normalized(r1_raw, &mut sc.r1_fwd);
                    if !r1_has_n {
                        pack_query_2bit(&sc.r1_fwd, &mut sc.r1_fwd_2b);
                    }
                    r1_fwd_ready = true;
                } else {
                    sc.r1_rc.clear();
                    r1_has_n = append_revcomp_normalized(r1_raw, &mut sc.r1_rc);
                    if !r1_has_n {
                        pack_query_2bit(&sc.r1_rc, &mut sc.r1_rc_2b);
                    }
                    r1_rc_ready = true;
                }
                let q1_2b: &[u64] = if !rc1 { &sc.r1_fwd_2b } else { &sc.r1_rc_2b };
                if let Some(h1) = try_tier1_ungapped_2bit(
                    didx,
                    cid1,
                    loc1,
                    q1_2b,
                    r1_raw.len(),
                    r1_has_n,
                    cfg,
                ) {
                    let m1 = h1.mismatches;
                    // If Batch-1 early-stopped at 5 and m1 > 0, run Batch 2 in parallel to get full disjoint count
                    let target_disjoint = 3 + m1 + if r2_raw.len() >= 40 { 2 } else { 1 };
                    if disjoint_r1 < target_disjoint && !r1_all_probed {
                        finish_r1_batch2(&view, &sc.mins, &mut cached_r1, r1_probed_mask);
                        r1_all_probed = true;
                        let mut full_disjoint = 0u16;
                        let mut last_end = 0u32;
                        for (m, h_opt) in sc.mins.iter().zip(cached_r1.iter()) {
                            if let Some(MinimizerHits::Inline { global_pos, is_rc }) = *h_opt {
                                let read_is_rc = m.is_rc != is_rc;
                                if read_is_rc == rc1 {
                                    let fwd_off = m.pos as i64;
                                    let rc_off = l1 - fwd_off - k_i64;
                                    let d = (global_pos as i64)
                                        - if !read_is_rc { fwd_off } else { rc_off };
                                    if d == d1 && m.pos >= last_end {
                                        full_disjoint += 1;
                                        last_end = m.pos.saturating_add(k_u32);
                                    }
                                }
                            }
                        }
                        disjoint_r1 = full_disjoint;
                        best_r1_sing = Some((rc1, d1, disjoint_r1));
                    }
                    if disjoint_r1 >= 3 + m1 {
                        let max_m2 = (disjoint_r1 - 3 - m1).min(if r2_raw.len() >= 40 { 2 } else { 1 }) as u32;
                        let want_rc2 = !rc1;
                        if !want_rc2 {
                            sc.r2_fwd.clear();
                            r2_has_n = append_normalized(r2_raw, &mut sc.r2_fwd);
                            r2_fwd_ready = true;
                        } else {
                            sc.r2_rc.clear();
                            r2_has_n = append_revcomp_normalized(r2_raw, &mut sc.r2_rc);
                            r2_rc_ready = true;
                        }
                        if !r2_has_n {
                            let c1 = &didx.chroms()[cid1 as usize];
                            let clen = c1.length;
                            let r1_end = loc1.saturating_add(r1_raw.len() as u32);
                            let (win_start, win_end) = if !rc1 {
                                (
                                    loc1.saturating_sub(8),
                                    loc1.saturating_add(cfg.max_insert_size)
                                        .saturating_add(8)
                                        .min(clen),
                                )
                            } else {
                                (
                                    r1_end
                                        .saturating_sub(cfg.max_insert_size)
                                        .saturating_sub(8),
                                    r1_end.saturating_add(8).min(clen),
                                )
                            };
                            if win_end > win_start
                                && (win_end - win_start) as usize >= r2_raw.len()
                                && !didx.range_may_have_n(
                                    c1.global_offset + win_start,
                                    c1.global_offset + win_end,
                                )
                            {
                                didx.unpack_chrom_seq_into(
                                    cid1,
                                    win_start,
                                    (win_end - win_start) as usize,
                                    &mut sc.ref_buf,
                                );
                                let q2_ascii: &[u8] = if !want_rc2 { &sc.r2_fwd } else { &sc.r2_rc };
                                if let Some((r_off, m2)) =
                                    probe_anchored_mate_in_window(&sc.ref_buf, q2_ascii, max_m2, cfg)
                                {
                                    let s2 = ((r2_raw.len() as i32) - (m2 as i32)) * cfg.match_score
                                        + (m2 as i32) * cfg.mismatch_penalty;
                                    if s2 >= min_valid_score(r2_raw.len(), cfg) {
                                        let psc = h1.score + s2;
                                        let mq = compute_mapq(psc, 0, max_pair_possible, 1);
                                        let mut c2_ops = SmallVec::new();
                                        c2_ops.push(CigarOp::Match(r2_raw.len() as u16));
                                        let a1 = ReadAlignment {
                                            chrom_id: cid1,
                                            pos_0based: h1.ref_start as u32,
                                            ref_len: h1.ref_len as u32,
                                            is_rc: rc1,
                                            score: h1.score,
                                            second_best_score: 0,
                                            mapq: mq,
                                            mismatches: h1.mismatches,
                                            indels: 0,
                                            left_clip: 0,
                                            right_clip: 0,
                                            cigar: h1.cigar.clone(),
                                        };
                                        let a2 = ReadAlignment {
                                            chrom_id: cid1,
                                            pos_0based: win_start + (r_off as u32),
                                            ref_len: r2_raw.len() as u32,
                                            is_rc: want_rc2,
                                            score: s2,
                                            second_best_score: 0,
                                            mapq: mq,
                                            mismatches: m2 as u16,
                                            indels: 0,
                                            left_clip: 0,
                                            right_clip: 0,
                                            cigar: c2_ops,
                                        };
                                        if is_concordant_fr(&a1, &a2, cfg.max_insert_size) {
                                            let frag_start = a1.pos_0based.min(a2.pos_0based);
                                            let frag_end = a1.end_0based().max(a2.end_0based());
                                            return PairedAlignOutcome::Concordant {
                                                r1: a1,
                                                r2: a2,
                                                pair_score: psc,
                                                pair_second_best: 0,
                                                pair_mapq: mq,
                                                frag_start,
                                                frag_end,
                                                is_f1r2: !rc1,
                                            };
                                        }
                                    }
                                }
                            }
                        }
                    }
                    r1_tier1_cache = Some((cid1, loc1, rc1, h1));
                }
            }
        }
    }

    // Stage 0c: Anchored fast-path did not resolve -> complete R1 Batch 2 if needed, then batch-probe R2!
    if !r1_all_probed {
        finish_r1_batch2(&view, &sc.mins, &mut cached_r1, r1_probed_mask);
        best_r1_sing = tally_r1_all(&sc.mins, &cached_r1);
    }

    sc.mins_r2.clear();
    for_each_minimizer(r2_raw, k, w, hash_bits, |m| sc.mins_r2.push(m));
    if sc.mins.is_empty() && sc.mins_r2.is_empty() {
        return PairedAlignOutcome::Unmapped;
    }

    let n_r2_mins = sc.mins_r2.len();
    let mut cached_r2: SmallVec<[Option<MinimizerHits<'_>>; 64]> = SmallVec::new();
    cached_r2.resize(n_r2_mins, None);
    if n_r2_mins > 0 {
        let mut r2_hashes: SmallVec<[u64; 64]> = SmallVec::with_capacity(n_r2_mins);
        for m in &sc.mins_r2 {
            r2_hashes.push(m.hash);
        }
        view.lookup_batch(&r2_hashes, &mut cached_r2);
    }

    let mut r2_slots: [(i64, u32, u16); 4] = [(0, 0, 0); 4];
    let mut r2_used = 0usize;
    let max_ins_i = cfg.max_insert_size as i64;
    let r1_anchor_check = best_r1_sing.and_then(|(rc1, d1, dcnt1)| {
        r1_tier1_cache.as_ref().map(|_| (rc1, d1, dcnt1))
    });

    if let Some((rc1, d1, _)) = r1_anchor_check {
        for (m, h_opt) in sc.mins_r2.iter().zip(cached_r2.iter()) {
            if let Some(MinimizerHits::Inline { global_pos, is_rc }) = *h_opt {
                let read_is_rc = m.is_rc != is_rc;
                if read_is_rc == !rc1 {
                    let fwd_off = m.pos as i64;
                    let rc_off = l2 - fwd_off - k_i64;
                    let d = (global_pos as i64) - if !read_is_rc { fwd_off } else { rc_off };
                    let (fwd_s, fwd_e, rev_s, rev_e) = if !rc1 {
                        (d1, d1 + l1, d, d + l2)
                    } else {
                        (d, d + l2, d1, d1 + l1)
                    };
                    if rev_s + 8 >= fwd_s && rev_e + 8 >= fwd_e {
                        let span = fwd_e.max(rev_e) - fwd_s.min(rev_s);
                        if span >= 1 && span <= max_ins_i {
                            let mut matched = false;
                            for slot in r2_slots.iter_mut().take(r2_used) {
                                if slot.0 == d {
                                    if m.pos >= slot.1 {
                                        slot.2 += 1;
                                        slot.1 = m.pos.saturating_add(k_u32);
                                    }
                                    matched = true;
                                    break;
                                }
                            }
                            if !matched && r2_used < 4 {
                                r2_slots[r2_used] = (d, m.pos.saturating_add(k_u32), 1);
                                r2_used += 1;
                            }
                        }
                    }
                }
            }
        }
    }

    // Combined Tier-1 paired singleton check (e.g. 50–75 bp reads with disjoint_r1 == 2 + disjoint_r2 >= 2)
    if let (Some((rc1, _, disjoint_r1)), Some((cid1, _, _, h1))) = (best_r1_sing, r1_tier1_cache) {
        let mut best_r2_sing: Option<(i64, u16)> = None;
        for &(d, _, dcnt) in r2_slots.iter().take(r2_used) {
            if dcnt >= 1 && best_r2_sing.is_none_or(|b| dcnt > b.1) {
                best_r2_sing = Some((d, dcnt));
            }
        }
        if let Some((d2, disjoint_r2)) = best_r2_sing {
            if disjoint_r1 + disjoint_r2 >= 3 + h1.mismatches && d2 >= 0 && d2 <= (u32::MAX as i64)
            {
                if let Some((cid2, loc2)) = didx.resolve_global_pos(d2 as u32) {
                    if cid1 == cid2 {
                        let want_rc2 = !rc1;
                        if !want_rc2 {
                            if !r2_fwd_ready {
                                sc.r2_fwd.clear();
                                r2_has_n = append_normalized(r2_raw, &mut sc.r2_fwd);
                                r2_fwd_ready = true;
                            }
                            if !r2_has_n {
                                pack_query_2bit(&sc.r2_fwd, &mut sc.r2_fwd_2b);
                            }
                        } else {
                            if !r2_rc_ready {
                                sc.r2_rc.clear();
                                r2_has_n = append_revcomp_normalized(r2_raw, &mut sc.r2_rc);
                                r2_rc_ready = true;
                            }
                            if !r2_has_n {
                                pack_query_2bit(&sc.r2_rc, &mut sc.r2_rc_2b);
                            }
                        }
                        let q2_2b: &[u64] = if !want_rc2 { &sc.r2_fwd_2b } else { &sc.r2_rc_2b };
                        if let Some(h2) = try_tier1_ungapped_2bit(
                            didx,
                            cid2,
                            loc2,
                            q2_2b,
                            r2_raw.len(),
                            r2_has_n,
                            cfg,
                        ) {
                            if disjoint_r1 + disjoint_r2 >= 3 + h1.mismatches + h2.mismatches {
                                let psc = h1.score + h2.score;
                                let mq = compute_mapq(psc, 0, max_pair_possible, 1);
                                let a1 = ReadAlignment {
                                    chrom_id: cid1,
                                    pos_0based: h1.ref_start as u32,
                                    ref_len: h1.ref_len as u32,
                                    is_rc: rc1,
                                    score: h1.score,
                                    second_best_score: 0,
                                    mapq: mq,
                                    mismatches: h1.mismatches,
                                    indels: 0,
                                    left_clip: 0,
                                    right_clip: 0,
                                    cigar: h1.cigar,
                                };
                                let a2 = ReadAlignment {
                                    chrom_id: cid2,
                                    pos_0based: h2.ref_start as u32,
                                    ref_len: h2.ref_len as u32,
                                    is_rc: want_rc2,
                                    score: h2.score,
                                    second_best_score: 0,
                                    mapq: mq,
                                    mismatches: h2.mismatches,
                                    indels: 0,
                                    left_clip: 0,
                                    right_clip: 0,
                                    cigar: h2.cigar,
                                };
                                if is_concordant_fr(&a1, &a2, cfg.max_insert_size) {
                                    let frag_start = a1.pos_0based.min(a2.pos_0based);
                                    let frag_end = a1.end_0based().max(a2.end_0based());
                                    return PairedAlignOutcome::Concordant {
                                        r1: a1,
                                        r2: a2,
                                        pair_score: psc,
                                        pair_second_best: 0,
                                        pair_mapq: mq,
                                        frag_start,
                                        frag_end,
                                        is_f1r2: !rc1,
                                    };
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // Ensure 2-bit query buffers are packed if R2 ASCII was prepared during anchored fast-path
    if r2_fwd_ready && !r2_has_n && sc.r2_fwd_2b.len() != r2_raw.len().div_ceil(32) {
        pack_query_2bit(&sc.r2_fwd, &mut sc.r2_fwd_2b);
    }
    if r2_rc_ready && !r2_has_n && sc.r2_rc_2b.len() != r2_raw.len().div_ceil(32) {
        pack_query_2bit(&sc.r2_rc, &mut sc.r2_rc_2b);
    }

    // Reuse cached `.didx` lookup hits -> ZERO double DRAM probing!
    let seed_sum_r1 = collect_seed_clusters_from_mins(
        didx,
        view,
        r1_raw.len(),
        cfg,
        &sc.mins,
        Some(&cached_r1),
        &mut sc.raw_hits_r1,
        &mut sc.cands_r1,
    );
    let seed_sum_r2 = collect_seed_clusters_from_mins(
        didx,
        view,
        r2_raw.len(),
        cfg,
        &sc.mins_r2,
        Some(&cached_r2),
        &mut sc.raw_hits_r2,
        &mut sc.cands_r2,
    );

    if sc.cands_r1.is_empty() && sc.cands_r2.is_empty() {
        return PairedAlignOutcome::Unmapped;
    }

    let min_sc1 = min_valid_score(r1_raw.len(), cfg);
    let min_sc2 = min_valid_score(r2_raw.len(), cfg);
    let max_ins = cfg.max_insert_size as i64;
    let max_sc2 = (r2_raw.len() as i32) * cfg.match_score;

    // 1. Enumerate ALL concordant FR candidate pairs `(c1, c2)` across R1 and R2 clusters
    //    via O(C) half-merge + O(C1 + C2) two-pointer merge on `(chrom_id, est_start)`.
    sort_cands_by_coord(&mut sc.cands_r1, &mut sc.cands_merge_tmp);
    sort_cands_by_coord(&mut sc.cands_r2, &mut sc.cands_merge_tmp);

    let mut pair_cands: SmallVec<[(usize, usize, u32, bool); 16]> = SmallVec::new();
    let l1 = r1_raw.len() as i64;
    let l2 = r2_raw.len() as i64;
    let max_span = max_ins + 64;

    let mut j_lo = 0usize;
    let n2_all = sc.cands_r2.len();
    for (i, &c1) in sc.cands_r1.iter().enumerate() {
        let min_r2_start = c1.est_start - max_span;
        while j_lo < n2_all
            && (sc.cands_r2[j_lo].chrom_id < c1.chrom_id
                || (sc.cands_r2[j_lo].chrom_id == c1.chrom_id
                    && sc.cands_r2[j_lo].est_start < min_r2_start))
        {
            j_lo += 1;
        }
        let max_r2_start = c1.est_start + max_span;
        let mut j = j_lo;
        while j < n2_all {
            let c2 = sc.cands_r2[j];
            if c2.chrom_id > c1.chrom_id || c2.est_start > max_r2_start {
                break;
            }
            if c1.is_rc != c2.is_rc {
                let is_f1r2 = !c1.is_rc;
                let (fwd_s, fwd_e, rev_s, rev_e) = if is_f1r2 {
                    (c1.est_start, c1.est_start + l1, c2.est_start, c2.est_start + l2)
                } else {
                    (c2.est_start, c2.est_start + l2, c1.est_start, c1.est_start + l1)
                };
                if rev_s + 32 >= fwd_s && rev_e + 32 >= fwd_e {
                    let span = fwd_e.max(rev_e) - fwd_s.min(rev_s);
                    if span >= 1 && span <= max_span {
                        pair_cands.push((i, j, c1.weight + c2.weight, is_f1r2));
                    }
                }
            }
            j += 1;
        }
    }
    pair_cands.sort_unstable_by_key(|&(i, j, w, _)| (std::cmp::Reverse(w), i, j));
    const MAX_PAIR_EVAL: usize = 12;
    let top_pair_weight = pair_cands.first().map_or(0, |p| p.2);
    let extra_strong_pairs: u32 = if pair_cands.len() > MAX_PAIR_EVAL {
        pair_cands[MAX_PAIR_EVAL..]
            .iter()
            .filter(|p| p.2 * 4 >= top_pair_weight * 3)
            .count() as u32
    } else {
        0
    };
    pair_cands.truncate(MAX_PAIR_EVAL);

    let mut best_pair: Option<(ReadAlignment, ReadAlignment, i32, bool)> = None;
    let mut second_pair_sc = 0i32;
    let mut near_ties = 0u32;

    for (pi, &(i1, i2, pair_w, is_f1r2)) in pair_cands.iter().enumerate() {
        let c1 = sc.cands_r1[i1];
        let c2 = sc.cands_r2[i2];
        // Skip low-seed noise candidates once we already have a near-perfect primary pair
        if let Some((_, _, bsc, _)) = best_pair {
            if bsc >= max_pair_possible - 12
                && pi >= 2
                && ((c1.hit_count < 2 && c2.hit_count < 2) || pair_w * 4 < top_pair_weight)
            {
                break;
            }
        }
        if !c1.is_rc && !r1_fwd_ready {
            sc.r1_fwd.clear();
            r1_has_n = append_normalized(r1_raw, &mut sc.r1_fwd);
            if !r1_has_n {
                pack_query_2bit(&sc.r1_fwd, &mut sc.r1_fwd_2b);
            }
            r1_fwd_ready = true;
        } else if c1.is_rc && !r1_rc_ready {
            sc.r1_rc.clear();
            r1_has_n = append_revcomp_normalized(r1_raw, &mut sc.r1_rc);
            if !r1_has_n {
                pack_query_2bit(&sc.r1_rc, &mut sc.r1_rc_2b);
            }
            r1_rc_ready = true;
        }
        if !c2.is_rc && !r2_fwd_ready {
            sc.r2_fwd.clear();
            r2_has_n = append_normalized(r2_raw, &mut sc.r2_fwd);
            if !r2_has_n {
                pack_query_2bit(&sc.r2_fwd, &mut sc.r2_fwd_2b);
            }
            r2_fwd_ready = true;
        } else if c2.is_rc && !r2_rc_ready {
            sc.r2_rc.clear();
            r2_has_n = append_revcomp_normalized(r2_raw, &mut sc.r2_rc);
            if !r2_has_n {
                pack_query_2bit(&sc.r2_rc, &mut sc.r2_rc_2b);
            }
            r2_rc_ready = true;
        }

        let is_runner_up_probe = pi >= 1 && best_pair.is_some();
        let (min_sc1_eff, need_pair_floor) = if let Some((_, _, bsc, _)) = best_pair {
            let need = if second_pair_sc > 0 {
                (second_pair_sc + 1).min(bsc - 6)
            } else {
                bsc - 48
            };
            (min_sc1.max(need - max_sc2), Some(need))
        } else {
            (min_sc1, None)
        };
        let (q1, q1_2b): (&[u8], &[u64]) = if !c1.is_rc {
            (&sc.r1_fwd, &sc.r1_fwd_2b)
        } else {
            (&sc.r1_rc, &sc.r1_rc_2b)
        };
        let Some(mut a1) = align_at_candidate(
            didx,
            c1.chrom_id,
            c1.est_start,
            c1.is_rc,
            c1.diag_span,
            q1,
            q1_2b,
            r1_has_n,
            min_sc1_eff,
            is_runner_up_probe,
            cfg,
            &mut sc.ref_buf,
            &mut sc.gotoh,
        ) else {
            continue;
        };
        let min_sc2_eff = match need_pair_floor {
            Some(need) => min_sc2.max(need - a1.score),
            None => min_sc2,
        };
        let (q2, q2_2b): (&[u8], &[u64]) = if !c2.is_rc {
            (&sc.r2_fwd, &sc.r2_fwd_2b)
        } else {
            (&sc.r2_rc, &sc.r2_rc_2b)
        };
        let Some(mut a2) = align_at_candidate(
            didx,
            c2.chrom_id,
            c2.est_start,
            c2.is_rc,
            c2.diag_span,
            q2,
            q2_2b,
            r2_has_n,
            min_sc2_eff,
            is_runner_up_probe,
            cfg,
            &mut sc.ref_buf,
            &mut sc.gotoh,
        ) else {
            continue;
        };
        if !is_concordant_fr(&a1, &a2, cfg.max_insert_size) {
            continue;
        }
        let mut psc = a1.score + a2.score;
        // If a score-only runner-up actually beats the current best pair, re-align with full CIGAR!
        if is_runner_up_probe && best_pair.as_ref().is_some_and(|(_, _, bsc, _)| psc > *bsc) {
            let Some(full1) = align_at_candidate(
                didx,
                c1.chrom_id,
                c1.est_start,
                c1.is_rc,
                c1.diag_span,
                q1,
                q1_2b,
                r1_has_n,
                min_sc1,
                false,
                cfg,
                &mut sc.ref_buf,
                &mut sc.gotoh,
            ) else {
                continue;
            };
            let Some(full2) = align_at_candidate(
                didx,
                c2.chrom_id,
                c2.est_start,
                c2.is_rc,
                c2.diag_span,
                q2,
                q2_2b,
                r2_has_n,
                min_sc2,
                false,
                cfg,
                &mut sc.ref_buf,
                &mut sc.gotoh,
            ) else {
                continue;
            };
            if !is_concordant_fr(&full1, &full2, cfg.max_insert_size) {
                continue;
            }
            a1 = full1;
            a2 = full2;
            psc = a1.score + a2.score;
        }
        if let Some((ref b1, ref b2, bsc, _)) = best_pair {
            if b1.chrom_id == a1.chrom_id
                && b1.pos_0based.abs_diff(a1.pos_0based) <= 24
                && b2.pos_0based.abs_diff(a2.pos_0based) <= 24
            {
                if psc > bsc {
                    best_pair = Some((a1, a2, psc, is_f1r2));
                }
                continue;
            }
            if psc > bsc {
                near_ties = if psc - bsc <= 6 {
                    near_ties.saturating_add(1)
                } else {
                    1
                };
                second_pair_sc = bsc;
                best_pair = Some((a1, a2, psc, is_f1r2));
            } else {
                if psc > second_pair_sc {
                    second_pair_sc = psc;
                }
                if bsc - psc <= 6 {
                    near_ties = near_ties.saturating_add(1);
                }
            }
        } else {
            near_ties = 1;
            best_pair = Some((a1, a2, psc, is_f1r2));
        }
    }

    if let Some((mut a1, mut a2, psc, is_f1r2)) = best_pair {
        let mut mq = compute_mapq(
            psc,
            second_pair_sc,
            max_pair_possible,
            near_ties.saturating_add(extra_strong_pairs),
        );
        let pair_has_distinct_unique_flanks = seed_sum_r1.has_outer_unique_flank()
            && seed_sum_r2.has_outer_unique_flank()
            && {
                let disjoint_step_u32 = (k + didx.minimizer_w().saturating_sub(1)) as u32;
                let g1 = if !a1.is_rc {
                    a1.pos_0based
                        .saturating_add(seed_sum_r1.first_non_trunc_pos as u32)
                } else {
                    a1.end_0based()
                        .saturating_sub(seed_sum_r1.first_non_trunc_pos as u32 + k_u32)
                };
                let g2 = if !a2.is_rc {
                    a2.pos_0based
                        .saturating_add(seed_sum_r2.first_non_trunc_pos as u32)
                } else {
                    a2.end_0based()
                        .saturating_sub(seed_sum_r2.first_non_trunc_pos as u32 + k_u32)
                };
                g1.abs_diff(g2) >= disjoint_step_u32
            };
        if extra_strong_pairs >= 2
            || (seed_sum_r1.is_trunc_dominated()
                && seed_sum_r2.is_trunc_dominated()
                && !pair_has_distinct_unique_flanks)
        {
            mq = mq.min(3);
        } else if extra_strong_pairs == 1 {
            mq = mq.min(15);
        }
        a1.mapq = mq;
        a2.mapq = mq;
        a1.second_best_score = second_pair_sc;
        a2.second_best_score = second_pair_sc;
        let frag_start = a1.pos_0based.min(a2.pos_0based);
        let frag_end = a1.end_0based().max(a2.end_0based());
        return PairedAlignOutcome::Concordant {
            r1: a1,
            r2: a2,
            pair_score: psc,
            pair_second_best: second_pair_sc,
            pair_mapq: mq,
            frag_start,
            frag_end,
            is_f1r2,
        };
    }

    // 2. Fallback: sort per-mate clusters by weight descending and prepare strands lazily
    sc.cands_r1.sort_unstable_by(|a, b| {
        b.weight
            .cmp(&a.weight)
            .then_with(|| b.hit_count.cmp(&a.hit_count))
            .then_with(|| a.chrom_id.cmp(&b.chrom_id))
            .then_with(|| a.est_start.cmp(&b.est_start))
    });
    sc.cands_r2.sort_unstable_by(|a, b| {
        b.weight
            .cmp(&a.weight)
            .then_with(|| b.hit_count.cmp(&a.hit_count))
            .then_with(|| a.chrom_id.cmp(&b.chrom_id))
            .then_with(|| a.est_start.cmp(&b.est_start))
    });
    if !r1_fwd_ready {
        sc.r1_fwd.clear();
        r1_has_n = append_normalized(r1_raw, &mut sc.r1_fwd);
        if !r1_has_n {
            pack_query_2bit(&sc.r1_fwd, &mut sc.r1_fwd_2b);
        }
    }
    if !r1_rc_ready {
        sc.r1_rc.clear();
        append_revcomp_normalized(r1_raw, &mut sc.r1_rc);
        if !r1_has_n {
            pack_query_2bit(&sc.r1_rc, &mut sc.r1_rc_2b);
        }
    }
    if !r2_fwd_ready {
        sc.r2_fwd.clear();
        r2_has_n = append_normalized(r2_raw, &mut sc.r2_fwd);
        if !r2_has_n {
            pack_query_2bit(&sc.r2_fwd, &mut sc.r2_fwd_2b);
        }
    }
    if !r2_rc_ready {
        sc.r2_rc.clear();
        append_revcomp_normalized(r2_raw, &mut sc.r2_rc);
        if !r2_has_n {
            pack_query_2bit(&sc.r2_rc, &mut sc.r2_rc_2b);
        }
    }

    let s1 = align_best_from_clusters(
        didx,
        &sc.cands_r1,
        seed_sum_r1,
        &sc.r1_fwd,
        &sc.r1_rc,
        &sc.r1_fwd_2b,
        &sc.r1_rc_2b,
        r1_has_n,
        min_sc1,
        cfg,
        &mut sc.ref_buf,
        &mut sc.gotoh,
    );
    let s2 = align_best_from_clusters(
        didx,
        &sc.cands_r2,
        seed_sum_r2,
        &sc.r2_fwd,
        &sc.r2_rc,
        &sc.r2_fwd_2b,
        &sc.r2_rc_2b,
        r2_has_n,
        min_sc2,
        cfg,
        &mut sc.ref_buf,
        &mut sc.gotoh,
    );

    if cfg.enable_mate_rescue {
        if let (Some(a1), None) = (&s1, &s2) {
            let mate_rc = !a1.is_rc;
            let mate_q: &[u8] = if !mate_rc { &sc.r2_fwd } else { &sc.r2_rc };
            if let Some(mut a2) = rescue_mate_local(
                didx,
                a1.chrom_id,
                a1,
                mate_q,
                mate_rc,
                cfg,
                &mut sc.ref_buf,
                &mut sc.gotoh,
            ) {
                let mut a1_c = a1.clone();
                let psc = a1_c.score + a2.score;
                let mut mq = a1_c.mapq.min(45);
                if seed_sum_r1.is_trunc_dominated() {
                    mq = mq.min(3);
                }
                a1_c.mapq = mq;
                a2.mapq = mq;
                let fs = a1_c.pos_0based.min(a2.pos_0based);
                let fe = a1_c.end_0based().max(a2.end_0based());
                return PairedAlignOutcome::Concordant {
                    is_f1r2: !a1_c.is_rc,
                    r1: a1_c,
                    r2: a2,
                    pair_score: psc,
                    pair_second_best: 0,
                    pair_mapq: mq,
                    frag_start: fs,
                    frag_end: fe,
                };
            }
        } else if let (None, Some(a2)) = (&s1, &s2) {
            let mate_rc = !a2.is_rc;
            let mate_q: &[u8] = if !mate_rc { &sc.r1_fwd } else { &sc.r1_rc };
            if let Some(mut a1) = rescue_mate_local(
                didx,
                a2.chrom_id,
                a2,
                mate_q,
                mate_rc,
                cfg,
                &mut sc.ref_buf,
                &mut sc.gotoh,
            ) {
                let mut a2_c = a2.clone();
                let psc = a1.score + a2_c.score;
                let mut mq = a2_c.mapq.min(45);
                if seed_sum_r2.is_trunc_dominated() {
                    mq = mq.min(3);
                }
                a1.mapq = mq;
                a2_c.mapq = mq;
                let fs = a1.pos_0based.min(a2_c.pos_0based);
                let fe = a1.end_0based().max(a2_c.end_0based());
                return PairedAlignOutcome::Concordant {
                    is_f1r2: !a1.is_rc,
                    r1: a1,
                    r2: a2_c,
                    pair_score: psc,
                    pair_second_best: 0,
                    pair_mapq: mq,
                    frag_start: fs,
                    frag_end: fe,
                };
            }
        } else if let (Some(a1), Some(a2)) = (&s1, &s2) {
            let try_r1_anchor = a1.mapq >= 20 && a1.mapq >= a2.mapq && a2.mapq < 45;
            let try_r2_anchor = !try_r1_anchor && a2.mapq >= 20 && a1.mapq < 45;
            if try_r1_anchor {
                let mate_rc = !a1.is_rc;
                let mate_q: &[u8] = if !mate_rc { &sc.r2_fwd } else { &sc.r2_rc };
                if let Some(mut r2_new) = rescue_mate_local(
                    didx,
                    a1.chrom_id,
                    a1,
                    mate_q,
                    mate_rc,
                    cfg,
                    &mut sc.ref_buf,
                    &mut sc.gotoh,
                ) {
                    if r2_new.score >= a2.score - 12 {
                        let mut a1_c = a1.clone();
                        let psc = a1_c.score + r2_new.score;
                        let mq = a1_c.mapq.min(50);
                        a1_c.mapq = mq;
                        r2_new.mapq = mq;
                        let fs = a1_c.pos_0based.min(r2_new.pos_0based);
                        let fe = a1_c.end_0based().max(r2_new.end_0based());
                        return PairedAlignOutcome::Concordant {
                            is_f1r2: !a1_c.is_rc,
                            r1: a1_c,
                            r2: r2_new,
                            pair_score: psc,
                            pair_second_best: 0,
                            pair_mapq: mq,
                            frag_start: fs,
                            frag_end: fe,
                        };
                    }
                }
            } else if try_r2_anchor {
                let mate_rc = !a2.is_rc;
                let mate_q: &[u8] = if !mate_rc { &sc.r1_fwd } else { &sc.r1_rc };
                if let Some(mut r1_new) = rescue_mate_local(
                    didx,
                    a2.chrom_id,
                    a2,
                    mate_q,
                    mate_rc,
                    cfg,
                    &mut sc.ref_buf,
                    &mut sc.gotoh,
                ) {
                    if r1_new.score >= a1.score - 12 {
                        let mut a2_c = a2.clone();
                        let psc = r1_new.score + a2_c.score;
                        let mq = a2_c.mapq.min(50);
                        r1_new.mapq = mq;
                        a2_c.mapq = mq;
                        let fs = r1_new.pos_0based.min(a2_c.pos_0based);
                        let fe = r1_new.end_0based().max(a2_c.end_0based());
                        return PairedAlignOutcome::Concordant {
                            is_f1r2: !r1_new.is_rc,
                            r1: r1_new,
                            r2: a2_c,
                            pair_score: psc,
                            pair_second_best: 0,
                            pair_mapq: mq,
                            frag_start: fs,
                            frag_end: fe,
                        };
                    }
                }
            }
        }
    }

    match (s1, s2) {
        (Some(a1), Some(a2)) => {
            let circular_rf = if a1.chrom_id == a2.chrom_id && a1.is_rc != a2.is_rc {
                let mq = a1.mapq.min(a2.mapq);
                let (left, right) = if a1.pos_0based <= a2.pos_0based {
                    (&a1, &a2)
                } else {
                    (&a2, &a1)
                };
                let span = right.pos_0based.saturating_sub(left.pos_0based);
                if mq >= 30 && left.is_rc && !right.is_rc && (50_000..=5_000_000).contains(&span) {
                    Some(CircularDiscordantPair {
                        chrom_id: a1.chrom_id as u16,
                        mapq: mq,
                        left_pos: left.pos_0based,
                        right_pos: right.pos_0based,
                    })
                } else {
                    None
                }
            } else {
                None
            };
            PairedAlignOutcome::Discordant {
                r1: a1,
                r2: a2,
                circular_rf,
            }
        }
        (None, None) => PairedAlignOutcome::Unmapped,
        (r1, r2) => PairedAlignOutcome::SingleMapped { r1, r2 },
    }
}

#[allow(clippy::too_many_arguments)]
fn align_best_from_clusters(
    didx: &MmapDidx,
    cands: &[SeedCluster],
    seed_summary: SeedSummary,
    q_fwd: &[u8],
    q_rc: &[u8],
    q_fwd_2b: &[u64],
    q_rc_2b: &[u64],
    has_n: bool,
    min_sc: i32,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    gotoh: &mut GotohScratch,
) -> Option<ReadAlignment> {
    if cands.is_empty() {
        return None;
    }
    let max_possible = (q_fwd.len() as i32) * cfg.match_score;
    let mut best: Option<ReadAlignment> = None;
    let mut second_best = 0i32;
    let mut near_ties = 0u32;
    let has_unexamined_strong = cands
        .get(8)
        .is_some_and(|c| c.weight * 4 >= cands[0].weight * 3);

    for (ci, c) in cands.iter().take(8).enumerate() {
        if let Some(ref cur) = best {
            if cur.score >= max_possible - 6 && c.hit_count < 2 && ci >= 2 {
                break;
            }
        }
        let (qa, q2b): (&[u8], &[u64]) = if !c.is_rc {
            (q_fwd, q_fwd_2b)
        } else {
            (q_rc, q_rc_2b)
        };
        let is_runner_up = ci >= 1 && best.is_some();
        let eff_min_sc = if let Some(ref cur) = best {
            let need = if second_best > 0 {
                (second_best + 1).min(cur.score - 4)
            } else {
                cur.score - 48
            };
            min_sc.max(need)
        } else {
            min_sc
        };
        if let Some(mut aln) = align_at_candidate(
            didx,
            c.chrom_id,
            c.est_start,
            c.is_rc,
            c.diag_span,
            qa,
            q2b,
            has_n,
            eff_min_sc,
            is_runner_up,
            cfg,
            ref_buf,
            gotoh,
        ) {
            if is_runner_up && best.as_ref().is_some_and(|cur| aln.score > cur.score) {
                let Some(full) = align_at_candidate(
                    didx,
                    c.chrom_id,
                    c.est_start,
                    c.is_rc,
                    c.diag_span,
                    qa,
                    q2b,
                    has_n,
                    min_sc,
                    false,
                    cfg,
                    ref_buf,
                    gotoh,
                ) else {
                    continue;
                };
                aln = full;
            }
            if let Some(ref cur) = best {
                if cur.chrom_id == aln.chrom_id
                    && cur.is_rc == aln.is_rc
                    && cur.pos_0based.abs_diff(aln.pos_0based) <= 24
                {
                    if aln.score > cur.score {
                        best = Some(aln);
                    }
                    continue;
                }
                if aln.score > cur.score {
                    let old = cur.score;
                    near_ties = if aln.score - old <= 4 {
                        near_ties.saturating_add(1)
                    } else {
                        1
                    };
                    second_best = old;
                    best = Some(aln);
                } else {
                    if aln.score > second_best {
                        second_best = aln.score;
                    }
                    if cur.score - aln.score <= 4 {
                        near_ties = near_ties.saturating_add(1);
                    }
                }
            } else {
                near_ties = 1;
                best = Some(aln);
            }
        }
    }
    best.map(|mut b| {
        b.second_best_score = second_best;
        let mut mq = compute_mapq(b.score, second_best, max_possible, near_ties);
        if has_unexamined_strong || seed_summary.is_trunc_dominated() {
            mq = mq.min(3);
        }
        b.mapq = mq;
        b
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use drongo_index::seq::{mix64, revcomp};
    use drongo_index::{build_didx_from_files, IndexBuildConfig, MmapDidx};
    use std::fs::File;
    use std::io::Write;

    #[test]
    fn test_paired_alignment_snv_indel_and_rescue() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("mini.fa");
        let didx_path = dir.path().join("mini.didx");

        let bases = *b"ACGT";
        let mut seq = Vec::with_capacity(40_000);
        let mut st = 0x5555_AAAA_1234_5678u64;
        for _ in 0..40_000 {
            st = mix64(st);
            seq.push(bases[(st & 3) as usize]);
        }
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&seq).unwrap();
            writeln!(f).unwrap();
        }
        build_didx_from_files(&fa_path, None, None, &didx_path, &IndexBuildConfig::default())
            .unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();
        let cfg = AlignConfig::default();
        let mut scratch = AlignScratch::new();

        let mut r1 = seq[5_000..5_075].to_vec();
        r1[30] = if r1[30] == b'A' { b'G' } else { b'A' };
        let r2 = revcomp(&seq[5_105..5_180]);
        match align_paired_reads(&didx, &r1, &r2, &cfg, &mut scratch) {
            PairedAlignOutcome::Concordant {
                r1: a1,
                r2: a2,
                frag_start,
                frag_end,
                pair_mapq,
                is_f1r2,
                ..
            } => {
                assert_eq!(a1.chrom_id, 0);
                assert_eq!(frag_start, 5_000);
                assert_eq!(frag_end, 5_180);
                assert_eq!(a1.mismatches, 1);
                assert_eq!(a2.mismatches, 0);
                assert!(is_f1r2);
                assert!(pair_mapq >= 50, "expected high MAPQ, got {pair_mapq}");
            }
            other => panic!("expected concordant hit, got {other:?}"),
        }

        let r1_del = seq[12_000..12_075].to_vec();
        let mut r2_fwd_del = Vec::new();
        r2_fwd_del.extend_from_slice(&seq[12_150..12_185]);
        r2_fwd_del.extend_from_slice(&seq[12_189..12_229]);
        let r2_del = revcomp(&r2_fwd_del);
        match align_paired_reads(&didx, &r1_del, &r2_del, &cfg, &mut scratch) {
            PairedAlignOutcome::Concordant {
                r2: a2,
                frag_start,
                frag_end,
                ..
            } => {
                assert_eq!(frag_start, 12_000);
                assert_eq!(frag_end, 12_229);
                assert_eq!(a2.indels, 4);
                assert!(a2.cigar.contains(&CigarOp::Del(4)));
            }
            other => panic!("expected concordant indel hit, got {other:?}"),
        }

        let r1_cr = seq[20_000..20_037].to_vec();
        let mut r2_cr_fwd = seq[20_080..20_117].to_vec();
        r2_cr_fwd[11] = if r2_cr_fwd[11] == b'A' { b'C' } else { b'A' };
        r2_cr_fwd[24] = if r2_cr_fwd[24] == b'T' { b'G' } else { b'T' };
        let r2_cr = revcomp(&r2_cr_fwd);
        match align_paired_reads(&didx, &r1_cr, &r2_cr, &cfg, &mut scratch) {
            PairedAlignOutcome::Concordant {
                frag_start,
                frag_end,
                ..
            } => {
                assert_eq!(frag_start, 20_000);
                assert_eq!(frag_end, 20_117);
            }
            other => panic!("expected rescued 37bp CUT&RUN pair, got {other:?}"),
        }
    }

    #[test]
    fn test_repeat_mate_rescue_and_truncated_seed_guard() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("rep.fa");
        let didx_path = dir.path().join("rep.didx");

        let bases = *b"ACGT";
        let mut seq = Vec::with_capacity(60_000);
        let mut st = 0x1357_9BDF_2468_ACE0u64;
        for _ in 0..60_000 {
            st = mix64(st);
            seq.push(bases[(st & 3) as usize]);
        }
        // Plant 25 identical copies of a 200 bp repeat unit (exceeds MAX_PAIR_EVAL=12 & max_occ=8)
        let rep_unit = seq[500..700].to_vec();
        for copy in 0..25usize {
            let off = 2_000 + copy * 1_800;
            seq[off..off + 200].copy_from_slice(&rep_unit);
        }
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&seq).unwrap();
            writeln!(f).unwrap();
        }
        let icfg = IndexBuildConfig {
            max_occ: 8, // makes all minimizers inside rep_unit truncated!
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();
        let cfg = AlignConfig::default();
        let mut scratch = AlignScratch::new();

        // Pure repeat fragment: truncated minimizers must NOT map to copy #0 with high MAPQ!
        let r1_rep = rep_unit[0..75].to_vec();
        let r2_rep = revcomp(&rep_unit[100..175]);
        match align_paired_reads(&didx, &r1_rep, &r2_rep, &cfg, &mut scratch) {
            PairedAlignOutcome::Unmapped => {}
            PairedAlignOutcome::Concordant { pair_mapq, .. } => {
                assert!(pair_mapq <= 3, "pure repeat should not get MAPQ={pair_mapq}");
            }
            _ => {}
        }

        // Repeat R1 (copy #20) + Unique R2 flanking copy #20 -> MUST rescue R1 at copy #20!
        let copy20 = 2_000 + 20 * 1_800;
        let r1_alu = seq[copy20 + 10..copy20 + 110].to_vec();
        let r2_uniq = revcomp(&seq[copy20 + 220..copy20 + 320]);
        match align_paired_reads(&didx, &r1_alu, &r2_uniq, &cfg, &mut scratch) {
            PairedAlignOutcome::Concordant {
                frag_start,
                frag_end,
                pair_mapq,
                ..
            } => {
                assert_eq!(frag_start, (copy20 + 10) as u32);
                assert_eq!(frag_end, (copy20 + 320) as u32);
                assert!(pair_mapq >= 30, "expected high MAPQ rescue, got {pair_mapq}");
            }
            other => panic!("expected concordant rescue of repeat mate, got {other:?}"),
        }
    }

    #[test]
    fn test_anchored_mate_paralog_tie_safety_and_clean_fastpath() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("paralog.fa");
        let didx_path = dir.path().join("paralog.didx");

        let bases = *b"ACGT";
        let mut seq = Vec::with_capacity(50_000);
        let mut st = 0xABCD_EF01_2345_6789u64;
        for _ in 0..50_000 {
            st = mix64(st);
            seq.push(bases[(st & 3) as usize]);
        }

        // Plant a 2-copy segmental duplication (Copy A @ 5_000, Copy B @ 25_000, 400 bp)
        // differing by 2 SNPs in R1 (at offsets 30, 75 -> 2 disjoint unique 17-mers on R1)
        // and 2 SNPs in R2 (at offsets 230, 275).
        let copy_a = 5_000usize;
        let copy_b = 25_000usize;
        let dup_block = seq[copy_a..copy_a + 400].to_vec();
        seq[copy_b..copy_b + 400].copy_from_slice(&dup_block);
        let flip = |b: u8| if b == b'A' { b'G' } else { b'A' };
        for &off in &[30usize, 75, 230, 275] {
            seq[copy_b + off] = flip(seq[copy_b + off]);
        }
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&seq).unwrap();
            writeln!(f).unwrap();
        }
        build_didx_from_files(&fa_path, None, None, &didx_path, &IndexBuildConfig::default())
            .unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();
        let cfg = AlignConfig::default();
        let mut scratch = AlignScratch::new();

        // Adversarial chimeric paralog pair: R1 matches Copy A (0 mm vs A, 2 mm vs B),
        // R2 matches Copy B (2 mm vs A, 0 mm vs B) -> exact score tie, MUST get MAPQ == 0!
        let r1_par = seq[copy_a..copy_a + 120].to_vec();
        let r2_par = revcomp(&seq[copy_b + 200..copy_b + 320]);
        match align_paired_reads(&didx, &r1_par, &r2_par, &cfg, &mut scratch) {
            PairedAlignOutcome::Concordant { pair_mapq, .. } => {
                assert_eq!(
                    pair_mapq, 0,
                    "2-copy paralog exact tie must NOT get false high MAPQ (got {pair_mapq})"
                );
            }
            other => panic!("expected concordant tie on 2-copy paralog, got {other:?}"),
        }

        // Clean unique 120 bp anchor @ 40_000 + R2 with 2 interior mismatches -> anchored fast-path MAPQ 60!
        let r1_u = seq[40_000..40_120].to_vec();
        let mut r2_u_fwd = seq[40_220..40_340].to_vec();
        r2_u_fwd[25] = flip(r2_u_fwd[25]);
        r2_u_fwd[80] = flip(r2_u_fwd[80]);
        let r2_u = revcomp(&r2_u_fwd);
        match align_paired_reads(&didx, &r1_u, &r2_u, &cfg, &mut scratch) {
            PairedAlignOutcome::Concordant {
                frag_start,
                frag_end,
                pair_mapq,
                r2: a2,
                ..
            } => {
                assert_eq!(frag_start, 40_000);
                assert_eq!(frag_end, 40_340);
                assert_eq!(a2.mismatches, 2);
                assert!(pair_mapq >= 55, "expected calibrated high MAPQ, got {pair_mapq}");
            }
            other => panic!("expected concordant clean fast-path hit, got {other:?}"),
        }

        // Verify `lookup_batch` returns identical hits to `lookup_minimizer` across inline, multi, and miss
        let view = didx.lookup_view();
        let mut mins_chk = Vec::new();
        for_each_minimizer(
            &seq[copy_a..copy_a + 120],
            didx.minimizer_k(),
            didx.minimizer_w(),
            didx.hash_bits(),
            |m| mins_chk.push(m.hash),
        );
        for_each_minimizer(
            &seq[40_000..40_120],
            didx.minimizer_k(),
            didx.minimizer_w(),
            didx.hash_bits(),
            |m| mins_chk.push(m.hash),
        );
        mins_chk.push(0x1234_5678_9abc_def0u64 & ((1u64 << didx.hash_bits()) - 1));
        let mut batch_out = vec![None; mins_chk.len()];
        view.lookup_batch(&mins_chk, &mut batch_out);
        for (&h, &bh) in mins_chk.iter().zip(batch_out.iter()) {
            let sh = view.lookup_minimizer(h);
            assert_eq!(sh.map(|x| x.len()), bh.map(|x| x.len()));
            if let (Some(a), Some(b)) = (sh, bh) {
                let mut va = Vec::new();
                let mut vb = Vec::new();
                a.for_each(|p, r| va.push((p, r)));
                b.for_each(|p, r| vb.push((p, r)));
                assert_eq!(va, vb);
            }
        }

        // Verify `clip_tail_may_have_wide_indel` preserves 15 bp deletion and 12 bp insertion near read end
        // while rejecting unrelated adapter junk tails.
        let mut del_read = seq[30_000..30_110].to_vec();
        del_read.extend_from_slice(&seq[30_125..30_135]); // 15 bp deletion 10 bp from right end (2*10+5=25 > 21)
        match align_single_read(&didx, &del_read, &cfg, &mut scratch) {
            SingleAlignOutcome::Mapped(a) => {
                assert_eq!(a.pos_0based, 30_000);
                assert_eq!(a.indels, 15, "15 bp terminal deletion must be rescued by BAND=24");
                assert_eq!(a.right_clip, 0);
            }
            other => panic!("expected mapped 15 bp deletion read, got {other:?}"),
        }

        let mut ins_read = seq[32_000..32_100].to_vec();
        ins_read.extend_from_slice(b"ACGTTGCACGTA"); // 12 bp insertion 12 bp from right end
        ins_read.extend_from_slice(&seq[32_100..32_112]);
        match align_single_read(&didx, &ins_read, &cfg, &mut scratch) {
            SingleAlignOutcome::Mapped(a) => {
                assert_eq!(a.pos_0based, 32_000);
                assert_eq!(a.indels, 12, "12 bp terminal insertion must be rescued by BAND=24");
                assert_eq!(a.right_clip, 0);
            }
            other => panic!("expected mapped 12 bp insertion read, got {other:?}"),
        }

        // Pure 10 bp homopolymer adapter tail must NOT trigger wide retry!
        let mut junk_q = seq[35_000..35_110].to_vec();
        junk_q.extend_from_slice(b"GGGGGGGGGG");
        let fake_h = LinearHit {
            ref_start: 100,
            ref_len: 110,
            score: 215,
            mismatches: 0,
            indels: 0,
            left_clip: 0,
            right_clip: 10,
            cigar: SmallVec::new(),
        };
        let win_ref = &seq[34_900..35_250];
        assert!(
            !clip_tail_may_have_wide_indel(&junk_q, win_ref, &fake_h, 0, 10, &cfg),
            "10 bp poly-G adapter clip tail should skip BAND=24"
        );
    }

    #[test]
    fn test_truncated_repeat_single_snp_disjoint_seed_guard() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("rep_1snp.fa");
        let didx_path = dir.path().join("rep_1snp.didx");

        let bases = *b"ACGT";
        let mut seq = Vec::with_capacity(80_000);
        let mut st = 0xAAAA_BBBB_CCCC_DDDDu64;
        for _ in 0..80_000 {
            st = mix64(st);
            seq.push(bases[(st & 3) as usize]);
        }
        let rep_unit = seq[500..800].to_vec();
        for copy in 0..25usize {
            let off = 2_000 + copy * 2_500;
            seq[off..off + 300].copy_from_slice(&rep_unit);
        }
        let flip = |b: u8| match b {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        };
        let copy0 = 2_000usize;
        seq[copy0 + 50] = flip(seq[copy0 + 50]);
        seq[copy0 + 230] = flip(seq[copy0 + 230]);
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&seq).unwrap();
            writeln!(f).unwrap();
        }
        build_didx_from_files(
            &fa_path,
            None,
            None,
            &didx_path,
            &IndexBuildConfig {
                max_occ: 8,
                embed_grch38_metadata: false,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();
        let cfg = AlignConfig::default();
        let mut sc = AlignScratch::new();

        let r1_1snp = &seq[copy0..copy0 + 100];
        let r2_pure_rep = revcomp(&rep_unit[150..250]);
        let r2_1snp = revcomp(&seq[copy0 + 180..copy0 + 280]);

        let ss_r1 = collect_seed_clusters(
            &didx,
            r1_1snp,
            &cfg,
            &mut sc.mins,
            &mut sc.raw_hits_r1,
            &mut sc.cands_r1,
        );
        let ss_r2 = collect_seed_clusters(
            &didx,
            &r2_1snp,
            &cfg,
            &mut sc.mins_r2,
            &mut sc.raw_hits_r2,
            &mut sc.cands_r2,
        );
        assert!(ss_r1.is_trunc_dominated(), "expected R1 trunc-dominated: {ss_r1:?}");
        assert!(ss_r2.is_trunc_dominated(), "expected R2 trunc-dominated: {ss_r2:?}");

        // 2a: SE 100 bp 1-SNP in 25-copy truncated repeat -> MAPQ <= 3
        match align_single_read(&didx, r1_1snp, &cfg, &mut sc) {
            SingleAlignOutcome::Mapped(a) => {
                assert!(a.mapq <= 3, "SE 1-SNP repeat must cap MAPQ <= 3, got {}", a.mapq);
            }
            SingleAlignOutcome::Unmapped => panic!("expected mapped"),
        }

        // 2b: PE R1=1-SNP, R2=pure repeat (mate rescue) -> MAPQ <= 3
        match align_paired_reads(&didx, r1_1snp, &r2_pure_rep, &cfg, &mut sc) {
            PairedAlignOutcome::Concordant { pair_mapq, .. } => {
                assert!(
                    pair_mapq <= 3,
                    "PE 1-SNP + pure-repeat mate rescue must cap MAPQ <= 3, got {pair_mapq}"
                );
            }
            other => panic!("expected concordant, got {other:?}"),
        }

        // 2c: PE R1=1-SNP, R2=1-SNP (both truncation-dominated)
        match align_paired_reads(&didx, r1_1snp, &r2_1snp, &cfg, &mut sc) {
            PairedAlignOutcome::Concordant { pair_mapq, .. } => {
                assert!(
                    pair_mapq <= 3,
                    "PE both-mates 1-SNP truncated repeat must cap MAPQ <= 3, got {pair_mapq}"
                );
            }
            other => panic!("expected concordant, got {other:?}"),
        }

        // 2d: Unique Alu-flank anchor (45–50 bp unique + 100–105 bp repeat) rescuing a pure-repeat mate
        //     must NOT be crushed to MAPQ <= 3 whenever the anchor itself maps uniquely (DR2-P1-2).
        for unique_bp in [45usize, 50] {
            let mut crushed = 0usize;
            for copy in 1..=10usize {
                let alu_start = 2_000 + copy * 2_500;
                let r1_flank = &seq[alu_start - unique_bp..alu_start - unique_bp + 150];
                let r2_alu = revcomp(&seq[alu_start + 140..alu_start + 290]);
                let solo_mq = match align_single_read(&didx, r1_flank, &cfg, &mut sc) {
                    SingleAlignOutcome::Mapped(a) => a.mapq,
                    SingleAlignOutcome::Unmapped => 0,
                };
                if solo_mq >= 30 {
                    match align_paired_reads(&didx, r1_flank, &r2_alu, &cfg, &mut sc) {
                        PairedAlignOutcome::Concordant { pair_mapq, .. } if pair_mapq >= 30 => {}
                        _ => crushed += 1,
                    }
                }
            }
            assert_eq!(
                crushed, 0,
                "unique {unique_bp}bp Alu-flank anchor must not be crushed in mate rescue"
            );
        }
    }

    #[test]
    fn test_trunc_dominated_cap_not_bypassed_by_weak_decoy() {
        // DR4-P1-1: adding a weak diverged 26th repeat copy (`second_best > 0`) must NOT bypass
        // the `is_trunc_dominated()` MAPQ <= 3 cap on SE or concordant PE reads.
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("trunc_decoy.fa");
        let didx_path = dir.path().join("trunc_decoy.didx");

        let bases = *b"ACGT";
        let mut st = 0x3333_4444_5555_6666u64;
        let mut chr1: Vec<u8> = (0..200_000)
            .map(|_| {
                st = mix64(st);
                bases[(st & 3) as usize]
            })
            .collect();
        let mut rst = 0xCAFE_BABE_1234_5678u64;
        let rep: Vec<u8> = (0..400)
            .map(|_| {
                rst = mix64(rst);
                bases[(rst & 3) as usize]
            })
            .collect();
        for i in 0..25usize {
            let off = 5_000 + i * 5_000;
            chr1[off..off + 400].copy_from_slice(&rep);
        }
        let flip = |b: u8| match b {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        };
        let c0 = 5_000usize;
        chr1[c0 + 200] = flip(chr1[c0 + 200]);

        let mut decoy = chr1[c0..c0 + 400].to_vec();
        for &p in &[140usize, 155, 245, 260, 270] {
            decoy[p] = flip(decoy[p]);
        }
        chr1[170_000..170_400].copy_from_slice(&decoy);

        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&chr1).unwrap();
            writeln!(f).unwrap();
        }
        build_didx_from_files(
            &fa_path,
            None,
            None,
            &didx_path,
            &IndexBuildConfig {
                max_occ: 12,
                embed_grch38_metadata: false,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();
        let cfg = AlignConfig {
            max_seed_occ: 12,
            ..AlignConfig::default()
        };
        let mut sc = AlignScratch::new();

        let r1 = &chr1[c0 + 100..c0 + 250];
        let r2 = revcomp(&chr1[c0 + 150..c0 + 300]);

        match align_single_read(&didx, r1, &cfg, &mut sc) {
            SingleAlignOutcome::Mapped(a) => {
                assert!(a.second_best_score > 0, "weak decoy must produce second_best > 0");
                assert!(
                    a.mapq <= 3,
                    "SE trunc-dominated repeat + weak decoy must stay MAPQ <= 3, got {}",
                    a.mapq
                );
            }
            SingleAlignOutcome::Unmapped => panic!("expected SE mapped"),
        }

        match align_paired_reads(&didx, r1, &r2, &cfg, &mut sc) {
            PairedAlignOutcome::Concordant {
                pair_second_best,
                pair_mapq,
                ..
            } => {
                assert!(
                    pair_second_best > 0,
                    "weak decoy must produce pair_second_best > 0"
                );
                assert!(
                    pair_mapq <= 3,
                    "PE trunc-dominated repeat + weak decoy must stay pair_mapq <= 3, got {pair_mapq}"
                );
            }
            other => panic!("expected PE concordant, got {other:?}"),
        }
    }

    #[test]
    fn test_concordant_pe_distinct_outer_unique_flanks_recover_str_mapq() {
        // DR4-P2-1: paired 75 bp reads spanning a 60 bp truncated repeat (e.g., CODIS STR) with
        // unique 30 bp outer 5' flanks on both sides must recover high MAPQ even when each mate
        // individually is `is_trunc_dominated()`.
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("str_flank.fa");
        let didx_path = dir.path().join("str_flank.didx");

        let bases = *b"ACGT";
        let mut st = 0x7777_8888_1111_2222u64;
        let mut chr1: Vec<u8> = (0..120_000)
            .map(|_| {
                st = mix64(st);
                bases[(st & 3) as usize]
            })
            .collect();
        // Plant 25 copies of a 65 bp repeat (exceeding max_occ = 8) so the repeat core is truncated
        let mut rst = 0x55AA_33CC_9911_77EEu64;
        let str_core: Vec<u8> = (0..65)
            .map(|_| {
                rst = mix64(rst);
                bases[(rst & 3) as usize]
            })
            .collect();
        for i in 0..25usize {
            let off = 4_000 + i * 4_000;
            chr1[off..off + 65].copy_from_slice(&str_core);
        }

        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&chr1).unwrap();
            writeln!(f).unwrap();
        }
        build_didx_from_files(
            &fa_path,
            None,
            None,
            &didx_path,
            &IndexBuildConfig {
                max_occ: 8,
                embed_grch38_metadata: false,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();
        let cfg = AlignConfig {
            max_seed_occ: 8,
            ..AlignConfig::default()
        };
        let mut sc = AlignScratch::new();

        // Fragment spanning copy #5: [20 bp unique left][65 bp truncated repeat][20 bp unique right] = 105 bp
        let rep_start = 4_000 + 5 * 4_000;
        let frag = &chr1[rep_start - 20..rep_start + 65 + 20];
        let r1 = &frag[..75];
        let r2 = revcomp(&frag[frag.len() - 75..]);

        let ss_r1 = collect_seed_clusters(
            &didx,
            r1,
            &cfg,
            &mut sc.mins,
            &mut sc.raw_hits_r1,
            &mut sc.cands_r1,
        );
        let ss_r2 = collect_seed_clusters(
            &didx,
            &r2,
            &cfg,
            &mut sc.mins_r2,
            &mut sc.raw_hits_r2,
            &mut sc.cands_r2,
        );
        assert!(ss_r1.is_trunc_dominated(), "R1 individually trunc-dominated: {ss_r1:?}");
        assert!(ss_r2.is_trunc_dominated(), "R2 individually trunc-dominated: {ss_r2:?}");
        assert!(ss_r1.has_outer_unique_flank(), "R1 must have outer 5' unique flank: {ss_r1:?}");
        assert!(ss_r2.has_outer_unique_flank(), "R2 must have outer 5' unique flank: {ss_r2:?}");

        match align_paired_reads(&didx, r1, &r2, &cfg, &mut sc) {
            PairedAlignOutcome::Concordant {
                frag_start,
                frag_end,
                pair_mapq,
                ..
            } => {
                assert_eq!(frag_start, (rep_start - 20) as u32);
                assert_eq!(frag_end, (rep_start + 65 + 20) as u32);
                assert!(
                    pair_mapq >= 50,
                    "concordant PE spanning truncated repeat with distinct outer unique flanks must recover high MAPQ, got {pair_mapq}"
                );
            }
            other => panic!("expected concordant PE, got {other:?}"),
        }
    }
}
