//! Motif-agnostic single-pass chimeric split-read aligner and 4DN / `pairtools`-compatible
//! walk parser for Hi-C, Micro-C, Omni-C, and HiChIP / PLAC-seq on `.didx v1`.
//!
//! Key algorithmic properties:
//! - **Tier-1 2-bit XOR fast path (~70–85% of mates):** resolves clean full-read alignments with
//!   `>= 3` singleton minimizers in ~15 ns with zero chimeric DP overhead.
//! - **Single-pass multi-segment local banded Gotoh (~15–35% chimeric/indel mates):** clusters all
//!   seeds across the read in one pass (anchoring `chrom_id` via an actual seed `gpos` to avoid
//!   contig-boundary gaps), extends disjoint query intervals with local `clip_penalty` alignment,
//!   calibrates MAPQ per segment using the segment's *own* aligned length, and rescues any
//!   remaining `>= 25 bp` unaligned 5'/3' overhangs.
//! - **Exact 4DN / `pairtools` walk semantics:** supports `5unique` (default), `5any`, `all`, and
//!   `mask`; rescues 3-segment ligation walks (`RU` = R1 split rescued, `UR` = R2 split rescued,
//!   `max_molecule_size = 750 bp`, `max_inter_align_gap = 20 bp`); and reports 0-based **aligned
//!   5'-end coordinates** (`pos_0based` on `+`, `pos_0based + ref_len - 1` on `-`).

use crate::gotoh::{
    compute_mapq, extend_banded_gotoh, extend_ungapped_ascii, pack_query_2bit,
    try_tier1_ungapped_2bit, AlignConfig, CigarOp, GotohScratch, LinearHit,
};
use crate::mapper::{align_single_read, AlignScratch, ReadAlignment, SingleAlignOutcome};
use drongo_index::seq::{
    append_normalized, append_revcomp_normalized, for_each_minimizer, Minimizer,
};
use drongo_index::MmapDidx;
use smallvec::SmallVec;

/// Default maximum linear molecule size (bp) for 3-segment `RU`/`UR` walk rescue (`pairtools` standard).
pub const DEFAULT_HIC_MAX_MOLECULE_SIZE: u32 = 750;
/// Default maximum gap/overlap (bp) between two chimeric segments on the same mate.
pub const DEFAULT_HIC_MAX_INTER_ALIGN_GAP: u16 = 20;
/// Minimum aligned query length (bp) for a chimeric split segment.
pub const HIC_MIN_SEG_LEN: usize = 25;
/// Minimum local alignment score for a chimeric split segment.
pub const HIC_MIN_SEG_SCORE: i32 = 38;
/// Minimum unpenalized segment score (`score + clip_penalties_paid`) to prevent noisy short clips.
pub const HIC_MIN_UNPENALIZED_SEG_SCORE: i32 = 44;

/// Coordinate reporting mode for single-end chimeric 3D ligation reads (`pairtools parse2 --single-end`).
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum SePairPosMode {
    /// Report the exact ligation junction coordinates: 3'-end of the upstream segment and 5'-end
    /// of the downstream segment (`pairtools parse2 --single-end --report-position junction`).
    /// Recommended default for variable-length single-end Micro-C / Ultima UG 100 so read-length
    /// truncation never prevents PCR duplicate collapsing.
    #[default]
    Junction,
    /// Report outer-most mapped ends: 5'-end of the upstream segment and 3'-end of the downstream
    /// segment (`pairtools parse2 --single-end --report-position outer`).
    Outer,
}

impl SePairPosMode {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "junction" | "inner" => Some(Self::Junction),
            "outer" | "ends" => Some(Self::Outer),
            _ => None,
        }
    }

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Junction => "junction",
            Self::Outer => "outer",
        }
    }
}

/// 4DN / `pairtools` walk-resolution policy (`--walks-policy`).
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum WalksPolicy {
    /// Emit 5'-most uniquely mapped segments (plus rescued `RU`/`UR`); non-rescued 5'-unique walks emit as `UU`.
    #[default]
    FiveUnique,
    /// Emit 5'-most segments regardless of MAPQ (`UU`/`MU`/`UM`/`MM`).
    FiveAny,
    /// Emit every adjacent ligation junction along multi-hop walks (`UU`/`RU`/`UR`/`WW`).
    All,
    /// Mask unrescued multi-junction walks as `WW` (counted in QC, excluded from `.pairs.gz`).
    Mask,
}

impl WalksPolicy {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "5unique" | "fiveunique" => Some(Self::FiveUnique),
            "5any" | "fiveany" => Some(Self::FiveAny),
            "all" => Some(Self::All),
            "mask" => Some(Self::Mask),
            _ => None,
        }
    }

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::FiveUnique => "5unique",
            Self::FiveAny => "5any",
            Self::All => "all",
            Self::Mask => "mask",
        }
    }
}

/// Standard 4DN / `pairtools` pair-type taxonomy (`u8` wire representation).
#[repr(u8)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum PairType {
    UU = 0,
    UR = 1,
    RU = 2,
    WW = 3,
    MU = 4,
    UM = 5,
    MM = 6,
    NU = 7,
    UN = 8,
    NN = 9,
    DD = 10,
}

impl PairType {
    #[inline]
    pub const fn from_u8(v: u8) -> Self {
        match v {
            0 => Self::UU,
            1 => Self::UR,
            2 => Self::RU,
            3 => Self::WW,
            4 => Self::MU,
            5 => Self::UM,
            6 => Self::MM,
            7 => Self::NU,
            8 => Self::UN,
            9 => Self::NN,
            _ => Self::DD,
        }
    }

    /// Reverse side-1 and side-2 designation when flipping a contact into upper-triangular order!
    #[inline]
    pub const fn flip(self) -> Self {
        match self {
            Self::UR => Self::RU,
            Self::RU => Self::UR,
            Self::MU => Self::UM,
            Self::UM => Self::MU,
            Self::NU => Self::UN,
            Self::UN => Self::NU,
            other => other,
        }
    }

    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::UU => "UU",
            Self::UR => "UR",
            Self::RU => "RU",
            Self::WW => "WW",
            Self::MU => "MU",
            Self::UM => "UM",
            Self::MM => "MM",
            Self::NU => "NU",
            Self::UN => "UN",
            Self::NN => "NN",
            Self::DD => "DD",
        }
    }

    /// Deterministic representative preference during wobble dedup (`UU > UR/RU > WW > MU/UM > MM`).
    #[inline]
    pub const fn dedup_priority(self) -> u8 {
        match self {
            Self::UU => 0,
            Self::UR | Self::RU => 1,
            Self::WW => 2,
            Self::MU | Self::UM => 3,
            Self::MM => 4,
            _ => 5,
        }
    }

    /// True if this contact is a valid uniquely mapped ligation pair (`UU`, `UR`, `RU`, or `all`-walk `WW`).
    #[inline]
    pub const fn is_valid_contact(self) -> bool {
        matches!(self, Self::UU | Self::UR | Self::RU | Self::WW)
    }
}

/// One aligned chimeric or linear segment of a Hi-C / Micro-C / HiChIP read mate.
#[derive(Clone, Debug)]
pub struct HicSegment {
    pub aln: ReadAlignment,
    /// 0-based start offset in the **original 5'->3' read** (corrected for `is_rc`).
    pub q_start: u16,
    /// 0-based exclusive end offset in the **original 5'->3' read** (corrected for `is_rc`).
    pub q_end: u16,
    /// True if `aln.mapq >= hic_min_mapq`.
    pub is_unique: bool,
}

impl HicSegment {
    /// 0-based outer-most **aligned** 5' coordinate per 4DN `.pairs` v1.0.0 spec
    /// (`pos_0based` for `+`, `pos_0based + ref_len - 1` for `-`; emitted 1-based as `+ 1`).
    #[inline]
    pub const fn aligned_5p(&self) -> u32 {
        if !self.aln.is_rc {
            self.aln.pos_0based
        } else {
            self.aln
                .pos_0based
                .saturating_add(self.aln.ref_len.saturating_sub(1))
        }
    }

    /// 0-based inner / 3'-most **aligned** coordinate
    /// (`pos_0based + ref_len - 1` for `+`, `pos_0based` for `-`).
    #[inline]
    pub const fn aligned_3p(&self) -> u32 {
        if !self.aln.is_rc {
            self.aln
                .pos_0based
                .saturating_add(self.aln.ref_len.saturating_sub(1))
        } else {
            self.aln.pos_0based
        }
    }

    #[inline]
    pub const fn aligned_q_len(&self) -> usize {
        self.q_end.saturating_sub(self.q_start) as usize
    }

    /// Slice `(raw_seq, raw_qual)` to this segment's aligned sub-read `[q_start..q_end]` and
    /// return a clip-stripped `ReadAlignment` so downstream `wasp_verify_single`, `TrackedSiteIndex`,
    /// `collect_single_var_obs`, and `StrProfilerIndex` operate strictly on the aligned segment
    /// (with `end_dist` accurately measuring distance to the ligation junction!).
    pub fn subslice_for_downstream<'a>(
        &self,
        raw_seq: &'a [u8],
        raw_qual: &'a [u8],
    ) -> (&'a [u8], &'a [u8], ReadAlignment) {
        let s = (self.q_start as usize).min(raw_seq.len());
        let e = (self.q_end as usize).min(raw_seq.len()).max(s);
        let sub_seq = &raw_seq[s..e];
        let qs = s.min(raw_qual.len());
        let qe = e.min(raw_qual.len()).max(qs);
        let sub_qual = &raw_qual[qs..qe];

        let mut stripped_cigar: SmallVec<[CigarOp; 8]> = SmallVec::new();
        for &op in &self.aln.cigar {
            if !matches!(op, CigarOp::SoftClip(_)) {
                stripped_cigar.push(op);
            }
        }
        let mut sub_aln = self.aln.clone();
        sub_aln.left_clip = 0;
        sub_aln.right_clip = 0;
        sub_aln.cigar = stripped_cigar;
        (sub_seq, sub_qual, sub_aln)
    }
}

/// One resolved raw ligation contact before upper-triangular canonicalization and dedup.
#[derive(Clone, Debug)]
pub struct ResolvedHicContact {
    pub seg1_from_r1: bool,
    pub seg1_idx: u8,
    pub seg2_from_r1: bool,
    pub seg2_idx: u8,
    pub pair_type: PairType,
    /// True if this contact is a short linear unligated `FR` fragment (`cis`, `+-`, `<= max_molecule_size`).
    pub is_short_fr: bool,
    /// True for single-end chimeric pairs where `seg2` was sequenced on the same strand as `seg1`
    /// and must have its strand flipped (`!seg2.aln.is_rc`) to match paired-end 4DN `pair` orientation.
    pub flip_seg2_strand: bool,
}

/// Complete walk-resolution output for one Hi-C / Micro-C / HiChIP read pair.
#[derive(Clone, Debug)]
pub struct HicPairOutcome {
    pub r1_segs: SmallVec<[HicSegment; 4]>,
    pub r2_segs: SmallVec<[HicSegment; 4]>,
    /// Primary classification for QC pair-type tallies (`UU`, `UR`, `RU`, `WW`, `MU`, `UM`, `MM`, `NU`, `UN`, `NN`).
    pub qc_pair_type: PairType,
    /// Emittable contacts (`0` for `NU`/`UN`/`NN`/`Mask`-ed `WW`; `1` for `5unique`/`5any`; `>= 1` for `all`).
    pub contacts: SmallVec<[ResolvedHicContact; 4]>,
}

const HIC_DIAG_BIAS: i64 = 65_536;

#[inline(always)]
fn pack_hic_hit(is_rc: bool, diag: i64, qpos: u16, wt: u32) -> u64 {
    let rc_bit = (is_rc as u64) << 63;
    let biased_diag = ((diag + HIC_DIAG_BIAS).max(0) as u64) & 0x3_FFFF_FFFF;
    let q = (qpos as u64) & 0x3FFF;
    let w = (wt as u64) & 0x7FFF;
    rc_bit | (biased_diag << 29) | (q << 15) | w
}

#[inline(always)]
fn unpack_hic_hit(v: u64) -> (bool, i64, u16, u32) {
    let is_rc = (v >> 63) != 0;
    let diag = (((v >> 29) & 0x3_FFFF_FFFF) as i64) - HIC_DIAG_BIAS;
    let qpos = ((v >> 15) & 0x3FFF) as u16;
    let wt = (v & 0x7FFF) as u32;
    (is_rc, diag, qpos, wt)
}

#[derive(Copy, Clone, Default)]
struct RawHicCluster {
    weight: u32,
    best_d: i64,
    best_g: u32,
    is_rc: bool,
}

#[inline]
fn insert_top5(arr: &mut [RawHicCluster; 5], len: &mut usize, cand: RawHicCluster) {
    #[inline(always)]
    fn better(a: &RawHicCluster, b: &RawHicCluster) -> bool {
        a.weight > b.weight
            || (a.weight == b.weight && (a.best_d, a.is_rc) < (b.best_d, b.is_rc))
    }
    if *len == 5 && !better(&cand, &arr[4]) {
        return;
    }
    let mut pos = (*len).min(4);
    if *len < 5 {
        *len += 1;
    }
    while pos > 0 && better(&cand, &arr[pos - 1]) {
        arr[pos] = arr[pos - 1];
        pos -= 1;
    }
    arr[pos] = cand;
}

/// Reusable per-thread scratch space for chimeric Hi-C alignment (zero per-read heap allocations).
pub struct HicAlignScratch {
    mins: Vec<Minimizer>,
    /// Packed 8-byte `(is_rc[63], biased_diag[29..62], qpos[15..28], weight[0..14])` hits.
    raw_hits: Vec<u64>,
    fwd: Vec<u8>,
    rc: Vec<u8>,
    fwd_2b: Vec<u64>,
    rc_2b: Vec<u64>,
    ref_buf: Vec<u8>,
    gotoh: GotohScratch,
    tail_scratch: AlignScratch,
}

#[derive(Copy, Clone, Debug)]
struct HicSeedCluster {
    chrom_id: u32,
    est_start: i64,
    is_rc: bool,
    weight: u32,
}

impl HicAlignScratch {
    pub fn new() -> Self {
        Self {
            mins: Vec::with_capacity(64),
            raw_hits: Vec::with_capacity(512),
            fwd: Vec::with_capacity(256),
            rc: Vec::with_capacity(256),
            fwd_2b: Vec::with_capacity(8),
            rc_2b: Vec::with_capacity(8),
            ref_buf: Vec::with_capacity(512),
            gotoh: GotohScratch::new(),
            tail_scratch: AlignScratch::new(),
        }
    }
}

impl Default for HicAlignScratch {
    fn default() -> Self {
        Self::new()
    }
}

/// Map `(left_clip, right_clip, is_rc, read_len)` back to original 5'->3' read interval `[q_start, q_end)`.
#[inline]
fn original_q_interval(left_clip: u16, right_clip: u16, is_rc: bool, read_len: usize) -> (u16, u16) {
    let rl = read_len as u16;
    if !is_rc {
        let qs = left_clip.min(rl);
        let qe = rl.saturating_sub(right_clip).max(qs);
        (qs, qe)
    } else {
        let qs = right_clip.min(rl);
        let qe = rl.saturating_sub(left_clip).max(qs);
        (qs, qe)
    }
}

#[inline]
fn query_overlap(a_s: u16, a_e: u16, b_s: u16, b_e: u16) -> u16 {
    let s = a_s.max(b_s);
    let e = a_e.min(b_e);
    e.saturating_sub(s)
}

/// Align a single Hi-C / Micro-C / HiChIP mate (`seq`), returning 0..=4 disjoint segments
/// ordered from 5' to 3' along `seq`.
pub fn align_hic_mate(
    didx: &MmapDidx,
    seq: &[u8],
    cfg: &AlignConfig,
    hic_min_mapq: u8,
    sc: &mut HicAlignScratch,
) -> SmallVec<[HicSegment; 4]> {
    let mut out = SmallVec::new();
    let read_len = seq.len();
    if read_len < HIC_MIN_SEG_LEN {
        return out;
    }

    let hdr = didx.header();
    let k = hdr.minimizer_k as usize;
    let w = hdr.minimizer_w as usize;
    let hbits = hdr.hash_bits as u32;

    sc.fwd.clear();
    sc.rc.clear();
    append_normalized(seq, &mut sc.fwd);

    sc.mins.clear();
    for_each_minimizer(&sc.fwd, k, w, hbits, |m| sc.mins.push(m));
    if sc.mins.is_empty() {
        return out;
    }

    // --- Stage 1: 2-Batch Strided MLP Zero-Postings Tier-1 Singleton Fast Path (~75-85% of mates) ---
    // Batch 1 probes 8 evenly strided minimizers in ONE parallel `lookup_batch` wave; if `cnt >= 3`
    // spanning `>= k` bp resolves cleanly via Tier-1 ungapped 2-bit check, skip Batch 2 completely!
    // Otherwise Batch 2 probes all remaining unprobed minimizers in parallel (zero double-probes!).
    let n_mins = sc.mins.len();
    let mut cached_hits: SmallVec<[Option<drongo_index::MinimizerHits<'_>>; 64]> = SmallVec::new();
    cached_hits.resize(n_mins, None);
    let mut all_probed = false;
    let mut probed_mask: u64 = 0;

    let lookup_view = didx.lookup_view();

    let k_u16 = k as u16;
    let tally_best_sing = |mins: &[drongo_index::seq::Minimizer],
                           hits: &[Option<drongo_index::MinimizerHits<'_>>]|
     -> Option<(bool, i64, u32, u16)> {
        // (is_rc, diag, gpos, disjoint_cnt, last_end)
        let mut sing_slots: [(bool, i64, u32, u16, u16); 4] = [(false, 0, 0, 0, 0); 4];
        let mut sing_used = 0usize;
        for (m, h_opt) in mins.iter().zip(hits.iter()) {
            if let Some(drongo_index::MinimizerHits::Inline { global_pos, is_rc }) = *h_opt {
                let qpos = m.pos as u16;
                let read_is_rc = m.is_rc != is_rc;
                let rq = if !read_is_rc {
                    qpos as i64
                } else {
                    (read_len - k - qpos as usize) as i64
                };
                let diag = (global_pos as i64) - rq;
                let mut matched = false;
                for slot in sing_slots.iter_mut().take(sing_used) {
                    if slot.0 == read_is_rc && slot.1 == diag {
                        if qpos >= slot.4 {
                            slot.3 = slot.3.saturating_add(1);
                            slot.4 = qpos.saturating_add(k_u16);
                        }
                        matched = true;
                        break;
                    }
                }
                if !matched && sing_used < 4 {
                    sing_slots[sing_used] =
                        (read_is_rc, diag, global_pos, 1, qpos.saturating_add(k_u16));
                    sing_used += 1;
                }
            }
        }
        let mut best: Option<(bool, i64, u32, u16)> = None;
        for &(is_rc, diag, gpos, dcnt, _) in sing_slots.iter().take(sing_used) {
            if dcnt >= 3 && best.is_none_or(|b| dcnt > b.3) {
                best = Some((is_rc, diag, gpos, dcnt));
            }
        }
        best
    };

    #[inline]
    fn finish_batch2<'a>(
        lookup_view: &drongo_index::DidxLookupView<'a>,
        mins: &[drongo_index::seq::Minimizer],
        cached: &mut [Option<drongo_index::MinimizerHits<'a>>],
        mask: u64,
    ) {
        let mut b2_idxs = [0usize; 64];
        let mut b2_hashes = [0u64; 64];
        let mut b2_len = 0usize;
        for (idx, m) in mins.iter().enumerate() {
            if (mask & (1u64 << idx)) == 0 {
                b2_idxs[b2_len] = idx;
                b2_hashes[b2_len] = m.hash;
                b2_len += 1;
            }
        }
        if b2_len > 0 {
            let mut b2_hits: [Option<drongo_index::MinimizerHits<'a>>; 64] = [None; 64];
            lookup_view.lookup_batch(&b2_hashes[..b2_len], &mut b2_hits[..b2_len]);
            for j in 0..b2_len {
                cached[b2_idxs[j]] = b2_hits[j];
            }
        }
    }

    let best_sing = if n_mins > 8 && n_mins <= 64 {
        let mut b1_idxs = [0usize; 8];
        let mut b1_hashes = [0u64; 8];
        for j in 0..8 {
            let idx = (j * (n_mins - 1)) / 7;
            b1_idxs[j] = idx;
            b1_hashes[j] = sc.mins[idx].hash;
            probed_mask |= 1u64 << idx;
        }
        let mut b1_hits: [Option<drongo_index::MinimizerHits<'_>>; 8] = [None; 8];
        lookup_view.lookup_batch(&b1_hashes, &mut b1_hits);
        // (is_rc, diag, gpos, disjoint_cnt, last_end)
        let mut sing_slots: [(bool, i64, u32, u16, u16); 4] = [(false, 0, 0, 0, 0); 4];
        let mut sing_used = 0usize;
        for j in 0..8 {
            let idx = b1_idxs[j];
            let h_opt = b1_hits[j];
            cached_hits[idx] = h_opt;
            if let Some(drongo_index::MinimizerHits::Inline { global_pos, is_rc }) = h_opt {
                let m = sc.mins[idx];
                let qpos = m.pos as u16;
                let read_is_rc = m.is_rc != is_rc;
                let rq = if !read_is_rc {
                    qpos as i64
                } else {
                    (read_len - k - qpos as usize) as i64
                };
                let diag = (global_pos as i64) - rq;
                let mut matched = false;
                for slot in sing_slots.iter_mut().take(sing_used) {
                    if slot.0 == read_is_rc && slot.1 == diag {
                        if qpos >= slot.4 {
                            slot.3 = slot.3.saturating_add(1);
                            slot.4 = qpos.saturating_add(k_u16);
                        }
                        matched = true;
                        break;
                    }
                }
                if !matched && sing_used < 4 {
                    sing_slots[sing_used] =
                        (read_is_rc, diag, global_pos, 1, qpos.saturating_add(k_u16));
                    sing_used += 1;
                }
            }
        }
        let mut b1_best: Option<(bool, i64, u32, u16)> = None;
        for &(is_rc, diag, gpos, dcnt, _) in sing_slots.iter().take(sing_used) {
            if dcnt >= 3 && b1_best.is_none_or(|b| dcnt > b.3) {
                b1_best = Some((is_rc, diag, gpos, dcnt));
            }
        }
        if b1_best.is_some() {
            b1_best
        } else {
            finish_batch2(&lookup_view, &sc.mins, &mut cached_hits, probed_mask);
            all_probed = true;
            tally_best_sing(&sc.mins, &cached_hits)
        }
    } else {
        let mut hashes: SmallVec<[u64; 64]> = SmallVec::with_capacity(n_mins);
        for m in &sc.mins {
            hashes.push(m.hash);
        }
        lookup_view.lookup_batch(&hashes, &mut cached_hits);
        all_probed = true;
        tally_best_sing(&sc.mins, &cached_hits)
    };
    if let Some((sing_best_rc, sing_best_diag, sing_best_gpos, mut disjoint_cnt)) = best_sing {
        if let Some((cid, _)) = didx.resolve_global_pos(sing_best_gpos) {
            let c = &didx.chroms()[cid as usize];
            let local_start = sing_best_diag - (c.global_offset as i64);
            if local_start >= 0 && (local_start as u32) < c.length {
                // Lazy 2-bit packing (only pack the winning strand!)
                let (has_n, q_2b) = if !sing_best_rc {
                    let hn = pack_query_2bit(&sc.fwd, &mut sc.fwd_2b);
                    (hn, &sc.fwd_2b)
                } else {
                    append_revcomp_normalized(seq, &mut sc.rc);
                    let hn = pack_query_2bit(&sc.rc, &mut sc.rc_2b);
                    (hn, &sc.rc_2b)
                };
                if let Some(hit) = try_tier1_ungapped_2bit(
                    didx,
                    cid,
                    local_start as u32,
                    q_2b,
                    read_len,
                    has_n,
                    cfg,
                ) {
                    // Exact pigeonhole bound (matching `mapper.rs` Stage 0b):
                    // `disjoint >= 3 + hit.mismatches` proves `margin >= 6 * 3 = 18` against any
                    // 2-copy paralog; if Batch-1 stopped early, finish Batch-2 to recount disjoint.
                    let needed = 3u16.saturating_add(hit.mismatches);
                    if disjoint_cnt < needed && !all_probed {
                        finish_batch2(&lookup_view, &sc.mins, &mut cached_hits, probed_mask);
                        all_probed = true;
                        let mut full_disjoint = 0u16;
                        let mut last_end = 0u16;
                        for (m, h_opt) in sc.mins.iter().zip(cached_hits.iter()) {
                            if let Some(drongo_index::MinimizerHits::Inline { global_pos, is_rc }) =
                                *h_opt
                            {
                                let read_is_rc = m.is_rc != is_rc;
                                if read_is_rc == sing_best_rc {
                                    let qpos = m.pos as u16;
                                    let rq = if !read_is_rc {
                                        qpos as i64
                                    } else {
                                        (read_len - k - qpos as usize) as i64
                                    };
                                    let diag = (global_pos as i64) - rq;
                                    if diag == sing_best_diag && qpos >= last_end {
                                        full_disjoint = full_disjoint.saturating_add(1);
                                        last_end = qpos.saturating_add(k_u16);
                                    }
                                }
                            }
                        }
                        disjoint_cnt = full_disjoint;
                    }
                    if disjoint_cnt >= needed {
                        let max_possible = (read_len as i32) * cfg.match_score;
                        let mq = compute_mapq(hit.score, 0, max_possible, 1);
                        let aln = ReadAlignment {
                            chrom_id: cid,
                            pos_0based: hit.ref_start as u32,
                            ref_len: hit.ref_len as u32,
                            is_rc: sing_best_rc,
                            score: hit.score,
                            second_best_score: 0,
                            mapq: mq,
                            mismatches: hit.mismatches,
                            indels: 0,
                            left_clip: 0,
                            right_clip: 0,
                            cigar: hit.cigar,
                        };
                        out.push(HicSegment {
                            aln,
                            q_start: 0,
                            q_end: read_len as u16,
                            is_unique: mq >= hic_min_mapq,
                        });
                        return out;
                    }
                }
            }
        }
    }

    // --- Stage 2: Multi-segment / chimeric / repeat-bearing read path ---
    if !all_probed {
        finish_batch2(&lookup_view, &sc.mins, &mut cached_hits, probed_mask);
    }
    if sc.rc.is_empty() {
        append_revcomp_normalized(seq, &mut sc.rc);
    }

    // Per-minimizer status: `0 = absent (None)`, `1 = truncated / high-occ`, `2 = active non-truncated seed`
    let mut min_status: SmallVec<[u8; 64]> = SmallVec::with_capacity(sc.mins.len());
    sc.raw_hits.clear();

    const PASS_A_OCC: usize = 32;
    let mid_q = (read_len / 2) as u16;
    let half_k = (k / 2) as u16;
    let mut left_low_occ = 0u16;
    let mut right_low_occ = 0u16;
    let mut has_high_occ_left = false;
    let mut has_high_occ_right = false;

    for (m, &h_opt) in sc.mins.iter().zip(cached_hits.iter()) {
        let Some(hits) = h_opt else {
            min_status.push(0);
            continue;
        };
        let occ = hits.len();
        if hits.is_truncated() || occ == 0 || occ > cfg.max_seed_occ {
            min_status.push(1);
            continue;
        }
        min_status.push(2);
        let qpos = m.pos as u16;
        let is_left = qpos.saturating_add(half_k) < mid_q;
        if occ <= PASS_A_OCC {
            if is_left {
                left_low_occ += 1;
            } else {
                right_low_occ += 1;
            }
            let wt = if occ == 1 {
                100
            } else {
                (100u32 / (occ as u32)).max(4)
            };
            let fwd_rq = qpos as i64;
            let rc_rq = (read_len - k - qpos as usize) as i64;
            hits.for_each(|gpos, ref_rc| {
                let is_rc = m.is_rc != ref_rc;
                let diag = (gpos as i64) - if !is_rc { fwd_rq } else { rc_rq };
                sc.raw_hits.push(pack_hic_hit(is_rc, diag, qpos, wt));
            });
        } else if is_left {
            has_high_occ_left = true;
        } else {
            has_high_occ_right = true;
        }
    }

    // Pass-B: only expand higher-occ seeds (`PASS_A_OCC < occ <= max_seed_occ`) for a query half
    // that has `< 2` low-occ seeds (preserves chimeric repeat-half rescue without dumping 500+
    // repeat hits into `raw_hits` on well-anchored reads!).
    let need_left_b = left_low_occ < 2 && has_high_occ_left;
    let need_right_b = right_low_occ < 2 && has_high_occ_right;
    if need_left_b || need_right_b {
        for (m, &h_opt) in sc.mins.iter().zip(cached_hits.iter()) {
            let qpos = m.pos as u16;
            let is_left = qpos.saturating_add(half_k) < mid_q;
            if (is_left && !need_left_b) || (!is_left && !need_right_b) {
                continue;
            }
            if let Some(hits) = h_opt {
                let occ = hits.len();
                if occ > PASS_A_OCC && occ <= cfg.max_seed_occ {
                    let wt = (100u32 / (occ as u32)).max(1);
                    let fwd_rq = qpos as i64;
                    let rc_rq = (read_len - k - qpos as usize) as i64;
                    hits.for_each(|gpos, ref_rc| {
                        let is_rc = m.is_rc != ref_rc;
                        let diag = (gpos as i64) - if !is_rc { fwd_rq } else { rc_rq };
                        sc.raw_hits.push(pack_hic_hit(is_rc, diag, qpos, wt));
                    });
                }
            }
        }
    }

    if sc.raw_hits.is_empty() {
        return out;
    }

    // Sort packed 8-byte `u64` hits directly in registers and keep ONLY top-5 left + top-5 right
    // clusters inline (eliminating genome-wide `HicSeedCluster` sorting and `resolve_global_pos`
    // calls on 99% of noise clusters!).
    sc.raw_hits.sort_unstable();
    let mut top_left = [RawHicCluster::default(); 5];
    let mut top_right = [RawHicCluster::default(); 5];
    let mut n_left_raw = 0usize;
    let mut n_right_raw = 0usize;

    let mut hi = 0usize;
    let hn = sc.raw_hits.len();
    let k_u16 = k as u16;
    let rl_u16 = read_len as u16;
    while hi < hn {
        let (is_rc, d0, q0, w0) = unpack_hic_hit(sc.raw_hits[hi]);
        let mut w_sum = w0;
        let mut best_d = d0;
        let mut best_q = q0;
        let mut best_w = w0;
        let mut prev_d = d0;
        let mut q_min = q0;
        let mut q_max = q0.saturating_add(k_u16).min(rl_u16);
        let mut hj = hi + 1;
        while hj < hn {
            let (rc_j, dj, qj, wj) = unpack_hic_hit(sc.raw_hits[hj]);
            if rc_j != is_rc || dj - prev_d > 16 {
                break;
            }
            prev_d = dj;
            w_sum += wj;
            if wj > best_w {
                best_w = wj;
                best_d = dj;
                best_q = qj;
            }
            q_min = q_min.min(qj);
            q_max = q_max.max(qj.saturating_add(k_u16).min(rl_u16));
            hj += 1;
        }
        let rq = if !is_rc {
            best_q as i64
        } else {
            (read_len - k - best_q as usize) as i64
        };
        let best_g = (best_d + rq).max(0) as u32;
        let raw_cl = RawHicCluster {
            weight: w_sum,
            best_d,
            best_g,
            is_rc,
        };
        let center = (q_min as usize + q_max as usize) / 2;
        if center < mid_q as usize {
            insert_top5(&mut top_left, &mut n_left_raw, raw_cl);
        } else {
            insert_top5(&mut top_right, &mut n_right_raw, raw_cl);
        }
        hi = hj;
    }

    if n_left_raw == 0 && n_right_raw == 0 {
        return out;
    }

    // Resolve `chrom_id` ONLY for the <=10 winning clusters, merged descending by weight!
    let mut selected_clusters: SmallVec<[HicSeedCluster; 10]> = SmallVec::new();
    let best_left_w = if n_left_raw > 0 { top_left[0].weight } else { 0 };
    let best_right_w = if n_right_raw > 0 { top_right[0].weight } else { 0 };
    let chroms = didx.chroms();
    let mut li = 0usize;
    let mut ri = 0usize;
    while (li < n_left_raw || ri < n_right_raw) && selected_clusters.len() < 10 {
        let take_left = if li >= n_left_raw {
            false
        } else if ri >= n_right_raw {
            true
        } else {
            let a = &top_left[li];
            let b = &top_right[ri];
            a.weight > b.weight || (a.weight == b.weight && (a.best_d, a.is_rc) <= (b.best_d, b.is_rc))
        };
        let (cl_raw, idx_in_half, best_half_w) = if take_left {
            let c = top_left[li];
            let idx = li;
            li += 1;
            (c, idx, best_left_w)
        } else {
            let c = top_right[ri];
            let idx = ri;
            ri += 1;
            (c, idx, best_right_w)
        };
        if idx_in_half >= 2 && cl_raw.weight * 5 < best_half_w {
            continue;
        }
        if let Some((cid, _)) = didx.resolve_global_pos(cl_raw.best_g) {
            let c_off = chroms[cid as usize].global_offset as i64;
            selected_clusters.push(HicSeedCluster {
                chrom_id: cid,
                est_start: cl_raw.best_d - c_off,
                is_rc: cl_raw.is_rc,
                weight: cl_raw.weight,
            });
        }
    }
    if selected_clusters.is_empty() {
        return out;
    }

    // Extend each selected cluster with local ungapped Kadane + banded Gotoh.
    // Early-exit once a clean full-length alignment (<= 2 mm, 0 clips) AND its top 2 runner-ups
    // have been evaluated (avoids extending trailing low-weight noise seeds!).
    let mut raw_segs: SmallVec<[HicSegment; 12]> = SmallVec::new();
    let mut full_clean_idx: Option<usize> = None;
    let mut checked_after_full = 0usize;
    for cl in selected_clusters {
        if let Some(fi) = full_clean_idx {
            if checked_after_full >= 2 && cl.weight * 3 < raw_segs[fi].aln.score.max(1) as u32 {
                break;
            }
            checked_after_full += 1;
        }
        if let Some(seg) = extend_hic_cluster(didx, cl, read_len, cfg, sc) {
            // Deduplicate identical `(chrom_id, pos_0based, is_rc)` placements
            if let Some(existing) = raw_segs.iter_mut().find(|s| {
                s.aln.chrom_id == seg.aln.chrom_id
                    && s.aln.is_rc == seg.aln.is_rc
                    && s.aln.pos_0based.abs_diff(seg.aln.pos_0based) <= 8
            }) {
                if seg.aln.score > existing.aln.score {
                    *existing = seg;
                }
            } else {
                let is_full_clean = seg.q_start == 0
                    && seg.q_end as usize == read_len
                    && seg.aln.mismatches <= 2
                    && seg.aln.indels == 0;
                if is_full_clean && full_clean_idx.is_none() {
                    full_clean_idx = Some(raw_segs.len());
                }
                raw_segs.push(seg);
            }
        }
    }

    // Calibrate MAPQ independently per segment using the segment's *own* aligned length and
    // per-segment seed truncation fraction!
    let mut calibrated: SmallVec<[HicSegment; 16]> = SmallVec::with_capacity(raw_segs.len());
    for i in 0..raw_segs.len() {
        let s = &raw_segs[i];
        let a_len = s.aligned_q_len();
        let mut best_as2 = 0i32;
        let mut near_ties = 0u32;
        for (j, other) in raw_segs.iter().enumerate() {
            if i == j {
                continue;
            }
            let ov = query_overlap(s.q_start, s.q_end, other.q_start, other.q_end) as usize;
            let min_l = a_len.min(other.aligned_q_len()).max(1);
            if ov * 2 >= min_l {
                if other.aln.score > best_as2 {
                    best_as2 = other.aln.score;
                }
                if other.aln.score >= s.aln.score - 4 {
                    near_ties += 1;
                }
            }
        }
        let max_poss = (a_len as i32) * cfg.match_score;
        let mut mq = compute_mapq(s.aln.score, best_as2, max_poss, near_ties);

        // Per-segment truncation guard on `[s.q_start, s.q_end)` counting window-disjoint (`k + w - 1`)
        // non-truncated seeds so a single SNP cannot escape via adjacent minimizer window shifts.
        let disjoint_step = (k + w.saturating_sub(1)) as u16;
        let mut seg_mins = 0u16;
        let mut seg_trunc = 0u16;
        let mut seg_non_trunc_disjoint = 0u16;
        let mut last_nt_end = 0u16;
        for (mi, m) in sc.mins.iter().enumerate() {
            let ms = m.pos as u16;
            let me = ms.saturating_add(k_u16);
            if ms >= s.q_start && me <= s.q_end {
                seg_mins = seg_mins.saturating_add(1);
                match min_status[mi] {
                    1 => seg_trunc = seg_trunc.saturating_add(1),
                    2 if ms >= last_nt_end => {
                        seg_non_trunc_disjoint = seg_non_trunc_disjoint.saturating_add(1);
                        last_nt_end = ms.saturating_add(disjoint_step);
                    }
                    _ => {}
                }
            }
        }
        if seg_mins >= 3
            && (seg_trunc as u32) * 2 >= (seg_mins as u32)
            && seg_non_trunc_disjoint <= 1
        {
            mq = mq.min(3);
        }

        let mut seg_c = s.clone();
        seg_c.aln.second_best_score = best_as2;
        seg_c.aln.mapq = mq;
        seg_c.is_unique = mq >= hic_min_mapq;
        calibrated.push(seg_c);
    }

    // Greedy non-overlapping query-interval chaining (allowing <= 12 bp junction microhomology)
    calibrated.sort_unstable_by(|a, b| {
        b.aln
            .score
            .cmp(&a.aln.score)
            .then_with(|| b.aln.mapq.cmp(&a.aln.mapq))
            .then_with(|| (a.aln.chrom_id, a.aln.pos_0based).cmp(&(b.aln.chrom_id, b.aln.pos_0based)))
    });
    const MAX_MICROHOMOLOGY: u16 = 12;
    for seg in calibrated {
        let conflicts = out.iter().any(|kept: &HicSegment| {
            query_overlap(kept.q_start, kept.q_end, seg.q_start, seg.q_end) > MAX_MICROHOMOLOGY
        });
        if !conflicts {
            out.push(seg);
            if out.len() >= 4 {
                break;
            }
        }
    }
    out.sort_unstable_by_key(|s| (s.q_start, s.q_end));

    // Clipped-tail rescue: if an unaligned 5' prefix or 3' suffix >= 25 bp remains uncovered,
    // run targeted single-read alignment on just that clipped sub-slice!
    if !out.is_empty() && out.len() < 4 {
        let mut tail_cfg = cfg.clone();
        tail_cfg.min_read_len = HIC_MIN_SEG_LEN;
        tail_cfg.min_score_frac = 0.65;

        let first_qs = out[0].q_start as usize;
        if first_qs >= HIC_MIN_SEG_LEN {
            if let SingleAlignOutcome::Mapped(mut taln) =
                align_single_read(didx, &seq[..first_qs], &tail_cfg, &mut sc.tail_scratch)
            {
                let (tqs, tqe) = original_q_interval(taln.left_clip, taln.right_clip, taln.is_rc, first_qs);
                if (tqe - tqs) as usize >= HIC_MIN_SEG_LEN {
                    // Translate clips back to full-read coordinates
                    let full_tail_after = (read_len - first_qs) as u16;
                    if !taln.is_rc {
                        taln.right_clip = taln.right_clip.saturating_add(full_tail_after);
                        if full_tail_after > 0 {
                            taln.cigar.push(CigarOp::SoftClip(full_tail_after));
                        }
                    } else {
                        taln.left_clip = taln.left_clip.saturating_add(full_tail_after);
                        if full_tail_after > 0 {
                            taln.cigar.insert(0, CigarOp::SoftClip(full_tail_after));
                        }
                    }
                    let is_u = taln.mapq >= hic_min_mapq;
                    out.push(HicSegment {
                        aln: taln,
                        q_start: tqs,
                        q_end: tqe,
                        is_unique: is_u,
                    });
                }
            }
        }

        let last_qe = out.iter().map(|s| s.q_end as usize).max().unwrap_or(0);
        if read_len.saturating_sub(last_qe) >= HIC_MIN_SEG_LEN && out.len() < 4 {
            let sub = &seq[last_qe..];
            if let SingleAlignOutcome::Mapped(mut taln) =
                align_single_read(didx, sub, &tail_cfg, &mut sc.tail_scratch)
            {
                let (tqs, tqe) = original_q_interval(taln.left_clip, taln.right_clip, taln.is_rc, sub.len());
                if (tqe - tqs) as usize >= HIC_MIN_SEG_LEN {
                    let prefix_skip = last_qe as u16;
                    if !taln.is_rc {
                        taln.left_clip = taln.left_clip.saturating_add(prefix_skip);
                        if prefix_skip > 0 {
                            taln.cigar.insert(0, CigarOp::SoftClip(prefix_skip));
                        }
                    } else {
                        taln.right_clip = taln.right_clip.saturating_add(prefix_skip);
                        if prefix_skip > 0 {
                            taln.cigar.push(CigarOp::SoftClip(prefix_skip));
                        }
                    }
                    let is_u = taln.mapq >= hic_min_mapq;
                    out.push(HicSegment {
                        aln: taln,
                        q_start: prefix_skip + tqs,
                        q_end: prefix_skip + tqe,
                        is_unique: is_u,
                    });
                }
            }
        }
        out.sort_unstable_by_key(|s| (s.q_start, s.q_end));
    }

    out
}

/// Extend one seed cluster using local ungapped Kadane + banded Gotoh for chimeric segments.
fn extend_hic_cluster(
    didx: &MmapDidx,
    cl: HicSeedCluster,
    read_len: usize,
    cfg: &AlignConfig,
    sc: &mut HicAlignScratch,
) -> Option<HicSegment> {
    let clen = didx.chroms()[cl.chrom_id as usize].length;
    let pad = (cfg.band_width as i64).max(32);
    let win_start = (cl.est_start - pad).max(0) as u32;
    let win_end = ((cl.est_start + (read_len as i64) + pad).min(clen as i64)).max(0) as u32;
    if win_end <= win_start {
        return None;
    }

    didx.unpack_chrom_seq_into(
        cl.chrom_id,
        win_start,
        (win_end - win_start) as usize,
        &mut sc.ref_buf,
    );
    let diag_in_win = (cl.est_start - (win_start as i64)) as i32;
    let q_ascii: &[u8] = if !cl.is_rc { &sc.fwd } else { &sc.rc };

    let ug_hit = extend_ungapped_ascii(q_ascii, &sc.ref_buf, diag_in_win, cfg);
    let hit: LinearHit = if let Some(ref u) = ug_hit {
        // Fast path: clean 0-2 mismatch full OR cleanly end-anchored chimeric half skips Gotoh!
        // Under `--platform ultima` (`require_gotoh_on_clips`), only truly 0-clip full-length
        // ungapped hits skip Gotoh so internal homopolymer indels are always bridged cleanly.
        let end_anchored = u.left_clip == 0 || u.right_clip == 0;
        let allow_ungapped_fast = if cfg.require_gotoh_on_clips {
            u.left_clip == 0 && u.right_clip == 0
        } else {
            end_anchored
        };
        if u.mismatches <= 2 && allow_ungapped_fast && u.score >= HIC_MIN_SEG_SCORE {
            u.clone()
        } else {
            let fast_min = if u.left_clip > 0 || u.right_clip > 0 {
                HIC_MIN_SEG_SCORE.max(u.score)
            } else {
                HIC_MIN_SEG_SCORE.max(u.score + 1)
            };
            let fast = extend_banded_gotoh(
                q_ascii,
                &sc.ref_buf,
                diag_in_win,
                false,
                false,
                fast_min,
                cfg,
                &mut sc.gotoh,
            );
            let mut best = match fast {
                Some(g) if g.score >= u.score => g,
                _ => u.clone(),
            };
            // Pre-screen wide ±24 Gotoh with SCORE_ONLY before spending traceback memory/CPU
            let max_poss = (read_len as i32) * cfg.match_score;
            if best.mismatches >= 4 && best.indels == 0 && best.score < max_poss - 24 {
                let wide_min = HIC_MIN_SEG_SCORE.max(best.score + 1);
                if let Some(wide_sc) = extend_banded_gotoh(
                    q_ascii,
                    &sc.ref_buf,
                    diag_in_win,
                    true,
                    true,
                    wide_min,
                    cfg,
                    &mut sc.gotoh,
                ) {
                    if wide_sc.score > best.score {
                        if !wide_sc.cigar.is_empty() {
                            best = wide_sc;
                        } else if let Some(wide) = extend_banded_gotoh(
                            q_ascii,
                            &sc.ref_buf,
                            diag_in_win,
                            true,
                            false,
                            wide_min,
                            cfg,
                            &mut sc.gotoh,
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
    } else if cl.weight >= 80 {
        // Only spend Gotoh DP when ungapped extension failed if the cluster has real seed support!
        extend_banded_gotoh(
            q_ascii,
            &sc.ref_buf,
            diag_in_win,
            false,
            false,
            HIC_MIN_SEG_SCORE,
            cfg,
            &mut sc.gotoh,
        )?
    } else {
        return None;
    };

    let (q_start, q_end) = original_q_interval(hit.left_clip, hit.right_clip, cl.is_rc, read_len);
    let aligned_len = q_end.saturating_sub(q_start) as usize;
    if aligned_len < HIC_MIN_SEG_LEN || hit.score < HIC_MIN_SEG_SCORE {
        return None;
    }
    let clips_paid = (i32::from(hit.left_clip > 0) + i32::from(hit.right_clip > 0)) * (-cfg.clip_penalty);
    if hit.score + clips_paid < HIC_MIN_UNPENALIZED_SEG_SCORE {
        return None;
    }

    Some(HicSegment {
        aln: ReadAlignment {
            chrom_id: cl.chrom_id,
            pos_0based: win_start + (hit.ref_start as u32),
            ref_len: hit.ref_len as u32,
            is_rc: cl.is_rc,
            score: hit.score,
            second_best_score: 0,
            mapq: 0,
            mismatches: hit.mismatches,
            indels: hit.indels,
            left_clip: hit.left_clip,
            right_clip: hit.right_clip,
            cigar: hit.cigar,
        },
        q_start,
        q_end,
        is_unique: false,
    })
}

/// Check if two segments `a` and `b` form a convergent linear `FR` DNA molecule end within
/// `max_molecule_size` bp (exact `pairtools` 3-segment rescue criterion).
#[inline]
pub fn is_linear_fr_bridge(a: &HicSegment, b: &HicSegment, max_molecule_size: u32) -> bool {
    if a.aln.chrom_id != b.aln.chrom_id || a.aln.is_rc == b.aln.is_rc {
        return false;
    }
    let (fwd, rev) = if !a.aln.is_rc { (a, b) } else { (b, a) };
    let fwd_5p = fwd.aligned_5p();
    let rev_5p = rev.aligned_5p();
    // Convergent `FR`: `+` anchor <= `-` anchor (allowing tiny <= 10 bp read-through dovetail)
    rev_5p.saturating_add(10) >= fwd_5p && rev_5p.saturating_sub(fwd_5p) <= max_molecule_size
}

#[inline]
fn query_gap_between(prev: &HicSegment, next: &HicSegment) -> u16 {
    next.q_start.abs_diff(prev.q_end)
}

/// Check if two adjacent segments `(a, b)` on a single-end read represent a collinear internal
/// indel/homopolymer break on the SAME contiguous DNA fragment (not a 3D ligation junction).
#[inline]
pub fn is_collinear_indel_break(a: &HicSegment, b: &HicSegment) -> bool {
    if a.aln.chrom_id != b.aln.chrom_id || a.aln.is_rc != b.aln.is_rc {
        return false;
    }
    let ref_delta = if !a.aln.is_rc {
        (b.aligned_5p() as i64) - (a.aligned_3p() as i64)
    } else {
        (a.aligned_3p() as i64) - (b.aligned_5p() as i64)
    };
    let q_gap = b.q_start.abs_diff(a.q_end);
    (-30..=50).contains(&ref_delta) && q_gap <= 50
}

/// Collapse collinear same-strand indel breaks along a single-end read (keeping the higher-scoring
/// segment) so large unbridged indels never masquerade as ultra-short cis ligation contacts.
fn collapse_collinear_se_segments(segs: SmallVec<[HicSegment; 4]>) -> SmallVec<[HicSegment; 4]> {
    if segs.len() <= 1 {
        return segs;
    }
    let mut out: SmallVec<[HicSegment; 4]> = SmallVec::with_capacity(segs.len());
    for seg in segs {
        if let Some(prev) = out.last_mut() {
            if is_collinear_indel_break(prev, &seg) {
                if seg.aln.score > prev.aln.score
                    || (seg.aln.score == prev.aln.score && seg.aln.mapq > prev.aln.mapq)
                {
                    *prev = seg;
                }
                continue;
            }
        }
        out.push(seg);
    }
    out
}

/// Check if two single-end chimeric segments `(a, b)` (where `b`'s strand is flipped in 4DN `pair`
/// orientation) form a short linear convergent `FR` (`+-`) DNA molecule within `max_molecule_size`.
#[inline]
pub fn is_linear_fr_bridge_se(a: &HicSegment, b: &HicSegment, max_molecule_size: u32) -> bool {
    if a.aln.chrom_id != b.aln.chrom_id || a.aln.is_rc != b.aln.is_rc {
        return false;
    }
    if !a.aln.is_rc {
        let lo = a.aligned_5p();
        let hi = b.aligned_3p();
        hi.saturating_add(10) >= lo && hi.saturating_sub(lo) <= max_molecule_size
    } else {
        let hi = a.aligned_5p();
        let lo = b.aligned_3p();
        hi.saturating_add(10) >= lo && hi.saturating_sub(lo) <= max_molecule_size
    }
}

/// Align a single-end chimeric Hi-C / Micro-C / HiChIP read (e.g., Ultima Genomics UG 100
/// intact Hi-C / Micro-C) and resolve 4DN / `pairtools parse2 --single-end` contacts.
pub fn align_hic_single(
    didx: &MmapDidx,
    seq: &[u8],
    cfg: &AlignConfig,
    walks_policy: WalksPolicy,
    hic_min_mapq: u8,
    sc: &mut HicAlignScratch,
) -> HicPairOutcome {
    let segs = align_hic_mate(didx, seq, cfg, hic_min_mapq, sc);
    resolve_hic_single_walk(
        segs,
        walks_policy,
        DEFAULT_HIC_MAX_MOLECULE_SIZE,
        DEFAULT_HIC_MAX_INTER_ALIGN_GAP,
    )
}

/// Pure single-end chimeric walk resolution (`pairtools parse2 --single-end --report-orientation pair`).
/// Adjacent ligation segments `(seg_a, seg_b)` emit with `flip_seg2_strand = true` so forward and
/// reverse-complement reads of the same ligated molecule produce identical canonical 4DN contacts.
pub fn resolve_hic_single_walk(
    r1_segs: SmallVec<[HicSegment; 4]>,
    walks_policy: WalksPolicy,
    max_molecule_size: u32,
    _max_inter_align_gap: u16,
) -> HicPairOutcome {
    let segs = collapse_collinear_se_segments(r1_segs);
    let mut contacts: SmallVec<[ResolvedHicContact; 4]> = SmallVec::new();
    let empty_r2: SmallVec<[HicSegment; 4]> = SmallVec::new();

    // 1. Unmapped (`NN`) or single linear unligated segment (`UN` if unique, else `NN`)
    if segs.is_empty() {
        return HicPairOutcome {
            r1_segs: segs,
            r2_segs: empty_r2,
            qc_pair_type: PairType::NN,
            contacts,
        };
    }
    if segs.len() == 1 {
        let pt = if segs[0].is_unique {
            PairType::UN
        } else {
            PairType::NN
        };
        return HicPairOutcome {
            r1_segs: segs,
            r2_segs: empty_r2,
            qc_pair_type: pt,
            contacts,
        };
    }

    // 2. Standard 2-segment chimeric single-end ligation read (`seg[0] -> junction -> seg[1]`)
    if segs.len() == 2 {
        let pt = match (segs[0].is_unique, segs[1].is_unique) {
            (true, true) => PairType::UU,
            (false, true) => PairType::MU,
            (true, false) => PairType::UM,
            (false, false) => PairType::MM,
        };
        if pt == PairType::UU || walks_policy == WalksPolicy::FiveAny {
            contacts.push(ResolvedHicContact {
                seg1_from_r1: true,
                seg1_idx: 0,
                seg2_from_r1: true,
                seg2_idx: 1,
                pair_type: pt,
                is_short_fr: is_linear_fr_bridge_se(&segs[0], &segs[1], max_molecule_size),
                flip_seg2_strand: true,
            });
        }
        return HicPairOutcome {
            r1_segs: segs,
            r2_segs: empty_r2,
            qc_pair_type: pt,
            contacts,
        };
    }

    // 3. Multi-way single-end walk (`3..=4` segments on one read)
    match walks_policy {
        WalksPolicy::Mask => HicPairOutcome {
            r1_segs: segs,
            r2_segs: empty_r2,
            qc_pair_type: PairType::WW,
            contacts,
        },
        WalksPolicy::FiveUnique => {
            let mut uniq: SmallVec<[usize; 4]> = SmallVec::new();
            for (i, s) in segs.iter().enumerate() {
                if s.is_unique {
                    uniq.push(i);
                }
            }
            let pt = if uniq.len() >= 2 {
                let i1 = uniq[0];
                let i2 = uniq[1];
                contacts.push(ResolvedHicContact {
                    seg1_from_r1: true,
                    seg1_idx: i1 as u8,
                    seg2_from_r1: true,
                    seg2_idx: i2 as u8,
                    pair_type: PairType::UU,
                    is_short_fr: is_linear_fr_bridge_se(&segs[i1], &segs[i2], max_molecule_size),
                    flip_seg2_strand: true,
                });
                PairType::UU
            } else if uniq.len() == 1 {
                if uniq[0] == 0 {
                    PairType::UM
                } else {
                    PairType::MU
                }
            } else {
                PairType::MM
            };
            HicPairOutcome {
                r1_segs: segs,
                r2_segs: empty_r2,
                qc_pair_type: pt,
                contacts,
            }
        }
        WalksPolicy::FiveAny => {
            let pt = match (segs[0].is_unique, segs[1].is_unique) {
                (true, true) => PairType::UU,
                (false, true) => PairType::MU,
                (true, false) => PairType::UM,
                (false, false) => PairType::MM,
            };
            contacts.push(ResolvedHicContact {
                seg1_from_r1: true,
                seg1_idx: 0,
                seg2_from_r1: true,
                seg2_idx: 1,
                pair_type: pt,
                is_short_fr: is_linear_fr_bridge_se(&segs[0], &segs[1], max_molecule_size),
                flip_seg2_strand: true,
            });
            HicPairOutcome {
                r1_segs: segs,
                r2_segs: empty_r2,
                qc_pair_type: pt,
                contacts,
            }
        }
        WalksPolicy::All => {
            let mut uniq: SmallVec<[usize; 4]> = SmallVec::new();
            for (i, s) in segs.iter().enumerate() {
                if s.is_unique {
                    uniq.push(i);
                }
            }
            for w in uniq.windows(2) {
                let i1 = w[0];
                let i2 = w[1];
                contacts.push(ResolvedHicContact {
                    seg1_from_r1: true,
                    seg1_idx: i1 as u8,
                    seg2_from_r1: true,
                    seg2_idx: i2 as u8,
                    pair_type: PairType::WW,
                    is_short_fr: is_linear_fr_bridge_se(&segs[i1], &segs[i2], max_molecule_size),
                    flip_seg2_strand: true,
                });
            }
            let qc_pt = if contacts.is_empty() {
                PairType::MM
            } else {
                PairType::WW
            };
            HicPairOutcome {
                r1_segs: segs,
                r2_segs: empty_r2,
                qc_pair_type: qc_pt,
                contacts,
            }
        }
    }
}

/// Align a paired-end Hi-C / Micro-C / HiChIP read pair and resolve walks according to
/// 4DN / `pairtools` semantics (`5unique`, `5any`, `all`, `mask`).
pub fn align_hic_pair(
    didx: &MmapDidx,
    r1_seq: &[u8],
    r2_seq: &[u8],
    cfg: &AlignConfig,
    walks_policy: WalksPolicy,
    hic_min_mapq: u8,
    sc: &mut HicAlignScratch,
) -> HicPairOutcome {
    let r1_segs = align_hic_mate(didx, r1_seq, cfg, hic_min_mapq, sc);
    let r2_segs = align_hic_mate(didx, r2_seq, cfg, hic_min_mapq, sc);
    resolve_hic_walk(
        r1_segs,
        r2_segs,
        walks_policy,
        DEFAULT_HIC_MAX_MOLECULE_SIZE,
        DEFAULT_HIC_MAX_INTER_ALIGN_GAP,
    )
}

/// Pure walk-resolution logic (separated for clean unit testing on synthetic segment walks).
pub fn resolve_hic_walk(
    r1_segs: SmallVec<[HicSegment; 4]>,
    r2_segs: SmallVec<[HicSegment; 4]>,
    walks_policy: WalksPolicy,
    max_molecule_size: u32,
    max_inter_align_gap: u16,
) -> HicPairOutcome {
    let mut contacts: SmallVec<[ResolvedHicContact; 4]> = SmallVec::new();

    // 1. Unmapped on one or both sides (`NN`, `NU`, `UN`, `NM`/`MN` bucketed into `NU`/`UN`)
    if r1_segs.is_empty() && r2_segs.is_empty() {
        return HicPairOutcome {
            r1_segs,
            r2_segs,
            qc_pair_type: PairType::NN,
            contacts,
        };
    }
    if r1_segs.is_empty() {
        return HicPairOutcome {
            r1_segs,
            r2_segs,
            qc_pair_type: PairType::NU,
            contacts,
        };
    }
    if r2_segs.is_empty() {
        return HicPairOutcome {
            r1_segs,
            r2_segs,
            qc_pair_type: PairType::UN,
            contacts,
        };
    }

    // 2. Standard 2-segment linear/non-chimeric pair (most common case!)
    if r1_segs.len() == 1 && r2_segs.len() == 1 {
        let u1 = r1_segs[0].is_unique;
        let u2 = r2_segs[0].is_unique;
        let pt = match (u1, u2) {
            (true, true) => PairType::UU,
            (false, true) => PairType::MU,
            (true, false) => PairType::UM,
            (false, false) => PairType::MM,
        };
        let emit = pt == PairType::UU || walks_policy == WalksPolicy::FiveAny;
        if emit {
            contacts.push(ResolvedHicContact {
                seg1_from_r1: true,
                seg1_idx: 0,
                seg2_from_r1: false,
                seg2_idx: 0,
                pair_type: pt,
                is_short_fr: is_linear_fr_bridge(&r1_segs[0], &r2_segs[0], max_molecule_size),
                flip_seg2_strand: false,
            });
        }
        return HicPairOutcome {
            r1_segs,
            r2_segs,
            qc_pair_type: pt,
            contacts,
        };
    }

    // 3. 3-segment single-ligation rescue (`pairtools` exact convention):
    //    - R1 = [A, B], R2 = [C], B & C form linear FR <= 750 bp -> `RU` (R1 split rescued!)
    //    - R1 = [A], R2 = [C, D], A & D form linear FR <= 750 bp -> `UR` (R2 split rescued!)
    if r1_segs.len() == 2 && r2_segs.len() == 1 {
        let a = &r1_segs[0];
        let b = &r1_segs[1];
        let c = &r2_segs[0];
        if a.is_unique
            && b.is_unique
            && c.is_unique
            && query_gap_between(a, b) <= max_inter_align_gap
            && is_linear_fr_bridge(b, c, max_molecule_size)
        {
            contacts.push(ResolvedHicContact {
                seg1_from_r1: true,
                seg1_idx: 0,
                seg2_from_r1: false,
                seg2_idx: 0,
                pair_type: PairType::RU,
                is_short_fr: is_linear_fr_bridge(a, c, max_molecule_size),
                flip_seg2_strand: false,
            });
            return HicPairOutcome {
                r1_segs,
                r2_segs,
                qc_pair_type: PairType::RU,
                contacts,
            };
        }
    }
    if r1_segs.len() == 1 && r2_segs.len() == 2 {
        let a = &r1_segs[0];
        let c = &r2_segs[0];
        let d = &r2_segs[1];
        if a.is_unique
            && c.is_unique
            && d.is_unique
            && query_gap_between(c, d) <= max_inter_align_gap
            && is_linear_fr_bridge(a, d, max_molecule_size)
        {
            contacts.push(ResolvedHicContact {
                seg1_from_r1: true,
                seg1_idx: 0,
                seg2_from_r1: false,
                seg2_idx: 0,
                pair_type: PairType::UR,
                is_short_fr: is_linear_fr_bridge(a, c, max_molecule_size),
                flip_seg2_strand: false,
            });
            return HicPairOutcome {
                r1_segs,
                r2_segs,
                qc_pair_type: PairType::UR,
                contacts,
            };
        }
    }

    // 4. General multi-segment walks (`len(R1) + len(R2) >= 3`, unrescued)
    match walks_policy {
        WalksPolicy::Mask => HicPairOutcome {
            r1_segs,
            r2_segs,
            qc_pair_type: PairType::WW,
            contacts,
        },
        WalksPolicy::FiveUnique => {
            // Find 5'-most uniquely mapped segment on each mate; emit as `UU` (matching `pairtools 5unique`)
            let u1 = r1_segs.iter().position(|s| s.is_unique);
            let u2 = r2_segs.iter().position(|s| s.is_unique);
            let pt = match (u1, u2) {
                (Some(i1), Some(i2)) => {
                    contacts.push(ResolvedHicContact {
                        seg1_from_r1: true,
                        seg1_idx: i1 as u8,
                        seg2_from_r1: false,
                        seg2_idx: i2 as u8,
                        pair_type: PairType::UU,
                        is_short_fr: is_linear_fr_bridge(
                            &r1_segs[i1],
                            &r2_segs[i2],
                            max_molecule_size,
                        ),
                        flip_seg2_strand: false,
                    });
                    PairType::UU
                }
                (None, Some(_)) => PairType::MU,
                (Some(_), None) => PairType::UM,
                (None, None) => PairType::MM,
            };
            HicPairOutcome {
                r1_segs,
                r2_segs,
                qc_pair_type: pt,
                contacts,
            }
        }
        WalksPolicy::FiveAny => {
            let pt = match (r1_segs[0].is_unique, r2_segs[0].is_unique) {
                (true, true) => PairType::UU,
                (false, true) => PairType::MU,
                (true, false) => PairType::UM,
                (false, false) => PairType::MM,
            };
            contacts.push(ResolvedHicContact {
                seg1_from_r1: true,
                seg1_idx: 0,
                seg2_from_r1: false,
                seg2_idx: 0,
                pair_type: pt,
                is_short_fr: is_linear_fr_bridge(&r1_segs[0], &r2_segs[0], max_molecule_size),
                flip_seg2_strand: false,
            });
            HicPairOutcome {
                r1_segs,
                r2_segs,
                qc_pair_type: pt,
                contacts,
            }
        }
        WalksPolicy::All => {
            // Emit every adjacent unique ligation junction along the linear walk:
            // R1[0] -> R1[1] -> ... -> R1[last] --(bridge if not FR<=750)--> R2[last] -> ... -> R2[0]
            let mut chain: SmallVec<[(bool, u8); 8]> = SmallVec::new();
            for (i, s) in r1_segs.iter().enumerate() {
                if s.is_unique {
                    chain.push((true, i as u8));
                }
            }
            for (i, s) in r2_segs.iter().enumerate().rev() {
                if s.is_unique {
                    chain.push((false, i as u8));
                }
            }
            let get_seg = |from_r1: bool, idx: u8| -> &HicSegment {
                if from_r1 {
                    &r1_segs[idx as usize]
                } else {
                    &r2_segs[idx as usize]
                }
            };
            for w in chain.windows(2) {
                let (f1, i1) = w[0];
                let (f2, i2) = w[1];
                let s1 = get_seg(f1, i1);
                let s2 = get_seg(f2, i2);
                // If R1_last and R2_last form the same linear DNA fragment (FR <= 750 bp),
                // they are NOT a ligation junction — skip!
                if f1 && !f2 && is_linear_fr_bridge(s1, s2, max_molecule_size) {
                    continue;
                }
                contacts.push(ResolvedHicContact {
                    seg1_from_r1: f1,
                    seg1_idx: i1,
                    seg2_from_r1: f2,
                    seg2_idx: i2,
                    pair_type: PairType::WW,
                    is_short_fr: is_linear_fr_bridge(s1, s2, max_molecule_size),
                    flip_seg2_strand: false,
                });
            }
            let qc_pt = if contacts.is_empty() {
                PairType::MM
            } else {
                PairType::WW
            };
            HicPairOutcome {
                r1_segs,
                r2_segs,
                qc_pair_type: qc_pt,
                contacts,
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use drongo_index::seq::{mix64, revcomp};
    use drongo_index::{build_didx_from_files, IndexBuildConfig, MmapDidx};
    use std::fs::File;
    use std::io::Write;

    #[test]
    fn test_hic_chimeric_midpoint_split_walk_rescue_and_trans_contacts() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("hic_synth.fa");
        let didx_path = dir.path().join("hic_synth.didx");

        let make_seq = |seed: u64, len: usize| -> Vec<u8> {
            let bases = *b"ACGT";
            let mut st = seed;
            (0..len)
                .map(|_| {
                    st = mix64(st);
                    bases[(st & 3) as usize]
                })
                .collect()
        };
        let chr1 = make_seq(0x1234_5678_9ABC_DEF0, 120_000);
        let chr2 = make_seq(0x0FED_CBA9_8765_4321, 120_000);
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&chr1).unwrap();
            writeln!(f).unwrap();
            writeln!(f, ">chr2").unwrap();
            f.write_all(&chr2).unwrap();
            writeln!(f).unwrap();
        }
        let icfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        let acfg = AlignConfig::default();
        let mut sc = HicAlignScratch::new();

        // 1. Clean long-range trans UU contact: R1 at chr1:10_000 (+), R2 at chr2:50_000 (-)
        let r1_uu = &chr1[10_000..10_150];
        let r2_uu = revcomp(&chr2[50_000..50_150]);
        let res_uu = align_hic_pair(&didx, r1_uu, &r2_uu, &acfg, WalksPolicy::FiveUnique, 10, &mut sc);
        assert_eq!(res_uu.qc_pair_type, PairType::UU);
        assert_eq!(res_uu.contacts.len(), 1);
        assert_eq!(res_uu.r1_segs[0].aln.chrom_id, 0);
        assert_eq!(res_uu.r1_segs[0].aligned_5p(), 10_000);
        assert_eq!(res_uu.r2_segs[0].aln.chrom_id, 1);
        assert_eq!(res_uu.r2_segs[0].aligned_5p(), 50_149);

        // 2. Motif-free Micro-C midpoint chimeric split (75 bp + 75 bp on R1) + 3-segment RU rescue!
        //    R1 = chr1:20_000..20_075 (+) ligated to chr2:80_000..80_075 (+)
        //    R2 = revcomp(chr2:80_200..80_350) (-) -> forms linear FR 350 bp bridge with R1's 3' half!
        let mut r1_chim = Vec::with_capacity(150);
        r1_chim.extend_from_slice(&chr1[20_000..20_075]);
        r1_chim.extend_from_slice(&chr2[80_000..80_075]);
        let r2_bridge = revcomp(&chr2[80_200..80_350]);

        let res_ru = align_hic_pair(
            &didx,
            &r1_chim,
            &r2_bridge,
            &acfg,
            WalksPolicy::FiveUnique,
            10,
            &mut sc,
        );
        assert_eq!(res_ru.r1_segs.len(), 2, "midpoint 75+75 split must recover both segments: {:?}", res_ru.r1_segs);
        assert_eq!(res_ru.r1_segs[0].aln.chrom_id, 0);
        assert_eq!(res_ru.r1_segs[0].aligned_5p(), 20_000);
        assert!(res_ru.r1_segs[0].aln.mapq >= 30, "75bp split segment must get high MAPQ, got {}", res_ru.r1_segs[0].aln.mapq);
        assert_eq!(res_ru.r1_segs[1].aln.chrom_id, 1);
        assert_eq!(res_ru.r1_segs[1].aligned_5p(), 80_000);
        assert!(res_ru.r1_segs[1].aln.mapq >= 30);
        assert_eq!(res_ru.qc_pair_type, PairType::RU, "R1 split rescued with R2 FR bridge must be RU!");
        assert_eq!(res_ru.contacts.len(), 1);
        assert_eq!(res_ru.contacts[0].pair_type, PairType::RU);

        // Verify subslice_for_downstream trims outer SoftClip for accurate WASP/variant calling
        let fake_q = vec![b'I'; 150];
        let (sub_s, sub_q, sub_a) = res_ru.r1_segs[1].subslice_for_downstream(&r1_chim, &fake_q);
        assert_eq!(sub_s.len(), 75);
        assert_eq!(sub_q.len(), 75);
        assert_eq!(sub_a.left_clip, 0);
        assert_eq!(sub_a.right_clip, 0);

        // 3. Short 35 bp 3' tail rescue (chr1:30_000..30_115 + chr2:15..50 near contig start!)
        let mut r1_short_tail = Vec::with_capacity(150);
        r1_short_tail.extend_from_slice(&chr1[30_000..30_115]);
        r1_short_tail.extend_from_slice(&chr2[15..50]);
        let segs_tail = align_hic_mate(&didx, &r1_short_tail, &acfg, 10, &mut sc);
        assert_eq!(
            segs_tail.len(),
            2,
            "35bp tail near chr2 start (pos 15) must not drop in padding gap: {segs_tail:?}"
        );
        assert_eq!(segs_tail[0].aln.chrom_id, 0);
        assert_eq!(segs_tail[1].aln.chrom_id, 1);
        assert!(
            segs_tail[1].aligned_5p().abs_diff(15) <= 8,
            "expected junction 5p near 15 (allowing random microhomology), got {}",
            segs_tail[1].aligned_5p()
        );
        assert_eq!(segs_tail[1].aln.end_0based(), 50);
        assert!(segs_tail[1].is_unique);

        // 4. 3-way multi-junction walk under `WalksPolicy::All` vs `Mask`
        let mut r1_3way = Vec::with_capacity(150);
        r1_3way.extend_from_slice(&chr1[40_000..40_075]);
        r1_3way.extend_from_slice(&chr1[90_000..90_075]); // 50 kb cis jump
        let r2_3way = revcomp(&chr2[60_000..60_150]); // trans to chr2 (NOT a linear bridge!)
        let res_all = align_hic_pair(&didx, &r1_3way, &r2_3way, &acfg, WalksPolicy::All, 10, &mut sc);
        assert_eq!(res_all.qc_pair_type, PairType::WW);
        assert_eq!(res_all.contacts.len(), 2, "3-way walk under --walks-policy all must emit 2 junctions");
        let res_mask = align_hic_pair(&didx, &r1_3way, &r2_3way, &acfg, WalksPolicy::Mask, 10, &mut sc);
        assert_eq!(res_mask.qc_pair_type, PairType::WW);
        assert!(res_mask.contacts.is_empty());

        // Verify PairType flip symmetry
        assert_eq!(PairType::RU.flip(), PairType::UR);
        assert_eq!(PairType::UR.flip(), PairType::RU);
        assert_eq!(PairType::MU.flip(), PairType::UM);
        assert_eq!(PairType::UU.flip(), PairType::UU);
    }

    #[test]
    fn test_hic_stage1_paralog_tie_short_read_len_cap_and_repeat_guard() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("hic_paralog.fa");
        let didx_path = dir.path().join("hic_paralog.didx");

        let bases = *b"ACGT";
        let mut seq = Vec::with_capacity(120_000);
        let mut st = 0x1357_9BDF_2468_ACE0u64;
        for _ in 0..120_000 {
            st = mix64(st);
            seq.push(bases[(st & 3) as usize]);
        }
        let flip = |b: u8| match b {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        };

        // 1. 2-copy segmental duplication (Copy A @ 5_000, Copy B @ 35_000, 300 bp) differing at 4 SNPs
        let copy_a = 5_000usize;
        let copy_b = 35_000usize;
        let block = seq[copy_a..copy_a + 300].to_vec();
        seq[copy_b..copy_b + 300].copy_from_slice(&block);
        for &off in &[45usize, 95, 115, 135] {
            seq[copy_b + off] = flip(seq[copy_b + off]);
        }

        // 2. 25-copy truncated repeat (300 bp each, Copy #0 @ 50_000 with 1 SNP at offset 50)
        let rep = seq[1_000..1_300].to_vec();
        for c in 0..25usize {
            let off = 50_000 + c * 2_000;
            seq[off..off + 300].copy_from_slice(&rep);
        }
        let rep_c0 = 50_000usize;
        seq[rep_c0 + 50] = flip(seq[rep_c0 + 50]);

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
        let mut hsc = HicAlignScratch::new();
        let mut msc = crate::AlignScratch::new();

        // 1a: Exact 2-copy paralog tie (2 mm vs Copy A, 2 mm vs Copy B -> score 288 == 288, MAPQ = 0!)
        let mut tie_read = seq[copy_a..copy_a + 150].to_vec();
        tie_read[115] = seq[copy_b + 115];
        tie_read[135] = seq[copy_b + 135];
        let segs_tie = align_hic_mate(&didx, &tie_read, &cfg, 10, &mut hsc);
        assert_eq!(segs_tie.len(), 1);
        assert_eq!(segs_tie[0].aln.score, 288);
        assert_eq!(segs_tie[0].aln.second_best_score, 288);
        assert_eq!(segs_tie[0].aln.mapq, 0, "exact 2-copy paralog tie must have MAPQ 0");
        assert!(!segs_tie[0].is_unique);

        // 1b: delta=6 paralog (2 mm vs Copy A = 288, 3 mm vs Copy B = 282 -> MAPQ = 20, NOT hardcoded 60!)
        let mut d6_read = seq[copy_a..copy_a + 150].to_vec();
        d6_read[115] = seq[copy_b + 115];
        d6_read[135] = match (seq[copy_a + 135], seq[copy_b + 135]) {
            (b'A', b'G') | (b'G', b'A') => b'C',
            _ => b'A',
        };
        let segs_d6 = align_hic_mate(&didx, &d6_read, &cfg, 10, &mut hsc);
        assert_eq!(segs_d6.len(), 1);
        assert_eq!(segs_d6[0].aln.score - segs_d6[0].aln.second_best_score, 6);
        assert_eq!(segs_d6[0].aln.mapq, 20, "delta=6 paralog must get MAPQ=20, got {}", segs_d6[0].aln.mapq);

        // 1c: Short unique reads (36 bp, 38 bp, 40 bp) must match `align_single_read` `len_cap` (never hardcoded 60)
        for &len in &[36usize, 38, 40] {
            let sub = &seq[20_000..20_000 + len];
            let hs = align_hic_mate(&didx, sub, &cfg, 10, &mut hsc);
            let ls = crate::align_single_read(&didx, sub, &cfg, &mut msc);
            let SingleAlignOutcome::Mapped(la) = ls else {
                panic!("expected linear map for {len} bp unique read");
            };
            assert_eq!(hs.len(), 1);
            assert_eq!(
                hs[0].aln.mapq, la.mapq,
                "{len} bp Hi-C MAPQ {} must match linear len_cap MAPQ {}",
                hs[0].aln.mapq, la.mapq
            );
            assert!(hs[0].aln.mapq < 60, "{len} bp read must respect len_cap");
        }

        // 2d: 100 bp 1-SNP read in 25-copy truncated repeat must cap MAPQ <= 3
        let rep_read = &seq[rep_c0..rep_c0 + 100];
        let hs_rep = align_hic_mate(&didx, rep_read, &cfg, 10, &mut hsc);
        assert_eq!(hs_rep.len(), 1);
        assert!(
            hs_rep[0].aln.mapq <= 3,
            "Hi-C 1-SNP truncated repeat must cap MAPQ <= 3, got {}",
            hs_rep[0].aln.mapq
        );
    }

    #[test]
    fn test_ultima_single_end_chimeric_symmetry_homopolymer_and_collinear_guard() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("ultima_se.fa");
        let didx_path = dir.path().join("ultima_se.didx");

        let make_seq = |seed: u64, len: usize| -> Vec<u8> {
            let bases = *b"ACGT";
            let mut st = seed;
            (0..len)
                .map(|_| {
                    st = mix64(st);
                    bases[(st & 3) as usize]
                })
                .collect()
        };
        let chr1 = make_seq(0xABCD_1234_5678_90EF, 120_000);
        let chr2 = make_seq(0xFEDC_BA98_7654_3210, 120_000);
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&chr1).unwrap();
            writeln!(f).unwrap();
            writeln!(f, ">chr2").unwrap();
            f.write_all(&chr2).unwrap();
            writeln!(f).unwrap();
        }
        build_didx_from_files(
            &fa_path,
            None,
            None,
            &didx_path,
            &IndexBuildConfig {
                embed_grch38_metadata: false,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        let ultima_cfg = AlignConfig {
            gap_open: -4,
            require_gotoh_on_clips: true,
            ..AlignConfig::default()
        };
        let mut sc = HicAlignScratch::new();

        // 1. Forward vs reverse-complement single-end chimeric molecule symmetry!
        //    Molecule: chr1:10_000..10_080 (+) ligated to revcomp(chr2:40_000..40_090) (-)
        let mut fwd_mol = Vec::with_capacity(170);
        fwd_mol.extend_from_slice(&chr1[10_000..10_080]);
        fwd_mol.extend_from_slice(&revcomp(&chr2[40_000..40_090]));
        let rc_mol = revcomp(&fwd_mol);

        let res_f = align_hic_single(&didx, &fwd_mol, &ultima_cfg, WalksPolicy::FiveUnique, 10, &mut sc);
        let res_r = align_hic_single(&didx, &rc_mol, &ultima_cfg, WalksPolicy::FiveUnique, 10, &mut sc);
        assert_eq!(res_f.qc_pair_type, PairType::UU);
        assert_eq!(res_r.qc_pair_type, PairType::UU);
        assert_eq!(res_f.contacts.len(), 1);
        assert_eq!(res_r.contacts.len(), 1);
        assert!(res_f.contacts[0].flip_seg2_strand);
        assert!(res_r.contacts[0].flip_seg2_strand);

        // Both Junction and Outer coordinates + flipped seg2 strands must match identically after canonicalization!
        let f1 = &res_f.r1_segs[res_f.contacts[0].seg1_idx as usize];
        let f2 = &res_f.r1_segs[res_f.contacts[0].seg2_idx as usize];
        let r1 = &res_r.r1_segs[res_r.contacts[0].seg1_idx as usize];
        let r2 = &res_r.r1_segs[res_r.contacts[0].seg2_idx as usize];

        let canon = |a: &HicSegment, b: &HicSegment, mode: SePairPosMode| {
            let (p1, p2) = match mode {
                SePairPosMode::Junction => (a.aligned_3p(), b.aligned_5p()),
                SePairPosMode::Outer => (a.aligned_5p(), b.aligned_3p()),
            };
            let k1 = (a.aln.chrom_id, p1, a.aln.is_rc);
            let k2 = (b.aln.chrom_id, p2, !b.aln.is_rc);
            if k1 <= k2 { (k1, k2) } else { (k2, k1) }
        };
        assert_eq!(
            canon(f1, f2, SePairPosMode::Junction),
            canon(r1, r2, SePairPosMode::Junction),
            "SE Junction canonical contact must be identical for forward vs RC reads!"
        );
        assert_eq!(
            canon(f1, f2, SePairPosMode::Outer),
            canon(r1, r2, SePairPosMode::Outer),
            "SE Outer canonical contact must be identical for forward vs RC reads!"
        );

        // 2. Ultima homopolymer 1-bp deletion inside Segment A must be bridged by Gotoh (NOT split into 2 segments!)
        let mut hp_chim = Vec::with_capacity(190);
        hp_chim.extend_from_slice(&chr1[20_000..20_045]);
        hp_chim.extend_from_slice(&chr1[20_046..20_100]); // 1 bp deletion at offset 45
        hp_chim.extend_from_slice(&chr2[60_000..60_090]);
        let res_hp = align_hic_single(&didx, &hp_chim, &ultima_cfg, WalksPolicy::FiveUnique, 10, &mut sc);
        assert_eq!(
            res_hp.r1_segs.len(),
            2,
            "1-bp homopolymer del inside seg A must bridge cleanly into 2 segments, got {:?}",
            res_hp.r1_segs
        );
        assert_eq!(res_hp.qc_pair_type, PairType::UU);
        assert_eq!(res_hp.r1_segs[0].aln.chrom_id, 0);
        assert!(res_hp.r1_segs[0].aligned_3p().abs_diff(20_099) <= 4);
        assert_eq!(res_hp.r1_segs[1].aln.chrom_id, 1);
        assert!(res_hp.r1_segs[1].aligned_5p().abs_diff(60_000) <= 4);

        // 3. Unligated single-end read with a 25 bp internal deletion must collapse (NOT emit a fake cis contact!)
        let mut big_del = Vec::with_capacity(160);
        big_del.extend_from_slice(&chr1[30_000..30_080]);
        big_del.extend_from_slice(&chr1[30_105..30_185]); // 25 bp deletion
        let res_del = align_hic_single(&didx, &big_del, &ultima_cfg, WalksPolicy::FiveUnique, 10, &mut sc);
        assert_eq!(
            res_del.qc_pair_type,
            PairType::UN,
            "collinear 25bp internal deletion must collapse to UN (not UU contact), got {:?}",
            res_del.r1_segs
        );
        assert!(res_del.contacts.is_empty());

        // 4. 3-segment single-end walk (chr1 -> chr2 -> chr1_far) under FiveUnique vs All vs Mask
        let mut walk3 = Vec::with_capacity(225);
        walk3.extend_from_slice(&chr1[50_000..50_075]);
        walk3.extend_from_slice(&chr2[70_000..70_075]);
        walk3.extend_from_slice(&chr1[95_000..95_075]);
        let w_5u = align_hic_single(&didx, &walk3, &ultima_cfg, WalksPolicy::FiveUnique, 10, &mut sc);
        assert_eq!(w_5u.r1_segs.len(), 3);
        assert_eq!(w_5u.qc_pair_type, PairType::UU);
        assert_eq!(w_5u.contacts.len(), 1);
        let w_all = align_hic_single(&didx, &walk3, &ultima_cfg, WalksPolicy::All, 10, &mut sc);
        assert_eq!(w_all.qc_pair_type, PairType::WW);
        assert_eq!(w_all.contacts.len(), 2);
        let w_mask = align_hic_single(&didx, &walk3, &ultima_cfg, WalksPolicy::Mask, 10, &mut sc);
        assert_eq!(w_mask.qc_pair_type, PairType::WW);
        assert!(w_mask.contacts.is_empty());
    }
}
