//! Unified 2-tier linear DNA alignment engine:
//! 1. **Tier 1 (2-bit XOR + `popcnt` fast path, ~15 ns/read):** compares packed `u64` read words
//!    directly against `.didx`'s `GenomeSeq2Bit` when `BlockHasN` is clear.
//! 2. **Tier 2 (`i16` stack-banded Kogge-Stone Gotoh affine-gap DP + calibrated `compute_mapq`
//!    with short-read `len_cap`):** delegated directly to [`genomics_core::gotoh`].

use drongo_index::seq::{count_mismatches_2bit_xor_bounds, pack_2bit_words};
use drongo_index::MmapDidx;
use smallvec::SmallVec;

pub use genomics_core::gotoh::{
    compute_mapq, CigarOp, GotohConfig, GotohScratch, LinearHit, KS_BAND, KS_FAST_BAND,
};

/// Scoring & alignment parameters shared across primary and competing loci.
#[derive(Clone, Debug)]
pub struct AlignConfig {
    pub match_score: i32,
    pub mismatch_penalty: i32,
    pub ambig_score: i32,
    pub gap_open: i32,
    pub gap_extend: i32,
    pub clip_penalty: i32,
    pub min_score_frac: f32,
    pub band_width: usize,
    pub max_insert_size: u32,
    pub max_seed_occ: usize,
    pub max_candidates_per_mate: usize,
    pub min_read_len: usize,
    pub enable_mate_rescue: bool,
    /// When `true` (e.g., `--platform ultima`), never skip banded Gotoh on clipped ungapped hits
    /// so internal homopolymer indels are bridged instead of splitting a segment in two.
    pub require_gotoh_on_clips: bool,
}

impl Default for AlignConfig {
    fn default() -> Self {
        Self {
            match_score: 2,
            mismatch_penalty: -4,
            ambig_score: -1,
            gap_open: -6,
            gap_extend: -1,
            clip_penalty: -5,
            min_score_frac: 0.55,
            band_width: KS_BAND,
            max_insert_size: 2000,
            max_seed_occ: 500,
            max_candidates_per_mate: 16,
            min_read_len: 25,
            enable_mate_rescue: true,
            require_gotoh_on_clips: false,
        }
    }
}

impl AlignConfig {
    /// Extract the pure linear scoring/banding parameters for [`genomics_core::gotoh`].
    #[inline]
    pub const fn as_gotoh_config(&self) -> GotohConfig {
        GotohConfig {
            match_score: self.match_score,
            mismatch_penalty: self.mismatch_penalty,
            ambig_score: self.ambig_score,
            gap_open: self.gap_open,
            gap_extend: self.gap_extend,
            clip_penalty: self.clip_penalty,
            min_score_frac: self.min_score_frac,
            band_width: self.band_width,
        }
    }
}

#[inline]
pub fn min_valid_score(read_len: usize, cfg: &AlignConfig) -> i32 {
    let gcfg = cfg.as_gotoh_config();
    genomics_core::gotoh::min_valid_score(read_len, &gcfg)
}

/// Tier 1 ultra-fast 2-bit XOR ungapped check directly on `didx.genome_seq_2bit()`.
/// Returns `Some(LinearHit)` (with `ref_start = local_start`) if the full read aligns with
/// `<= 1` mismatch anywhere (or `2` mismatches strictly interior, `>= 5 bp` from both ends so
/// neither soft-clipping nor tip-indels can beat ungapped) and zero `N` bases.
#[inline]
pub fn try_tier1_ungapped_2bit(
    didx: &MmapDidx,
    chrom_id: u32,
    local_start: u32,
    q_words: &[u64],
    q_len: usize,
    q_has_n: bool,
    cfg: &AlignConfig,
) -> Option<LinearHit> {
    if q_has_n || q_len == 0 {
        return None;
    }
    let c = &didx.chroms()[chrom_id as usize];
    if (local_start as usize) + q_len > (c.length as usize) {
        return None;
    }
    let gstart = c.global_offset + local_start;
    if didx.range_may_have_n(gstart, gstart + (q_len as u32)) {
        return None;
    }
    let max_mm = if q_len >= 40 { 2u32 } else { 1u32 };
    let (mm, first_mm, last_mm) = count_mismatches_2bit_xor_bounds(
        q_words,
        q_len,
        didx.genome_seq_2bit(),
        gstart as usize,
        max_mm,
    );
    if mm > max_mm {
        return None;
    }
    if mm == 1 {
        if cfg.mismatch_penalty < cfg.clip_penalty && (first_mm == 0 || last_mm + 1 == q_len) {
            return None;
        }
    } else if mm == 2
        && (first_mm < 5
            || last_mm + 5 >= q_len
            || 5 * cfg.match_score + 2 * cfg.mismatch_penalty <= cfg.clip_penalty)
    {
        return None;
    }
    let score =
        ((q_len as i32) - (mm as i32)) * cfg.match_score + (mm as i32) * cfg.mismatch_penalty;
    if score < min_valid_score(q_len, cfg) {
        return None;
    }
    let mut cigar = SmallVec::new();
    cigar.push(CigarOp::Match(q_len as u16));
    Some(LinearHit {
        score,
        ref_start: local_start as usize,
        ref_len: q_len,
        mismatches: mm as u16,
        indels: 0,
        left_clip: 0,
        right_clip: 0,
        cigar,
    })
}

/// Helper to pack an ASCII read into reusable `q_words`, returning `has_n`.
#[inline]
pub fn pack_query_2bit(q: &[u8], q_words: &mut Vec<u64>) -> bool {
    pack_2bit_words(q, q_words)
}

/// Local ungapped Kadane scan along `q_in_r` with exact `clip_penalty` semantics
/// (delegated to [`genomics_core::gotoh::extend_ungapped_ascii`]).
#[inline]
pub fn extend_ungapped_ascii(q: &[u8], r: &[u8], q_in_r: i32, cfg: &AlignConfig) -> Option<LinearHit> {
    let gcfg = cfg.as_gotoh_config();
    genomics_core::gotoh::extend_ungapped_ascii(q, r, q_in_r, &gcfg)
}

/// Dispatch banded Gotoh DP via [`genomics_core::gotoh::extend_banded_gotoh`].
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn extend_banded_gotoh(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    need_wide_band: bool,
    score_only: bool,
    min_score: i32,
    cfg: &AlignConfig,
    scratch: &mut GotohScratch,
) -> Option<LinearHit> {
    let gcfg = cfg.as_gotoh_config();
    genomics_core::gotoh::extend_banded_gotoh(
        q,
        r,
        diag_offset,
        need_wide_band,
        score_only,
        min_score,
        &gcfg,
        scratch,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gotoh_indel_and_mapq_len_cap() {
        let bases = *b"ACGT";
        let mut st = 0x1234_5678_9ABC_DEF0u64;
        let r: Vec<u8> = (0..160)
            .map(|_| {
                st = drongo_index::seq::mix64(st);
                bases[(st & 3) as usize]
            })
            .collect();
        let mut q_del = r[30..60].to_vec();
        q_del.extend_from_slice(&r[65..100]);
        let cfg = AlignConfig::default();
        let mut sc = GotohScratch::new();
        let hit = extend_banded_gotoh(&q_del, &r, 30, false, false, 60, &cfg, &mut sc).unwrap();
        assert_eq!(hit.indels, 5);
        assert_eq!(hit.ref_start, 30);

        // Verify short-read len_cap is preserved in compute_mapq
        assert_eq!(compute_mapq(300, 0, 300, 1), 60);
        assert!(compute_mapq(40, 0, 40, 1) <= 26); // 40 * 0.65 = 26
    }
}
