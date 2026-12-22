//! Native whole-genome WASP allele-flip verification and sample-calibrated Beta-Binomial
//! Allele-Specific Chromatin Accessibility & Binding (ASCA / ASB) calling (`.asca.snps.tsv.gz`).
//!
//! Eliminates reference mapping bias symmetrically without BAM files:
//! 1. **Selective 3-condition whole-genome WASP (`wasp_verify_paired` / `wasp_verify_single`):**
//!    triggers full allele-flip re-alignment on reads where a SNP lies `<= 16 bp` from a read end
//!    or indel, the alignment margin is tight (`mapq < 45` or `AS1 - AS2 <= 12`), or a flipped
//!    minimizer hits a multi-hit (`occ >= 16`) / truncated `.didx` bucket (`m <= 4` SNPs/read).
//! 2. **Empirical `(p0_hat, rho_hat)` Beta-Binomial calibration + LRT + Benjamini-Hochberg FDR**
//!    scoped to `--peaks <bed>` or internal enriched windows (excluding ENCODE blacklist &
//!    masking biological monoallelic loci `HLA`/`Imprinted`/`Ig_TCR` from null calibration).

use crate::chromatin_qc::EnrichedWindow;
use crate::cnv::builtin_masked_locus_label;
use crate::fingerprint::{TrackedSiteCounts, TrackedSiteIndex, TrackedSiteMeta};
use crate::{DrongoError, Result};
use drongo_align::{
    align_paired_reads, align_single_read, AlignConfig, AlignScratch, CigarOp, PairedAlignOutcome,
    ReadAlignment, SingleAlignOutcome,
};
use drongo_index::format::IntervalRecord;
use drongo_index::seq::{complement_base, for_each_minimizer};
use drongo_index::MmapDidx;

#[inline]
const fn twobit_to_base(b: u8) -> u8 {
    match b & 3 {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        _ => b'T',
    }
}
use flate2::write::GzEncoder;
use flate2::Compression;
pub use genomics_core::stats::benjamini_hochberg;
use genomics_core::stats::{erfc, ln_gamma};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Map genomic 0-based position `target_pos0` to raw read index `raw_idx` (`0..seq.len()`)
/// and return `(raw_idx, dist_from_read_end)` if covered by a `Match` CIGAR segment.
fn map_genomic_pos_to_raw_read(
    aln: &ReadAlignment,
    read_len: usize,
    target_pos0: u32,
) -> Option<(usize, usize)> {
    if target_pos0 < aln.pos_0based || target_pos0 >= aln.end_0based() {
        return None;
    }
    let mut rpos = aln.pos_0based;
    let mut qpos = 0usize;
    for &op in &aln.cigar {
        match op {
            CigarOp::SoftClip(n) | CigarOp::Ins(n) => qpos += n as usize,
            CigarOp::Del(n) => {
                rpos += n as u32;
                if rpos > target_pos0 {
                    return None;
                }
            }
            CigarOp::Match(n) => {
                let seg_end = rpos + n as u32;
                if target_pos0 >= rpos && target_pos0 < seg_end {
                    let qi = qpos + (target_pos0 - rpos) as usize;
                    if qi >= read_len {
                        return None;
                    }
                    let aligned_start = aln.left_clip as usize;
                    let aligned_end = read_len.saturating_sub(aln.right_clip as usize);
                    let dist_left = qi.saturating_sub(aligned_start);
                    let dist_right = aligned_end.saturating_sub(1 + qi);
                    let dist_end = dist_left.min(dist_right);
                    let raw_idx = if !aln.is_rc { qi } else { read_len - 1 - qi };
                    return Some((raw_idx, dist_end));
                }
                rpos = seg_end;
                qpos += n as usize;
            }
        }
    }
    None
}

/// Apply symmetric allele flip (`REF <-> ALT`) onto `buf` at tracked SNPs selected by `mask`.
/// Returns `(flipped_raw_indices, min_end_dist)` for trigger evaluation.
fn apply_allele_flips_masked(
    aln: &ReadAlignment,
    buf: &mut [u8],
    resolved: &[(TrackedSiteMeta, bool, bool)],
    mask: usize,
    flipped_positions: &mut Vec<usize>,
) -> usize {
    let read_len = buf.len();
    flipped_positions.clear();
    let mut min_end_dist = usize::MAX;
    for (bit, &(meta, is_alt, _)) in resolved.iter().enumerate() {
        if (mask & (1usize << bit)) == 0 {
            continue;
        }
        if let Some((raw_idx, dist_end)) = map_genomic_pos_to_raw_read(aln, read_len, meta.pos_0based)
        {
            // Target genomic base is the opposite allele
            let target_genomic = twobit_to_base(if is_alt { meta.ref_2b } else { meta.alt_2b });
            let target_raw = if !aln.is_rc {
                target_genomic
            } else {
                complement_base(target_genomic)
            };
            buf[raw_idx] = target_raw;
            flipped_positions.push(raw_idx);
            if dist_end < min_end_dist {
                min_end_dist = dist_end;
            }
        }
    }
    min_end_dist
}

/// Condition 3: check whether any minimizer in the flipped read hits a multi-hit (`occ >= 16`)
/// or truncated `.didx` bucket, OR any minimizer overlapping a flipped SNP hits `occ >= 2` OR
/// maps uniquely to a *different* genomic locus than `orig_aln` (catches 2-copy segmental
/// duplications even when the original alignment took the singleton fast path).
fn flipped_minimizer_hits_repeat(
    didx: &MmapDidx,
    flipped_seq: &[u8],
    flipped_positions: &[usize],
    orig_aln: &ReadAlignment,
    no_second_best: bool,
) -> bool {
    let hdr = didx.header();
    let k = hdr.minimizer_k as usize;
    let w = hdr.minimizer_w as usize;
    let hbits = hdr.hash_bits as u32;
    let orig_gpos = didx.chroms()[orig_aln.chrom_id as usize]
        .global_offset
        .saturating_add(orig_aln.pos_0based);
    let mut triggered = false;
    for_each_minimizer(flipped_seq, k, w, hbits, |m| {
        if triggered {
            return;
        }
        if let Some(hits) = didx.lookup_minimizer(m.hash) {
            if hits.is_truncated() || hits.len() >= 16 || (no_second_best && hits.len() >= 2) {
                triggered = true;
                return;
            }
            let mp = m.pos as usize;
            let covers_snp = flipped_positions
                .iter()
                .any(|&fp| fp >= mp && fp < mp + k);
            if covers_snp {
                if hits.len() >= 2 {
                    triggered = true;
                } else if hits.len() == 1 {
                    // A flipped SNP minimizer uniquely matching a distant locus signals a 2-copy paralog!
                    hits.for_each(|gpos, _| {
                        if gpos.abs_diff(orig_gpos) > 2_000 {
                            triggered = true;
                        }
                    });
                }
            }
        }
    });
    triggered
}

/// Native selective whole-genome WASP allele-flip verification for a concordant paired-end fragment.
/// Tests all `2^m - 1` non-empty allele-flip combinations (`m <= 4`) and returns `true` iff every
/// flipped pair maps back to the exact same `(chrom_id, r1.pos, r2.pos, strand)`.
#[allow(clippy::too_many_arguments)]
pub fn wasp_verify_paired(
    didx: &MmapDidx,
    r1: &ReadAlignment,
    r1_seq: &[u8],
    r2: &ReadAlignment,
    r2_seq: &[u8],
    pair_score: i32,
    pair_second_best: i32,
    pair_mapq: u8,
    resolved: &[(TrackedSiteMeta, bool, bool)],
    align_cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> bool {
    if resolved.is_empty() {
        return true;
    }
    // Standard WASP cap: reads spanning >4 het SNPs have exponential flip combinations -> drop
    if resolved.len() > 4 {
        return false;
    }

    let full_mask = (1usize << resolved.len()) - 1;
    let mut flip1 = r1_seq.to_vec();
    let mut flip2 = r2_seq.to_vec();
    let mut pos1 = Vec::with_capacity(4);
    let mut pos2 = Vec::with_capacity(4);

    // Evaluate selective 3-condition trigger on the all-flipped haplotype first:
    // 1. SNP <= 16 bp from read end or mate has indel
    // 2. Tight alignment score margin (`pair_mapq < 45` or `AS1 - AS2 <= 12`)
    // 3. Flipped minimizer hits `occ >= 16`/truncated bucket, SNP-overlapping `occ >= 2` / distant
    //    paralog, or `occ >= 2` when Tier-1 singleton fast path left `pair_second_best == 0`
    let ed1 = apply_allele_flips_masked(r1, &mut flip1, resolved, full_mask, &mut pos1);
    let ed2 = apply_allele_flips_masked(r2, &mut flip2, resolved, full_mask, &mut pos2);
    if pos1.is_empty() && pos2.is_empty() {
        return true;
    }

    let no_sec = pair_second_best == 0;
    let cond1 = ed1 <= 16
        || ed2 <= 16
        || r1.indels > 0
        || r2.indels > 0
        || r1.left_clip > 0
        || r1.right_clip > 0
        || r2.left_clip > 0
        || r2.right_clip > 0;
    let cond2 = pair_mapq < 45 || (pair_second_best > 0 && pair_score - pair_second_best <= 12);
    let needs_realign = cond1
        || cond2
        || resolved.len() > 1
        || (!pos1.is_empty() && flipped_minimizer_hits_repeat(didx, &flip1, &pos1, r1, no_sec))
        || (!pos2.is_empty() && flipped_minimizer_hits_repeat(didx, &flip2, &pos2, r2, no_sec));

    if !needs_realign {
        return true;
    }

    // Iterate descending so `mask == full_mask` runs FIRST while `flip1`/`flip2` already hold it!
    for mask in (1..=full_mask).rev() {
        if mask != full_mask {
            flip1.copy_from_slice(r1_seq);
            flip2.copy_from_slice(r2_seq);
            apply_allele_flips_masked(r1, &mut flip1, resolved, mask, &mut pos1);
            apply_allele_flips_masked(r2, &mut flip2, resolved, mask, &mut pos2);
            if pos1.is_empty() && pos2.is_empty() {
                continue;
            }
        }
        let ok = match align_paired_reads(didx, &flip1, &flip2, align_cfg, scratch) {
            PairedAlignOutcome::Concordant {
                r1: f1,
                r2: f2,
                pair_mapq: f_mq,
                ..
            } => {
                f_mq >= 20
                    && f1.chrom_id == r1.chrom_id
                    && f1.pos_0based == r1.pos_0based
                    && f1.ref_len == r1.ref_len
                    && f2.pos_0based == r2.pos_0based
                    && f2.ref_len == r2.ref_len
                    && f1.is_rc == r1.is_rc
                    && f2.is_rc == r2.is_rc
                    && resolved.iter().enumerate().all(|(bit, &(meta, _, _))| {
                        if (mask & (1usize << bit)) == 0 {
                            return true;
                        }
                        let r1_cov =
                            map_genomic_pos_to_raw_read(r1, flip1.len(), meta.pos_0based).is_some();
                        let r2_cov =
                            map_genomic_pos_to_raw_read(r2, flip2.len(), meta.pos_0based).is_some();
                        (!r1_cov
                            || map_genomic_pos_to_raw_read(&f1, flip1.len(), meta.pos_0based)
                                .is_some())
                            && (!r2_cov
                                || map_genomic_pos_to_raw_read(&f2, flip2.len(), meta.pos_0based)
                                    .is_some())
                    })
            }
            _ => false,
        };
        if !ok {
            return false;
        }
    }
    true
}

/// Native selective whole-genome WASP allele-flip verification for a single-end read.
pub fn wasp_verify_single(
    didx: &MmapDidx,
    aln: &ReadAlignment,
    seq: &[u8],
    resolved: &[(TrackedSiteMeta, bool, bool)],
    align_cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> bool {
    if resolved.is_empty() {
        return true;
    }
    if resolved.len() > 4 {
        return false;
    }
    let full_mask = (1usize << resolved.len()) - 1;
    let mut flip = seq.to_vec();
    let mut pos = Vec::with_capacity(4);
    let ed = apply_allele_flips_masked(aln, &mut flip, resolved, full_mask, &mut pos);
    if pos.is_empty() {
        return true;
    }
    let no_sec = aln.second_best_score == 0;
    let cond1 = ed <= 16 || aln.indels > 0 || aln.left_clip > 0 || aln.right_clip > 0;
    let cond2 =
        aln.mapq < 45 || (aln.second_best_score > 0 && aln.score - aln.second_best_score <= 12);
    let needs_realign = cond1
        || cond2
        || resolved.len() > 1
        || flipped_minimizer_hits_repeat(didx, &flip, &pos, aln, no_sec);
    if !needs_realign {
        return true;
    }
    for mask in (1..=full_mask).rev() {
        if mask != full_mask {
            flip.copy_from_slice(seq);
            apply_allele_flips_masked(aln, &mut flip, resolved, mask, &mut pos);
            if pos.is_empty() {
                continue;
            }
        }
        let ok = match align_single_read(didx, &flip, align_cfg, scratch) {
            SingleAlignOutcome::Mapped(f) => {
                f.mapq >= 20
                    && f.chrom_id == aln.chrom_id
                    && f.pos_0based == aln.pos_0based
                    && f.ref_len == aln.ref_len
                    && f.is_rc == aln.is_rc
                    && resolved.iter().enumerate().all(|(bit, &(meta, _, _))| {
                        (mask & (1usize << bit)) == 0
                            || map_genomic_pos_to_raw_read(&f, flip.len(), meta.pos_0based)
                                .is_some()
                    })
            }
            SingleAlignOutcome::Unmapped => false,
        };
        if !ok {
            return false;
        }
    }
    true
}

/// Configuration for Beta-Binomial ASCA / ASB testing.
#[derive(Clone, Debug)]
pub struct AscaConfig {
    /// Minimum WASP-verified depth (`ref + alt`) at a heterozygous SNP (default `15`).
    pub min_dp: u32,
    /// Minimum minor-allele count (`min(ref, alt)`) to consider heterozygous (default `2`).
    pub min_minor: u32,
    /// Benjamini-Hochberg FDR cutoff for significance flag (default `0.05`).
    pub fdr_cut: f64,
    /// Whether native WASP verification was active during Pass 1 (recorded in TSV header).
    pub wasp_enabled: bool,
}

impl Default for AscaConfig {
    fn default() -> Self {
        Self {
            min_dp: 15,
            min_minor: 2,
            fdr_cut: 0.05,
            wasp_enabled: true,
        }
    }
}

/// One SNP-level WASP-verified ASCA / ASB test result.
#[derive(Clone, Debug)]
pub struct AscaSnpCall {
    pub chrom: String,
    pub chrom_id: u16,
    pub pos_1based: u32,
    pub ref_base: char,
    pub alt_base: char,
    pub peak_id: String,
    pub ref_wasp: u32,
    pub alt_wasp: u32,
    pub dp_wasp: u32,
    pub alt_frac: f64,
    pub log2_alt_ref: f64,
    pub wasp_dropped: u32,
    pub raw_ref: u32,
    pub raw_alt: u32,
    pub lrt_stat: f64,
    pub pvalue: f64,
    pub fdr: f64,
    pub significant: bool,
    pub masked_region: String,
}

/// Full ASCA / ASB analysis output including sample-calibrated `(p0_hat, rho_hat)`.
#[derive(Clone, Debug)]
pub struct AscaReport {
    pub wasp_enabled: bool,
    pub null_alt_frac: f64,
    pub estimated_rho: f64,
    pub total_tested: usize,
    pub significant_snps: usize,
    pub wasp_total_dropped: u64,
    pub snps: Vec<AscaSnpCall>,
}

#[inline]
fn ln_bb_kernel(n: u32, k: u32, p: f64, rho: f64) -> f64 {
    let p = p.clamp(1e-5, 1.0 - 1e-5);
    let r = rho.clamp(1e-5, 0.45);
    let m = ((1.0 - r) / r).max(1.0);
    let a = p * m;
    let b = (1.0 - p) * m;
    let nf = n as f64;
    let kf = k as f64;
    ln_gamma(kf + a) + ln_gamma(nf - kf + b) - ln_gamma(nf + a + b)
        + ln_gamma(a + b)
        - ln_gamma(a)
        - ln_gamma(b)
}

/// Estimate empirical sample-wide diploid `(p0_hat, rho_hat)` on unmasked autosomal het SNPs.
fn calibrate_p0_and_rho(calib_pairs: &[(u32, u32)]) -> (f64, f64) {
    if calib_pairs.len() < 10 {
        return (0.50, 0.01);
    }
    let mut sum_alt = 0u64;
    let mut sum_dp = 0u64;
    for &(dp, alt) in calib_pairs {
        sum_alt += alt as u64;
        sum_dp += dp as u64;
    }
    let p0 = if sum_dp > 0 {
        (sum_alt as f64 / sum_dp as f64).clamp(0.45, 0.55)
    } else {
        0.50
    };

    // Golden-section search over `rho in [1e-4, 0.25]` maximizing Beta-Binomial log-likelihood
    let eval = |rho: f64| -> f64 {
        calib_pairs
            .iter()
            .map(|&(dp, alt)| ln_bb_kernel(dp, alt, p0, rho))
            .sum()
    };
    let mut lo = 1e-4_f64;
    let mut hi = 0.25_f64;
    let phi = 0.618_033_988_749_895_f64;
    let mut x1 = hi - phi * (hi - lo);
    let mut x2 = lo + phi * (hi - lo);
    let mut f1 = eval(x1);
    let mut f2 = eval(x2);
    for _ in 0..32 {
        if f1 < f2 {
            lo = x1;
            x1 = x2;
            f1 = f2;
            x2 = lo + phi * (hi - lo);
            f2 = eval(x2);
        } else {
            hi = x2;
            x2 = x1;
            f2 = f1;
            x1 = hi - phi * (hi - lo);
            f1 = eval(x1);
        }
    }
    let rho_hat = (0.5 * (lo + hi)).clamp(1e-4, 0.25);
    (p0, rho_hat)
}

/// Run sample-calibrated Beta-Binomial ASCA / ASB testing over all tracked heterozygous SNPs
/// inside `target_windows` (`--peaks <bed>` or internal enriched windows).
pub fn call_asca(
    didx: &MmapDidx,
    tracked: &TrackedSiteIndex,
    site_counts: &[TrackedSiteCounts],
    target_windows: &[EnrichedWindow],
    cfg: &AscaConfig,
) -> AscaReport {
    let chroms = didx.chroms();
    let n_chroms = chroms.len();

    let mut win_by_chrom: Vec<Vec<(u32, u32)>> = vec![Vec::new(); n_chroms];
    for w in target_windows {
        let cid = w.chrom_id as usize;
        if cid < n_chroms && w.end > w.start {
            win_by_chrom[cid].push((w.start, w.end));
        }
    }
    // Sort and merge overlapping/nested intervals so `partition_point` has monotonic `end`!
    for wins in &mut win_by_chrom {
        wins.sort_unstable_by_key(|&(s, e)| (s, e));
        let mut merged: Vec<(u32, u32)> = Vec::with_capacity(wins.len());
        for (s, e) in wins.drain(..) {
            if let Some(last) = merged.last_mut() {
                if s <= last.1 {
                    last.1 = last.1.max(e);
                    continue;
                }
            }
            merged.push((s, e));
        }
        *wins = merged;
    }

    let mut bl_by_chrom: Vec<Vec<IntervalRecord>> = vec![Vec::new(); n_chroms];
    for &b in didx.blacklist() {
        let cid = b.chrom_id as usize;
        if cid < n_chroms {
            bl_by_chrom[cid].push(b);
        }
    }
    for bl in &mut bl_by_chrom {
        bl.sort_unstable_by_key(|r| (r.start, r.end));
    }

    struct Cand {
        cid: u16,
        meta: TrackedSiteMeta,
        counts: TrackedSiteCounts,
        peak_id: String,
        masked: Option<&'static str>,
        is_autosome: bool,
    }

    let mut cands: Vec<Cand> = Vec::new();
    let mut calib_pairs: Vec<(u32, u32)> = Vec::new();
    let mut total_dropped: u64 = 0;

    for cid in 0..n_chroms {
        if !chroms[cid].is_autosome() && !chroms[cid].is_chrx() {
            continue;
        }
        let wins = &win_by_chrom[cid];
        if wins.is_empty() {
            continue;
        }
        let bl = &bl_by_chrom[cid];
        let canon = didx.get_str(chroms[cid].canonical_name);
        let is_auto = chroms[cid].is_autosome();

        for &meta in tracked.sites_on_chrom(cid) {
            let sc = site_counts[meta.site_idx as usize];
            total_dropped += sc.wasp_dropped as u64;
            let dp = sc.wasp_depth();
            if dp < cfg.min_dp {
                continue;
            }
            // Check blacklist
            let b_idx = bl.partition_point(|r| r.end <= meta.pos_0based);
            if b_idx < bl.len() && bl[b_idx].start <= meta.pos_0based {
                continue;
            }
            // Check target window overlap
            let w_idx = wins.partition_point(|&(_, e)| e <= meta.pos_0based);
            if w_idx >= wins.len() || wins[w_idx].0 > meta.pos_0based {
                continue;
            }
            let (ws, we) = wins[w_idx];
            // Require genuine heterozygous evidence (BOTH minor >= min_minor AND AF in [0.02, 0.98])
            let minor = sc.wasp_ref.min(sc.wasp_alt);
            let af = sc.wasp_alt as f64 / dp as f64;
            if minor < cfg.min_minor || !(0.02..=0.98).contains(&af) {
                continue;
            }
            let masked = if !is_auto {
                Some("ChrX")
            } else {
                builtin_masked_locus_label(canon, meta.pos_0based + 1)
            };
            if is_auto && masked.is_none() && (0.05..=0.95).contains(&af) {
                calib_pairs.push((dp, sc.wasp_alt));
            }
            cands.push(Cand {
                cid: cid as u16,
                meta,
                counts: sc,
                peak_id: format!("{}:{}-{}", didx.get_str(chroms[cid].name), ws, we),
                masked,
                is_autosome: is_auto,
            });
        }
    }

    let (p0_hat, rho_hat) = calibrate_p0_and_rho(&calib_pairs);

    let mut snps: Vec<AscaSnpCall> = Vec::with_capacity(cands.len());
    let mut pvals: Vec<f64> = Vec::with_capacity(cands.len());

    for c in cands {
        let dp = c.counts.wasp_depth();
        let alt = c.counts.wasp_alt;
        let r = c.counts.wasp_ref;
        let p_hat = (alt as f64 / dp as f64).clamp(1e-5, 1.0 - 1e-5);
        let ll_null = ln_bb_kernel(dp, alt, p0_hat, rho_hat);
        let ll_alt = ln_bb_kernel(dp, alt, p_hat, rho_hat);
        let lrt = (2.0 * (ll_alt - ll_null)).max(0.0);
        // Chi-square(df=1) tail probability: P(X >= lrt) = erfc(sqrt(lrt / 2))
        let pval = erfc((lrt * 0.5).sqrt()).clamp(1e-300, 1.0);
        let log2_ar = ((alt as f64 + 0.5) / (r as f64 + 0.5)).log2();
        pvals.push(pval);

        snps.push(AscaSnpCall {
            chrom: didx.get_str(chroms[c.cid as usize].name).to_owned(),
            chrom_id: c.cid,
            pos_1based: c.meta.pos_0based + 1,
            ref_base: twobit_to_base(c.meta.ref_2b) as char,
            alt_base: twobit_to_base(c.meta.alt_2b) as char,
            peak_id: c.peak_id,
            ref_wasp: r,
            alt_wasp: alt,
            dp_wasp: dp,
            alt_frac: alt as f64 / dp as f64,
            log2_alt_ref: log2_ar,
            wasp_dropped: c.counts.wasp_dropped,
            raw_ref: c.counts.ref_total(),
            raw_alt: c.counts.alt_total(),
            lrt_stat: lrt,
            pvalue: pval,
            fdr: 1.0,
            significant: false,
            masked_region: c
                .masked
                .unwrap_or(if c.is_autosome { "." } else { "ChrX" })
                .to_owned(),
        });
    }

    // Run BH FDR strictly on unmasked autosomal SNPs so naturally monoallelic ChrX/HLA/Imprinted
    // loci cannot pull down FDR thresholds for autosomal calls!
    let mut unmasked_indices: Vec<usize> = Vec::with_capacity(snps.len());
    let mut unmasked_pvals: Vec<f64> = Vec::with_capacity(snps.len());
    for (idx, (s, &p)) in snps.iter().zip(pvals.iter()).enumerate() {
        if s.masked_region == "." {
            unmasked_indices.push(idx);
            unmasked_pvals.push(p);
        }
    }
    let qvals = benjamini_hochberg(&unmasked_pvals);
    let mut sig_n = 0usize;
    for (idx, q) in unmasked_indices.into_iter().zip(qvals) {
        let s = &mut snps[idx];
        s.fdr = q;
        s.significant = q <= cfg.fdr_cut && (s.alt_frac - p0_hat).abs() >= 0.10;
        if s.significant {
            sig_n += 1;
        }
    }

    snps.sort_unstable_by(|a, b| {
        a.pvalue
            .total_cmp(&b.pvalue)
            .then_with(|| (a.chrom_id, a.pos_1based).cmp(&(b.chrom_id, b.pos_1based)))
    });

    AscaReport {
        wasp_enabled: cfg.wasp_enabled,
        null_alt_frac: p0_hat,
        estimated_rho: rho_hat,
        total_tested: snps.len(),
        significant_snps: sig_n,
        wasp_total_dropped: total_dropped,
        snps,
    }
}

/// Write `<prefix>.asca.snps.tsv.gz`.
pub fn write_asca_tsv_gz(out_prefix: &Path, report: &AscaReport) -> Result<()> {
    let path = Path::new(&format!("{}.asca.snps.tsv.gz", out_prefix.display())).to_path_buf();
    let f = File::create(&path).map_err(|e| DrongoError::io_path(&path, e))?;
    let mut w = BufWriter::new(GzEncoder::new(f, Compression::fast()));
    writeln!(
        w,
        "#WASP_Enabled={}\tNull_Alt_Frac={:.4}\tEstimated_Rho={:.5}\tTotal_Tested={}\tSignificant_SNPs={}\tWASP_Dropped_Obs={}",
        report.wasp_enabled,
        report.null_alt_frac,
        report.estimated_rho,
        report.total_tested,
        report.significant_snps,
        report.wasp_total_dropped
    )?;
    writeln!(
        w,
        "Chrom\tPos\tRef\tAlt\tPeak_ID\tRef_WASP\tAlt_WASP\tDP_WASP\tAlt_Frac\tLog2_Alt_Ref\tWASP_Dropped\tRaw_Ref\tRaw_Alt\tLRT_Stat\tP_Value\tFDR\tSignificant\tMasked_Region"
    )?;
    for s in &report.snps {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{}\t{}\t{}\t{:.3}\t{:.3e}\t{:.3e}\t{}\t{}",
            s.chrom,
            s.pos_1based,
            s.ref_base,
            s.alt_base,
            s.peak_id,
            s.ref_wasp,
            s.alt_wasp,
            s.dp_wasp,
            s.alt_frac,
            s.log2_alt_ref,
            s.wasp_dropped,
            s.raw_ref,
            s.raw_alt,
            s.lrt_stat,
            s.pvalue,
            s.fdr,
            s.significant,
            s.masked_region
        )?;
    }
    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ann::{build_gann_from_files, drongo_build_gann_config, BuildGannConfig, MmapAnn};
    use drongo_index::seq::{mix64, revcomp};
    use drongo_index::{build_didx_from_files, IndexBuildConfig, MmapDidx};
    use std::io::Write;

    #[test]
    fn test_native_wasp_drops_paralog_biased_reads_and_calls_true_asca() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("wasp_synth.fa");
        let didx_path = dir.path().join("wasp_synth.didx");
        let fp_tsv = dir.path().join("fp.tsv");
        let lann_path = dir.path().join("wasp.lann");

        // 60 kb synthetic chr1 containing a 400 bp paralogous segmental duplication:
        // Copy A = 10_000..10_400 (base 'A' at +200 -> pos 10_200)
        // Copy B = 40_000..40_400 (identical except 'G' at +200 -> pos 40_200!)
        // Unique locus = 25_000 (base 'C', alt 'T')
        let bases = *b"ACGT";
        let mut st = 0xDEAD_BEEF_CAFE_1111u64;
        let mut chr1: Vec<u8> = (0..60_000)
            .map(|_| {
                st = mix64(st);
                bases[(st & 3) as usize]
            })
            .collect();
        chr1[10_200] = b'A';
        let copy_a = chr1[10_000..10_400].to_vec();
        chr1[40_000..40_400].copy_from_slice(&copy_a);
        chr1[40_200] = b'G';
        chr1[25_000] = b'C';

        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&chr1).unwrap();
            writeln!(f).unwrap();
        }
        let icfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        let acfg = AlignConfig::default();
        let mut scratch = AlignScratch::new();

        // 1. Paralogous locus Copy A (pos 10_200, REF=A, ALT=G):
        //    A REF-carrying PE fragment (10_150..10_290) maps to Copy A,
        //    but flipping A->G makes it match Copy B perfectly at 40_150..40_290 -> WASP MUST DROP IT!
        let r1_para = &chr1[10_150..10_225];
        let r2_para = revcomp(&chr1[10_215..10_290]);
        let (a1, a2, pscore, psec, pmq) = match align_paired_reads(&didx, r1_para, &r2_para, &acfg, &mut scratch) {
            PairedAlignOutcome::Concordant {
                r1,
                r2,
                pair_score,
                pair_second_best,
                pair_mapq,
                ..
            } => (r1, r2, pair_score, pair_second_best, pair_mapq),
            other => panic!("expected concordant alignment at Copy A, got {other:?}"),
        };
        assert_eq!(a1.pos_0based, 10_150);
        let para_meta = TrackedSiteMeta {
            site_idx: 0,
            fp_idx: 0,
            pos_0based: 10_200,
            ref_2b: 0, // A
            alt_2b: 2, // G
            maf: 0.4,
            is_chrx_non_par: false,
        };
        let wasp_para = wasp_verify_paired(
            &didx,
            &a1,
            r1_para,
            &a2,
            &r2_para,
            pscore,
            psec,
            pmq,
            &[(para_meta, false, true)],
            &acfg,
            &mut scratch,
        );
        assert!(
            !wasp_para,
            "WASP must drop paralog-biased REF read whose ALT flip shifts to Copy B!"
        );

        // 2. Unique locus (pos 25_000, REF=C, ALT=T): WASP MUST KEEP both REF and ALT reads!
        let r1_uniq = &chr1[24_950..25_025];
        let r2_uniq = revcomp(&chr1[25_015..25_090]);
        let (u1, u2, uscore, usec, umq) = match align_paired_reads(&didx, r1_uniq, &r2_uniq, &acfg, &mut scratch) {
            PairedAlignOutcome::Concordant {
                r1,
                r2,
                pair_score,
                pair_second_best,
                pair_mapq,
                ..
            } => (r1, r2, pair_score, pair_second_best, pair_mapq),
            other => panic!("expected concordant alignment at unique locus, got {other:?}"),
        };
        let uniq_meta = TrackedSiteMeta {
            site_idx: 1,
            fp_idx: 1,
            pos_0based: 25_000,
            ref_2b: 1, // C
            alt_2b: 3, // T
            maf: 0.4,
            is_chrx_non_par: false,
        };
        assert!(
            wasp_verify_paired(
                &didx,
                &u1,
                r1_uniq,
                &u2,
                &r2_uniq,
                uscore,
                usec,
                umq,
                &[(uniq_meta, false, true)],
                &acfg,
                &mut scratch,
            ),
            "WASP must retain unique-locus read"
        );

        // 3. Empirical Beta-Binomial ASCA calibration + LRT + BH FDR:
        //    12 balanced diploid het SNPs (25/25) + 1 imbalanced true ASCA SNP (44 ref / 6 alt)
        {
            let mut f = File::create(&fp_tsv).unwrap();
            writeln!(f, "Chrom\tPos\tRef\tAlt\tMAF").unwrap();
            for i in 0..13u32 {
                let p1 = 20_000 + i * 500 + 1;
                let rb = chr1[(p1 - 1) as usize];
                let ab = if rb == b'A' { b'G' } else { b'A' };
                writeln!(f, "chr1\t{p1}\t{}\t{}\t0.40", rb as char, ab as char).unwrap();
            }
        }
        let bcfg = BuildGannConfig {
            fp_snps_path: Some(fp_tsv),
            ..drongo_build_gann_config()
        };
        build_gann_from_files(&lann_path, &bcfg).unwrap();
        let ann = MmapAnn::open(&lann_path).unwrap();
        let binding = crate::ann::bind_ann_to_didx(&ann, &didx).unwrap();
        let tracked = TrackedSiteIndex::build(&didx, &ann, &binding);

        let mut counts = vec![TrackedSiteCounts::default(); tracked.num_sites];
        for (i, c) in counts.iter_mut().enumerate() {
            if i == 5 {
                // True ASCA SNP: 44 REF / 6 ALT
                c.ref_fwd = 22;
                c.ref_rev = 22;
                c.alt_fwd = 3;
                c.alt_rev = 3;
                c.wasp_ref = 44;
                c.wasp_alt = 6;
            } else if i == 12 {
                // Homozygous SNP with 1 sequencing error (19 REF / 1 ALT) -> MUST be excluded!
                c.ref_fwd = 10;
                c.ref_rev = 9;
                c.alt_fwd = 1;
                c.wasp_ref = 19;
                c.wasp_alt = 1;
            } else {
                c.ref_fwd = 13;
                c.ref_rev = 12;
                c.alt_fwd = 12;
                c.alt_rev = 13;
                c.wasp_ref = 25;
                c.wasp_alt = 25;
            }
        }
        let windows = vec![EnrichedWindow {
            chrom_id: 0,
            start: 19_500,
            end: 27_000,
        }];
        let rep = call_asca(&didx, &tracked, &counts, &windows, &AscaConfig::default());
        assert_eq!(rep.total_tested, 12, "1-error homozygous SNP must be excluded");
        assert!((rep.null_alt_frac - 0.50).abs() < 0.05);
        assert_eq!(rep.significant_snps, 1);
        assert_eq!(rep.snps[0].pos_1based, 22_501);
        assert!(rep.snps[0].significant);
        assert!(rep.snps[0].fdr < 0.01);
    }

    #[test]
    fn test_wasp_soft_clipped_read_triggers_realign_symmetrically() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("wasp_clip.fa");
        let didx_path = dir.path().join("wasp_clip.didx");

        let bases = *b"ACGT";
        let mut seq = Vec::with_capacity(40_000);
        let mut st = 0xCAFE_BABE_9999_1111u64;
        for _ in 0..40_000 {
            st = mix64(st);
            seq.push(bases[(st & 3) as usize]);
        }
        seq[15_000] = b'A';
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
                embed_grch38_metadata: false,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();
        let cfg = AlignConfig::default();
        let mut sc = AlignScratch::new();
        let meta = TrackedSiteMeta {
            site_idx: 0,
            fp_idx: 0,
            pos_0based: 15_000,
            ref_2b: 0,
            alt_2b: 2,
            maf: 0.5,
            is_chrx_non_par: false,
        };
        let flip = |b: u8| match b {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        };
        // 20 bp mismatched left soft-clip + 130 bp matching [14_999..15_129]; SNP 15_000 is 1 bp past clip!
        let mut sc_ref: Vec<u8> = (0..20).map(|i| flip(seq[14_999 - 20 + i])).collect();
        sc_ref.extend_from_slice(&seq[14_999..15_129]);
        let SingleAlignOutcome::Mapped(ar) = align_single_read(&didx, &sc_ref, &cfg, &mut sc) else {
            panic!("expected clipped REF read to map");
        };
        assert_eq!(ar.pos_0based, 14_999);
        assert_eq!(ar.left_clip, 20);
        // Flipping REF->ALT shifts the soft-clip past pos 15_000; WASP must trigger & reject REF!
        assert!(
            !wasp_verify_single(&didx, &ar, &sc_ref, &[(meta, false, false)], &cfg, &mut sc),
            "WASP must trigger on left soft-clipped read near SNP and drop unilateral REF allele"
        );

        // Right-clipped SE + PE (`[130 bp ref][20 bp junk]`, SNP 2 bp before right aligned end)
        let r_snp = 15_127u32;
        let r_ref_b = seq[r_snp as usize];
        let r_alt_b = flip(r_ref_b);
        let r_meta = TrackedSiteMeta {
            site_idx: 1,
            fp_idx: 1,
            pos_0based: r_snp,
            ref_2b: drongo_index::seq::base_to_2bit(r_ref_b),
            alt_2b: drongo_index::seq::base_to_2bit(r_alt_b),
            maf: 0.5,
            is_chrx_non_par: false,
        };
        let mut r_clip_ref = seq[15_000..15_130].to_vec();
        for i in 0..20 {
            r_clip_ref.push(flip(seq[15_130 + i]));
        }
        let SingleAlignOutcome::Mapped(ar_r) = align_single_read(&didx, &r_clip_ref, &cfg, &mut sc)
        else {
            panic!("expected right-clipped REF read to map");
        };
        assert_eq!(ar_r.pos_0based, 15_000);
        assert!(ar_r.right_clip >= 18);
        assert!(
            !wasp_verify_single(&didx, &ar_r, &r_clip_ref, &[(r_meta, false, false)], &cfg, &mut sc),
            "WASP SE must reject right-clipped REF when flipped ALT clips past the SNP"
        );

        let mut r2_rev = seq[15_200..15_350].to_vec();
        r2_rev.reverse();
        for b in &mut r2_rev {
            *b = match *b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            };
        }
        if let PairedAlignOutcome::Concordant {
            r1: pr1,
            r2: pr2,
            pair_score,
            pair_second_best,
            pair_mapq,
            ..
        } = align_paired_reads(&didx, &r_clip_ref, &r2_rev, &cfg, &mut sc)
        {
            assert!(
                !wasp_verify_paired(
                    &didx,
                    &pr1,
                    &r_clip_ref,
                    &pr2,
                    &r2_rev,
                    pair_score,
                    pair_second_best,
                    pair_mapq,
                    &[(r_meta, false, false)],
                    &cfg,
                    &mut sc,
                ),
                "WASP PE must reject right-clipped REF when flipped ALT clips past the SNP"
            );
        } else {
            panic!("expected right-clipped PE read to align concordantly");
        }

        // Both-end-clipped SE (`[20 bp junk][110 bp ref][20 bp junk]`, SNP 2 bp before right end)
        let b_snp = 15_107u32;
        let b_ref_b = seq[b_snp as usize];
        let b_alt_b = flip(b_ref_b);
        let b_meta = TrackedSiteMeta {
            site_idx: 2,
            fp_idx: 2,
            pos_0based: b_snp,
            ref_2b: drongo_index::seq::base_to_2bit(b_ref_b),
            alt_2b: drongo_index::seq::base_to_2bit(b_alt_b),
            maf: 0.5,
            is_chrx_non_par: false,
        };
        let mut both_ref: Vec<u8> = (0..20).map(|i| flip(seq[15_000 - 20 + i])).collect();
        both_ref.extend_from_slice(&seq[15_000..15_110]);
        for i in 0..20 {
            both_ref.push(flip(seq[15_110 + i]));
        }
        let SingleAlignOutcome::Mapped(ar_b) = align_single_read(&didx, &both_ref, &cfg, &mut sc)
        else {
            panic!("expected both-end-clipped REF read to map");
        };
        assert!(ar_b.left_clip >= 18 && ar_b.right_clip >= 18);
        assert!(
            !wasp_verify_single(&didx, &ar_b, &both_ref, &[(b_meta, false, false)], &cfg, &mut sc),
            "WASP SE must reject both-end-clipped REF when flipped ALT clips past the SNP"
        );
    }
}
