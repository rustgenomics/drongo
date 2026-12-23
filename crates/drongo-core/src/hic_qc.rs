//! 3D chromatin conformation QC (`.hic_qc.tsv`) and log-binned `P(s)` contact-decay curve
//! (`.ps_curve.tsv`) for Hi-C, Micro-C, Omni-C, and HiChIP / PLAC-seq.
//!
//! Replaces `pairtools stats` + Dovetail `get_qc.py`:
//! - Exact 4DN pair-type breakdown (`UU`, `UR`, `RU`, `WW`, `MU`, `UM`, `MM`, `NU`, `UN`, `NN`, `DD`)
//! - `cis` vs `trans` contact counts and fractions
//! - Short-range `cis < 1 kb` orientation diagnostics (`FR` `+-` unligated/dangling, `RF` `-+`
//!   self-circle, `FF`/`RR` `++`/`--` same-strand baseline)
//! - Standard distance strata (`< 1 kb`, `1–10 kb`, `10–20 kb`, `>= 20 kb`, `100 kb–1 Mb`, `>= 1 Mb`)
//! - 64-bin log-spaced `P(s)` contact-decay curve (`100 bp`..`250 Mb`, 10 bins/decade) with local
//!   log-log slope `d(log10 P)/d(log10 s)`.

use crate::chromatin_qc::load_peaks_bed;
use crate::hic_dedup::HicContact;
use crate::{DrongoError, Result};
use drongo_align::{AssayPreset, PairType};
use drongo_index::MmapDidx;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::Arc;

/// Number of log-spaced `P(s)` bins covering `10^2` (100 bp) to `10^8.4` (~251 Mb) at 10 bins/decade.
pub const PS_NUM_BINS: usize = 64;
const PS_LOG10_MIN: f64 = 2.0; // 100 bp
const PS_BINS_PER_DECADE: f64 = 10.0;

/// Streaming accumulator for 3D Hi-C / Micro-C / HiChIP QC metrics.
#[derive(Clone, Debug)]
pub struct HicQcAccum {
    pub total_pairs: u64,
    /// Counts per `PairType` index (`0..=10`: UU, UR, RU, WW, MU, UM, MM, NU, UN, NN, DD).
    pub pair_type_counts: [u64; 11],
    pub chrm_pairs: u64,
    pub unique_contacts: u64,
    pub duplicate_contacts: u64,
    pub cis_contacts: u64,
    pub trans_contacts: u64,
    /// `< 1 kb` cis orientation counts after upper-triangular flip (`pos1 <= pos2`):
    /// `+-` (FR unligated/dangling), `-+` (RF self-circle), `++`/`--` (same-strand).
    pub cis_lt_1k_fr: u64,
    pub cis_lt_1k_rf: u64,
    pub cis_lt_1k_same: u64,
    pub cis_1k_10k: u64,
    pub cis_10k_20k: u64,
    pub cis_20k_100k: u64,
    pub cis_100k_1m: u64,
    pub cis_ge_1m: u64,
    /// Log-spaced `P(s)` contact counts (`100 bp`..`251 Mb`, 10 bins/decade).
    pub ps_counts: [u64; PS_NUM_BINS],
}

impl HicQcAccum {
    pub fn new() -> Self {
        Self {
            total_pairs: 0,
            pair_type_counts: [0; 11],
            chrm_pairs: 0,
            unique_contacts: 0,
            duplicate_contacts: 0,
            cis_contacts: 0,
            trans_contacts: 0,
            cis_lt_1k_fr: 0,
            cis_lt_1k_rf: 0,
            cis_lt_1k_same: 0,
            cis_1k_10k: 0,
            cis_10k_20k: 0,
            cis_20k_100k: 0,
            cis_100k_1m: 0,
            cis_ge_1m: 0,
            ps_counts: [0; PS_NUM_BINS],
        }
    }

    #[inline]
    pub fn record_raw_pair_type(&mut self, pt: PairType) {
        self.total_pairs += 1;
        let idx = (pt as usize).min(10);
        self.pair_type_counts[idx] += 1;
    }

    pub fn merge_raw(&mut self, other: &Self) {
        self.total_pairs += other.total_pairs;
        self.chrm_pairs += other.chrm_pairs;
        for (a, &b) in self.pair_type_counts.iter_mut().zip(&other.pair_type_counts) {
            *a += b;
        }
    }

    /// Deterministically merge post-dedup contact counters from a parallel
    /// `3 * lex_rank[chrom1] + {0, 1, 2}` shard.
    pub fn merge_dedup(&mut self, other: &Self) {
        self.unique_contacts += other.unique_contacts;
        self.cis_contacts += other.cis_contacts;
        self.trans_contacts += other.trans_contacts;
        self.cis_lt_1k_fr += other.cis_lt_1k_fr;
        self.cis_lt_1k_rf += other.cis_lt_1k_rf;
        self.cis_lt_1k_same += other.cis_lt_1k_same;
        self.cis_1k_10k += other.cis_1k_10k;
        self.cis_10k_20k += other.cis_10k_20k;
        self.cis_20k_100k += other.cis_20k_100k;
        self.cis_100k_1m += other.cis_100k_1m;
        self.cis_ge_1m += other.cis_ge_1m;
        for (a, &b) in self.ps_counts.iter_mut().zip(&other.ps_counts) {
            *a += b;
        }
    }

    /// Observe one surviving deduplicated contact during the post-sort dedup stream.
    #[inline]
    pub fn observe_dedup_contact(&mut self, c: &HicContact) {
        self.unique_contacts += 1;
        if !c.is_cis() {
            self.trans_contacts += 1;
            return;
        }
        self.cis_contacts += 1;
        let d = c.cis_dist();
        if d < 1_000 {
            match (c.strand1_rc(), c.strand2_rc()) {
                (false, true) => self.cis_lt_1k_fr += 1,  // +- (FR dangling / unligated)
                (true, false) => self.cis_lt_1k_rf += 1,  // -+ (RF self-circle)
                _ => self.cis_lt_1k_same += 1,            // ++ or -- (same-strand)
            }
        } else if d < 10_000 {
            self.cis_1k_10k += 1;
        } else if d < 20_000 {
            self.cis_10k_20k += 1;
        } else if d < 100_000 {
            self.cis_20k_100k += 1;
        } else if d < 1_000_000 {
            self.cis_100k_1m += 1;
        } else {
            self.cis_ge_1m += 1;
        }

        if d >= 100 {
            let bin = (((d as f64).log10() - PS_LOG10_MIN) * PS_BINS_PER_DECADE).floor() as isize;
            if (0..PS_NUM_BINS as isize).contains(&bin) {
                self.ps_counts[bin as usize] += 1;
            }
        }
    }

    pub fn cis_ge_20k(&self) -> u64 {
        self.cis_20k_100k + self.cis_100k_1m + self.cis_ge_1m
    }

    pub fn cis_lt_1k(&self) -> u64 {
        self.cis_lt_1k_fr + self.cis_lt_1k_rf + self.cis_lt_1k_same
    }
}

impl Default for HicQcAccum {
    fn default() -> Self {
        Self::new()
    }
}

/// Capture Hi-C / Promoter Capture Hi-C / RCMC bait-overlap summary appended to `.hic_qc.tsv`
/// whenever `--bait-bed` is supplied.
#[derive(Clone, Debug, Default)]
pub struct BaitCaptureQc {
    pub bait_regions: u64,
    pub bait_total_bp: u64,
    pub bait_pad_bp: u32,
    pub bait_regions_covered: u64,
    pub on_bait_pairs: u64,
    pub bait_bait_pairs: u64,
    pub bait_other_pairs: u64,
    pub off_bait_pairs: u64,
    pub capture_efficiency_pct: f64,
    pub filtered_pairs_emitted: bool,
}

/// Sorted, merged per-chromosome bait interval index for `O(log N)` streaming capture QC
/// and optional `--keep-on-bait-only` pair filtering.
#[derive(Clone, Debug)]
pub struct BaitIntervalIndex {
    /// Merged non-overlapping half-open `[start, end)` bait intervals per `chrom_id` (shared across shards).
    intervals: Arc<Vec<Vec<(u32, u32)>>>,
    /// Per-interval covered flags (at least one surviving unique contact anchor overlapped).
    covered: Vec<Vec<bool>>,
    pub bait_regions: u64,
    pub bait_total_bp: u64,
    pub bait_pad_bp: u32,
    pub on_bait_pairs: u64,
    pub bait_bait_pairs: u64,
    pub bait_other_pairs: u64,
    pub off_bait_pairs: u64,
}

impl BaitIntervalIndex {
    /// Load a plain or gzipped BED file of capture baits, apply symmetric `pad_bp`,
    /// clamp to chromosome bounds, and merge overlapping intervals per chromosome.
    pub fn load(path: &Path, didx: &MmapDidx, pad_bp: u32) -> Result<Self> {
        let chroms = didx.chroms();
        let n_chroms = chroms.len();
        let raw = load_peaks_bed(path, didx)?;
        let mut by_chr: Vec<Vec<(u32, u32)>> = vec![Vec::new(); n_chroms];
        for w in raw {
            let cid = w.chrom_id as usize;
            if cid >= n_chroms {
                continue;
            }
            let clen = chroms[cid].length;
            let s = w.start.saturating_sub(pad_bp);
            let e = w.end.saturating_add(pad_bp).min(clen);
            if e > s {
                by_chr[cid].push((s, e));
            }
        }
        let mut intervals: Vec<Vec<(u32, u32)>> = Vec::with_capacity(n_chroms);
        let mut covered: Vec<Vec<bool>> = Vec::with_capacity(n_chroms);
        let mut bait_regions = 0u64;
        let mut bait_total_bp = 0u64;
        for mut v in by_chr {
            v.sort_unstable();
            let mut merged: Vec<(u32, u32)> = Vec::with_capacity(v.len());
            for (s, e) in v {
                if let Some(last) = merged.last_mut() {
                    if s <= last.1 {
                        if e > last.1 {
                            last.1 = e;
                        }
                        continue;
                    }
                }
                merged.push((s, e));
            }
            bait_regions += merged.len() as u64;
            for &(s, e) in &merged {
                bait_total_bp += (e - s) as u64;
            }
            covered.push(vec![false; merged.len()]);
            intervals.push(merged);
        }
        if bait_regions == 0 {
            return Err(DrongoError::InvalidParam(format!(
                "--bait-bed '{}' contained 0 valid bait intervals matching index contigs",
                path.display()
            )));
        }
        Ok(Self {
            intervals: Arc::new(intervals),
            covered,
            bait_regions,
            bait_total_bp,
            bait_pad_bp: pad_bp,
            on_bait_pairs: 0,
            bait_bait_pairs: 0,
            bait_other_pairs: 0,
            off_bait_pairs: 0,
        })
    }

    #[inline]
    fn mark_overlap(&mut self, chrom_id: u16, start: u32, end: u32) -> bool {
        let cid = chrom_id as usize;
        if cid >= self.intervals.len() || end <= start {
            return false;
        }
        let ivs = &self.intervals[cid];
        if ivs.is_empty() {
            return false;
        }
        // First interval whose end > start (intervals are sorted and disjoint, so ends are strictly increasing)
        let mut idx = ivs.partition_point(|&(_, e)| e <= start);
        let mut hit = false;
        while idx < ivs.len() && ivs[idx].0 < end {
            self.covered[cid][idx] = true;
            hit = true;
            idx += 1;
        }
        hit
    }

    /// Observe one surviving deduplicated contact's two anchor intervals, updating capture counters
    /// and returning `(anchor1_on_bait, anchor2_on_bait)`.
    #[inline]
    pub fn observe_pair_overlap(
        &mut self,
        c1: u16,
        s1: u32,
        e1: u32,
        c2: u16,
        s2: u32,
        e2: u32,
    ) -> (bool, bool) {
        let h1 = self.mark_overlap(c1, s1, e1);
        let h2 = self.mark_overlap(c2, s2, e2);
        match (h1, h2) {
            (true, true) => {
                self.on_bait_pairs += 1;
                self.bait_bait_pairs += 1;
            }
            (true, false) | (false, true) => {
                self.on_bait_pairs += 1;
                self.bait_other_pairs += 1;
            }
            (false, false) => {
                self.off_bait_pairs += 1;
            }
        }
        (h1, h2)
    }

    /// Create a zeroed shard-local copy sharing the same `Arc` bait intervals for parallel Phase 2.
    pub fn spawn_empty_shard(&self) -> Self {
        Self {
            intervals: Arc::clone(&self.intervals),
            covered: self.intervals.iter().map(|v| vec![false; v.len()]).collect(),
            bait_regions: self.bait_regions,
            bait_total_bp: self.bait_total_bp,
            bait_pad_bp: self.bait_pad_bp,
            on_bait_pairs: 0,
            bait_bait_pairs: 0,
            bait_other_pairs: 0,
            off_bait_pairs: 0,
        }
    }

    /// Deterministically merge capture counters and covered-bait flags from a parallel shard.
    pub fn merge_from(&mut self, other: &Self) {
        self.on_bait_pairs += other.on_bait_pairs;
        self.bait_bait_pairs += other.bait_bait_pairs;
        self.bait_other_pairs += other.bait_other_pairs;
        self.off_bait_pairs += other.off_bait_pairs;
        for (dst, src) in self.covered.iter_mut().zip(&other.covered) {
            for (d, &s) in dst.iter_mut().zip(src) {
                *d |= s;
            }
        }
    }

    /// Finalize into a deterministic `BaitCaptureQc` summary report.
    pub fn finalize(&self, filtered_pairs_emitted: bool) -> BaitCaptureQc {
        let bait_regions_covered: u64 = self
            .covered
            .iter()
            .flat_map(|v| v.iter())
            .filter(|&&c| c)
            .count() as u64;
        let tot = self.on_bait_pairs + self.off_bait_pairs;
        let capture_efficiency_pct = if tot > 0 {
            100.0 * (self.on_bait_pairs as f64) / (tot as f64)
        } else {
            0.0
        };
        BaitCaptureQc {
            bait_regions: self.bait_regions,
            bait_total_bp: self.bait_total_bp,
            bait_pad_bp: self.bait_pad_bp,
            bait_regions_covered,
            on_bait_pairs: self.on_bait_pairs,
            bait_bait_pairs: self.bait_bait_pairs,
            bait_other_pairs: self.bait_other_pairs,
            off_bait_pairs: self.off_bait_pairs,
            capture_efficiency_pct,
            filtered_pairs_emitted,
        }
    }
}

/// Summary report emitted to `<prefix>.hic_qc.tsv` and `<prefix>.ps_curve.tsv`.
#[derive(Clone, Debug)]
pub struct HicQcReport {
    pub sample_name: String,
    pub assay: AssayPreset,
    pub walks_policy: String,
    pub wobble_bp: u32,
    pub accum: HicQcAccum,
    pub dup_pct: f64,
    pub cis_pct: f64,
    pub trans_pct: f64,
    pub cis_ge_20k_pct: f64,
    pub chrm_pct: f64,
    pub hichip_frip: Option<f64>,
    pub hichip_tss_enrichment: Option<f64>,
    pub bait_capture: Option<BaitCaptureQc>,
    pub elapsed_secs: f64,
}

impl HicQcReport {
    #[allow(clippy::too_many_arguments)]
    pub fn from_accum(
        sample_name: String,
        assay: AssayPreset,
        walks_policy: String,
        wobble_bp: u32,
        mut accum: HicQcAccum,
        duplicate_contacts: u64,
        hichip_frip: Option<f64>,
        hichip_tss_enrichment: Option<f64>,
        elapsed_secs: f64,
    ) -> Self {
        accum.duplicate_contacts = duplicate_contacts;
        accum.pair_type_counts[PairType::DD as usize] = duplicate_contacts;
        let tot_emitted = accum.unique_contacts + duplicate_contacts;
        let dup_pct = if tot_emitted > 0 {
            100.0 * (duplicate_contacts as f64) / (tot_emitted as f64)
        } else {
            0.0
        };
        let u = accum.unique_contacts.max(1) as f64;
        let cis_pct = if accum.unique_contacts > 0 {
            100.0 * (accum.cis_contacts as f64) / u
        } else {
            0.0
        };
        let trans_pct = if accum.unique_contacts > 0 {
            100.0 * (accum.trans_contacts as f64) / u
        } else {
            0.0
        };
        let cis_ge_20k_pct = if accum.unique_contacts > 0 {
            100.0 * (accum.cis_ge_20k() as f64) / u
        } else {
            0.0
        };
        let chrm_pct = if accum.total_pairs > 0 {
            100.0 * (accum.chrm_pairs as f64) / (accum.total_pairs as f64)
        } else {
            0.0
        };
        Self {
            sample_name,
            assay,
            walks_policy,
            wobble_bp,
            accum,
            dup_pct,
            cis_pct,
            trans_pct,
            cis_ge_20k_pct,
            chrm_pct,
            hichip_frip,
            hichip_tss_enrichment,
            bait_capture: None,
            elapsed_secs,
        }
    }

    pub fn with_bait_capture(mut self, bait_capture: Option<BaitCaptureQc>) -> Self {
        self.bait_capture = bait_capture;
        self
    }
}

/// Write `<prefix>.hic_qc.tsv` and `<prefix>.ps_curve.tsv`.
pub fn write_hic_qc_reports(out_prefix: &Path, rep: &HicQcReport) -> Result<()> {
    let qc_path = Path::new(&format!("{}.hic_qc.tsv", out_prefix.display())).to_path_buf();
    let mut w = BufWriter::new(File::create(&qc_path).map_err(|e| DrongoError::io_path(&qc_path, e))?);
    let a = &rep.accum;
    let pt = &a.pair_type_counts;
    writeln!(w, "Metric\tValue")?;
    writeln!(w, "Sample_Name\t{}", rep.sample_name)?;
    writeln!(w, "Assay\t{}", rep.assay.as_str())?;
    writeln!(w, "Walks_Policy\t{}", rep.walks_policy)?;
    writeln!(w, "Dedup_Wobble_bp\t{}", rep.wobble_bp)?;
    writeln!(w, "Total_Read_Pairs\t{}", a.total_pairs)?;
    writeln!(w, "PairType_UU\t{}", pt[PairType::UU as usize])?;
    writeln!(w, "PairType_UR\t{}", pt[PairType::UR as usize])?;
    writeln!(w, "PairType_RU\t{}", pt[PairType::RU as usize])?;
    writeln!(w, "PairType_WW\t{}", pt[PairType::WW as usize])?;
    writeln!(w, "PairType_MU\t{}", pt[PairType::MU as usize])?;
    writeln!(w, "PairType_UM\t{}", pt[PairType::UM as usize])?;
    writeln!(w, "PairType_MM\t{}", pt[PairType::MM as usize])?;
    writeln!(w, "PairType_NU\t{}", pt[PairType::NU as usize])?;
    writeln!(w, "PairType_UN\t{}", pt[PairType::UN as usize])?;
    writeln!(w, "PairType_NN\t{}", pt[PairType::NN as usize])?;
    writeln!(w, "Unique_Valid_Contacts\t{}", a.unique_contacts)?;
    writeln!(w, "Duplicate_Contacts_DD\t{}", a.duplicate_contacts)?;
    writeln!(w, "Duplicate_Pct\t{:.2}", rep.dup_pct)?;
    writeln!(w, "ChrM_Pct\t{:.2}", rep.chrm_pct)?;
    writeln!(w, "Cis_Contacts\t{}", a.cis_contacts)?;
    writeln!(w, "Cis_Pct\t{:.2}", rep.cis_pct)?;
    writeln!(w, "Trans_Contacts\t{}", a.trans_contacts)?;
    writeln!(w, "Trans_Pct\t{:.2}", rep.trans_pct)?;
    writeln!(w, "Cis_LT_1kb_Total\t{}", a.cis_lt_1k())?;
    writeln!(w, "Cis_LT_1kb_FR_Unligated\t{}", a.cis_lt_1k_fr)?;
    writeln!(w, "Cis_LT_1kb_RF_SelfCircle\t{}", a.cis_lt_1k_rf)?;
    writeln!(w, "Cis_LT_1kb_SameStrand\t{}", a.cis_lt_1k_same)?;
    writeln!(w, "Cis_1kb_10kb\t{}", a.cis_1k_10k)?;
    writeln!(w, "Cis_10kb_20kb\t{}", a.cis_10k_20k)?;
    writeln!(w, "Cis_GE_20kb\t{}", a.cis_ge_20k())?;
    writeln!(w, "Cis_GE_20kb_Pct\t{:.2}", rep.cis_ge_20k_pct)?;
    writeln!(w, "Cis_100kb_1Mb\t{}", a.cis_100k_1m)?;
    writeln!(w, "Cis_GE_1Mb\t{}", a.cis_ge_1m)?;
    if let Some(frip) = rep.hichip_frip {
        writeln!(w, "Anchor_1D_FRiP\t{frip:.4}")?;
    }
    if let Some(tss) = rep.hichip_tss_enrichment {
        writeln!(w, "Anchor_1D_TSS_Enrichment\t{tss:.3}")?;
    }
    if let Some(ref bc) = rep.bait_capture {
        writeln!(w, "Bait_Regions\t{}", bc.bait_regions)?;
        writeln!(w, "Bait_Total_bp\t{}", bc.bait_total_bp)?;
        writeln!(w, "Bait_Pad_bp\t{}", bc.bait_pad_bp)?;
        writeln!(w, "Bait_Regions_Covered\t{}", bc.bait_regions_covered)?;
        writeln!(w, "On_Bait_Pairs\t{}", bc.on_bait_pairs)?;
        writeln!(w, "Bait_Bait_Pairs\t{}", bc.bait_bait_pairs)?;
        writeln!(w, "Bait_Other_Pairs\t{}", bc.bait_other_pairs)?;
        writeln!(w, "Off_Bait_Pairs\t{}", bc.off_bait_pairs)?;
        writeln!(w, "Capture_Efficiency_Pct\t{:.2}", bc.capture_efficiency_pct)?;
        writeln!(w, "Pairs_Filtered_To_Baits\t{}", bc.filtered_pairs_emitted)?;
    }
    w.flush()?;

    // Write log-binned `P(s)` contact-decay curve (`<prefix>.ps_curve.tsv`)
    let ps_path = Path::new(&format!("{}.ps_curve.tsv", out_prefix.display())).to_path_buf();
    let mut pw = BufWriter::new(File::create(&ps_path).map_err(|e| DrongoError::io_path(&ps_path, e))?);
    writeln!(
        pw,
        "Bin_Start_bp\tBin_End_bp\tBin_Mid_bp\tContacts\tContact_Density_Per_bp\tLog10_Slope"
    )?;
    let mut mids = [0.0_f64; PS_NUM_BINS];
    let mut densities = [0.0_f64; PS_NUM_BINS];
    let tot_cis = a.cis_contacts.max(1) as f64;
    for b in 0..PS_NUM_BINS {
        let s = 10.0_f64.powf(PS_LOG10_MIN + (b as f64) / PS_BINS_PER_DECADE);
        let e = 10.0_f64.powf(PS_LOG10_MIN + ((b + 1) as f64) / PS_BINS_PER_DECADE);
        let width = (e - s).max(1.0);
        mids[b] = (s * e).sqrt();
        densities[b] = (a.ps_counts[b] as f64) / (width * tot_cis);
    }
    for b in 0..PS_NUM_BINS {
        let s = 10.0_f64.powf(PS_LOG10_MIN + (b as f64) / PS_BINS_PER_DECADE).round() as u64;
        let e = 10.0_f64.powf(PS_LOG10_MIN + ((b + 1) as f64) / PS_BINS_PER_DECADE).round() as u64;
        let slope_s = if b > 0
            && b + 1 < PS_NUM_BINS
            && densities[b - 1] > 0.0
            && densities[b + 1] > 0.0
        {
            let dy = densities[b + 1].log10() - densities[b - 1].log10();
            let dx = mids[b + 1].log10() - mids[b - 1].log10();
            format!("{:.3}", dy / dx)
        } else {
            "NA".to_owned()
        };
        writeln!(
            pw,
            "{s}\t{e}\t{:.1}\t{}\t{:.6e}\t{slope_s}",
            mids[b], a.ps_counts[b], densities[b]
        )?;
    }
    pw.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use drongo_index::seq::mix64;
    use drongo_index::{build_didx_from_files, IndexBuildConfig, MmapDidx};

    #[test]
    fn test_bait_interval_index_rejects_empty_or_unmatched_bed() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("bait_test.fa");
        let didx_path = dir.path().join("bait_test.didx");
        {
            let mut f = File::create(&fa_path).unwrap();
            let bases = *b"ACGT";
            let mut st = 0xBEEF_1234_5678_9ABCu64;
            writeln!(f, ">chr1").unwrap();
            let seq: Vec<u8> = (0..50_000)
                .map(|_| {
                    st = mix64(st);
                    bases[(st & 3) as usize]
                })
                .collect();
            f.write_all(&seq).unwrap();
            writeln!(f).unwrap();
        }
        let icfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        // 1. Completely empty BED -> DrongoError::InvalidParam
        let empty_bed = dir.path().join("empty.bed");
        File::create(&empty_bed).unwrap();
        let err_empty = BaitIntervalIndex::load(&empty_bed, &didx, 500).unwrap_err();
        assert!(
            matches!(err_empty, DrongoError::InvalidParam(_)),
            "expected InvalidParam for empty bait BED, got {err_empty:?}"
        );

        // 2. Unmatched contig names -> DrongoError::InvalidParam
        let unmatched_bed = dir.path().join("unmatched.bed");
        {
            let mut f = File::create(&unmatched_bed).unwrap();
            writeln!(f, "chrNonExistent\t1000\t2000").unwrap();
        }
        let err_unmatched = BaitIntervalIndex::load(&unmatched_bed, &didx, 500).unwrap_err();
        assert!(
            matches!(err_unmatched, DrongoError::InvalidParam(_)),
            "expected InvalidParam for unmatched bait contigs, got {err_unmatched:?}"
        );

        // 3. Valid BED loads and shares Arc intervals across spawned shards
        let valid_bed = dir.path().join("valid.bed");
        {
            let mut f = File::create(&valid_bed).unwrap();
            writeln!(f, "chr1\t5000\t6000").unwrap();
        }
        let idx = BaitIntervalIndex::load(&valid_bed, &didx, 500).unwrap();
        assert_eq!(idx.bait_regions, 1);
        let shard = idx.spawn_empty_shard();
        assert!(Arc::ptr_eq(&idx.intervals, &shard.intervals));
    }
}
