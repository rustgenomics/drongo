//! Lightweight internal enriched-window pass (`< 0.3 s` on in-memory nuclear fragments),
//! ENCODE TSS enrichment on 5' Tn5 cut sites, insert-size nucleosome periodicity QC,
//! external `--peaks <bed>` loader, `.chromatin_qc.tsv`, and unified 2-line horizontal `.qc.tsv`.

use crate::{DrongoError, Result};
use drongo_align::{AssayPreset, LibraryComplexity, Tn5ShiftMode, UniqueFragment};
use drongo_index::format::{NRunRecord, BIN_FLAG_BLACKLIST};
use drongo_index::seq::canonical_chrom_loris;
use drongo_index::{IntervalRecord, MmapDidx};
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use genomics_core::stats::poisson_sf;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

/// Resolution of the internal enriched-window pass (200 bp bins).
pub const ENRICH_BIN_BP: u32 = 200;

/// One internal enriched window (strictly for FRiP, off-peak background masking & variant/ASCA scope).
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct EnrichedWindow {
    pub chrom_id: u32,
    pub start: u32,
    pub end: u32,
}

/// Insert-size distribution & nucleosome periodicity summary.
#[derive(Clone, Debug, Default)]
pub struct InsertSizeQc {
    pub paired_fragments: u64,
    pub mean_bp: f64,
    pub median_bp: u32,
    /// Nucleosome-free region fraction (`< 100 bp`).
    pub nfr_frac: f64,
    /// Mononucleosome fraction (`180..=247 bp`).
    pub mono_nuc_frac: f64,
    /// Dinucleosome fraction (`315..=473 bp`).
    pub di_nuc_frac: f64,
    /// Trinucleosome fraction (`558..=615 bp`).
    pub tri_nuc_frac: f64,
    /// Ratio of NFR to mononucleosome fragments (ATAC/CUT&RUN QC).
    pub nfr_to_mono_ratio: f64,
    /// Nucleosome periodicity score (`mono_peak_density / trough_120_150_density`).
    pub periodicity_score: f64,
}

impl InsertSizeQc {
    /// Summarize from a `0..=2000` bp insert-size histogram (`hist[len] = count`).
    pub fn from_histogram(hist: &[u64]) -> Self {
        let total: u64 = hist.iter().sum();
        if total == 0 {
            return Self::default();
        }
        let mut weighted_sum = 0u64;
        let mut cum = 0u64;
        let half = total.div_ceil(2);
        let mut median_bp = 0u32;
        let mut found_med = false;

        let mut nfr = 0u64;
        let mut mono = 0u64;
        let mut di = 0u64;
        let mut tri = 0u64;
        let mut mono_peak = 0u64;
        let mut trough = 0u64;

        for (len, &cnt) in hist.iter().enumerate() {
            if cnt == 0 {
                continue;
            }
            weighted_sum = weighted_sum.saturating_add((len as u64).saturating_mul(cnt));
            cum += cnt;
            if !found_med && cum >= half {
                median_bp = len as u32;
                found_med = true;
            }
            if len < 100 {
                nfr += cnt;
            } else if (180..=247).contains(&len) {
                mono += cnt;
            } else if (315..=473).contains(&len) {
                di += cnt;
            } else if (558..=615).contains(&len) {
                tri += cnt;
            }
            if (185..=215).contains(&len) {
                mono_peak += cnt;
            }
            if (125..=155).contains(&len) {
                trough += cnt;
            }
        }
        let tf = total as f64;
        let nfr_frac = (nfr as f64) / tf;
        let mono_nuc_frac = (mono as f64) / tf;
        let di_nuc_frac = (di as f64) / tf;
        let tri_nuc_frac = (tri as f64) / tf;
        let nfr_to_mono_ratio = if mono > 0 {
            (nfr as f64) / (mono as f64)
        } else {
            0.0
        };
        let periodicity_score = if trough > 0 {
            (mono_peak as f64) / (trough as f64)
        } else {
            0.0
        };
        Self {
            paired_fragments: total,
            mean_bp: (weighted_sum as f64) / tf,
            median_bp,
            nfr_frac,
            mono_nuc_frac,
            di_nuc_frac,
            tri_nuc_frac,
            nfr_to_mono_ratio,
            periodicity_score,
        }
    }
}

/// Assay-aware, peak-caller-independent chromatin signal quality status.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum SignalQcStatus {
    /// Clean chromatin signal passing assay-appropriate signal & complexity checks.
    Pass,
    /// Weak or borderline chromatin enrichment (review tracks / depth / antibody).
    WarnLowSignal,
    /// Enriched chromatin signal but severe PCR bottleneck / low library complexity.
    WarnLowComplexity,
    /// Weak/moderate CUT&RUN or CUT&Tag signal heavily skewed to open promoters ("ATAC-ification").
    WarnOpenChromatinLeakage,
    /// Flat background library lacking genuine chromatin enrichment (dead antibody / Input / IgG).
    FailFlatBackground,
    /// Declared background control (`--assay input` or `--assay igg`); exempt from enrichment failure.
    ControlExempt,
    /// Non-enrichment assay (`wgs`, `hic`, `microc`) where peak-enrichment QC does not apply.
    #[default]
    NotApplicable,
}

impl SignalQcStatus {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Pass => "PASS",
            Self::WarnLowSignal => "WARN_LOW_SIGNAL",
            Self::WarnLowComplexity => "WARN_LOW_COMPLEXITY",
            Self::WarnOpenChromatinLeakage => "WARN_OPEN_CHROMATIN_LEAKAGE",
            Self::FailFlatBackground => "FAIL_FLAT_BACKGROUND",
            Self::ControlExempt => "Control_Exempt",
            Self::NotApplicable => "Not_Applicable",
        }
    }

    /// Returns `true` only for hard failure verdicts (`FAIL_*`) that trigger `--fail-on-bad-qc`.
    pub const fn is_fail(self) -> bool {
        matches!(self, Self::FailFlatBackground)
    }
}

/// Peak-caller-independent chromatin signal quality metrics (`< 50 ms` on in-memory nuclear fragments).
#[derive(Copy, Clone, Debug, Default)]
pub struct SignalQcMetrics {
    /// Median fold-enrichment of the top 500 post-dedup, MAPQ>=20, non-blacklisted,
    /// multi-start 1 kb windows over their local 10 kb flanking background.
    pub top500_snr: f64,
    /// Excess Jensen-Shannon Distance (base-2, in `[0, 1]`) over mappable non-blacklisted
    /// autosomal 1 kb bins after local 400 kb trimmed-mean CNV detrending and exact
    /// block-wise Poisson-null subtraction.
    pub detrended_jsd: f64,
    /// Strand cross-correlation Normalized Strand Coefficient (`ChIP_NSC`), computed ONLY
    /// when `assay == AssayPreset::Chip` (`None` / `NA` for ATAC, CUT&RUN, CUT&Tag, WGS, Hi-C).
    pub chip_nsc: Option<f64>,
    /// Strand cross-correlation Relative Strand Coefficient (`ChIP_RSC`), computed ONLY
    /// when `assay == AssayPreset::Chip` (`None` / `NA` for ATAC, CUT&RUN, CUT&Tag, WGS, Hi-C).
    pub chip_rsc: Option<f64>,
    /// Fraction of Top500 enriched windows overlapping a `.didx` TSS (`±2 kb`).
    pub top500_promoter_frac: f64,
    /// Final assay-aware signal QC status.
    pub status: SignalQcStatus,
}

impl SignalQcMetrics {
    pub const fn not_applicable() -> Self {
        Self {
            top500_snr: 0.0,
            detrended_jsd: 0.0,
            chip_nsc: None,
            chip_rsc: None,
            top500_promoter_frac: 0.0,
            status: SignalQcStatus::NotApplicable,
        }
    }

    pub const fn control_exempt() -> Self {
        Self {
            top500_snr: 0.0,
            detrended_jsd: 0.0,
            chip_nsc: None,
            chip_rsc: None,
            top500_promoter_frac: 0.0,
            status: SignalQcStatus::ControlExempt,
        }
    }
}

/// Complete Phase 1 chromatin QC summary emitted to `.chromatin_qc.tsv` (and `.qc.tsv`).
#[derive(Clone, Debug)]
pub struct ChromatinQcReport {
    pub sample_name: String,
    pub assay: AssayPreset,
    pub total_read_pairs: u64,
    pub mapped_pairs: u64,
    pub concordant_pairs: u64,
    pub chrm_pairs: u64,
    pub chrm_pct: f64,
    pub blacklist_frags: u64,
    pub blacklist_pct: f64,
    pub adapter_trimmed_pct: f64,
    pub polyg_trimmed_pct: f64,
    pub complexity: LibraryComplexity,
    pub insert_qc: InsertSizeQc,
    pub tss_enrichment: f64,
    pub tss_sites_evaluated: usize,
    pub internal_windows_count: usize,
    pub internal_windows_bp: u64,
    pub internal_window_frip: f64,
    pub external_peaks_count: Option<usize>,
    pub external_peak_frip: Option<f64>,
    pub track_norm_mode: String,
    pub track_scale_factor: f64,
    pub cpm_scale_factor: f64,
    pub spikein_species: String,
    pub spikein_unique_reads: u64,
    pub spikein_scale_factor: Option<f64>,
    pub signal_qc: SignalQcMetrics,
    pub elapsed_secs: f64,
}

/// Load external user peaks (`--peaks <bed>`, plain or `.gz`, 0-based half-open) sorted & merged per chrom.
pub fn load_peaks_bed(path: &Path, didx: &MmapDidx) -> Result<Vec<EnrichedWindow>> {
    let mut f = File::open(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    f.seek(SeekFrom::Start(0))?;
    let mut rdr: Box<dyn BufRead> = if n >= 2 && magic == [0x1F, 0x8B] {
        Box::new(BufReader::new(MultiGzDecoder::new(BufReader::new(f))))
    } else {
        Box::new(BufReader::new(f))
    };

    let mut canon_to_cid: FxHashMap<String, u32> = FxHashMap::default();
    for (cid, c) in didx.chroms().iter().enumerate() {
        canon_to_cid
            .entry(didx.get_str(c.canonical_name).to_owned())
            .or_insert(cid as u32);
    }

    let mut raw: Vec<EnrichedWindow> = Vec::new();
    let mut line = String::new();
    loop {
        line.clear();
        if rdr.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with("track") || s.starts_with("browser") {
            continue;
        }
        let mut it = s.split('\t');
        let (Some(ch), Some(st_s), Some(en_s)) = (it.next(), it.next(), it.next()) else {
            continue;
        };
        let canon = canonical_chrom_loris(ch);
        let Some(&cid) = canon_to_cid.get(&canon) else {
            continue;
        };
        let (Ok(st), Ok(en)) = (st_s.parse::<u32>(), en_s.parse::<u32>()) else {
            continue;
        };
        let clen = didx.chroms()[cid as usize].length;
        let sc = st.min(clen);
        let ec = en.min(clen);
        if ec > sc {
            raw.push(EnrichedWindow {
                chrom_id: cid,
                start: sc,
                end: ec,
            });
        }
    }

    raw.sort_unstable_by_key(|w| (w.chrom_id, w.start, w.end));
    let mut merged: Vec<EnrichedWindow> = Vec::with_capacity(raw.len());
    for w in raw {
        if let Some(last) = merged.last_mut() {
            if last.chrom_id == w.chrom_id && w.start <= last.end {
                last.end = last.end.max(w.end);
                continue;
            }
        }
        merged.push(w);
    }
    Ok(merged)
}

/// Fast `< 0.3 s` internal enriched-window pass on coordinate-sorted nuclear fragments.
/// Strictly for computing FRiP, separating off-peak background for DNA sex/CNV, and scoping variants/ASCA.
pub fn find_internal_enriched_windows(
    didx: &MmapDidx,
    sorted_frags: &[UniqueFragment],
    assay: AssayPreset,
    tn5_mode: Tn5ShiftMode,
) -> Vec<EnrichedWindow> {
    if sorted_frags.is_empty() {
        return Vec::new();
    }
    let chroms = didx.chroms();
    let mut ranges = vec![(0usize, 0usize); chroms.len()];
    {
        let mut i = 0usize;
        while i < sorted_frags.len() {
            let cid = sorted_frags[i].chrom_id as usize;
            let s = i;
            while i < sorted_frags.len() && (sorted_frags[i].chrom_id as usize) == cid {
                i += 1;
            }
            ranges[cid] = (s, i);
        }
    }

    let blacklist = didx.blacklist();
    let mut bl_ranges = vec![(0usize, 0usize); chroms.len()];
    {
        let mut i = 0usize;
        while i < blacklist.len() {
            let cid = blacklist[i].chrom_id as usize;
            let s = i;
            while i < blacklist.len() && (blacklist[i].chrom_id as usize) == cid {
                i += 1;
            }
            bl_ranges[cid] = (s, i);
        }
    }

    let total_nuclear_bp: u64 = chroms
        .iter()
        .filter(|c| !c.is_chrm() && !c.is_spikein())
        .map(|c| c.length as u64)
        .sum();
    let total_bins = (total_nuclear_bp / (ENRICH_BIN_BP as u64)).max(1);
    let genome_mean = (sorted_frags.len() as f64) / (total_bins as f64);
    let min_bin_cnt = (3.0 * genome_mean).ceil().max(5.0) as u32;
    let merge_gap: u32 = if matches!(assay, AssayPreset::Chip | AssayPreset::HiChip) {
        500
    } else {
        200
    };
    let flank_pad: u32 = 150;

    let per_chrom: Vec<Vec<EnrichedWindow>> = (0..chroms.len())
        .into_par_iter()
        .map(|cid| {
            let c = &chroms[cid];
            let (rs, re) = ranges[cid];
            if rs == re || c.is_chrm() || c.is_spikein() {
                return Vec::new();
            }
            let n_bins = (c.length as usize).div_ceil(ENRICH_BIN_BP as usize);
            if n_bins == 0 {
                return Vec::new();
            }
            let mut bins = vec![0u32; n_bins];
            for fr in &sorted_frags[rs..re] {
                if let Some((s, e)) = fr.shifted_interval(tn5_mode, c.length) {
                    let mid = s + (e - s) / 2;
                    let bi = (mid / ENRICH_BIN_BP) as usize;
                    if bi < n_bins {
                        bins[bi] = bins[bi].saturating_add(1);
                    }
                }
            }

            // Mask blacklist bins
            let (bs, be) = bl_ranges[cid];
            for iv in &blacklist[bs..be] {
                let b0 = (iv.start / ENRICH_BIN_BP) as usize;
                let b1 = (iv.end.saturating_sub(1) / ENRICH_BIN_BP) as usize;
                for slot in &mut bins[b0.min(n_bins)..=b1.min(n_bins - 1)] {
                    *slot = 0;
                }
            }

            // 10 kb local background via O(N) prefix sums (50 bins = 10,000 bp)
            let mut prefix = vec![0u64; n_bins + 1];
            for (i, &cnt) in bins.iter().enumerate() {
                prefix[i + 1] = prefix[i] + (cnt as u64);
            }
            const HALF_WIN: usize = 25; // ±25 bins = 10 kb window

            let mut flagged: Vec<(u32, u32)> = Vec::new();
            for (bi, &cnt) in bins.iter().enumerate() {
                if cnt < min_bin_cnt {
                    continue;
                }
                let lo = bi.saturating_sub(HALF_WIN);
                let hi = (bi + HALF_WIN + 1).min(n_bins);
                let local_mean = ((prefix[hi] - prefix[lo]) as f64) / ((hi - lo) as f64);
                let lambda = genome_mean.max(local_mean).max(0.05);
                // Upper-tail Poisson p-value P(X >= cnt | lambda) = P(X > cnt - 1 | lambda)
                let p_val = poisson_sf((cnt - 1) as u64, lambda);
                if p_val < 1e-5 {
                    let st = (bi as u32) * ENRICH_BIN_BP;
                    let en = (st + ENRICH_BIN_BP).min(c.length);
                    if let Some(last) = flagged.last_mut() {
                        if st <= last.1 + merge_gap {
                            last.1 = en;
                            continue;
                        }
                    }
                    flagged.push((st, en));
                }
            }

            // Pad ±150 bp and merge any newly overlapping windows
            let mut out: Vec<EnrichedWindow> = Vec::with_capacity(flagged.len());
            for (s, e) in flagged {
                let ps = s.saturating_sub(flank_pad);
                let pe = e.saturating_add(flank_pad).min(c.length);
                if let Some(last) = out.last_mut() {
                    if ps <= last.end {
                        last.end = last.end.max(pe);
                        continue;
                    }
                }
                out.push(EnrichedWindow {
                    chrom_id: cid as u32,
                    start: ps,
                    end: pe,
                });
            }
            out
        })
        .collect();

    per_chrom.into_iter().flatten().collect()
}

/// Count how many fragments overlap sorted, non-overlapping `windows` (O(N + W) two-pointer sweep).
pub fn count_fragments_in_windows(
    didx: &MmapDidx,
    sorted_frags: &[UniqueFragment],
    windows: &[EnrichedWindow],
    tn5_mode: Tn5ShiftMode,
) -> u64 {
    if sorted_frags.is_empty() || windows.is_empty() {
        return 0;
    }
    let chroms = didx.chroms();
    let mut wi = 0usize;
    let mut in_win = 0u64;
    for fr in sorted_frags {
        let cid = fr.chrom_id as u32;
        let clen = chroms[cid as usize].length;
        let Some((s, e)) = fr.shifted_interval(tn5_mode, clen) else {
            continue;
        };
        // Advance `wi` strictly on monotonic raw `fr.start` (SE `+` shifts +4 while `-` stays 0,
        // so shifted `s` can step backward by 4 bp across consecutive SE reads!).
        while wi < windows.len()
            && (windows[wi].chrom_id < cid
                || (windows[wi].chrom_id == cid && windows[wi].end <= fr.start))
        {
            wi += 1;
        }
        let mut k = wi;
        while k < windows.len() && windows[k].chrom_id == cid && windows[k].start < e {
            if windows[k].end > s {
                in_win += 1;
                break;
            }
            k += 1;
        }
    }
    in_win
}

/// Count fragments overlapping `.didx` blacklist intervals (O(N + B) two-pointer sweep).
pub fn count_blacklist_fragments(
    sorted_frags: &[UniqueFragment],
    blacklist: &[IntervalRecord],
) -> u64 {
    if sorted_frags.is_empty() || blacklist.is_empty() {
        return 0;
    }
    let mut bi = 0usize;
    let mut hit = 0u64;
    for fr in sorted_frags {
        let cid = fr.chrom_id as u32;
        while bi < blacklist.len()
            && (blacklist[bi].chrom_id < cid
                || (blacklist[bi].chrom_id == cid && blacklist[bi].end <= fr.start))
        {
            bi += 1;
        }
        if bi < blacklist.len() && blacklist[bi].chrom_id == cid && blacklist[bi].start < fr.end {
            hit += 1;
        }
    }
    hit
}

/// Compute ENCODE-standard TSS enrichment score on **5' Tn5/fragment cut sites** within `±2000 bp`
/// around `.didx` `TssSites`, normalized to the outer `±1900..2000 bp` flanking background.
pub fn compute_tss_enrichment(
    didx: &MmapDidx,
    sorted_frags: &[UniqueFragment],
    tn5_mode: Tn5ShiftMode,
) -> (f64, usize) {
    const FLANK: i64 = 2000;
    const PROFILE_LEN: usize = (2 * FLANK + 1) as usize; // 4001 bp
    let tss_all = didx.tss_sites();
    if tss_all.is_empty() || sorted_frags.is_empty() {
        return (0.0, 0);
    }
    let chroms = didx.chroms();
    let mut ranges = vec![(0usize, 0usize); chroms.len()];
    {
        let mut i = 0usize;
        while i < sorted_frags.len() {
            let cid = sorted_frags[i].chrom_id as usize;
            let s = i;
            while i < sorted_frags.len() && (sorted_frags[i].chrom_id as usize) == cid {
                i += 1;
            }
            ranges[cid] = (s, i);
        }
    }

    let profile: Vec<u64> = (0..chroms.len())
        .into_par_iter()
        .map(|cid| {
            let c = &chroms[cid];
            let (rs, re) = ranges[cid];
            if rs == re || c.tss_count == 0 {
                return vec![0u64; PROFILE_LEN];
            }
            let c_tss = &tss_all[c.tss_offset as usize..(c.tss_offset + c.tss_count) as usize];
            let mut cuts: Vec<u32> = Vec::with_capacity((re - rs) * 2);
            for fr in &sorted_frags[rs..re] {
                let (c1, c2) = fr.cut_sites(tn5_mode, c.length);
                if let Some(p) = c1 {
                    cuts.push(p);
                }
                if let Some(p) = c2 {
                    cuts.push(p);
                }
            }
            cuts.sort_unstable();

            let mut local = vec![0u64; PROFILE_LEN];
            for t in c_tss {
                let tpos = t.pos as i64;
                let lo = (tpos - FLANK).max(0) as u32;
                let hi = (tpos + FLANK).min((c.length as i64) - 1) as u32;
                let idx0 = cuts.partition_point(|&p| p < lo);
                let mut idx = idx0;
                while idx < cuts.len() && cuts[idx] <= hi {
                    let rel = (cuts[idx] as i64) - tpos;
                    let oriented = if t.is_pos_strand() { rel } else { -rel };
                    let bin = (oriented + FLANK) as usize;
                    if bin < PROFILE_LEN {
                        local[bin] += 1;
                    }
                    idx += 1;
                }
            }
            local
        })
        .reduce(
            || vec![0u64; PROFILE_LEN],
            |mut a, b| {
                for (x, y) in a.iter_mut().zip(b) {
                    *x += y;
                }
                a
            },
        );

    // Outer 100 bp on each side (`0..100` and `3901..4001`, 200 bp total) as background
    let flank_sum: u64 = profile[..100].iter().sum::<u64>()
        + profile[PROFILE_LEN - 100..].iter().sum::<u64>();
    let bg_mean = (flank_sum as f64) / 200.0;
    if bg_mean <= 1e-9 {
        return (0.0, tss_all.len());
    }

    // Smooth with a 101-bp (±50 bp) rolling mean around TSS (`±250 bp` window) per ENCODE spec
    let mut max_enrichment = 0.0f64;
    let center = FLANK as usize;
    for pos in (center - 250)..=(center + 250) {
        let s = pos - 50;
        let e = pos + 51;
        let mean = (profile[s..e].iter().sum::<u64>() as f64) / 101.0;
        let enr = mean / bg_mean;
        if enr > max_enrichment {
            max_enrichment = enr;
        }
    }
    (max_enrichment, tss_all.len())
}

/// Continuous Poisson upper-tail quantile `k` where `P(Poisson(lambda) >= k) = p_tail`
/// (computed via `genomics_core::stats::poisson_sf` with log-probability linear interpolation).
/// Calibrates `Top500_SNR` across 3 orders of magnitude of genome size (4 Mb synthetic to 3 Gb
/// GRCh38) so flat Poisson libraries always land near `Top500_SNR ~ 1.5-1.9x` regardless of the
/// number of multiple-testing windows.
fn poisson_upper_quantile(lambda: f64, p_tail: f64) -> f64 {
    if !lambda.is_finite() || lambda <= 0.0 {
        return 1.0;
    }
    let pt = p_tail.clamp(1e-12, 0.49);
    let max_k = ((lambda + 10.0 * lambda.sqrt() + 30.0).ceil() as u64).max(10);
    let mut prev_p = 1.0f64;
    for k in 1..=max_k {
        let p = poisson_sf(k, lambda);
        if p <= pt {
            if prev_p > p && p > 0.0 && prev_p > 0.0 {
                let frac = ((prev_p.ln() - pt.ln()) / (prev_p.ln() - p.ln())).clamp(0.0, 1.0);
                return (k - 1) as f64 + frac;
            }
            return k as f64;
        }
        prev_p = p;
    }
    max_k as f64
}

/// Base-2 Jensen-Shannon divergence contribution for a single normalized bin value `x = N * p_i`
/// against uniform `1.0`: `0.5 * (x * log2(2x / (x + 1)) + log2(2 / (x + 1)))`.
#[inline]
fn jsd_term_base2(x: f64) -> f64 {
    let m = 0.5 * (x + 1.0);
    if m <= 0.0 {
        return 0.0;
    }
    let t1 = if x > 0.0 { x * (x / m).log2() } else { 0.0 };
    let t2 = (1.0 / m).log2();
    0.5 * (t1 + t2)
}

/// Exact expected base-2 JSD^2 per bin for `K ~ Poisson(lambda)` normalized by `lambda`
/// (`X = K / lambda`, `E[X] = 1`). Used to cancel depth-dependent Poisson shot noise from
/// `Detrended_JSD` so flat Inputs/IgGs stay near `0.00` from 0.5M to 100M reads.
fn expected_poisson_jsd_sq(lambda: f64) -> f64 {
    if !lambda.is_finite() || lambda <= 1e-6 {
        return 0.0;
    }
    // For high lambda (>= 80), Taylor expansion `Var(X) / (8 * ln(2)) = 1 / (8 * ln(2) * lambda)`
    // is accurate to < 1e-5 and avoids long sums.
    if lambda >= 80.0 {
        return 1.0 / (8.0 * std::f64::consts::LN_2 * lambda);
    }
    let k_max = ((lambda + 8.0 * lambda.sqrt() + 18.0).ceil() as usize).min(400);
    let mut prob = (-lambda).exp();
    let mut sum = prob * jsd_term_base2(0.0);
    for k in 1..=k_max {
        prob *= lambda / (k as f64);
        if prob < 1e-15 && (k as f64) > lambda {
            break;
        }
        sum += prob * jsd_term_base2((k as f64) / lambda);
    }
    sum.max(0.0)
}

/// Compute sparse R1-only strand cross-correlation (`ChIP_NSC`, `ChIP_RSC`) at 5 bp bin resolution
/// strictly for `AssayPreset::Chip` (Guardrail 3). Using R1-only 5' ends avoids trivial
/// within-fragment PE cross-correlation spikes on flat Inputs while capturing true TF/histone
/// strand shift on both SE and PE ChIP-seq libraries.
fn compute_chip_strand_cc(
    didx: &MmapDidx,
    per_chrom_slices: &[(usize, &[UniqueFragment])],
    bl_by_chrom: &[&[IntervalRecord]],
) -> (Option<f64>, Option<f64>) {
    const STEP_BP: u32 = 5;
    let chroms = didx.chroms();

    // Estimate median R1 read length and detect paired-end fragment length deterministically
    let mut rl_hist = [0u64; 512];
    let mut fl_hist = [0u64; 1024];
    let mut total_auto_frags = 0u64;
    let mut paired_auto_frags = 0u64;
    for &(cid, slice) in per_chrom_slices {
        if !chroms[cid].is_autosome() {
            continue;
        }
        for fr in slice {
            if fr.mapq() < 20 {
                continue;
            }
            let rl = (fr.r1_ref_len() as usize).clamp(25, 511);
            rl_hist[rl] += 1;
            if fr.is_paired() {
                let fl = (fr.raw_len() as usize).clamp(25, 1023);
                fl_hist[fl] += 1;
                paired_auto_frags += 1;
            }
            total_auto_frags += 1;
        }
    }
    if total_auto_frags < 200 {
        return (None, None);
    }
    let half = total_auto_frags.div_ceil(2);
    let mut cum = 0u64;
    let mut read_len = 75u32;
    for (l, &c) in rl_hist.iter().enumerate() {
        cum += c;
        if cum >= half {
            read_len = l as u32;
            break;
        }
    }
    let is_pe = paired_auto_frags * 2 >= total_auto_frags && paired_auto_frags >= 100;
    let mut med_frag_len = 180u32;
    if is_pe {
        let fhalf = paired_auto_frags.div_ceil(2);
        let mut fcum = 0u64;
        for (l, &c) in fl_hist.iter().enumerate() {
            fcum += c;
            if fcum >= fhalf {
                med_frag_len = l as u32;
                break;
            }
        }
    }

    // Deterministic stride if > 2M autosomal fragments to guarantee < 10 ms even on 50M ChIP
    let stride = (total_auto_frags / 2_000_000).max(1) as usize;

    // Build evaluation shifts (in 5 bp bins):
    // - SE ChIP (or short PE): phantom peak around `[read_len - 10 ..= read_len + 10]`, fragment
    //   peak over `[max(read_len + 20, 100) ..= max(360, frag_lo + 150)]` (never empty even when
    //   `read_len > 340 bp`).
    // - Long PE ChIP (`is_pe && read_len >= 130` where read length collides with 150-170 bp
    //   TF/mononucleosome fragments): search fragment lags `[100 ..= max(360, med_frag_len + 120)]`
    //   at 5-10 bp resolution including `med_frag_len`, and evaluate phantom baseline below the
    //   fragment peak (`60..=80 bp`) when `|med_frag_len - read_len| <= 25` so true 155-160 bp
    //   PE ChIP fragments are not swallowed by the phantom window.
    let mut shifts_bp: Vec<u32> = Vec::with_capacity(48);
    let pe_long_overlap =
        is_pe && read_len >= 130 && (med_frag_len as i32 - read_len as i32).abs() <= 25;
    let (ph_lo, ph_hi) = if pe_long_overlap {
        (60u32, 80u32)
    } else {
        (read_len.saturating_sub(10).max(20), read_len.saturating_add(10))
    };
    let mut s = ph_lo;
    while s <= ph_hi {
        shifts_bp.push(s);
        s += STEP_BP;
    }
    let n_phantom = shifts_bp.len();
    let (frag_lo, frag_hi, frag_step) = if is_pe && read_len >= 130 {
        let flo = 100u32;
        let fhi = 360u32.max(med_frag_len.saturating_add(120)).min(800);
        (flo, fhi, 10u32)
    } else {
        let flo = read_len.saturating_add(20).max(100);
        let fhi = 360u32.max(flo.saturating_add(150));
        (flo, fhi, 15u32)
    };
    let mut fs = frag_lo;
    while fs <= frag_hi {
        shifts_bp.push(fs);
        fs += frag_step;
    }
    if is_pe && (frag_lo..=frag_hi).contains(&med_frag_len) {
        let aligned = (med_frag_len / STEP_BP) * STEP_BP;
        if !shifts_bp[n_phantom..].contains(&aligned) {
            shifts_bp.push(aligned);
        }
    }
    let n_frag_end = shifts_bp.len();
    if n_frag_end <= n_phantom {
        return (None, None);
    }
    let bg_base = frag_hi.saturating_add(600).max(1000);
    for bg in [bg_base, bg_base + 500, bg_base + 1000, bg_base + 1500] {
        shifts_bp.push(bg);
    }
    let shift_bins: Vec<u32> = shifts_bp.iter().map(|&bp| (bp / STEP_BP).max(1)).collect();
    let n_shifts = shift_bins.len();

    // Per-chrom parallel sparse R1 +/- cross-correlation accumulation (ordered reduce -> deterministic)
    let per_chr: Vec<(f64, f64, f64, f64, f64, Vec<f64>)> = per_chrom_slices
        .par_iter()
        .filter(|&&(cid, _)| chroms[cid].is_autosome())
        .map(|&(cid, slice)| {
            let clen = chroms[cid].length;
            let n_bins = (clen / STEP_BP).max(1) as f64;
            let c_bl = bl_by_chrom[cid];
            let mut bl_idx = 0usize;
            let mut plus_raw: Vec<u32> = Vec::new();
            let mut minus_raw: Vec<u32> = Vec::new();
            let mut kept = 0usize;
            for fr in slice {
                if fr.mapq() < 20 {
                    continue;
                }
                while bl_idx < c_bl.len() && c_bl[bl_idx].end <= fr.start {
                    bl_idx += 1;
                }
                if bl_idx < c_bl.len() && c_bl[bl_idx].start < fr.end {
                    continue;
                }
                let take = kept.is_multiple_of(stride);
                kept += 1;
                if !take {
                    continue;
                }
                // R1-only strand assignment: paired F1R2 -> +5', F2R1 -> -5'; SE !rc -> +5', rc -> -5'
                let is_plus = if fr.is_paired() {
                    fr.is_f1r2()
                } else {
                    !fr.is_se_rc()
                };
                if is_plus {
                    plus_raw.push(fr.start / STEP_BP);
                } else {
                    minus_raw.push(fr.end.saturating_sub(1) / STEP_BP);
                }
            }
            if plus_raw.is_empty() || minus_raw.is_empty() {
                return (0.0, 0.0, 0.0, 0.0, 0.0, vec![0.0; n_shifts]);
            }
            plus_raw.sort_unstable();
            minus_raw.sort_unstable();
            // Run-length encode into sparse `(bin, count)` pairs
            let rle = |raw: &[u32]| -> (Vec<(u32, u32)>, f64, f64) {
                let mut out: Vec<(u32, u32)> = Vec::new();
                let mut sum = 0.0f64;
                let mut sum2 = 0.0f64;
                let mut i = 0;
                while i < raw.len() {
                    let b = raw[i];
                    let mut j = i + 1;
                    while j < raw.len() && raw[j] == b {
                        j += 1;
                    }
                    let c = (j - i) as u32;
                    let cf = c as f64;
                    sum += cf;
                    sum2 += cf * cf;
                    out.push((b, c));
                    i = j;
                }
                (out, sum, sum2)
            };
            let (p_rle, sp, sp2) = rle(&plus_raw);
            let (m_rle, sm, sm2) = rle(&minus_raw);

            let mut dots = vec![0.0f64; n_shifts];
            for (si, &lag) in shift_bins.iter().enumerate() {
                let mut pi = 0usize;
                let mut mi = 0usize;
                let mut dot = 0.0f64;
                while pi < p_rle.len() && mi < m_rle.len() {
                    let target = p_rle[pi].0.saturating_add(lag);
                    let mb = m_rle[mi].0;
                    if mb < target {
                        mi += 1;
                    } else if mb > target {
                        pi += 1;
                    } else {
                        dot += (p_rle[pi].1 as f64) * (m_rle[mi].1 as f64);
                        pi += 1;
                        mi += 1;
                    }
                }
                dots[si] = dot;
            }
            (n_bins, sp, sm, sp2, sm2, dots)
        })
        .collect();

    let mut tot_n = 0.0f64;
    let mut tot_sp = 0.0f64;
    let mut tot_sm = 0.0f64;
    let mut tot_sp2 = 0.0f64;
    let mut tot_sm2 = 0.0f64;
    let mut tot_dots = vec![0.0f64; n_shifts];
    for (nb, sp, sm, sp2, sm2, dots) in per_chr {
        tot_n += nb;
        tot_sp += sp;
        tot_sm += sm;
        tot_sp2 += sp2;
        tot_sm2 += sm2;
        for (dst, src) in tot_dots.iter_mut().zip(dots) {
            *dst += src;
        }
    }
    if tot_n <= 0.0 || tot_sp < 50.0 || tot_sm < 50.0 {
        return (None, None);
    }
    let mp = tot_sp / tot_n;
    let mm = tot_sm / tot_n;
    let vp = (tot_sp2 / tot_n - mp * mp).max(0.0);
    let vm = (tot_sm2 / tot_n - mm * mm).max(0.0);
    let denom = (vp * vm).sqrt();
    if denom <= 1e-12 {
        return (None, None);
    }
    let corrs: Vec<f64> = tot_dots
        .iter()
        .map(|&d| (d / tot_n - mp * mm) / denom)
        .collect();

    let cc_phantom = corrs[..n_phantom]
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let cc_frag = corrs[n_phantom..n_frag_end]
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let mut bg_vals: Vec<f64> = corrs[n_frag_end..].to_vec();
    bg_vals.sort_unstable_by(|a, b| a.total_cmp(b));
    let cc_bg = bg_vals[bg_vals.len() / 2];

    // Finite-sample white-noise floor `se = 1 / sqrt(N_bins)` prevents max-of-17-lags sampling
    // jitter on flat Inputs from spoofing elevated NSC/RSC, while remaining < 2e-4 on GRCh38.
    let se = 1.0 / tot_n.sqrt().max(1.0);
    let noise_floor = (3.5 * se).max(1e-4);
    let eff_frag = if cc_frag - cc_bg > noise_floor {
        cc_frag
    } else {
        cc_bg
    };
    let nsc = ((eff_frag.max(0.0) + noise_floor) / (cc_bg.max(0.0) + noise_floor)).max(1.0);
    let rsc = ((eff_frag - cc_bg) / (cc_phantom - cc_bg).max(noise_floor)).clamp(0.0, 20.0);
    (Some(nsc), Some(rsc))
}

/// Compute peak-caller-independent chromatin `Signal_QC_Status` and supporting metrics in `< 50 ms`
/// with all 4 safety guardrails:
/// 1. Post-dedup, `MAPQ >= 20`, non-chrM, ENCODE-blacklist-masked fragments + distinct-start floor
///    for `Top500_SNR` (blocks alpha-satellite / NUMT / residual PCR jackpots).
/// 2. Mappable, non-blacklisted autosomal 1 kb bins detrended by local 400 kb trimmed-mean
///    background with block-wise Poisson-null subtraction for `Detrended_JSD` (immune to cancer
///    CNV arms and depth variation).
/// 3. Strand cross-correlation `ChIP_NSC`/`ChIP_RSC` strictly gated to `AssayPreset::Chip` (never
///    computed or gated for ATAC, CUT&RUN, or CUT&Tag).
/// 4. Matched-IgG-free open-chromatin leakage ("ATAC-ification") check (`Top500_Promoter_Frac` +
///    `TSS_Enrichment`) for CUT&RUN/CUT&Tag without falsely flagging strong promoter marks.
#[allow(clippy::too_many_arguments)]
pub fn compute_signal_qc(
    didx: &MmapDidx,
    sorted_frags: &[UniqueFragment],
    assay: AssayPreset,
    tss_enrichment: f64,
    tss_sites_evaluated: usize,
    insert_qc: &InsertSizeQc,
    complexity: &LibraryComplexity,
) -> SignalQcMetrics {
    if matches!(
        assay,
        AssayPreset::Wgs | AssayPreset::Hic | AssayPreset::MicroC
    ) {
        return SignalQcMetrics::not_applicable();
    }

    let is_control_exempt = matches!(assay, AssayPreset::Input | AssayPreset::Igg);
    let chroms = didx.chroms();
    let n_chroms = chroms.len();
    if n_chroms == 0 || sorted_frags.is_empty() {
        return if is_control_exempt {
            SignalQcMetrics::control_exempt()
        } else {
            SignalQcMetrics {
                status: SignalQcStatus::FailFlatBackground,
                ..Default::default()
            }
        };
    }

    // Partition blacklist, N-runs, & TSS slices per chromosome
    let bl_all = didx.blacklist();
    let mut bl_by_chrom: Vec<&[IntervalRecord]> = vec![&[]; n_chroms];
    {
        let mut i = 0;
        while i < bl_all.len() {
            let cid = bl_all[i].chrom_id as usize;
            let mut j = i + 1;
            while j < bl_all.len() && bl_all[j].chrom_id as usize == cid {
                j += 1;
            }
            if cid < n_chroms {
                bl_by_chrom[cid] = &bl_all[i..j];
            }
            i = j;
        }
    }

    let nruns_all = didx.n_runs();
    let mut nruns_by_chrom: Vec<&[NRunRecord]> = vec![&[]; n_chroms];
    {
        let mut i = 0;
        while i < nruns_all.len() {
            let cid = nruns_all[i].chrom_id as usize;
            let mut j = i + 1;
            while j < nruns_all.len() && nruns_all[j].chrom_id as usize == cid {
                j += 1;
            }
            if cid < n_chroms {
                nruns_by_chrom[cid] = &nruns_all[i..j];
            }
            i = j;
        }
    }

    let tss_all = didx.tss_sites();
    let mut tss_by_chrom: Vec<Vec<u32>> = vec![Vec::new(); n_chroms];
    for t in tss_all {
        let cid = t.chrom_id as usize;
        if cid < n_chroms {
            tss_by_chrom[cid].push(t.pos);
        }
    }
    for v in &mut tss_by_chrom {
        v.sort_unstable();
        v.dedup();
    }

    // Index 25 kb mappability / blacklist tiles per chromosome (for excluding N-gaps & repeats)
    let bins_25k = didx.cnv_bins_25k();
    let mut auto_maps: Vec<f64> = bins_25k
        .iter()
        .filter(|r| {
            let cid = r.chrom_id as usize;
            cid < n_chroms
                && chroms[cid].is_autosome()
                && (r.flags & BIN_FLAG_BLACKLIST) == 0
                && r.mappable_frac() > 0.05
        })
        .map(|r| r.mappable_frac())
        .collect();
    let med_map = if auto_maps.is_empty() {
        1.0
    } else {
        auto_maps.sort_unstable_by(|a, b| a.total_cmp(b));
        auto_maps[auto_maps.len() / 2]
    };
    let eff_min_map = (0.35 * med_map).clamp(0.10, 0.50);

    let mut cnv25_by_chrom: Vec<&[drongo_index::format::CnvBinRecord]> = vec![&[]; n_chroms];
    {
        let mut i = 0;
        while i < bins_25k.len() {
            let cid = bins_25k[i].chrom_id as usize;
            let mut j = i + 1;
            while j < bins_25k.len() && bins_25k[j].chrom_id as usize == cid {
                j += 1;
            }
            if cid < n_chroms {
                cnv25_by_chrom[cid] = &bins_25k[i..j];
            }
            i = j;
        }
    }

    // Partition sorted_frags into contiguous per-chrom slices (primary nuclear only)
    let mut per_chrom_slices: Vec<(usize, &[UniqueFragment])> = Vec::new();
    {
        let mut i = 0;
        while i < sorted_frags.len() {
            let cid = sorted_frags[i].chrom_id as usize;
            let mut j = i + 1;
            while j < sorted_frags.len() && sorted_frags[j].chrom_id as usize == cid {
                j += 1;
            }
            if cid < n_chroms && chroms[cid].is_primary_nuclear() {
                per_chrom_slices.push((cid, &sorted_frags[i..j]));
            }
            i = j;
        }
    }

    // Per-chrom parallel single-pass 200 bp binning (post-dedup, MAPQ>=20, non-chrM, non-blacklisted):
    // - Rolls up every 5 x 200 bp bins into exact mappable non-blacklisted non-N autosomal 1 kb counts
    //   and computes the step-preserving 125 kb sliding median baseline (Guardrail 2).
    // - Computes candidate 400 bp sliding-window local-max peaks (step 200 bp) with distinct-start
    //   guard over `min(flank_10kb, local_125kb_median)` (Guardrail 1): blocks 200 kb - 2 Mb 20x
    //   focal amplicons (where BOTH 10 kb flank and 125 kb median equal 20x) while preserving full
    //   SNR on 15-50 kb broad H3K27me3 domains (where 125 kb median sits at true background!).
    // Note: temporary 200 bp arrays are dropped per chromosome before returning, keeping peak RAM tiny.
    struct ChromSignalData {
        is_autosome: bool,
        valid_1kb_bins: u64,
        valid_200bp_bins: u64,
        valid_frags: u64,
        /// Candidate local-max 400 bp windows: `(raw_400bp_cnt, flank_400bp_mean, cid, win_start_bp)`
        raw_cands: Vec<(u32, f64, usize, u32)>,
        /// Rolled-up 1 kb counts for autosomes (`u32::MAX` = masked/unmappable/blacklisted)
        counts_1kb: Vec<u32>,
    }

    let chrom_data: Vec<ChromSignalData> = (0..n_chroms)
        .into_par_iter()
        .filter(|&cid| chroms[cid].is_primary_nuclear())
        .map(|cid| {
            let clen = chroms[cid].length;
            let n200 = (clen as usize).div_ceil(200);
            let mut counts200 = vec![0u32; n200];
            let mut ds200 = vec![0u16; n200];
            let mut last_start = vec![u32::MAX; n200];

            // Mark unmappable 25 kb tiles & ENCODE blacklist bins with `u32::MAX` sentinel
            let c25 = cnv25_by_chrom[cid];
            for rec in c25 {
                if (rec.flags & BIN_FLAG_BLACKLIST) != 0 || rec.mappable_frac() < eff_min_map {
                    let b_lo = (rec.start as usize) / 200;
                    let b_hi = ((rec.end as usize).div_ceil(200)).min(n200);
                    for slot in &mut counts200[b_lo..b_hi] {
                        *slot = u32::MAX;
                    }
                }
            }
            let c_bl = bl_by_chrom[cid];
            for iv in c_bl {
                let b_lo = (iv.start as usize) / 200;
                let b_hi = ((iv.end as usize).div_ceil(200)).min(n200);
                for slot in &mut counts200[b_lo..b_hi] {
                    *slot = u32::MAX;
                }
            }
            // Mask any 1 kb bin with > 200 N bases (non-N fraction < 0.80) using `.didx` NRuns
            // so centromeres, telomeres, and assembly N-gaps never inflate Detrended_JSD.
            let c_nruns = nruns_by_chrom[cid];
            if !c_nruns.is_empty() {
                let n1k_len = (clen as usize).div_ceil(1000);
                let mut n_bases_1k = vec![0u16; n1k_len];
                for nr in c_nruns {
                    let s = (nr.start as usize).min(clen as usize);
                    let e = (nr.end as usize).min(clen as usize);
                    if e <= s {
                        continue;
                    }
                    let b_lo = s / 1000;
                    let b_hi = (e.saturating_sub(1) / 1000).min(n1k_len.saturating_sub(1));
                    for (off, slot) in n_bases_1k[b_lo..=b_hi].iter_mut().enumerate() {
                        let b1 = b_lo + off;
                        let ov_s = s.max(b1 * 1000);
                        let ov_e = e.min((b1 + 1) * 1000);
                        if ov_e > ov_s {
                            *slot = slot.saturating_add((ov_e - ov_s) as u16);
                        }
                    }
                }
                for (b1, &nb) in n_bases_1k.iter().enumerate() {
                    if nb > 200 {
                        let lo = b1 * 5;
                        let hi = (lo + 5).min(n200);
                        for slot in &mut counts200[lo..hi] {
                            *slot = u32::MAX;
                        }
                    }
                }
            }

            let slice = per_chrom_slices
                .binary_search_by_key(&cid, |&(c, _)| c)
                .ok()
                .map(|idx| per_chrom_slices[idx].1)
                .unwrap_or(&[]);
            let mut bl_idx = 0usize;
            let mut valid_frags = 0u64;
            for fr in slice {
                if fr.mapq() < 20 {
                    continue;
                }
                while bl_idx < c_bl.len() && c_bl[bl_idx].end <= fr.start {
                    bl_idx += 1;
                }
                if bl_idx < c_bl.len() && c_bl[bl_idx].start < fr.end {
                    continue;
                }
                let mid = fr.start.saturating_add(fr.end.saturating_sub(fr.start) / 2);
                let b = (mid as usize) / 200;
                if b < n200 && counts200[b] != u32::MAX {
                    counts200[b] = counts200[b].saturating_add(1);
                    if fr.start != last_start[b] {
                        last_start[b] = fr.start;
                        ds200[b] = ds200[b].saturating_add(1);
                    }
                    valid_frags += 1;
                }
            }
            drop(last_start);

            let valid_200bp_bins = counts200.iter().filter(|&&c| c != u32::MAX).count() as u64;

            // Roll up into exact 1 kb bins FIRST so we can derive the step-preserving 125 kb
            // sliding median baseline for BOTH Guardrail 2 Detrended_JSD and broad-domain SNR!
            let is_auto = chroms[cid].is_autosome();
            let n1k = (clen as usize).div_ceil(1000);
            let mut counts_1kb = vec![0u32; n1k];
            let mut valid_1kb_bins = 0u64;
            for (b1, c1_slot) in counts_1kb.iter_mut().enumerate() {
                let lo = b1 * 5;
                let hi = (lo + 5).min(n200);
                let mut masked = false;
                let mut sum = 0u32;
                for b200 in lo..hi {
                    let c = counts200[b200];
                    if c == u32::MAX {
                        masked = true;
                        break;
                    }
                    // Apply the same Guardrail 1 distinct-start jackpot cap to 1 kb JSD bins so
                    // alpha-satellite / NUMT / residual PCR pileups on 1-4 start coords cannot
                    // inflate Detrended_JSD either.
                    let ds = ds200[b200] as u32;
                    let eff_c = if c >= 8 && ds < 15 && (ds < 5 || ds.saturating_mul(4) < c) {
                        ds
                    } else {
                        c
                    };
                    sum = sum.saturating_add(eff_c);
                }
                if masked {
                    *c1_slot = u32::MAX;
                } else {
                    valid_1kb_bins += 1;
                    *c1_slot = sum;
                }
            }

            // Compute step-preserving 125 kb sliding local median (in 400 bp units) per 5 kb block
            // so broad 15-50 kb H3K27me3 domains aren't self-canceled by their 10 kb flank, while
            // 200 kb - 2 Mb 20x focal amplicons keep local_bg = 20x!
            let n5k = n1k.div_ceil(5);
            let mut local_bg_400_5k = vec![-1.0f64; n5k];
            if valid_frags > 0 && n5k > 0 {
                let mut sub5 = vec![0u32; n5k];
                let mut sub5_valid = vec![0u8; n5k];
                for s in 0..n5k {
                    let lo = s * 5;
                    let hi = (lo + 5).min(n1k);
                    let mut acc = 0u32;
                    let mut v = 0u8;
                    for &c in &counts_1kb[lo..hi] {
                        if c != u32::MAX {
                            acc = acc.saturating_add(c);
                            v += 1;
                        }
                    }
                    sub5[s] = acc;
                    sub5_valid[s] = v;
                }
                let half_w = 12usize.min(n5k / 2);
                let mut wbuf: Vec<f64> = Vec::with_capacity(2 * half_w + 1);
                for (s, bg_slot) in local_bg_400_5k.iter_mut().enumerate() {
                    let w_lo = s.saturating_sub(half_w);
                    let w_hi = (s + half_w + 1).min(n5k);
                    wbuf.clear();
                    for k in w_lo..w_hi {
                        if sub5_valid[k] >= 3 {
                            // Normalize to 400 bp units (`0.4 * count / valid_1kb_bins`)
                            wbuf.push(0.4 * (sub5[k] as f64) / (sub5_valid[k] as f64));
                        }
                    }
                    if wbuf.len() >= 5 {
                        let mid = wbuf.len() / 2;
                        wbuf.select_nth_unstable_by(mid, |a, b| a.total_cmp(b));
                        *bg_slot = wbuf[mid];
                    }
                }
            }

            // Prefix sums over 200 bp bins for O(1) local 10 kb flanking background (±5 kb outside ±1 kb shoulder)
            let mut raw_cands = Vec::new();
            if valid_frags > 0 && n200 >= 2 {
                let mut pref_cnt = vec![0u64; n200 + 1];
                let mut pref_val = vec![0u32; n200 + 1];
                for b in 0..n200 {
                    let c = counts200[b];
                    if c != u32::MAX {
                        pref_cnt[b + 1] = pref_cnt[b] + c as u64;
                        pref_val[b + 1] = pref_val[b] + 1;
                    } else {
                        pref_cnt[b + 1] = pref_cnt[b];
                        pref_val[b + 1] = pref_val[b];
                    }
                }
                // Evaluate 400 bp sliding window `[b, b+1]` (skipping masked bins)
                let win_cnt = |idx: usize| -> u32 {
                    if idx + 1 >= n200 {
                        return 0;
                    }
                    let c0 = counts200[idx];
                    let c1 = counts200[idx + 1];
                    if c0 == u32::MAX || c1 == u32::MAX {
                        0
                    } else {
                        c0.saturating_add(c1)
                    }
                };
                for b in 0..n200 - 1 {
                    let c0 = counts200[b];
                    let c1 = counts200[b + 1];
                    if c0 == u32::MAX || c1 == u32::MAX {
                        continue;
                    }
                    let cnt = c0.saturating_add(c1);
                    if cnt < 4 {
                        continue;
                    }
                    // Local-maximum non-max suppression across ±400 bp (±2 steps) so one peak
                    // only enters Top500 once.
                    if (b >= 1 && win_cnt(b - 1) > cnt)
                        || (b >= 2 && win_cnt(b - 2) > cnt)
                        || (b + 2 < n200 && win_cnt(b + 1) >= cnt)
                        || (b + 3 < n200 && win_cnt(b + 2) >= cnt)
                    {
                        continue;
                    }
                    // Guardrail 1 distinct-start jackpot filter:
                    // Blocks alpha-satellite / NUMT / residual PCR pileups stacked on a few start
                    // coordinates while passing genuine TF footprints and saturated deep NFRs.
                    let ds = (ds200[b] as u32).saturating_add(ds200[b + 1] as u32);
                    let min_ds = if cnt >= 8 { 5 } else { 4 };
                    if ds < min_ds || (ds < 15 && ds.saturating_mul(4) < cnt) {
                        continue;
                    }
                    // Local 10 kb flanking background: 25 bins (5 kb) on each side, skipping ±1 kb shoulder
                    let l_lo = b.saturating_sub(30);
                    let l_hi = b.saturating_sub(5);
                    let r_lo = (b + 7).min(n200);
                    let r_hi = (b + 32).min(n200);
                    let flank_sum =
                        (pref_cnt[l_hi] - pref_cnt[l_lo]) + (pref_cnt[r_hi] - pref_cnt[r_lo]);
                    let flank_n =
                        (pref_val[l_hi] - pref_val[l_lo]) + (pref_val[r_hi] - pref_val[r_lo]);
                    let mut bg_400_mean = if flank_n >= 6 {
                        2.0 * (flank_sum as f64) / (flank_n as f64)
                    } else {
                        -1.0 // sentinel -> use genome-wide 400 bp mean
                    };
                    // Compare against step-preserving 125 kb sliding median: inside 200 kb+ 20x
                    // focal amplicons BOTH equal 20x (no false SNR), whereas inside 15-50 kb broad
                    // H3K27me3 domains the 125 kb median tracks the true inter-domain background!
                    let s5 = (b / 25).min(n5k.saturating_sub(1));
                    let med125 = local_bg_400_5k[s5];
                    if bg_400_mean >= 0.0 && med125 > 0.0 {
                        bg_400_mean = bg_400_mean.min(med125);
                    }
                    raw_cands.push((cnt, bg_400_mean, cid, (b as u32).saturating_mul(200)));
                }
            }

            if !is_auto {
                counts_1kb.clear();
            }

            ChromSignalData {
                is_autosome: is_auto,
                valid_1kb_bins,
                valid_200bp_bins,
                valid_frags,
                raw_cands,
                counts_1kb,
            }
        })
        .collect();

    let total_valid_1kb_bins: u64 = chrom_data.iter().map(|c| c.valid_1kb_bins).sum();
    let total_valid_200bp_bins: u64 = chrom_data.iter().map(|c| c.valid_200bp_bins).sum();
    let total_valid_frags: u64 = chrom_data.iter().map(|c| c.valid_frags).sum();
    if total_valid_200bp_bins == 0 || total_valid_frags < 50 {
        return if is_control_exempt {
            SignalQcMetrics::control_exempt()
        } else {
            SignalQcMetrics {
                status: SignalQcStatus::FailFlatBackground,
                ..Default::default()
            }
        };
    }
    let genome_400bp_mean = 2.0 * (total_valid_frags as f64) / (total_valid_200bp_bins as f64);

    // Exact Top500 on human-scale genomes (>= 100k valid 1 kb bins); scales cleanly on tiny fixtures.
    let k_top = ((total_valid_1kb_bins as usize) / 200).clamp(5, 500);

    // Genome-size Poisson extreme-value calibration: on 3 Gb GRCh38 (~13.5M 200-bp windows), the
    // 99.998th percentile of flat Poisson(0.27) is ~5 reads (`raw_snr ~ 3.6`), whereas on a 4 Mb
    // genome (~20k windows) it is ~1.8. Normalize by `(null_raw_snr / 1.8).max(1.0)` so flat
    // Poisson background ALWAYS lands at `Top500_SNR ~ 1.5-1.9x` at any genome size or depth.
    let p_null = ((k_top / 2).max(1) as f64) / (total_valid_200bp_bins as f64).max(1.0);
    let null_top_k = poisson_upper_quantile(genome_400bp_mean, p_null);
    let genome_bg_eff = genome_400bp_mean + genome_400bp_mean.sqrt().max(0.5) + 0.5;
    let null_raw_snr = null_top_k / genome_bg_eff;
    let snr_null_scale = (null_raw_snr / 1.8).max(1.0);

    // Score candidate 400 bp windows with depth- and genome-size-invariant denominator
    let mut all_cands: Vec<(f64, usize, u32)> = Vec::new();
    for cd in &chrom_data {
        for &(cnt, flank_400_mean, cid, win_start_bp) in &cd.raw_cands {
            let flank_eff = if flank_400_mean >= 0.0 {
                flank_400_mean
            } else {
                genome_400bp_mean
            };
            let bg = flank_eff.max(genome_400bp_mean);
            let bg_eff = (bg + bg.sqrt().max(0.5) + 0.5) * snr_null_scale;
            let snr = (cnt as f64) / bg_eff;
            all_cands.push((snr, cid, win_start_bp));
        }
    }
    // Deterministic descending sort by (snr desc, cid asc, start_bp asc)
    all_cands.sort_unstable_by(|a, b| {
        b.0.total_cmp(&a.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
    });

    let selected = &all_cands[..all_cands.len().min(k_top)];
    let top500_snr = if selected.is_empty() {
        1.0
    } else {
        // Pad missing slots up to k_top with background SNR = 1.0 so a handful of stray outlier
        // bins in a dead library cannot spoof a high Top500 median.
        let mid_idx = k_top / 2;
        if mid_idx < selected.len() {
            selected[mid_idx].0
        } else {
            1.0
        }
    };

    // Guardrail 4: Top500_Promoter_Frac (fraction of selected Top500 windows overlapping TSS ±2 kb)
    let top500_promoter_frac = if selected.is_empty() || tss_sites_evaluated == 0 {
        0.0
    } else {
        let mut prom_hits = 0usize;
        for &(_, cid, win_s) in selected {
            let tss_vec = &tss_by_chrom[cid];
            if tss_vec.is_empty() {
                continue;
            }
            let win_e = win_s.saturating_add(400);
            let q_lo = win_s.saturating_sub(2000);
            let q_hi = win_e.saturating_add(2000);
            let pos = tss_vec.partition_point(|&p| p < q_lo);
            if pos < tss_vec.len() && tss_vec[pos] <= q_hi {
                prom_hits += 1;
            }
        }
        (prom_hits as f64) / (selected.len() as f64)
    };

    // Guardrail 2: CNV- and focal-amplicon-safe Detrended_JSD over mappable non-blacklisted
    // non-N autosomal 1 kb bins:
    // 1. Mask runs of `>= max(25, ceil(14 / chr_mean))` consecutive zero-coverage 1 kb bins on
    //    covered chromosomes (unmappable centromere/telomere/repeat deserts).
    // 2. Detrend each 1 kb bin using a step-preserving sliding middle-3 trimmed median over
    //    25 x 5 kb sub-blocks (`±60 kb` = 125 kb window) so sharp 200 kb - 2 Mb 20x focal cancer
    //    amplicons and 200 kb chromothripsis steps cancel cleanly with zero breakpoint bleed AND
    //    low-coverage integer discretization jitter is suppressed, while 15-50 kb broad H3K27me3
    //    domains preserve full enrichment.
    // 3. Globally re-normalize `x_i = d_i / mean(d)` so `E[x_i] == 1.0` holds identically before
    //    computing base-2 JSD and subtracting exact per-bin Poisson-null `JSD^2(local_rate)`.
    let detrend_parts: Vec<(Vec<f32>, f64, f64, usize)> = chrom_data
        .par_iter()
        .filter(|cb| cb.is_autosome && cb.valid_1kb_bins > 0 && cb.valid_frags > 0)
        .map(|cb| {
            let mut valid_vals: Vec<u32> = cb
                .counts_1kb
                .iter()
                .copied()
                .filter(|&c| c != u32::MAX)
                .collect();
            let nv_raw = valid_vals.len();
            if nv_raw < 20 {
                return (Vec::new(), 0.0, 0.0, 0);
            }
            // Mask unmappable zero-coverage deserts (`>= 25` consecutive zero bins on covered
            // chromosomes, scaling up smoothly at very low coverage so normal Poisson gaps stay).
            let raw_sum: u64 = valid_vals.iter().map(|&c| c as u64).sum();
            let chr_mean = (raw_sum as f64) / (nv_raw as f64);
            if chr_mean >= 0.15 {
                let min_zero_run = ((14.0 / chr_mean).ceil() as usize).max(25);
                let mut i = 0usize;
                while i < valid_vals.len() {
                    if valid_vals[i] == 0 {
                        let mut j = i + 1;
                        while j < valid_vals.len() && valid_vals[j] == 0 {
                            j += 1;
                        }
                        if j - i >= min_zero_run {
                            for slot in &mut valid_vals[i..j] {
                                *slot = u32::MAX;
                            }
                        }
                        i = j;
                    } else {
                        i += 1;
                    }
                }
            }
            let clean_vals: Vec<u32> = valid_vals
                .into_iter()
                .filter(|&c| c != u32::MAX)
                .collect();
            let nv = clean_vals.len();
            if nv < 20 {
                return (Vec::new(), 0.0, 0.0, 0);
            }

            // Aggregate into 5 kb sub-blocks for fast, non-zero step-preserving sliding median
            const SUB_LEN: usize = 5;
            let n_sub = nv / SUB_LEN;
            if n_sub < 6 {
                let bsum: u64 = clean_vals.iter().map(|&x| x as u64).sum();
                if bsum == 0 {
                    return (Vec::new(), 0.0, 0.0, 0);
                }
                let mean = (bsum as f64) / (nv as f64);
                let inv_mean = 1.0 / mean;
                let mut d_vals = Vec::with_capacity(nv);
                let mut d_sum = 0.0f64;
                for &c in &clean_vals {
                    let d = (c as f64) * inv_mean;
                    d_vals.push(d as f32);
                    d_sum += d;
                }
                let null = (nv as f64) * expected_poisson_jsd_sq(mean);
                return (d_vals, d_sum, null, nv);
            }
            let mut sub_sums: Vec<u32> = Vec::with_capacity(n_sub);
            for s in 0..n_sub {
                let base = s * SUB_LEN;
                let mut acc = 0u32;
                for &v in &clean_vals[base..base + SUB_LEN] {
                    acc = acc.saturating_add(v);
                }
                sub_sums.push(acc);
            }

            // Sliding window of `2 * half_w + 1` 5-kb sub-blocks (`half_w = 12` -> 25 blocks = 125 kb)
            let half_w = 12usize.min(n_sub / 2);
            let mut win_buf: Vec<u32> = Vec::with_capacity(2 * half_w + 1);
            let mut d_vals: Vec<f32> = Vec::with_capacity(n_sub * SUB_LEN);
            let mut d_sum = 0.0f64;
            let mut null_jsd_sq_sum = 0.0f64;
            let mut valid_n = 0usize;

            for s in 0..n_sub {
                let w_lo = s.saturating_sub(half_w);
                let w_hi = (s + half_w + 1).min(n_sub);
                win_buf.clear();
                win_buf.extend_from_slice(&sub_sums[w_lo..w_hi]);
                let wlen = win_buf.len();
                let mid = wlen / 2;
                let m5 = if wlen >= 5 {
                    win_buf.sort_unstable();
                    (win_buf[mid - 1] as f64 + win_buf[mid] as f64 + win_buf[mid + 1] as f64)
                        / 3.0
                } else {
                    win_buf.select_nth_unstable(mid);
                    win_buf[mid] as f64
                };
                let local_rate_1k = if m5 > 0.0 {
                    m5 / (SUB_LEN as f64)
                } else {
                    let wsum: u64 = win_buf.iter().map(|&x| x as u64).sum();
                    if wsum == 0 {
                        continue;
                    }
                    (wsum as f64) / ((wlen * SUB_LEN) as f64)
                };
                if local_rate_1k <= 1e-6 {
                    continue;
                }
                let inv_rate = 1.0 / local_rate_1k;
                let base = s * SUB_LEN;
                for &c in &clean_vals[base..base + SUB_LEN] {
                    let d = (c as f64) * inv_rate;
                    d_vals.push(d as f32);
                    d_sum += d;
                }
                null_jsd_sq_sum += (SUB_LEN as f64) * expected_poisson_jsd_sq(local_rate_1k);
                valid_n += SUB_LEN;
            }
            (d_vals, d_sum, null_jsd_sq_sum, valid_n)
        })
        .collect();

    let mut total_d_sum = 0.0f64;
    let mut total_null_jsd_sq = 0.0f64;
    let mut total_det_n = 0usize;
    for (_, ds, njsd, nb) in &detrend_parts {
        total_d_sum += *ds;
        total_null_jsd_sq += *njsd;
        total_det_n += *nb;
    }
    let detrended_jsd = if total_det_n >= 20 && total_d_sum > 0.0 {
        let mean_d = total_d_sum / (total_det_n as f64);
        let inv_mean = 1.0 / mean_d;
        let obs_jsd_sq_sum: f64 = detrend_parts
            .iter()
            .map(|(vals, _, _, _)| {
                vals.iter()
                    .map(|&v| jsd_term_base2((v as f64) * inv_mean))
                    .sum::<f64>()
            })
            .sum();
        let obs_jsd_sq = obs_jsd_sq_sum / (total_det_n as f64);
        let null_jsd_sq = total_null_jsd_sq / (total_det_n as f64);
        (obs_jsd_sq - null_jsd_sq).max(0.0).sqrt().clamp(0.0, 1.0)
    } else {
        0.0
    };

    // Guardrail 3: ChIP_NSC / ChIP_RSC strictly gated to `AssayPreset::Chip`!
    let (chip_nsc, chip_rsc) = if assay == AssayPreset::Chip {
        compute_chip_strand_cc(didx, &per_chrom_slices, &bl_by_chrom)
    } else {
        (None, None)
    };

    // Assay-aware Signal_QC_Status decision tree
    let low_complexity = complexity.distinct_fragments >= 500
        && complexity.total_fragments >= 2000
        && (complexity.nrf < 0.30 || complexity.pbc1 < 0.30);

    let status = match assay {
        AssayPreset::Wgs | AssayPreset::Hic | AssayPreset::MicroC => SignalQcStatus::NotApplicable,
        AssayPreset::Input | AssayPreset::Igg => SignalQcStatus::ControlExempt,
        AssayPreset::Atac => {
            let tss_eval = tss_sites_evaluated > 0;
            let has_nfr_mono = insert_qc.paired_fragments >= 100
                && insert_qc.nfr_frac >= 0.15
                && insert_qc.mono_nuc_frac >= 0.10;
            let is_flat = top500_snr < 2.8
                && detrended_jsd < 0.06
                && (!tss_eval || tss_enrichment < 2.5);
            let is_pass = (tss_eval
                && tss_enrichment >= 5.0
                && (top500_snr >= 4.0 || detrended_jsd >= 0.08))
                || (has_nfr_mono && tss_eval && tss_enrichment >= 4.0 && top500_snr >= 4.0)
                || (!tss_eval && top500_snr >= 6.0 && detrended_jsd >= 0.10)
                || (top500_snr >= 8.0 && detrended_jsd >= 0.12 && (!tss_eval || tss_enrichment >= 3.0));
            if is_flat {
                SignalQcStatus::FailFlatBackground
            } else if is_pass {
                if low_complexity {
                    SignalQcStatus::WarnLowComplexity
                } else {
                    SignalQcStatus::Pass
                }
            } else {
                SignalQcStatus::WarnLowSignal
            }
        }
        AssayPreset::CutRun | AssayPreset::CutTag | AssayPreset::HiChip => {
            // Guardrail 3: NEVER gate CUT&RUN/CUT&Tag on NSC/RSC; never fail sparse TFs for low FRiP.
            // Guardrail 4: Flag weak promoter-skewed open-chromatin leakage ("ATAC-ification")
            // without falsely flagging strong genuine promoter marks (e.g. H3K4me3).
            // Mirror ChIP broad-mark SNR floor (`top500_snr >= 2.8`) so flat IgGs can never PASS
            // via Detrended_JSD alone.
            let is_flat = top500_snr < 2.8 && detrended_jsd < 0.08;
            let atac_leakage = tss_sites_evaluated > 0
                && top500_promoter_frac >= 0.55
                && tss_enrichment >= 2.5
                && top500_snr < 10.0
                && detrended_jsd < 0.18;
            let is_pass = top500_snr >= 5.0
                || (detrended_jsd >= 0.12 && top500_snr >= 2.8)
                || (top500_snr >= 3.8 && detrended_jsd >= 0.08);
            if is_flat {
                SignalQcStatus::FailFlatBackground
            } else if atac_leakage {
                SignalQcStatus::WarnOpenChromatinLeakage
            } else if is_pass {
                if low_complexity {
                    SignalQcStatus::WarnLowComplexity
                } else {
                    SignalQcStatus::Pass
                }
            } else {
                SignalQcStatus::WarnLowSignal
            }
        }
        AssayPreset::Chip => {
            let nsc = chip_nsc.unwrap_or(1.0);
            let rsc = chip_rsc.unwrap_or(0.0);
            let is_flat = (top500_snr < 2.6 && detrended_jsd < 0.08 && !(nsc >= 2.0 && rsc >= 1.2 && top500_snr >= 2.2))
                || (top500_snr < 3.2 && detrended_jsd < 0.08 && nsc < 1.05 && rsc < 0.5);
            let is_narrow_pass =
                top500_snr >= 4.5 && (nsc >= 1.05 || rsc >= 0.5 || detrended_jsd >= 0.10);
            let is_broad_pass = (detrended_jsd >= 0.12 && top500_snr >= 2.6)
                || (top500_snr >= 2.8 && nsc >= 2.0 && rsc >= 1.2)
                || (top500_snr >= 2.2 && detrended_jsd >= 0.06 && nsc >= 2.0 && rsc >= 1.2);
            if is_flat {
                SignalQcStatus::FailFlatBackground
            } else if is_narrow_pass || is_broad_pass {
                if low_complexity {
                    SignalQcStatus::WarnLowComplexity
                } else {
                    SignalQcStatus::Pass
                }
            } else {
                SignalQcStatus::WarnLowSignal
            }
        }
    };

    SignalQcMetrics {
        top500_snr,
        detrended_jsd,
        chip_nsc,
        chip_rsc,
        top500_promoter_frac,
        status,
    }
}

/// Write rich chromatin QC summary (`<prefix>.chromatin_qc.tsv`).
/// Omits wall-clock `Elapsed_Secs` so `.chromatin_qc.tsv` is 100% SHA-256 deterministic across `-t`.
pub fn write_chromatin_qc_tsv(path: &Path, qc: &ChromatinQcReport) -> Result<()> {
    let f = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut w = BufWriter::new(f);
    let mapped_pct = if qc.total_read_pairs > 0 {
        100.0 * (qc.mapped_pairs as f64) / (qc.total_read_pairs as f64)
    } else {
        0.0
    };
    let conc_pct = if qc.total_read_pairs > 0 {
        100.0 * (qc.concordant_pairs as f64) / (qc.total_read_pairs as f64)
    } else {
        0.0
    };
    let dup_pct = if qc.complexity.total_fragments > 0 {
        100.0 * (qc.complexity.duplicate_fragments as f64) / (qc.complexity.total_fragments as f64)
    } else {
        0.0
    };
    writeln!(
        w,
        "Metric\tValue\n\
         Sample_Name\t{}\n\
         Assay\t{}\n\
         Total_Read_Pairs\t{}\n\
         Mapped_Pairs\t{} ({:.2}%)\n\
         Concordant_Pairs\t{} ({:.2}%)\n\
         ChrM_Pairs\t{} ({:.2}%)\n\
         Nuclear_Total_Fragments\t{}\n\
         Nuclear_Unique_Fragments\t{}\n\
         Duplicate_Rate_Pct\t{:.2}\n\
         NRF\t{:.4}\n\
         PBC1\t{:.4}\n\
         PBC2\t{:.2}\n\
         Blacklist_Fragments\t{} ({:.2}%)\n\
         Adapter_Trimmed_Pct\t{:.2}\n\
         PolyG_Trimmed_Pct\t{:.2}\n\
         Insert_Mean_Bp\t{:.1}\n\
         Insert_Median_Bp\t{}\n\
         NFR_Frac_Lt100\t{:.4}\n\
         MonoNuc_Frac_180_247\t{:.4}\n\
         DiNuc_Frac_315_473\t{:.4}\n\
         TriNuc_Frac_558_615\t{:.4}\n\
         NFR_To_Mono_Ratio\t{:.3}\n\
         Nucleosome_Periodicity\t{:.3}\n\
         TSS_Enrichment\t{:.3} (tss={})\n\
         Internal_Windows\t{} ({} bp)\n\
         Internal_Window_FRiP\t{:.4}\n\
         External_Peaks\t{}\n\
         External_Peak_FRiP\t{}\n\
         Track_Norm_Mode\t{}\n\
         Track_Scale_Factor\t{:.6}\n\
         CPM_Scale_Factor\t{:.6}\n\
         SpikeIn_Species\t{}\n\
         SpikeIn_Unique_Reads\t{}\n\
         SpikeIn_Scale_Factor\t{}\n\
         Top500_SNR\t{}\n\
         Detrended_JSD\t{}\n\
         ChIP_NSC\t{}\n\
         ChIP_RSC\t{}\n\
         Top500_Promoter_Frac\t{}\n\
         Signal_QC_Status\t{}",
        qc.sample_name,
        qc.assay.as_str(),
        qc.total_read_pairs,
        qc.mapped_pairs,
        mapped_pct,
        qc.concordant_pairs,
        conc_pct,
        qc.chrm_pairs,
        qc.chrm_pct,
        qc.complexity.total_fragments,
        qc.complexity.distinct_fragments,
        dup_pct,
        qc.complexity.nrf,
        qc.complexity.pbc1,
        qc.complexity.pbc2,
        qc.blacklist_frags,
        qc.blacklist_pct,
        qc.adapter_trimmed_pct,
        qc.polyg_trimmed_pct,
        qc.insert_qc.mean_bp,
        qc.insert_qc.median_bp,
        qc.insert_qc.nfr_frac,
        qc.insert_qc.mono_nuc_frac,
        qc.insert_qc.di_nuc_frac,
        qc.insert_qc.tri_nuc_frac,
        qc.insert_qc.nfr_to_mono_ratio,
        qc.insert_qc.periodicity_score,
        qc.tss_enrichment,
        qc.tss_sites_evaluated,
        qc.internal_windows_count,
        qc.internal_windows_bp,
        qc.internal_window_frip,
        qc.external_peaks_count
            .map(|v| v.to_string())
            .unwrap_or_else(|| "NA".to_owned()),
        qc.external_peak_frip
            .map(|v| format!("{v:.4}"))
            .unwrap_or_else(|| "NA".to_owned()),
        qc.track_norm_mode,
        qc.track_scale_factor,
        qc.cpm_scale_factor,
        qc.spikein_species,
        qc.spikein_unique_reads,
        qc.spikein_scale_factor
            .map(|v| format!("{v:.6}"))
            .unwrap_or_else(|| "NA".to_owned()),
        if qc.signal_qc.status == SignalQcStatus::NotApplicable {
            "NA".to_owned()
        } else {
            format!("{:.3}", qc.signal_qc.top500_snr)
        },
        if qc.signal_qc.status == SignalQcStatus::NotApplicable {
            "NA".to_owned()
        } else {
            format!("{:.4}", qc.signal_qc.detrended_jsd)
        },
        qc.signal_qc
            .chip_nsc
            .map(|v| format!("{v:.3}"))
            .unwrap_or_else(|| "NA".to_owned()),
        qc.signal_qc
            .chip_rsc
            .map(|v| format!("{v:.3}"))
            .unwrap_or_else(|| "NA".to_owned()),
        if qc.signal_qc.status == SignalQcStatus::NotApplicable {
            "NA".to_owned()
        } else {
            format!("{:.4}", qc.signal_qc.top500_promoter_frac)
        },
        qc.signal_qc.status.as_str(),
    )?;
    w.flush()?;
    Ok(())
}

/// Write the unified 2-line horizontal `<prefix>.qc.tsv` (header row + 1 data row) shared
/// across Drongo, Loris, and Spurfowl, with the 10 standardized leading columns:
/// `Sample`, `Total_Fragments`, `Mapped_Pct`, `Duplicate_Pct`, `Inferred_Sex`, `Contam_Alpha`,
/// `Contam_Status`, `FP_Status`, `FP_TopMatch`, `Mycoplasma_Status`, followed by Drongo
/// chromatin/Hi-C metrics. Omits wall-clock `Elapsed_Secs` so `.qc.tsv` is 100% SHA-256 deterministic.
#[allow(clippy::too_many_arguments)]
pub fn write_unified_qc_tsv(
    path: &Path,
    qc: &ChromatinQcReport,
    sex: &crate::fingerprint::DnaSexQcReport,
    fp: Option<&crate::fingerprint::SampleFingerprintReport>,
    mic: Option<&crate::microbial::MicrobialQcReport>,
    cnv: Option<&crate::cnv::CnvReport>,
    variants: Option<&[crate::variants::VariantCall]>,
    asca: Option<&crate::asca::AscaReport>,
    qc_skipped: bool,
) -> Result<()> {
    let f = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut w = BufWriter::new(f);
    let mapped_pct = if qc.total_read_pairs > 0 {
        100.0 * (qc.mapped_pairs as f64) / (qc.total_read_pairs as f64)
    } else {
        0.0
    };
    let dup_pct = if qc.complexity.total_fragments > 0 {
        100.0 * (qc.complexity.duplicate_fragments as f64) / (qc.complexity.total_fragments as f64)
    } else {
        0.0
    };
    let fp_status = fp
        .map(|r| r.status.as_str())
        .unwrap_or(if qc_skipped { "Skipped" } else { "NoDB" });
    let fp_sites_covered = fp.map(|r| r.sites_covered).unwrap_or(0);
    let fp_top_match = fp
        .and_then(|r| r.top_matches.first())
        .map(|m| format!("{}({})", m.name, m.model_id))
        .unwrap_or_else(|| "NA".to_owned());
    let fp_top_lod = fp
        .and_then(|r| r.top_matches.first())
        .map(|m| format!("{:.2}", m.lod_score))
        .unwrap_or_else(|| "NA".to_owned());
    let fp_mixture = fp
        .and_then(|r| r.mixture.as_ref())
        .map(|m| {
            format!(
                "{}+{:.1}%{}",
                m.primary_name,
                m.alpha * 100.0,
                m.contaminant_name
            )
        })
        .unwrap_or_else(|| "None".to_owned());
    let contam_alpha = fp
        .map(|r| format!("{:.4}", r.ref_free_contam.estimated_alpha))
        .unwrap_or_else(|| "NA".to_owned());
    let contam_status = fp
        .map(|r| r.ref_free_contam.status)
        .unwrap_or(if qc_skipped { "Skipped" } else { "NA" });
    let myco_status = mic
        .map(|m| m.mycoplasma_status)
        .unwrap_or(if qc_skipped { "Skipped" } else { "NA" });
    let myco_rpm = mic
        .map(|m| format!("{:.2}", m.mycoplasma_rpm))
        .unwrap_or_else(|| "NA".to_owned());
    let viral_hits = mic.map(|m| m.viral_hits_summary.as_str()).unwrap_or("NA");
    let xsp_hits = mic
        .map(|m| m.cross_species_hits_summary.as_str())
        .unwrap_or("NA");
    let vector_hits = mic
        .map(|m| m.vector_hits_summary.as_str())
        .unwrap_or("NA");

    let (emitted_vars, pass_snvs, pass_indels) = match variants {
        Some(vs) => (
            vs.len(),
            vs.iter().filter(|v| v.is_pass() && v.var_type == "SNV").count(),
            vs.iter().filter(|v| v.is_pass() && v.var_type != "SNV").count(),
        ),
        None => (0, 0, 0),
    };
    let (asca_tested, asca_sig) = match asca {
        Some(a) => (a.total_tested, a.significant_snps),
        None => (0, 0),
    };
    let (cnv_mode, alt_arms, focal_amps) = match cnv {
        Some(c) => (
            if c.offpeak_mode { "OffPeak_DNA" } else { "WGS_DNA" },
            c.altered_arm_count(),
            c.focal_amplicon_count(),
        ),
        None => ("NA", 0, 0),
    };

    let sig_snr = if qc.signal_qc.status == SignalQcStatus::NotApplicable {
        "NA".to_owned()
    } else {
        format!("{:.3}", qc.signal_qc.top500_snr)
    };
    let sig_jsd = if qc.signal_qc.status == SignalQcStatus::NotApplicable {
        "NA".to_owned()
    } else {
        format!("{:.4}", qc.signal_qc.detrended_jsd)
    };
    let sig_status = qc.signal_qc.status.as_str();

    writeln!(
        w,
        "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tAssay\tUnique_Fragments\tTSS_Enrichment\tFRiP\tNRF\tPBC1\tPBC2\tInsert_Mean\tInsert_Median\tChrM_Pct\tFP_Sites_Covered\tFP_Top_LOD\tFP_Mixture\tMycoplasma_RPM\tViral_Hits\tCross_Species_Hits\tVector_Hits\tSpikeIn_Species\tSpikeIn_Unique_Reads\tEmitted_Variants\tPASS_SNVs\tPASS_Indels\tASCA_Tested\tASCA_Sig\tCNV_Baseline_Mode\tCNV_Altered_Arms\tCNV_Focal_Amplicons\tTop500_SNR\tDetrended_JSD\tSignal_QC_Status"
    )?;
    writeln!(
        w,
        "{}\t{}\t{:.2}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.4}\t{:.4}\t{:.4}\t{:.2}\t{:.1}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        qc.sample_name,
        qc.total_read_pairs,
        mapped_pct,
        dup_pct,
        sex.inferred_sex,
        contam_alpha,
        contam_status,
        fp_status,
        fp_top_match,
        myco_status,
        qc.assay.as_str(),
        qc.complexity.distinct_fragments,
        qc.tss_enrichment,
        qc.internal_window_frip,
        qc.complexity.nrf,
        qc.complexity.pbc1,
        qc.complexity.pbc2,
        qc.insert_qc.mean_bp,
        qc.insert_qc.median_bp,
        qc.chrm_pct,
        fp_sites_covered,
        fp_top_lod,
        fp_mixture,
        myco_rpm,
        viral_hits,
        xsp_hits,
        vector_hits,
        qc.spikein_species,
        qc.spikein_unique_reads,
        emitted_vars,
        pass_snvs,
        pass_indels,
        asca_tested,
        asca_sig,
        cnv_mode,
        alt_arms,
        focal_amps,
        sig_snr,
        sig_jsd,
        sig_status,
    )?;
    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use drongo_index::{build_didx_from_files, IndexBuildConfig};
    use drongo_index::seq::mix64;

    /// Build a 2-autosome (2 Mb each = 4,000 × 1 kb bins) synthetic `.didx` with 40 annotated
    /// TSS sites (20 per chrom) and 2 ENCODE-style blacklist repeat intervals.
    fn build_signal_qc_didx(dir: &Path) -> MmapDidx {
        let fa_path = dir.join("sigqc.fa");
        let gtf_path = dir.join("sigqc.gtf");
        let bl_path = dir.join("sigqc_bl.bed");
        let didx_path = dir.join("sigqc.didx");

        let bases = *b"ACGT";
        let mut st = 0x51A0_0001_2233_4455u64;
        {
            let mut f = File::create(&fa_path).unwrap();
            for cname in ["chr1", "chr2"] {
                writeln!(f, ">{cname}").unwrap();
                let mut seq = vec![b'A'; 2_000_000];
                for b in &mut seq {
                    st = mix64(st);
                    *b = bases[(st & 3) as usize];
                }
                f.write_all(&seq).unwrap();
                writeln!(f).unwrap();
            }
        }
        // 20 TSSs on chr1 and 20 TSSs on chr2 (spaced every 90 kb starting at 50 kb)
        {
            let mut gf = File::create(&gtf_path).unwrap();
            for (ci, cname) in ["chr1", "chr2"].iter().enumerate() {
                for t in 0..20u32 {
                    let tss = 50_000 + t * 90_000;
                    writeln!(
                        gf,
                        "{cname}\tsynth\ttranscript\t{}\t{}\t.\t+\t.\tgene_id \"G{ci}_{t}\"; transcript_id \"T{ci}_{t}\";",
                        tss + 1,
                        tss + 5_000
                    )
                    .unwrap();
                }
            }
        }
        // 2 blacklist intervals (simulating alpha-satellite / NUMT artifact loci)
        {
            let mut bf = File::create(&bl_path).unwrap();
            writeln!(bf, "chr1\t10000\t20000\tsatellite_1").unwrap();
            writeln!(bf, "chr2\t10000\t20000\tnumt_1").unwrap();
        }
        let icfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, Some(&gtf_path), Some(&bl_path), &didx_path, &icfg)
            .unwrap();
        MmapDidx::open(&didx_path).unwrap()
    }

    fn sort_frags(frags: &mut [UniqueFragment]) {
        frags.sort_unstable_by_key(|f| (f.chrom_id, f.start, f.end));
    }

    /// Generate uniform random background fragments across chr1 & chr2 (`count_per_chrom`).
    fn uniform_bg_frags(
        count_chr1: usize,
        count_chr2: usize,
        frag_len: u32,
        read_len: u16,
        seed: u64,
    ) -> Vec<UniqueFragment> {
        let mut st = seed;
        let mut out = Vec::with_capacity(count_chr1 + count_chr2);
        for &(cid, n) in &[(0u16, count_chr1), (1u16, count_chr2)] {
            for k in 0..n {
                st = mix64(st.wrapping_add(0x9E37_79B9_7F4A_7C15));
                let pos = st as u32 % (2_000_000 - frag_len);
                let is_f1r2 = (k & 1) == 0;
                out.push(UniqueFragment::new(
                    cid,
                    pos,
                    pos + frag_len,
                    read_len,
                    read_len,
                    60,
                    false,
                    is_f1r2,
                    false,
                ));
            }
        }
        out
    }

    fn healthy_complexity(n: usize) -> LibraryComplexity {
        LibraryComplexity {
            total_fragments: (n as u64) * 11 / 10,
            distinct_fragments: n as u64,
            duplicate_fragments: (n as u64) / 10,
            m1: (n as u64) * 9 / 10,
            m2: (n as u64) / 10,
            nrf: 0.90,
            pbc1: 0.90,
            pbc2: 9.0,
        }
    }

    #[test]
    fn test_signal_qc_all_guardrails_and_assay_scenarios() {
        let dir = tempfile::tempdir().unwrap();
        let didx = build_signal_qc_didx(dir.path());
        let good_atac_ins = InsertSizeQc {
            paired_fragments: 10_000,
            mean_bp: 145.0,
            median_bp: 110,
            nfr_frac: 0.45,
            mono_nuc_frac: 0.28,
            di_nuc_frac: 0.10,
            tri_nuc_frac: 0.03,
            nfr_to_mono_ratio: 1.6,
            periodicity_score: 2.2,
        };

        // 1. Clean ATAC-seq -> PASS (ChIP_NSC / ChIP_RSC MUST be None!)
        {
            let mut frags = uniform_bg_frags(6_000, 6_000, 110, 75, 0x1001);
            // Add strong multi-start promoter + distal peaks at 30 loci (20 TSS + 10 distal)
            for cid in 0..2u16 {
                for t in 0..15u32 {
                    let center = 50_000 + t * 90_000;
                    for k in 0..60u32 {
                        let s = center.saturating_sub(120) + (k * 4);
                        frags.push(UniqueFragment::new(cid, s, s + 95, 75, 75, 60, false, (k & 1) == 0, false));
                    }
                }
            }
            sort_frags(&mut frags);
            let (tss_enr, tss_n) = compute_tss_enrichment(&didx, &frags, Tn5ShiftMode::Classical);
            let m = compute_signal_qc(
                &didx,
                &frags,
                AssayPreset::Atac,
                tss_enr,
                tss_n,
                &good_atac_ins,
                &healthy_complexity(frags.len()),
            );
            assert_eq!(m.status, SignalQcStatus::Pass, "clean ATAC must PASS: {m:?}");
            assert!(m.top500_snr >= 5.0, "expected strong ATAC Top500_SNR, got {}", m.top500_snr);
            assert!(m.detrended_jsd >= 0.10, "expected elevated ATAC Detrended_JSD, got {}", m.detrended_jsd);
            assert!(m.chip_nsc.is_none() && m.chip_rsc.is_none(), "Guardrail 3: ATAC must NOT emit ChIP NSC/RSC");
        }

        // 2. Valid sparse-TF CUT&RUN with low FRiP (~2%) + 60 bp sub-nucleosomal footprints
        //    -> PASS (proves Guardrail 3: NSC/RSC not gated AND sparse TF not failed for low FRiP!)
        {
            let mut frags = uniform_bg_frags(20_000, 20_000, 60, 75, 0x2002);
            // Only ~2.2% of reads in 25 sharp distal TF peaks (36 reads each = 900 reads / 40,900 = 2.2% FRiP!)
            // placed away from TSSs (+35 kb offset from TSSs)
            for p in 0..25u32 {
                let cid = (p % 2) as u16;
                let center = 85_000 + (p / 2) * 140_000;
                for k in 0..36u32 {
                    let s = center.saturating_sub(70) + k * 4;
                    frags.push(UniqueFragment::new(cid, s, s + 60, 60, 60, 60, false, (k & 1) == 0, false));
                }
            }
            sort_frags(&mut frags);
            let (tss_enr, tss_n) = compute_tss_enrichment(&didx, &frags, Tn5ShiftMode::None);
            let m = compute_signal_qc(
                &didx,
                &frags,
                AssayPreset::CutRun,
                tss_enr,
                tss_n,
                &InsertSizeQc::default(),
                &healthy_complexity(frags.len()),
            );
            assert_eq!(
                m.status,
                SignalQcStatus::Pass,
                "sparse-TF 60bp CUT&RUN (~2% FRiP) must PASS: {m:?}"
            );
            assert!(m.top500_snr >= 5.0);
            assert!(m.chip_nsc.is_none() && m.chip_rsc.is_none(), "Guardrail 3: CUT&RUN must NOT compute NSC/RSC");
        }

        // 3. Broad H3K27me3-like domain (25 kb broad domains across ~15% of genome) -> PASS
        {
            let mut frags = uniform_bg_frags(6_000, 6_000, 180, 75, 0x3003);
            let mut st = 0x3333_7777u64;
            for cid in 0..2u16 {
                // 12 broad 25 kb domains per chrom (300 kb / 2 Mb = 15% of chrom) at 6x local density
                for d in 0..12u32 {
                    let d_start = 80_000 + d * 155_000;
                    for k in 0..450u32 {
                        st = mix64(st);
                        let s = d_start + (st as u32 % 24_800);
                        frags.push(UniqueFragment::new(cid, s, s + 180, 75, 75, 60, false, (k & 1) == 0, false));
                    }
                }
            }
            sort_frags(&mut frags);
            let (tss_enr, tss_n) = compute_tss_enrichment(&didx, &frags, Tn5ShiftMode::None);
            let m = compute_signal_qc(
                &didx,
                &frags,
                AssayPreset::CutRun,
                tss_enr,
                tss_n,
                &InsertSizeQc::default(),
                &healthy_complexity(frags.len()),
            );
            assert_eq!(
                m.status,
                SignalQcStatus::Pass,
                "broad H3K27me3-like domain must PASS: {m:?}"
            );
            assert!(
                m.detrended_jsd >= 0.12,
                "broad H3K27me3 domain must show elevated Detrended_JSD, got {}",
                m.detrended_jsd
            );
        }

        // 4. Dead flat antibody -> FAIL_FLAT_BACKGROUND
        {
            let mut frags = uniform_bg_frags(8_000, 8_000, 160, 75, 0x4004);
            sort_frags(&mut frags);
            let (tss_enr, tss_n) = compute_tss_enrichment(&didx, &frags, Tn5ShiftMode::None);
            let m = compute_signal_qc(
                &didx,
                &frags,
                AssayPreset::CutRun,
                tss_enr,
                tss_n,
                &InsertSizeQc::default(),
                &healthy_complexity(frags.len()),
            );
            assert_eq!(
                m.status,
                SignalQcStatus::FailFlatBackground,
                "dead flat antibody must FAIL_FLAT_BACKGROUND: {m:?}"
            );
            assert!(m.detrended_jsd < 0.05, "flat background Detrended_JSD={}", m.detrended_jsd);
        }

        // 5. Guardrail 1: Dead IgG with massive alpha-satellite/NUMT blacklist pileups AND
        //    non-blacklisted single/double-start PCR jackpot spikes -> MUST STILL FAIL_FLAT_BACKGROUND!
        {
            let mut frags = uniform_bg_frags(8_000, 8_000, 160, 75, 0x5005);
            // (a) 2,000 fragments inside blacklisted satellite/NUMT intervals [10kb..20kb)
            for cid in 0..2u16 {
                for k in 0..1_000u32 {
                    let s = 12_000 + (k % 500) * 10;
                    frags.push(UniqueFragment::new(cid, s, s + 150, 75, 75, 60, false, true, false));
                }
            }
            // (b) 30 non-blacklisted PCR/NUMT jackpots of 200 reads each, stacked on only 2 start coords!
            for j in 0..30u32 {
                let cid = (j % 2) as u16;
                let base = 70_000 + (j / 2) * 110_000;
                for k in 0..200u32 {
                    let s = base + (k % 2); // only 2 distinct starts!
                    frags.push(UniqueFragment::new(cid, s, s + 120 + (k % 40), 75, 75, 60, false, true, false));
                }
            }
            // (c) Low-MAPQ (< 20) repeat spikes outside blacklist
            for j in 0..30u32 {
                let cid = (j % 2) as u16;
                let base = 95_000 + (j / 2) * 110_000;
                for k in 0..80u32 {
                    let s = base + k * 5;
                    frags.push(UniqueFragment::new(cid, s, s + 150, 75, 75, 5, false, true, false));
                }
            }
            sort_frags(&mut frags);
            let (tss_enr, tss_n) = compute_tss_enrichment(&didx, &frags, Tn5ShiftMode::None);
            let m = compute_signal_qc(
                &didx,
                &frags,
                AssayPreset::CutRun,
                tss_enr,
                tss_n,
                &InsertSizeQc::default(),
                &healthy_complexity(frags.len()),
            );
            assert_eq!(
                m.status,
                SignalQcStatus::FailFlatBackground,
                "Guardrail 1 failed: dead IgG with blacklist/PCR jackpots spoofed PASS: {m:?}"
            );
            assert!(
                m.top500_snr < 2.8,
                "Guardrail 1: jackpots must not inflate Top500_SNR, got {}",
                m.top500_snr
            );
        }

        // 6. Guardrail 2: Aneuploid MCF7-like flat Input with 4x CNV on chr1 and 0.5x CNV on chr2
        //    -> Detrended_JSD MUST stay flat (< 0.05) and status MUST be FAIL_FLAT_BACKGROUND!
        {
            // chr1 has 8x higher flat read density than chr2 (4x gain vs 0.5x loss!)
            let mut frags = uniform_bg_frags(32_000, 4_000, 170, 75, 0x6006);
            sort_frags(&mut frags);
            let (tss_enr, tss_n) = compute_tss_enrichment(&didx, &frags, Tn5ShiftMode::None);
            let m = compute_signal_qc(
                &didx,
                &frags,
                AssayPreset::Chip,
                tss_enr,
                tss_n,
                &InsertSizeQc::default(),
                &healthy_complexity(frags.len()),
            );
            assert_eq!(
                m.status,
                SignalQcStatus::FailFlatBackground,
                "Guardrail 2 failed: aneuploid 4x/0.5x flat Input spoofed PASS: {m:?}"
            );
            assert!(
                m.detrended_jsd < 0.05,
                "Guardrail 2: aneuploid flat Input Detrended_JSD must stay flat, got {}",
                m.detrended_jsd
            );
            assert!(
                m.chip_nsc.is_some() && m.chip_rsc.is_some(),
                "Guardrail 3: ChIP-seq must compute ChIP_NSC and ChIP_RSC"
            );
        }

        // 7. Guardrail 4: Weak ATAC-leaked CUT&RUN (open-chromatin leakage at promoters)
        //    -> WARN_OPEN_CHROMATIN_LEAKAGE, while strong genuine H3K4me3 -> PASS!
        {
            // 7a. Weak ATAC-leaked CUT&RUN: modest ~4-6x promoter enrichment over background
            let mut frags_leak = uniform_bg_frags(12_000, 12_000, 120, 75, 0x7007);
            for cid in 0..2u16 {
                for t in 0..20u32 {
                    let tss = 50_000 + t * 90_000;
                    for k in 0..38u32 {
                        let s = tss.saturating_sub(200) + k * 10;
                        frags_leak.push(UniqueFragment::new(cid, s, s + 110, 75, 75, 60, false, (k & 1) == 0, false));
                    }
                }
            }
            sort_frags(&mut frags_leak);
            let (tss_enr, tss_n) = compute_tss_enrichment(&didx, &frags_leak, Tn5ShiftMode::None);
            let m_leak = compute_signal_qc(
                &didx,
                &frags_leak,
                AssayPreset::CutRun,
                tss_enr,
                tss_n,
                &InsertSizeQc::default(),
                &healthy_complexity(frags_leak.len()),
            );
            assert_eq!(
                m_leak.status,
                SignalQcStatus::WarnOpenChromatinLeakage,
                "Guardrail 4: weak ATAC-leaked CUT&RUN must emit WARN_OPEN_CHROMATIN_LEAKAGE: {m_leak:?} (tss_enr={tss_enr:.2})"
            );
            assert!(m_leak.top500_promoter_frac >= 0.55);

            // 7b. Strong genuine H3K4me3 CUT&RUN at promoters -> MUST PASS (no false leakage warning!)
            let mut frags_k4 = uniform_bg_frags(6_000, 6_000, 150, 75, 0x7008);
            for cid in 0..2u16 {
                for t in 0..20u32 {
                    let tss = 50_000 + t * 90_000;
                    for k in 0..160u32 {
                        let s = tss.saturating_sub(250) + k * 3;
                        frags_k4.push(UniqueFragment::new(cid, s, s + 150, 75, 75, 60, false, (k & 1) == 0, false));
                    }
                }
            }
            sort_frags(&mut frags_k4);
            let (tss_k4, tss_n4) = compute_tss_enrichment(&didx, &frags_k4, Tn5ShiftMode::None);
            let m_k4 = compute_signal_qc(
                &didx,
                &frags_k4,
                AssayPreset::CutRun,
                tss_k4,
                tss_n4,
                &InsertSizeQc::default(),
                &healthy_complexity(frags_k4.len()),
            );
            assert_eq!(
                m_k4.status,
                SignalQcStatus::Pass,
                "Guardrail 4: genuine strong H3K4me3 promoter mark must PASS: {m_k4:?}"
            );
        }

        // 8. Non-enrichment assays (`wgs`, `hic`, `microc`) -> Not_Applicable;
        //    declared background controls (`input`, `igg`) -> Control_Exempt (never FAIL_FLAT_BACKGROUND!)
        for assay in [AssayPreset::Wgs, AssayPreset::Hic, AssayPreset::MicroC] {
            let m = compute_signal_qc(
                &didx,
                &[],
                assay,
                1.0,
                40,
                &InsertSizeQc::default(),
                &healthy_complexity(10_000),
            );
            assert_eq!(m.status, SignalQcStatus::NotApplicable);
            assert!(!m.status.is_fail());
            assert!(m.chip_nsc.is_none() && m.chip_rsc.is_none());
        }
        {
            let mut flat_ctrl = uniform_bg_frags(8_000, 8_000, 160, 75, 0x8008);
            sort_frags(&mut flat_ctrl);
            for assay in [AssayPreset::Input, AssayPreset::Igg] {
                let m_flat = compute_signal_qc(
                    &didx,
                    &flat_ctrl,
                    assay,
                    1.0,
                    40,
                    &InsertSizeQc::default(),
                    &healthy_complexity(flat_ctrl.len()),
                );
                assert_eq!(
                    m_flat.status,
                    SignalQcStatus::ControlExempt,
                    "{assay:?} flat control must emit Control_Exempt, got {m_flat:?}"
                );
                assert!(!m_flat.status.is_fail());
                assert!(m_flat.chip_nsc.is_none() && m_flat.chip_rsc.is_none());

                let m_empty = compute_signal_qc(
                    &didx,
                    &[],
                    assay,
                    1.0,
                    40,
                    &InsertSizeQc::default(),
                    &healthy_complexity(0),
                );
                assert_eq!(m_empty.status, SignalQcStatus::ControlExempt);
                assert!(!m_empty.status.is_fail());
            }
        }

        // 9. Schema check: `.qc.tsv` keeps all 37 existing columns intact + 3 trailing columns
        //    (`Top500_SNR`, `Detrended_JSD`, `Signal_QC_Status`), and `.chromatin_qc.tsv` emits all 6 rows.
        {
            let qc_rep = ChromatinQcReport {
                sample_name: "S1".to_owned(),
                assay: AssayPreset::Atac,
                total_read_pairs: 1000,
                mapped_pairs: 950,
                concordant_pairs: 900,
                chrm_pairs: 50,
                chrm_pct: 5.0,
                blacklist_frags: 10,
                blacklist_pct: 1.0,
                adapter_trimmed_pct: 2.0,
                polyg_trimmed_pct: 0.1,
                complexity: healthy_complexity(900),
                insert_qc: good_atac_ins,
                tss_enrichment: 12.5,
                tss_sites_evaluated: 40,
                internal_windows_count: 30,
                internal_windows_bp: 30_000,
                internal_window_frip: 0.40,
                external_peaks_count: None,
                external_peak_frip: None,
                track_norm_mode: "CPM".to_owned(),
                track_scale_factor: 1.0,
                cpm_scale_factor: 1.0,
                spikein_species: "None".to_owned(),
                spikein_unique_reads: 0,
                spikein_scale_factor: None,
                signal_qc: SignalQcMetrics {
                    top500_snr: 18.4,
                    detrended_jsd: 0.245,
                    chip_nsc: None,
                    chip_rsc: None,
                    top500_promoter_frac: 0.35,
                    status: SignalQcStatus::Pass,
                },
                elapsed_secs: 0.1,
            };
            let qc_path = dir.path().join("schema.qc.tsv");
            let cqc_path = dir.path().join("schema.chromatin_qc.tsv");
            write_unified_qc_tsv(
                &qc_path,
                &qc_rep,
                &crate::fingerprint::DnaSexQcReport::default(),
                None,
                None,
                None,
                None,
                None,
                true,
            )
            .unwrap();
            write_chromatin_qc_tsv(&cqc_path, &qc_rep).unwrap();

            let qc_txt = std::fs::read_to_string(&qc_path).unwrap();
            let lines: Vec<&str> = qc_txt.lines().collect();
            assert_eq!(lines.len(), 2);
            let hdr: Vec<&str> = lines[0].split('\t').collect();
            let vals: Vec<&str> = lines[1].split('\t').collect();
            assert_eq!(hdr.len(), 40);
            assert_eq!(vals.len(), 40);
            assert_eq!(hdr[0], "Sample");
            assert_eq!(hdr[9], "Mycoplasma_Status");
            assert_eq!(hdr[36], "CNV_Focal_Amplicons");
            assert_eq!(&hdr[37..40], &["Top500_SNR", "Detrended_JSD", "Signal_QC_Status"]);
            assert_eq!(vals[39], "PASS");

            let cqc_txt = std::fs::read_to_string(&cqc_path).unwrap();
            for key in [
                "Top500_SNR\t18.400",
                "Detrended_JSD\t0.2450",
                "ChIP_NSC\tNA",
                "ChIP_RSC\tNA",
                "Top500_Promoter_Frac\t0.3500",
                "Signal_QC_Status\tPASS",
            ] {
                assert!(cqc_txt.contains(key), "missing {key} in .chromatin_qc.tsv");
            }
        }
    }

    #[test]
    fn test_signal_qc_p0_1_ngap_focal_amplicons_chromothripsis_and_p1_2_chip_cc() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("adv_sig.fa");
        let didx_path = dir.path().join("adv_sig.didx");
        let bases = *b"ACGT";
        let mut st = 0xAA11_BB22_CC33_DD44u64;
        // 8 Mb chr1 with a 200 kb centromere N-gap at [3_900_000..4_100_000)
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            let mut seq = vec![b'A'; 8_000_000];
            for (idx, b) in seq.iter_mut().enumerate() {
                if (3_900_000..4_100_000).contains(&idx) {
                    *b = b'N';
                } else {
                    st = mix64(st);
                    *b = bases[(st & 3) as usize];
                }
            }
            f.write_all(&seq).unwrap();
            writeln!(f).unwrap();
        }
        let icfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        let make_uniform = |lo: u32, hi: u32, n: usize, flen: u32, rlen: u16, seed: u64| -> Vec<UniqueFragment> {
            let mut s = seed;
            let span = (hi - lo).saturating_sub(flen).max(1);
            let mut out = Vec::with_capacity(n);
            for k in 0..n {
                s = mix64(s.wrapping_add(0x9E37_79B9_7F4A_7C15));
                let pos = lo + (s as u32 % span);
                out.push(UniqueFragment::new(0, pos, pos + flen, rlen, rlen, 60, false, (k & 1) == 0, false));
            }
            out
        };

        // 1. DR-PH2-P0-1a: Centromere N-gap (200 kb) + unmappable repeat zero-desert (60 kb) on flat IgG
        //    -> Detrended_JSD MUST stay flat (< 0.06) and emit FAIL_FLAT_BACKGROUND!
        {
            let mut frags = make_uniform(0, 3_900_000, 16_000, 160, 75, 0x101);
            frags.extend(make_uniform(4_100_000, 6_000_000, 8_000, 160, 75, 0x102));
            // Leave [6_000_000..6_060_000) as a 60 kb unmappable zero-coverage repeat desert
            frags.extend(make_uniform(6_060_000, 8_000_000, 8_000, 160, 75, 0x103));
            sort_frags(&mut frags);
            let m = compute_signal_qc(
                &didx,
                &frags,
                AssayPreset::CutRun,
                1.0,
                0,
                &InsertSizeQc::default(),
                &healthy_complexity(frags.len()),
            );
            assert_eq!(
                m.status,
                SignalQcStatus::FailFlatBackground,
                "DR-PH2-P0-1a centromere N-gap + repeat desert flat IgG must FAIL_FLAT_BACKGROUND: {m:?}"
            );
            assert!(
                m.detrended_jsd < 0.06,
                "DR-PH2-P0-1a Detrended_JSD inflated by N-gap/desert: {}",
                m.detrended_jsd
            );
        }

        // 2. DR-PH2-P0-1b: Flat cancer Input with 4 x 200 kb 20x focal amplicons
        //    -> Detrended_JSD MUST stay flat (< 0.08) and emit FAIL_FLAT_BACKGROUND!
        {
            let mut frags = make_uniform(0, 3_900_000, 15_600, 160, 75, 0x201);
            frags.extend(make_uniform(4_100_000, 8_000_000, 15_600, 160, 75, 0x202));
            for (idx, &amp_start) in [500_000u32, 1_500_000, 2_700_000, 5_500_000].iter().enumerate() {
                // 4 reads/kb baseline -> +19x = 76 extra reads/kb * 200 kb = 15,200 reads
                frags.extend(make_uniform(amp_start, amp_start + 200_000, 15_200, 160, 75, 0x210 + idx as u64));
            }
            sort_frags(&mut frags);
            let m = compute_signal_qc(
                &didx,
                &frags,
                AssayPreset::CutRun,
                1.0,
                0,
                &InsertSizeQc::default(),
                &healthy_complexity(frags.len()),
            );
            assert_eq!(
                m.status,
                SignalQcStatus::FailFlatBackground,
                "DR-PH2-P0-1b 4x200kb 20x focal cancer amplicon flat IgG must FAIL_FLAT_BACKGROUND: {m:?}"
            );
            assert!(
                m.detrended_jsd < 0.08,
                "DR-PH2-P0-1b Detrended_JSD inflated by 20x focal amplicons: {}",
                m.detrended_jsd
            );
        }

        // 3. DR-PH2-P0-1c: Flat cancer Input with 15 x 200 kb 4x chromothripsis oscillating steps
        //    -> Detrended_JSD MUST stay flat (< 0.08) and emit FAIL_FLAT_BACKGROUND!
        {
            let mut frags = make_uniform(0, 3_900_000, 15_600, 160, 75, 0x301);
            frags.extend(make_uniform(4_100_000, 8_000_000, 15_600, 160, 75, 0x302));
            for step in 0..15u32 {
                let s0 = if step < 8 {
                    200_000 + step * 420_000
                } else {
                    4_300_000 + (step - 8) * 450_000
                };
                frags.extend(make_uniform(s0, s0 + 200_000, 2_400, 160, 75, 0x310 + step as u64));
            }
            sort_frags(&mut frags);
            let m = compute_signal_qc(
                &didx,
                &frags,
                AssayPreset::CutRun,
                1.0,
                0,
                &InsertSizeQc::default(),
                &healthy_complexity(frags.len()),
            );
            assert_eq!(
                m.status,
                SignalQcStatus::FailFlatBackground,
                "DR-PH2-P0-1c chromothripsis 200kb 4x steps flat IgG must FAIL_FLAT_BACKGROUND: {m:?}"
            );
            assert!(
                m.detrended_jsd < 0.08,
                "DR-PH2-P0-1c Detrended_JSD inflated by chromothripsis steps: {}",
                m.detrended_jsd
            );
        }

        // 4. DR-PH2-P1-2a: 2x150 bp PE ChIP-seq with 155 bp TF fragments -> RSC > 1.0, PASS!
        {
            let mut frags = make_uniform(0, 3_900_000, 8_000, 155, 150, 0x401);
            frags.extend(make_uniform(4_100_000, 8_000_000, 8_000, 155, 150, 0x402));
            // 60 sharp TF binding peaks with +/- strand shift = 155 bp
            for p in 0..60u32 {
                let base = if p < 30 {
                    100_000 + p * 120_000
                } else {
                    4_200_000 + (p - 30) * 120_000
                };
                for k in 0..40u32 {
                    let s = base + (k % 20) * 2;
                    let is_f1r2 = (k & 1) == 0;
                    frags.push(UniqueFragment::new(0, s, s + 155, 150, 150, 60, false, is_f1r2, false));
                }
            }
            sort_frags(&mut frags);
            let m = compute_signal_qc(
                &didx,
                &frags,
                AssayPreset::Chip,
                1.0,
                0,
                &InsertSizeQc::default(),
                &healthy_complexity(frags.len()),
            );
            assert_eq!(m.status, SignalQcStatus::Pass, "2x150 PE ChIP (flen=155) must PASS: {m:?}");
            assert!(
                m.chip_rsc.unwrap_or(0.0) > 1.0,
                "DR-PH2-P1-2a: 2x150 PE ChIP (flen=155) must recover RSC > 1.0, got {:?}",
                m.chip_rsc
            );
        }

        // 5. DR-PH2-P1-2b: Phantom-peak-only SE ChIP (rlen=75, + and - pileups separated by 75 bp only)
        //    -> RSC == 0.0, FAIL_FLAT_BACKGROUND!
        {
            let mut s = 0x501u64;
            let mut frags = Vec::new();
            for k in 0..16_000usize {
                s = mix64(s.wrapping_add(0x9E37_79B9_7F4A_7C15));
                let pos = s as u32 % 3_800_000;
                frags.push(UniqueFragment::new(0, pos, pos + 75, 75, 0, 60, (k & 1) == 1, false, false));
            }
            // Add phantom-lag-only pairs (d = 75 bp = read_len) at 400 scattered loci (2 reads each)
            for p in 0..400u32 {
                let pos = 50_000 + p * 8_000;
                frags.push(UniqueFragment::new(0, pos, pos + 75, 75, 0, 60, false, false, false));
                frags.push(UniqueFragment::new(0, pos + 1, pos + 76, 75, 0, 60, true, false, false));
            }
            sort_frags(&mut frags);
            let m = compute_signal_qc(
                &didx,
                &frags,
                AssayPreset::Chip,
                1.0,
                0,
                &InsertSizeQc::default(),
                &healthy_complexity(frags.len()),
            );
            assert_eq!(
                m.status,
                SignalQcStatus::FailFlatBackground,
                "DR-PH2-P1-2b phantom-only SE ChIP must FAIL_FLAT_BACKGROUND: {m:?}"
            );
            assert!(
                m.chip_rsc.unwrap_or(1.0) < 0.25,
                "DR-PH2-P1-2b phantom-only SE ChIP must give low RSC << 0.5, got {:?}",
                m.chip_rsc
            );
        }

        // 6. DR-PH2-P1-2c: Ultra-long read_len = 350 bp SE ChIP must NOT produce an empty fragment window
        {
            let mut s = 0x601u64;
            let mut frags = Vec::new();
            for k in 0..4_000usize {
                s = mix64(s.wrapping_add(0x9E37_79B9_7F4A_7C15));
                let pos = s as u32 % 3_800_000;
                frags.push(UniqueFragment::new(0, pos, pos + 350, 350, 0, 60, (k & 1) == 1, false, false));
            }
            sort_frags(&mut frags);
            let m = compute_signal_qc(
                &didx,
                &frags,
                AssayPreset::Chip,
                1.0,
                0,
                &InsertSizeQc::default(),
                &healthy_complexity(frags.len()),
            );
            assert!(
                m.chip_nsc.is_some_and(|v| v.is_finite()) && m.chip_rsc.is_some_and(|v| v.is_finite()),
                "DR-PH2-P1-2c: read_len=350 bp must produce finite ChIP NSC/RSC: {m:?}"
            );
        }
    }
}
