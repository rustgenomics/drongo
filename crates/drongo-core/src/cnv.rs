//! DNA-level Copy Number (CNV), cnLOH, focal homozygous deletions (`CDKN2A`, `PTEN`, `RB1`),
//! and ecDNA / focal oncogene amplicons (`MYCN`, `EGFR`, `MYC`, `MDM2`, `CDK4`) directly from
//! zero-BAM chromatin sequencing fragments (`ATAC-seq`, `CUT&RUN`, `CUT&Tag`, `ChIP-seq`, `WGS`).
//!
//! Architecture (adapted from Spurfowl's purity/ploidy 7-state DNA HMM for chromatin sequencing):
//! 1. **Off-peak background 100 kb binning** (adaptive 500 kb when background depth < 5M frags;
//!    full fragments for `--assay wgs`), GC-stratified median normalization + mappability scaling.
//! 2. **Iterative Purity/Ploidy 7-State Viterbi HMM** (`HomDel`, `HemDel`, `Neutral`, `cnLOH`,
//!    `Gain_2_1`, `BalGain_2_2`, `Amp_High`) combining clipped Gaussian `Log2R` and overdispersed
//!    Beta-Binomial BAF (`rho = 0.03`, biological monoallelic masking for `HLA`/`Imprinted`/`Ig_TCR`).
//! 3. **Focal 25 kb HomDel & ecDNA Amplicon Caller:**
//!    - Focal HomDel gated on `expected_frags_per_25kb_bin >= 15.0` (prevents Poisson-zero FPs on
//!      sparse CUT&RUN).
//!    - Focal amplicon / `Putative_ecDNA` requires **off-peak `Log2R >= 2.0`**, sharp flank drop-off
//!      (`>= 1.5`), and checks corroborating monoallelic BAF shift and outward-facing (`RF`,
//!      `50 kb..5 Mb`) circularization discordant pairs to cleanly separate true DNA amplicons from
//!      diploid super-enhancers and broad `H3K27me3` domains.

use crate::chromatin_qc::EnrichedWindow;
use crate::fingerprint::{TrackedSiteCounts, TrackedSiteIndex};
use crate::{DrongoError, Result};
use drongo_align::{AssayPreset, CircularDiscordantPair, UniqueFragment};
use drongo_index::format::{CnvBinRecord, BIN_FLAG_BLACKLIST};
use drongo_index::MmapDidx;
use genomics_core::stats::ln_gamma;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// 7 allele-specific DNA copy-number states.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum CnvState {
    HomDel = 0,
    HemDel = 1,
    Neutral = 2,
    CnLoh = 3,
    Gain21 = 4,
    BalGain22 = 5,
    AmpHigh = 6,
}

impl CnvState {
    pub const ALL: [Self; 7] = [
        Self::HomDel,
        Self::HemDel,
        Self::Neutral,
        Self::CnLoh,
        Self::Gain21,
        Self::BalGain22,
        Self::AmpHigh,
    ];

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::HomDel => "HomDel",
            Self::HemDel => "HemDel",
            Self::Neutral => "Neutral",
            Self::CnLoh => "cnLOH",
            Self::Gain21 => "Gain_2_1",
            Self::BalGain22 => "BalGain_2_2",
            Self::AmpHigh => "Amp_High",
        }
    }

    pub const fn total_cn(self) -> (u8, u8) {
        match self {
            Self::HomDel => (0, 0),
            Self::HemDel => (1, 0),
            Self::Neutral => (1, 1),
            Self::CnLoh => (2, 0),
            Self::Gain21 => (2, 1),
            Self::BalGain22 => (2, 2),
            Self::AmpHigh => (5, 1),
        }
    }

    pub const fn is_altered(self) -> bool {
        !matches!(self, Self::Neutral)
    }

    /// Purity- and ploidy-adjusted expected `log2R` for DNA copy state `(maj, min)`.
    #[inline]
    pub fn expected_log2r_for(self, purity: f64, ploidy: f64) -> f64 {
        let (maj, min) = self.total_cn();
        let cn = (maj + min) as f64;
        let denom = (purity * ploidy + (1.0 - purity) * 2.0).max(0.2);
        let num = (purity * cn + (1.0 - purity) * 2.0).max(0.05);
        (num / denom).log2()
    }

    /// Purity-adjusted expected folded major-allele BAF `mu in [0.50, 0.99]`.
    #[inline]
    pub fn expected_baf_mu_for(self, purity: f64) -> f64 {
        let (maj, min) = self.total_cn();
        let cn = (maj + min) as f64;
        let num = purity * (maj as f64) + (1.0 - purity);
        let den = (purity * cn + (1.0 - purity) * 2.0).max(0.1);
        let raw = num / den;
        raw.max(1.0 - raw).clamp(0.50, 0.99)
    }
}

/// Return `true` when `inferred_sex` indicates a haploid (`1N`) `chrX` baseline (e.g. `"XY"` / `"Male"`).
#[inline]
pub fn is_haploid_chrx_sex(inferred_sex: &str) -> bool {
    matches!(inferred_sex, "XY" | "Male")
}

/// Configuration for DNA CNV / HomDel / ecDNA calling.
#[derive(Clone, Debug)]
pub struct CnvConfig {
    pub min_mapq: u8,
    pub min_mappability: f64,
    /// Padding around enriched windows excluded when measuring off-peak background (bp).
    pub offpeak_pad_bp: u32,
    /// Minimum total background fragments before merging 5×100kb -> 500kb bins.
    pub adaptive_500kb_threshold: u64,
    /// Minimum depth at a common SNP to contribute to bin BAF.
    pub min_baf_dp: u32,
    /// Minimum expected fragments per 25 kb bin required to call focal HomDel (sparse-CUT&RUN guard).
    pub min_expected_25kb_for_homdel: f64,
    /// Off-peak `Log2R` cutoff for focal oncogene amplicons (`>= 2.0` -> `>= 4x`).
    pub min_amplicon_log2r: f64,
    /// Minimum flank drop-off (`peak_log2r - flank_log2r`) for sharp focal amplicon.
    pub min_amplicon_flank_drop: f64,
    /// Overdispersion parameter `rho` for Beta-Binomial BAF emission.
    pub baf_rho: f64,
    /// Whether `chrX` has a haploid (`1N`) baseline (e.g. male `XY` sample). When `Some(true)`,
    /// `chrX` `log2R` is shifted by `+1.0` to align 1N baseline with neutral `0.0` so male `chrX`
    /// is not falsely called as a whole-chromosome `HemDel`.
    pub chrx_haploid: Option<bool>,
}

impl Default for CnvConfig {
    fn default() -> Self {
        Self {
            min_mapq: 20,
            min_mappability: 0.60,
            offpeak_pad_bp: 500,
            adaptive_500kb_threshold: 5_000_000,
            min_baf_dp: 10,
            min_expected_25kb_for_homdel: 15.0,
            min_amplicon_log2r: 2.0,
            min_amplicon_flank_drop: 1.5,
            baf_rho: 0.03,
            chrx_haploid: None,
        }
    }
}

/// Arm-level CNV summary record (`.cnv.arms.tsv`).
#[derive(Clone, Debug)]
pub struct CnvArmCall {
    pub arm: String,
    pub chrom: String,
    pub start: u32,
    pub end: u32,
    pub bins: usize,
    pub median_log2r: f64,
    pub mean_baf: f64,
    pub het_snps: usize,
    pub state: CnvState,
    pub est_cn: f64,
    pub altered: bool,
}

/// Segmented CNV call (`.cnv.segments.tsv`).
#[derive(Clone, Debug)]
pub struct CnvSegmentCall {
    pub chrom: String,
    pub start: u32,
    pub end: u32,
    pub bins: usize,
    pub mean_log2r: f64,
    pub mean_baf: f64,
    pub het_snps: usize,
    pub state: CnvState,
    pub total_cn: u8,
    pub minor_cn: u8,
}

/// Focal amplicon / ecDNA / homozygous deletion call (`.cnv.amplicons.tsv`).
#[derive(Clone, Debug)]
pub struct FocalCnvCall {
    pub chrom: String,
    pub start: u32,
    pub end: u32,
    pub call_type: String, // "Putative_ecDNA", "Focal_Amplicon", "Focal_HomDel"
    pub gene: String,
    pub bins_25k: usize,
    pub offpeak_log2r: f64,
    pub all_frag_log2r: f64,
    pub flank_drop_log2r: f64,
    pub est_cn: f64,
    pub mean_baf: f64,
    pub het_snps: usize,
    pub rf_circ_pairs: u32,
    pub evidence: String,
}

/// Complete DNA CNV / HomDel / ecDNA report.
#[derive(Clone, Debug)]
pub struct CnvReport {
    pub bin_size_bp: u32,
    pub offpeak_mode: bool,
    pub background_frags: u64,
    pub expected_25kb_frags: f64,
    pub estimated_purity: f64,
    pub estimated_ploidy: f64,
    pub log2r_sigma: f64,
    pub arms: Vec<CnvArmCall>,
    pub segments: Vec<CnvSegmentCall>,
    pub focal_events: Vec<FocalCnvCall>,
}

impl CnvReport {
    pub fn altered_arm_count(&self) -> usize {
        self.arms.iter().filter(|a| a.altered).count()
    }

    pub fn focal_amplicon_count(&self) -> usize {
        self.focal_events
            .iter()
            .filter(|e| e.call_type == "Focal_Amplicon" || e.call_type == "Putative_ecDNA")
            .count()
    }

    pub fn focal_homdel_count(&self) -> usize {
        self.focal_events
            .iter()
            .filter(|e| e.call_type == "Focal_HomDel")
            .count()
    }

    pub fn top_amplicon_label(&self) -> String {
        self.focal_events
            .iter()
            .filter(|e| e.call_type == "Focal_Amplicon" || e.call_type == "Putative_ecDNA")
            .max_by(|a, b| {
                a.est_cn
                    .partial_cmp(&b.est_cn)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .map(|e| format!("{}:{:.1}x({})", e.gene, e.est_cn, e.call_type))
            .unwrap_or_else(|| "None".to_owned())
    }
}

/// Curated GRCh38 biological monoallelic regions excluded from CNV BAF & global ASCA calibration.
pub fn builtin_masked_locus_label(chrom_canonical: &str, pos_1based: u32) -> Option<&'static str> {
    match chrom_canonical {
        // MHC / HLA class I–III locus on 6p21.3
        "6" if (28_500_000..=33_500_000).contains(&pos_1based) => Some("HLA"),
        // Major imprinted domains (H19/IGF2 11p15, SNRPN/UBE3A 15q11-q13, DLK1/MEG3 14q32, GNAS 20q13)
        "11" if (1_950_000..=2_900_000).contains(&pos_1based) => Some("Imprinted"),
        "14" if (100_600_000..=101_200_000).contains(&pos_1based) => Some("Imprinted"),
        "15" if (23_500_000..=25_700_000).contains(&pos_1based) => Some("Imprinted"),
        "20" if (58_800_000..=59_000_000).contains(&pos_1based) => Some("Imprinted"),
        // Immunoglobulin & TCR somatic rearrangement loci
        "2" if (88_800_000..=90_300_000).contains(&pos_1based) => Some("Ig_TCR"),
        "7" if (38_200_000..=38_400_000).contains(&pos_1based)
            || (142_200_000..=142_900_000).contains(&pos_1based) =>
        {
            Some("Ig_TCR")
        }
        "14" if (21_600_000..=22_600_000).contains(&pos_1based)
            || (105_500_000..=106_900_000).contains(&pos_1based) =>
        {
            Some("Ig_TCR")
        }
        "22" if (22_000_000..=23_000_000).contains(&pos_1based) => Some("Ig_TCR"),
        _ => None,
    }
}

/// Curated GRCh38 focal oncogenes and tumor suppressors for labeling 25 kb amplicons & hom-dels.
fn label_focal_gene(chrom_canonical: &str, start: u32, end: u32, is_del: bool) -> String {
    const ONCOGENES: &[(&str, u32, u32, &str)] = &[
        ("2", 15_940_000, 15_950_000, "MYCN"),
        ("7", 55_019_000, 55_212_000, "EGFR"),
        ("7", 116_672_000, 116_799_000, "MET"),
        ("7", 92_604_000, 92_837_000, "CDK6"),
        ("8", 38_411_000, 38_469_000, "FGFR1"),
        ("8", 127_735_000, 127_743_000, "MYC"),
        ("11", 69_641_000, 69_655_000, "CCND1"),
        ("12", 25_205_000, 25_251_000, "KRAS"),
        ("12", 57_747_000, 57_753_000, "CDK4"),
        ("12", 68_808_000, 68_846_000, "MDM2"),
        ("17", 39_687_000, 39_729_000, "ERBB2"),
        ("19", 29_811_000, 29_825_000, "CCNE1"),
        ("20", 53_565_000, 53_632_000, "AURKA"),
    ];
    const TSGS: &[(&str, u32, u32, &str)] = &[
        ("1", 26_696_000, 26_783_000, "ARID1A"),
        ("9", 21_967_000, 21_996_000, "CDKN2A"),
        ("10", 87_863_000, 87_972_000, "PTEN"),
        ("13", 32_315_000, 32_400_000, "BRCA2"),
        ("13", 48_303_000, 48_482_000, "RB1"),
        ("17", 7_661_000, 7_688_000, "TP53"),
        ("17", 43_044_000, 43_126_000, "BRCA1"),
        ("22", 23_786_000, 23_839_000, "SMARCB1"),
    ];
    let table = if is_del { TSGS } else { ONCOGENES };
    let pad = 250_000u32;
    let mut hits: Vec<&str> = Vec::new();
    for &(c, gs, ge, name) in table {
        if c == chrom_canonical && start <= ge.saturating_add(pad) && end.saturating_add(pad) >= gs
        {
            hits.push(name);
        }
    }
    if hits.is_empty() {
        format!("{chrom_canonical}:{}-{}", start, end)
    } else {
        hits.join(",")
    }
}

#[inline]
fn ln_binom(n: u32, k: u32) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    ln_gamma((n + 1) as f64) - ln_gamma((k + 1) as f64) - ln_gamma((n - k + 1) as f64)
}

#[inline]
fn ln_betabinom_pmf(n: u32, k: u32, mu: f64, rho: f64) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    let p = mu.clamp(1e-4, 1.0 - 1e-4);
    let r = rho.clamp(1e-4, 0.5);
    let m = ((1.0 - r) / r).max(1.0);
    let a = p * m;
    let b = (1.0 - p) * m;
    let nf = n as f64;
    let kf = k as f64;
    ln_binom(n, k)
        + ln_gamma(kf + a)
        + ln_gamma(nf - kf + b)
        - ln_gamma(nf + a + b)
        + ln_gamma(a + b)
        - ln_gamma(a)
        - ln_gamma(b)
}

#[derive(Clone, Debug)]
struct WorkingBin {
    chrom_id: u32,
    start: u32,
    end: u32,
    gc: f64,
    raw_count: f64,
    log2r: f64,
    /// `(depth, major_count)` for het-informative SNPs (`minor >= 2`, `0.05 <= AF <= 0.95`) in this bin.
    baf_snps: Vec<(u32, u32)>,
    /// High-depth (`DP >= max(min_baf_dp, 12)`) common-BAF `HomAlt` SNPs (`AF > 0.95`) in this bin
    /// for pure-LOH (`purity ~ 1.0`) het-depletion detection without triggering diploid FPs.
    hom_alt_snps: u32,
    /// Sum of `alt / dp` across `hom_alt_snps` in this bin (for pure-LOH `mean_baf` reporting).
    hom_alt_baf_sum: f64,
}

fn median_f64(vals: &mut [f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.sort_by(|a, b| a.total_cmp(b));
    let m = vals.len() / 2;
    if vals.len() % 2 == 1 {
        vals[m]
    } else {
        0.5 * (vals[m - 1] + vals[m])
    }
}

/// Check if a midpoint falls inside any padded enriched window (sorted per chrom).
#[inline]
fn is_in_windows(pos: u32, wins: &[(u32, u32)]) -> bool {
    if wins.is_empty() {
        return false;
    }
    let idx = wins.partition_point(|&(_, e)| e <= pos);
    idx < wins.len() && wins[idx].0 <= pos
}

/// GC-stratified median normalization -> autosomal-centered `log2R`.
/// (`mappability` is used upstream as an adaptive centromere/satellite/N-gap filter rather than a
/// linear denominator, because paired-end reads map uniquely even across bins with varying
/// singleton-minimizer density such as Alu-rich euchromatin.)
fn gc_normalize_bins(bins: &mut [WorkingBin], didx: &MmapDidx) {
    let chroms = didx.chroms();
    // 20 GC bins covering [0.0, 1.0]; track distinct chromosomes per stratum so a single
    // chromosome's whole-arm CNV cannot hijack a sparse GC stratum's median.
    let mut gc_strata: Vec<Vec<f64>> = vec![Vec::new(); 20];
    let mut gc_chrom_masks: [u64; 20] = [0; 20];
    let mut all_auto: Vec<f64> = Vec::new();

    for b in bins.iter() {
        let rate = b.raw_count;
        if chroms[b.chrom_id as usize].is_autosome() && rate > 0.0 {
            let g = ((b.gc * 20.0).floor() as usize).min(19);
            gc_strata[g].push(rate);
            gc_chrom_masks[g] |= 1u64 << (b.chrom_id & 63);
            all_auto.push(rate);
        }
    }
    let global_med = median_f64(&mut all_auto).max(1e-6);
    let mut stratum_med = [global_med; 20];
    for (g, v) in gc_strata.iter_mut().enumerate() {
        if v.len() >= 30 && gc_chrom_masks[g].count_ones() >= 2 {
            stratum_med[g] = median_f64(v).max(1e-6);
        }
    }

    let mut auto_l2r = Vec::new();
    for b in bins.iter_mut() {
        let rate = b.raw_count;
        let g = ((b.gc * 20.0).floor() as usize).min(19);
        let expected = stratum_med[g];
        let ratio = (rate + 0.25) / (expected + 0.25);
        b.log2r = ratio.log2().clamp(-4.0, 6.0);
        if chroms[b.chrom_id as usize].is_autosome() {
            auto_l2r.push(b.log2r);
        }
    }
    let center = median_f64(&mut auto_l2r);
    for b in bins.iter_mut() {
        b.log2r = (b.log2r - center).clamp(-4.0, 6.0);
    }
}

/// Robust MAD-based standard deviation of autosomal `log2R` differences.
fn estimate_log2r_sigma(bins: &[WorkingBin], didx: &MmapDidx) -> f64 {
    let chroms = didx.chroms();
    let mut diffs = Vec::new();
    for w in bins.windows(2) {
        if w[0].chrom_id == w[1].chrom_id && chroms[w[0].chrom_id as usize].is_autosome() {
            diffs.push((w[1].log2r - w[0].log2r).abs());
        }
    }
    if diffs.len() < 10 {
        return 0.28;
    }
    let mad = median_f64(&mut diffs);
    // For i.i.d. N(0, sigma^2), median(|X_i - X_{i-1}|) = 0.6745 * sqrt(2) * sigma = 0.9539 * sigma
    (mad / 0.9539).clamp(0.12, 0.75)
}

#[inline]
fn bin_emission_ll(
    bin: &WorkingBin,
    state: CnvState,
    purity: f64,
    ploidy: f64,
    sigma: f64,
    baf_rho: f64,
) -> f64 {
    let exp_l2r = state.expected_log2r_for(purity, ploidy);
    // Clipped Student-t-like quadratic penalty (prevents single outlier bin from forcing a jump)
    let z = ((bin.log2r - exp_l2r) / sigma).clamp(-5.0, 5.0);
    let mut ll = -0.5 * z * z;
    // Slight prior preference for Neutral to prevent spurious transitions on noisy bins
    if state == CnvState::Neutral {
        ll += 0.35;
    } else if state == CnvState::HomDel {
        ll -= 0.50;
    }
    if !bin.baf_snps.is_empty() {
        let mu = state.expected_baf_mu_for(purity);
        // Cap per-bin BAF contribution to at most 4 SNPs so peak-dense regions don't drown out log2R
        let mut baf_ll = 0.0;
        let cap = bin.baf_snps.len().min(4);
        let scale = if bin.baf_snps.len() > cap {
            cap as f64 / bin.baf_snps.len() as f64
        } else {
            1.0
        };
        for &(dp, maj) in &bin.baf_snps {
            // Folded symmetric Beta-Binomial likelihood over major/minor orientation
            let l1 = ln_betabinom_pmf(dp, maj, mu, baf_rho);
            let l2 = ln_betabinom_pmf(dp, maj, 1.0 - mu, baf_rho);
            let m = l1.max(l2);
            baf_ll += m + ((l1 - m).exp() + (l2 - m).exp()).ln() - std::f64::consts::LN_2;
        }
        ll += baf_ll * scale;
    }
    // Pure-cnLOH / high-purity LOH evidence from common-BAF `HomAlt` vs balanced `Het` ratio.
    // Normal diploid bins carry ~65% Het / ~35% HomAlt among non-Ref common SNPs, whereas
    // pure LOH (purity ~ 1.0) converts every former Het to HomRef/HomAlt (`hom_alt` fraction -> ~1.0).
    if bin.hom_alt_snps > 0 {
        let balanced_het = bin
            .baf_snps
            .iter()
            .filter(|&&(dp, maj)| (maj as f64 / dp.max(1) as f64) < 0.75)
            .count() as f64;
        let hom_cnt = bin.hom_alt_snps as f64;
        let total = balanced_het + hom_cnt;
        let scale = if total > 4.0 { 4.0 / total } else { 1.0 };
        let purity_ramp = ((purity - 0.50) / 0.50).clamp(0.0, 1.0);
        let p_hom: f64 = match state {
            CnvState::CnLoh | CnvState::HemDel => 0.35 + 0.60 * purity_ramp,
            CnvState::AmpHigh => 0.35 + 0.45 * purity_ramp,
            CnvState::Gain21 => 0.35 + 0.15 * purity_ramp,
            CnvState::Neutral | CnvState::BalGain22 | CnvState::HomDel => 0.35,
        };
        ll += scale * (balanced_het * (1.0 - p_hom).ln() + hom_cnt * p_hom.ln());
    }
    ll
}

/// Run 7-state Viterbi HMM independently on each chromosome's bins.
fn run_viterbi(
    bins: &[WorkingBin],
    purity: f64,
    ploidy: f64,
    sigma: f64,
    baf_rho: f64,
    stay_prob: f64,
) -> (Vec<CnvState>, f64) {
    let n = bins.len();
    if n == 0 {
        return (Vec::new(), 0.0);
    }
    let ln_stay = stay_prob.ln();
    let ln_switch = ((1.0 - stay_prob) / 6.0).ln();

    let mut states = vec![CnvState::Neutral; n];
    let mut total_ll = 0.0;

    let mut i = 0;
    while i < n {
        let cid = bins[i].chrom_id;
        let mut j = i + 1;
        while j < n && bins[j].chrom_id == cid {
            j += 1;
        }
        let len = j - i;
        let mut dp = vec![[f64::NEG_INFINITY; 7]; len];
        let mut back = vec![[2u8; 7]; len];

        for (s, slot) in dp[0].iter_mut().enumerate() {
            *slot = bin_emission_ll(&bins[i], CnvState::ALL[s], purity, ploidy, sigma, baf_rho);
        }
        for t in 1..len {
            let bin = &bins[i + t];
            for s in 0..7 {
                let emit = bin_emission_ll(bin, CnvState::ALL[s], purity, ploidy, sigma, baf_rho);
                let mut best_val = f64::NEG_INFINITY;
                let mut best_prev = 2u8;
                for (p, &prev_dp) in dp[t - 1].iter().enumerate() {
                    let tr = if p == s { ln_stay } else { ln_switch };
                    let v = prev_dp + tr + emit;
                    if v > best_val {
                        best_val = v;
                        best_prev = p as u8;
                    }
                }
                dp[t][s] = best_val;
                back[t][s] = best_prev;
            }
        }

        let mut best_last = 2usize;
        let mut best_score = f64::NEG_INFINITY;
        for (s, &score) in dp[len - 1].iter().enumerate() {
            if score > best_score {
                best_score = score;
                best_last = s;
            }
        }
        total_ll += best_score;
        let mut cur = best_last;
        for t in (0..len).rev() {
            states[i + t] = CnvState::ALL[cur];
            cur = back[t][cur] as usize;
        }
        i = j;
    }

    (states, total_ll)
}

/// Grid-search joint `(purity, ploidy)` maximizing autosomal log-likelihood when altered bins exist.
fn estimate_purity_ploidy(
    bins: &[WorkingBin],
    pass1_states: &[CnvState],
    didx: &MmapDidx,
    sigma: f64,
    baf_rho: f64,
) -> (f64, f64) {
    let chroms = didx.chroms();
    let altered_auto: usize = bins
        .iter()
        .zip(pass1_states.iter())
        .filter(|(b, s)| chroms[b.chrom_id as usize].is_autosome() && s.is_altered())
        .count();
    let total_auto = bins
        .iter()
        .filter(|b| chroms[b.chrom_id as usize].is_autosome())
        .count();
    if total_auto == 0 || (altered_auto as f64 / total_auto as f64) < 0.03 {
        return (1.0, 2.0);
    }

    let mut best_p = 0.85_f64;
    let mut best_psi = 2.0_f64;
    let mut best_ll = f64::NEG_INFINITY;

    for pi in 3..=10 {
        let purity = pi as f64 * 0.10;
        for psi_i in 8..=20 {
            let ploidy = psi_i as f64 * 0.20;
            let mut ll = -0.5 * ((ploidy - 2.0) / 1.0).powi(2); // mild diploid prior
            for (b, &st) in bins.iter().zip(pass1_states.iter()) {
                if chroms[b.chrom_id as usize].is_autosome() {
                    ll += bin_emission_ll(b, st, purity, ploidy, sigma, baf_rho);
                }
            }
            if ll > best_ll {
                best_ll = ll;
                best_p = purity;
                best_psi = ploidy;
            }
        }
    }
    (best_p, best_psi)
}

/// Run DNA CNV, LOH, focal homozygous deletion, and ecDNA / oncogene amplicon calling.
#[allow(clippy::too_many_arguments)]
pub fn call_dna_cnv(
    didx: &MmapDidx,
    frags: &[UniqueFragment],
    assay: AssayPreset,
    enriched_windows: &[EnrichedWindow],
    tracked: Option<&TrackedSiteIndex>,
    site_counts: Option<&[TrackedSiteCounts]>,
    circular_rf_pairs: &[CircularDiscordantPair],
    cfg: &CnvConfig,
) -> CnvReport {
    let chroms = didx.chroms();
    let n_chroms = chroms.len();
    let offpeak_mode = !matches!(assay, AssayPreset::Wgs | AssayPreset::Hic | AssayPreset::MicroC);

    // Build padded sorted enriched windows per chromosome for O(log W) off-peak filtering
    let mut pad_wins: Vec<Vec<(u32, u32)>> = vec![Vec::new(); n_chroms];
    if offpeak_mode {
        for w in enriched_windows {
            let cid = w.chrom_id as usize;
            if cid < n_chroms {
                let s = w.start.saturating_sub(cfg.offpeak_pad_bp);
                let e = w.end.saturating_add(cfg.offpeak_pad_bp);
                pad_wins[cid].push((s, e));
            }
        }
        for wins in &mut pad_wins {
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
    }

    // Index 100 kb and 25 kb bins per chromosome
    let bins_100k = didx.cnv_bins_100k();
    let bins_25k = didx.cnv_bins_25k();
    let mut chrom_100k_off = vec![(0usize, 0usize); n_chroms];
    for (idx, b) in bins_100k.iter().enumerate() {
        let cid = b.chrom_id as usize;
        if cid < n_chroms {
            if chrom_100k_off[cid].1 == 0 {
                chrom_100k_off[cid].0 = idx;
            }
            chrom_100k_off[cid].1 += 1;
        }
    }
    let mut chrom_25k_off = vec![(0usize, 0usize); n_chroms];
    for (idx, b) in bins_25k.iter().enumerate() {
        let cid = b.chrom_id as usize;
        if cid < n_chroms {
            if chrom_25k_off[cid].1 == 0 {
                chrom_25k_off[cid].0 = idx;
            }
            chrom_25k_off[cid].1 += 1;
        }
    }

    let mut counts_100k_bg = vec![0u32; bins_100k.len()];
    let mut counts_25k_bg = vec![0u32; bins_25k.len()];
    let mut counts_25k_all = vec![0u32; bins_25k.len()];
    let mut background_frags: u64 = 0;

    for f in frags {
        if f.mapq() < cfg.min_mapq {
            continue;
        }
        let cid = f.chrom_id as usize;
        if cid >= n_chroms || !chroms[cid].is_primary_nuclear() {
            continue;
        }
        let mid = f.start.saturating_add(f.end.saturating_sub(f.start) / 2);
        let in_peak = offpeak_mode && is_in_windows(mid, &pad_wins[cid]);

        // 25 kb all-fragment count
        let (off25, cnt25) = chrom_25k_off[cid];
        if cnt25 > 0 {
            let b_idx = (mid / 25_000) as usize;
            if b_idx < cnt25 {
                counts_25k_all[off25 + b_idx] = counts_25k_all[off25 + b_idx].saturating_add(1);
                if !in_peak {
                    counts_25k_bg[off25 + b_idx] = counts_25k_bg[off25 + b_idx].saturating_add(1);
                }
            }
        }
        if !in_peak {
            background_frags += 1;
            let (off100, cnt100) = chrom_100k_off[cid];
            if cnt100 > 0 {
                let b_idx = (mid / 100_000) as usize;
                if b_idx < cnt100 {
                    counts_100k_bg[off100 + b_idx] =
                        counts_100k_bg[off100 + b_idx].saturating_add(1);
                }
            }
        }
    }

    call_dna_cnv_from_bins(
        didx,
        &counts_100k_bg,
        &counts_25k_bg,
        &counts_25k_all,
        background_frags,
        offpeak_mode,
        tracked,
        site_counts,
        circular_rf_pairs,
        cfg,
    )
}

/// Streaming bin-based DNA CNV / LOH / HomDel / ecDNA caller using pre-binned 100 kb and 25 kb
/// anchor counts (avoids materializing `Vec<UniqueFragment>` on deep Hi-C / Micro-C libraries).
#[allow(clippy::too_many_arguments)]
pub fn call_dna_cnv_from_bins(
    didx: &MmapDidx,
    counts_100k_bg: &[u32],
    counts_25k_bg: &[u32],
    counts_25k_all: &[u32],
    background_frags: u64,
    offpeak_mode: bool,
    tracked: Option<&TrackedSiteIndex>,
    site_counts: Option<&[TrackedSiteCounts]>,
    circular_rf_pairs: &[CircularDiscordantPair],
    cfg: &CnvConfig,
) -> CnvReport {
    let chroms = didx.chroms();
    let n_chroms = chroms.len();
    let bins_100k = didx.cnv_bins_100k();
    let bins_25k = didx.cnv_bins_25k();
    let mut chrom_100k_off = vec![(0usize, 0usize); n_chroms];
    for (idx, b) in bins_100k.iter().enumerate() {
        let cid = b.chrom_id as usize;
        if cid < n_chroms {
            if chrom_100k_off[cid].1 == 0 {
                chrom_100k_off[cid].0 = idx;
            }
            chrom_100k_off[cid].1 += 1;
        }
    }
    let mut chrom_25k_off = vec![(0usize, 0usize); n_chroms];
    for (idx, b) in bins_25k.iter().enumerate() {
        let cid = b.chrom_id as usize;
        if cid < n_chroms {
            if chrom_25k_off[cid].1 == 0 {
                chrom_25k_off[cid].0 = idx;
            }
            chrom_25k_off[cid].1 += 1;
        }
    }

    // Collect informative het BAF SNPs `(pos_0based, dp, major_count)` AND high-depth common-BAF
    // HomAlt SNPs `(pos_0based, dp, alt_count)` per chromosome for pure-cnLOH detection.
    let mut baf_by_chrom: Vec<Vec<(u32, u32, u32)>> = vec![Vec::new(); n_chroms];
    let mut hom_alt_by_chrom: Vec<Vec<(u32, u32, u32)>> = vec![Vec::new(); n_chroms];
    let min_hom_alt_dp = cfg.min_baf_dp.max(12);
    if let (Some(tr), Some(sc)) = (tracked, site_counts) {
        for cid in 0..n_chroms {
            if !chroms[cid].is_primary_nuclear() {
                continue;
            }
            let canon = didx.get_str(chroms[cid].canonical_name);
            for meta in tr.sites_on_chrom(cid) {
                let c = sc[meta.site_idx as usize];
                let dp = c.depth();
                if dp < cfg.min_baf_dp {
                    continue;
                }
                if builtin_masked_locus_label(canon, meta.pos_0based + 1).is_some() {
                    continue;
                }
                let r = c.ref_total();
                let a = c.alt_total();
                let minor = r.min(a);
                let major = r.max(a);
                let af = a as f64 / dp as f64;
                if minor >= 2 && (0.05..=0.95).contains(&af) {
                    baf_by_chrom[cid].push((meta.pos_0based, dp, major));
                } else if dp >= min_hom_alt_dp && af > 0.95 {
                    hom_alt_by_chrom[cid].push((meta.pos_0based, dp, a));
                }
            }
        }
    }

    // Adaptive bin resolution: 100 kb if >= 5M background frags (or tiny synthetic genome), else 500 kb
    let merge_k: usize = if background_frags < cfg.adaptive_500kb_threshold && bins_100k.len() > 200 {
        5
    } else {
        1
    };
    let bin_size_bp = (100_000 * merge_k) as u32;

    // Calibrate adaptive mappability cutoff relative to the index's autosomal median
    // `mappable_frac()` (which stores `non_n * non_bl * singleton_min_frac`, ~0.45 at k=17
    // on GRCh38 vs ~0.98 on synthetic genomes).
    let mut auto_maps_100k: Vec<f64> = bins_100k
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
    let med_map_100k = if auto_maps_100k.is_empty() {
        1.0
    } else {
        median_f64(&mut auto_maps_100k)
    };
    let eff_min_map_100k = (0.50 * med_map_100k).min(cfg.min_mappability).max(0.15);

    let mut working_bins: Vec<WorkingBin> = Vec::new();
    for cid in 0..n_chroms {
        if !chroms[cid].is_autosome() && !chroms[cid].is_chrx() {
            continue;
        }
        let (off, cnt) = chrom_100k_off[cid];
        if cnt == 0 {
            continue;
        }
        let slice = &bins_100k[off..off + cnt];
        let mut bi = 0;
        while bi < cnt {
            let end_bi = (bi + merge_k).min(cnt);
            let mut gc_sum = 0.0;
            let mut raw_sum = 0.0;
            let mut valid_n = 0usize;
            for k in bi..end_bi {
                let rec = &slice[k];
                let blen = rec.end.saturating_sub(rec.start);
                if blen < 50_000
                    || (rec.flags & BIN_FLAG_BLACKLIST) != 0
                    || rec.mappable_frac() < eff_min_map_100k
                {
                    continue;
                }
                gc_sum += rec.gc_frac();
                raw_sum += (counts_100k_bg[off + k] as f64) * (100_000.0 / blen as f64);
                valid_n += 1;
            }
            if valid_n > 0 {
                let start = slice[bi].start;
                let end = slice[end_bi - 1].end;
                let baf_chr = &baf_by_chrom[cid];
                let lo = baf_chr.partition_point(|&(p, _, _)| p < start);
                let hi = baf_chr.partition_point(|&(p, _, _)| p < end);
                let snps: Vec<(u32, u32)> = baf_chr[lo..hi]
                    .iter()
                    .map(|&(_, dp, maj)| (dp, maj))
                    .collect();
                let ha_chr = &hom_alt_by_chrom[cid];
                let ha_lo = ha_chr.partition_point(|&(p, _, _)| p < start);
                let ha_hi = ha_chr.partition_point(|&(p, _, _)| p < end);
                let hom_alt_snps = (ha_hi - ha_lo) as u32;
                let hom_alt_baf_sum: f64 = ha_chr[ha_lo..ha_hi]
                    .iter()
                    .map(|&(_, dp, a)| a as f64 / dp.max(1) as f64)
                    .sum();
                working_bins.push(WorkingBin {
                    chrom_id: cid as u32,
                    start,
                    end,
                    gc: gc_sum / valid_n as f64,
                    raw_count: raw_sum / valid_n as f64,
                    log2r: 0.0,
                    baf_snps: snps,
                    hom_alt_snps,
                    hom_alt_baf_sum,
                });
            }
            bi = end_bi;
        }
    }

    if working_bins.is_empty() || background_frags < 50 {
        return CnvReport {
            bin_size_bp,
            offpeak_mode,
            background_frags,
            expected_25kb_frags: 0.0,
            estimated_purity: 1.0,
            estimated_ploidy: 2.0,
            log2r_sigma: 0.3,
            arms: Vec::new(),
            segments: Vec::new(),
            focal_events: Vec::new(),
        };
    }

    gc_normalize_bins(&mut working_bins, didx);
    let chrx_is_haploid = cfg.chrx_haploid.unwrap_or(false);
    if chrx_is_haploid {
        // Align haploid 1N male `chrX` baseline (`log2R ~ -1.0`) to neutral `0.0` and suppress
        // diploid BAF/HomAlt LOH emission on single-copy `chrX` so XY males do not emit a false
        // whole-chromosome `HemDel` or `cnLOH`, while genuine chrX gains/deletions still call cleanly.
        for b in &mut working_bins {
            if chroms[b.chrom_id as usize].is_chrx() {
                b.log2r = (b.log2r + 1.0).clamp(-4.0, 6.0);
                b.baf_snps.clear();
                b.hom_alt_snps = 0;
                b.hom_alt_baf_sum = 0.0;
            }
        }
    }
    let sigma = estimate_log2r_sigma(&working_bins, didx);

    // Pass 1 Viterbi -> joint (purity, ploidy) -> Pass 2 Viterbi
    let (pass1_states, _) = run_viterbi(&working_bins, 0.85, 2.0, sigma, cfg.baf_rho, 0.992);
    let (purity, ploidy) =
        estimate_purity_ploidy(&working_bins, &pass1_states, didx, sigma, cfg.baf_rho);
    let (final_states, _) = run_viterbi(&working_bins, purity, ploidy, sigma, cfg.baf_rho, 0.992);

    // Build contiguous segments
    let mut segments = Vec::new();
    let mut i = 0;
    while i < working_bins.len() {
        let cid = working_bins[i].chrom_id;
        let st = final_states[i];
        let mut j = i + 1;
        while j < working_bins.len()
            && working_bins[j].chrom_id == cid
            && final_states[j] == st
        {
            j += 1;
        }
        let seg_bins = &working_bins[i..j];
        let mean_l2r = seg_bins.iter().map(|b| b.log2r).sum::<f64>() / seg_bins.len() as f64;
        let mut baf_sum = 0.0;
        let mut het_n = 0usize;
        let mut hom_alt_n = 0usize;
        let mut hom_alt_baf_sum = 0.0;
        for b in seg_bins {
            for &(dp, maj) in &b.baf_snps {
                baf_sum += maj as f64 / dp.max(1) as f64;
                het_n += 1;
            }
            hom_alt_n += b.hom_alt_snps as usize;
            hom_alt_baf_sum += b.hom_alt_baf_sum;
        }
        let mean_baf = if het_n > 0 {
            baf_sum / het_n as f64
        } else if st == CnvState::CnLoh && hom_alt_n > 0 {
            hom_alt_baf_sum / hom_alt_n as f64
        } else {
            f64::NAN
        };
        let (total_cn, minor_cn) = if chrx_is_haploid && chroms[cid as usize].is_chrx() {
            match st {
                CnvState::HomDel | CnvState::HemDel => (0, 0),
                CnvState::Neutral | CnvState::CnLoh => (1, 0),
                CnvState::Gain21 | CnvState::BalGain22 => (2, 0),
                CnvState::AmpHigh => (3, 0),
            }
        } else {
            let (maj_cn, min_cn) = st.total_cn();
            (maj_cn + min_cn, min_cn)
        };
        segments.push(CnvSegmentCall {
            chrom: didx.get_str(chroms[cid as usize].name).to_owned(),
            start: seg_bins[0].start,
            end: seg_bins[seg_bins.len() - 1].end,
            bins: seg_bins.len(),
            mean_log2r: mean_l2r,
            mean_baf,
            het_snps: het_n,
            state: st,
            total_cn,
            minor_cn,
        });
        i = j;
    }

    // Build arm-level summary (`p` / `q` split by centromere)
    let mut arms = Vec::new();
    for (cid, chrom) in chroms.iter().enumerate() {
        if !chrom.is_autosome() {
            continue;
        }
        let cname = didx.get_str(chrom.name);
        let canon = didx.get_str(chrom.canonical_name);
        let centro = chrom.centromere_pos;
        let chrom_bins: Vec<(&WorkingBin, CnvState)> = working_bins
            .iter()
            .zip(final_states.iter().copied())
            .filter(|(b, _)| b.chrom_id as usize == cid)
            .collect();
        if chrom_bins.is_empty() {
            continue;
        }
        let splits: Vec<(&str, Vec<(&WorkingBin, CnvState)>)> = if centro > 0 {
            let p_bins: Vec<_> = chrom_bins
                .iter()
                .copied()
                .filter(|(b, _)| b.end <= centro)
                .collect();
            let q_bins: Vec<_> = chrom_bins
                .iter()
                .copied()
                .filter(|(b, _)| b.start >= centro)
                .collect();
            vec![("p", p_bins), ("q", q_bins)]
        } else {
            vec![("whole", chrom_bins)]
        };

        for (arm_suffix, sub) in splits {
            if sub.len() < 3 {
                continue;
            }
            let mut l2rs: Vec<f64> = sub.iter().map(|(b, _)| b.log2r).collect();
            let med_l2r = median_f64(&mut l2rs);
            let mut baf_sum = 0.0;
            let mut het_n = 0usize;
            let mut hom_alt_n = 0usize;
            let mut hom_alt_baf_sum = 0.0;
            let mut state_counts = [0usize; 7];
            for &(b, st) in &sub {
                state_counts[st as usize] += 1;
                for &(dp, maj) in &b.baf_snps {
                    baf_sum += maj as f64 / dp.max(1) as f64;
                    het_n += 1;
                }
                hom_alt_n += b.hom_alt_snps as usize;
                hom_alt_baf_sum += b.hom_alt_baf_sum;
            }
            // Break exact ties in favor of Neutral (index 2) rather than arbitrary high-CN states
            let mut dom_idx = 2usize;
            let mut best_cnt = state_counts[2];
            for (idx, &c) in state_counts.iter().enumerate() {
                if c > best_cnt {
                    best_cnt = c;
                    dom_idx = idx;
                }
            }
            let dom_state = CnvState::ALL[dom_idx];
            let total_nonref = het_n + hom_alt_n;
            let pure_loh_arm = dom_state == CnvState::CnLoh
                && hom_alt_n >= 10
                && total_nonref > 0
                && (hom_alt_n as f64 / total_nonref as f64) >= 0.88;
            let mean_baf = if het_n > 0 {
                baf_sum / het_n as f64
            } else if pure_loh_arm {
                hom_alt_baf_sum / hom_alt_n as f64
            } else {
                f64::NAN
            };
            let eff_ploidy = purity * ploidy + 2.0 * (1.0 - purity);
            let est_cn = ((eff_ploidy * 2.0_f64.powf(med_l2r) - 2.0 * (1.0 - purity))
                / purity.max(0.2))
            .clamp(0.0, 20.0);
            let altered = dom_state.is_altered()
                && (med_l2r.abs() >= 0.25
                    || (dom_state == CnvState::CnLoh && het_n >= 5 && mean_baf >= 0.72)
                    || pure_loh_arm);
            let arm_label = if arm_suffix == "whole" {
                canon.to_owned()
            } else {
                format!("{canon}{arm_suffix}")
            };
            arms.push(CnvArmCall {
                arm: arm_label,
                chrom: cname.to_owned(),
                start: sub.first().unwrap().0.start,
                end: sub.last().unwrap().0.end,
                bins: sub.len(),
                median_log2r: med_l2r,
                mean_baf,
                het_snps: het_n,
                state: if altered { dom_state } else { CnvState::Neutral },
                est_cn,
                altered,
            });
        }
    }

    // Focal 25 kb HomDel & ecDNA / Oncogene Amplicons
    let (expected_25kb_frags, focal_events) = call_focal_25kb_events(
        didx,
        bins_25k,
        &chrom_25k_off,
        counts_25k_bg,
        counts_25k_all,
        &baf_by_chrom,
        circular_rf_pairs,
        offpeak_mode,
        purity,
        ploidy,
        cfg,
    );

    CnvReport {
        bin_size_bp,
        offpeak_mode,
        background_frags,
        expected_25kb_frags,
        estimated_purity: purity,
        estimated_ploidy: ploidy,
        log2r_sigma: sigma,
        arms,
        segments,
        focal_events,
    }
}

#[allow(clippy::too_many_arguments)]
fn call_focal_25kb_events(
    didx: &MmapDidx,
    bins_25k: &[CnvBinRecord],
    chrom_25k_off: &[(usize, usize)],
    counts_25k_bg: &[u32],
    counts_25k_all: &[u32],
    baf_by_chrom: &[Vec<(u32, u32, u32)>],
    circular_rf_pairs: &[CircularDiscordantPair],
    offpeak_mode: bool,
    purity: f64,
    ploidy: f64,
    cfg: &CnvConfig,
) -> (f64, Vec<FocalCnvCall>) {
    let chroms = didx.chroms();
    let mut auto_maps_25k: Vec<f64> = bins_25k
        .iter()
        .filter(|r| {
            let cid = r.chrom_id as usize;
            cid < chroms.len()
                && chroms[cid].is_autosome()
                && (r.flags & BIN_FLAG_BLACKLIST) == 0
                && r.mappable_frac() > 0.05
        })
        .map(|r| r.mappable_frac())
        .collect();
    let med_map_25k = if auto_maps_25k.is_empty() {
        1.0
    } else {
        median_f64(&mut auto_maps_25k)
    };
    let eff_min_map_25k = (0.55 * med_map_25k).clamp(0.18, 0.70);

    let mut bg_auto = Vec::new();
    let mut all_auto = Vec::new();
    for (idx, rec) in bins_25k.iter().enumerate() {
        let cid = rec.chrom_id as usize;
        let blen = rec.end.saturating_sub(rec.start);
        if cid >= chroms.len()
            || !chroms[cid].is_autosome()
            || blen < 15_000
            || (rec.flags & BIN_FLAG_BLACKLIST) != 0
            || rec.mappable_frac() < eff_min_map_25k
        {
            continue;
        }
        let len_scale = 25_000.0 / blen as f64;
        bg_auto.push(counts_25k_bg[idx] as f64 * len_scale);
        all_auto.push(counts_25k_all[idx] as f64 * len_scale);
    }
    if bg_auto.is_empty() {
        return (0.0, Vec::new());
    }
    let med_bg = median_f64(&mut bg_auto);
    let med_all = median_f64(&mut all_auto).max(1e-6);
    let expected_25kb = med_bg;

    let mut events = Vec::new();

    for (cid, &(off, cnt)) in chrom_25k_off.iter().enumerate() {
        if cnt < 4 || !chroms[cid].is_autosome() {
            continue;
        }
        let cname = didx.get_str(chroms[cid].name);
        let canon = didx.get_str(chroms[cid].canonical_name);

        let mut bg_l2r = vec![0.0_f64; cnt];
        let mut all_l2r = vec![0.0_f64; cnt];
        let mut usable = vec![false; cnt];

        for k in 0..cnt {
            let rec = &bins_25k[off + k];
            let blen = rec.end.saturating_sub(rec.start);
            if blen < 15_000
                || (rec.flags & BIN_FLAG_BLACKLIST) != 0
                || rec.mappable_frac() < eff_min_map_25k
            {
                continue;
            }
            usable[k] = true;
            let len_scale = 25_000.0 / blen as f64;
            let bg_rate = counts_25k_bg[off + k] as f64 * len_scale;
            let all_rate = counts_25k_all[off + k] as f64 * len_scale;
            bg_l2r[k] = ((bg_rate + 0.5) / (med_bg + 0.5)).log2();
            all_l2r[k] = ((all_rate + 0.5) / (med_all + 0.5)).log2();
        }

        // 1. Focal amplicons & Putative ecDNA (off-peak Log2R >= 2.0 + sharp flank drop-off)
        if med_bg >= 1.0 {
            let mut k = 0;
            while k < cnt {
                if !usable[k] || bg_l2r[k] < cfg.min_amplicon_log2r {
                    k += 1;
                    continue;
                }
                let start_k = k;
                let mut end_k = k + 1;
                while end_k < cnt
                    && (!usable[end_k] || bg_l2r[end_k] >= cfg.min_amplicon_log2r - 0.35)
                {
                    // Allow at most 1 unmappable bridge bin
                    if !usable[end_k]
                        && (end_k + 1 >= cnt || !usable[end_k + 1] || bg_l2r[end_k + 1] < cfg.min_amplicon_log2r - 0.35)
                    {
                        break;
                    }
                    end_k += 1;
                }
                let n_usable = (start_k..end_k).filter(|&x| usable[x]).count();
                // Focal amplicons span 50 kb .. 10 Mb (2..400 bins of 25 kb)
                if (2..=400).contains(&n_usable) {
                    let mean_bg_l2r = (start_k..end_k)
                        .filter(|&x| usable[x])
                        .map(|x| bg_l2r[x])
                        .sum::<f64>()
                        / n_usable as f64;
                    let mean_all_l2r = (start_k..end_k)
                        .filter(|&x| usable[x])
                        .map(|x| all_l2r[x])
                        .sum::<f64>()
                        / n_usable as f64;

                    // Compute flanking 500 kb background drop-off
                    let mut flank_vals = Vec::new();
                    for f_idx in start_k.saturating_sub(24)..start_k.saturating_sub(4) {
                        if usable[f_idx] {
                            flank_vals.push(bg_l2r[f_idx]);
                        }
                    }
                    for f_idx in (end_k + 4).min(cnt)..(end_k + 24).min(cnt) {
                        if usable[f_idx] {
                            flank_vals.push(bg_l2r[f_idx]);
                        }
                    }
                    let flank_med = if flank_vals.is_empty() {
                        0.0
                    } else {
                        median_f64(&mut flank_vals)
                    };
                    let flank_drop = mean_bg_l2r - flank_med;

                    if mean_bg_l2r >= cfg.min_amplicon_log2r
                        && flank_drop >= cfg.min_amplicon_flank_drop
                    {
                        let region_start = bins_25k[off + start_k].start;
                        let region_end = bins_25k[off + end_k - 1].end;

                        // Check monoallelic BAF shift inside amplicon
                        let mut baf_sum = 0.0;
                        let mut het_n = 0usize;
                        for &(p, dp, maj) in &baf_by_chrom[cid] {
                            if p >= region_start && p < region_end {
                                baf_sum += maj as f64 / dp.max(1) as f64;
                                het_n += 1;
                            }
                        }
                        let mean_baf = if het_n > 0 {
                            baf_sum / het_n as f64
                        } else {
                            f64::NAN
                        };

                        // Deduplicate outward-facing RF circularization discordant pairs by
                        // `(left_pos, right_pos)` and require overlap with `[region_start, region_end)`.
                        let rf_pad = 250_000u32;
                        let mut rf_uniq: Vec<(u32, u32)> = circular_rf_pairs
                            .iter()
                            .filter(|p| {
                                p.chrom_id as usize == cid
                                    && p.mapq >= 25
                                    && p.left_pos <= region_end
                                    && p.right_pos >= region_start
                                    && p.left_pos >= region_start.saturating_sub(rf_pad)
                                    && p.right_pos <= region_end.saturating_add(rf_pad)
                            })
                            .map(|p| (p.left_pos, p.right_pos))
                            .collect();
                        rf_uniq.sort_unstable();
                        rf_uniq.dedup();
                        let rf_circ = rf_uniq.len() as u32;

                        // On ATAC/CUT&RUN (offpeak_mode), block 50-75 kb open-chromatin gene
                        // clusters (e.g., HOXA) unless they span >=100 kb at Log2R >= 2.5 OR carry
                        // >=2 outward-facing RF circularization pairs.
                        if offpeak_mode
                            && rf_circ < 2
                            && (n_usable < 4 || mean_bg_l2r < 2.5)
                        {
                            k = end_k;
                            continue;
                        }

                        let eff_ploidy = purity * ploidy + 2.0 * (1.0 - purity);
                        let est_cn = ((eff_ploidy * 2.0_f64.powf(mean_bg_l2r)
                            - 2.0 * (1.0 - purity))
                            / purity.max(0.2))
                        .max(0.0);
                        let is_ecdna = est_cn >= 8.0
                            && (rf_circ >= 2
                                || (mean_bg_l2r >= 3.0 && (het_n == 0 || mean_baf >= 0.75)));
                        let call_type = if is_ecdna {
                            "Putative_ecDNA"
                        } else {
                            "Focal_Amplicon"
                        };
                        let mut ev = vec![format!("offpeak_l2r={mean_bg_l2r:.2}"), format!("flank_drop={flank_drop:.2}")];
                        if rf_circ > 0 {
                            ev.push(format!("RF_circ={rf_circ}"));
                        }
                        if het_n >= 2 && mean_baf >= 0.75 {
                            ev.push(format!("monoallelic_BAF={mean_baf:.2}"));
                        }
                        events.push(FocalCnvCall {
                            chrom: cname.to_owned(),
                            start: region_start,
                            end: region_end,
                            call_type: call_type.to_owned(),
                            gene: label_focal_gene(canon, region_start, region_end, false),
                            bins_25k: n_usable,
                            offpeak_log2r: mean_bg_l2r,
                            all_frag_log2r: mean_all_l2r,
                            flank_drop_log2r: flank_drop,
                            est_cn,
                            mean_baf,
                            het_snps: het_n,
                            rf_circ_pairs: rf_circ,
                            evidence: ev.join(";"),
                        });
                    }
                }
                k = end_k;
            }
        }

        // 2. Focal Homozygous Deletions (strictly gated on expected_25kb >= 15.0 to block sparse-CUT&RUN FPs!)
        if med_bg >= cfg.min_expected_25kb_for_homdel {
            let mut k = 0;
            while k < cnt {
                if !usable[k] || bg_l2r[k] > -1.8 {
                    k += 1;
                    continue;
                }
                let start_k = k;
                let mut end_k = k + 1;
                while end_k < cnt && usable[end_k] && bg_l2r[end_k] <= -1.6 {
                    end_k += 1;
                }
                let n_bins = end_k - start_k;
                if (2..=200).contains(&n_bins) {
                    let mean_bg_l2r =
                        (start_k..end_k).map(|x| bg_l2r[x]).sum::<f64>() / n_bins as f64;
                    let mean_all_l2r =
                        (start_k..end_k).map(|x| all_l2r[x]).sum::<f64>() / n_bins as f64;
                    let mut flank_vals = Vec::new();
                    for f_idx in start_k.saturating_sub(20)..start_k.saturating_sub(2) {
                        if usable[f_idx] {
                            flank_vals.push(bg_l2r[f_idx]);
                        }
                    }
                    for f_idx in (end_k + 2).min(cnt)..(end_k + 20).min(cnt) {
                        if usable[f_idx] {
                            flank_vals.push(bg_l2r[f_idx]);
                        }
                    }
                    let flank_med = if flank_vals.is_empty() {
                        0.0
                    } else {
                        median_f64(&mut flank_vals)
                    };
                    let flank_drop = flank_med - mean_bg_l2r;
                    if mean_bg_l2r <= -1.8 && mean_all_l2r <= -1.5 && flank_drop >= 1.2 {
                        let region_start = bins_25k[off + start_k].start;
                        let region_end = bins_25k[off + end_k - 1].end;
                        let eff_ploidy = purity * ploidy + 2.0 * (1.0 - purity);
                        let est_cn = ((eff_ploidy * 2.0_f64.powf(mean_bg_l2r)
                            - 2.0 * (1.0 - purity))
                            / purity.max(0.2))
                        .clamp(0.0, 1.0);
                        events.push(FocalCnvCall {
                            chrom: cname.to_owned(),
                            start: region_start,
                            end: region_end,
                            call_type: "Focal_HomDel".to_owned(),
                            gene: label_focal_gene(canon, region_start, region_end, true),
                            bins_25k: n_bins,
                            offpeak_log2r: mean_bg_l2r,
                            all_frag_log2r: mean_all_l2r,
                            flank_drop_log2r: flank_drop,
                            est_cn,
                            mean_baf: f64::NAN,
                            het_snps: 0,
                            rf_circ_pairs: 0,
                            evidence: format!(
                                "homdel_bg_l2r={mean_bg_l2r:.2};all_l2r={mean_all_l2r:.2};flank_drop={flank_drop:.2};exp25k={med_bg:.1}"
                            ),
                        });
                    }
                }
                k = end_k;
            }
        }
    }

    (expected_25kb, events)
}

/// Write `.cnv.arms.tsv`, `.cnv.segments.tsv`, and `.cnv.amplicons.tsv`.
pub fn write_cnv_reports(out_prefix: &Path, report: &CnvReport) -> Result<()> {
    let arms_path = Path::new(&format!("{}.cnv.arms.tsv", out_prefix.display())).to_path_buf();
    let mut w = BufWriter::new(File::create(&arms_path).map_err(|e| DrongoError::io_path(&arms_path, e))?);
    writeln!(
        w,
        "#Bin_Size_bp={}\tOffPeak_Mode={}\tBackground_Frags={}\tEst_Purity={:.2}\tEst_Ploidy={:.2}\tLog2R_Sigma={:.3}",
        report.bin_size_bp,
        report.offpeak_mode,
        report.background_frags,
        report.estimated_purity,
        report.estimated_ploidy,
        report.log2r_sigma
    )?;
    writeln!(
        w,
        "Arm\tChrom\tStart\tEnd\tBins\tMedian_Log2R\tMean_BAF\tHet_SNPs\tState\tEst_CN\tAltered"
    )?;
    for a in &report.arms {
        let baf_s = if a.mean_baf.is_nan() {
            "NA".to_owned()
        } else {
            format!("{:.4}", a.mean_baf)
        };
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{:.2}\t{}",
            a.arm,
            a.chrom,
            a.start,
            a.end,
            a.bins,
            a.median_log2r,
            baf_s,
            a.het_snps,
            a.state.as_str(),
            a.est_cn,
            a.altered
        )?;
    }
    w.flush()?;

    let seg_path = Path::new(&format!("{}.cnv.segments.tsv", out_prefix.display())).to_path_buf();
    let mut sw = BufWriter::new(File::create(&seg_path).map_err(|e| DrongoError::io_path(&seg_path, e))?);
    writeln!(
        sw,
        "Chrom\tStart\tEnd\tLength_bp\tBins\tMean_Log2R\tMean_BAF\tHet_SNPs\tState\tTotal_CN\tMinor_CN"
    )?;
    for s in &report.segments {
        let baf_s = if s.mean_baf.is_nan() {
            "NA".to_owned()
        } else {
            format!("{:.4}", s.mean_baf)
        };
        writeln!(
            sw,
            "{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}",
            s.chrom,
            s.start,
            s.end,
            s.end.saturating_sub(s.start),
            s.bins,
            s.mean_log2r,
            baf_s,
            s.het_snps,
            s.state.as_str(),
            s.total_cn,
            s.minor_cn
        )?;
    }
    sw.flush()?;

    let amp_path = Path::new(&format!("{}.cnv.amplicons.tsv", out_prefix.display())).to_path_buf();
    let mut aw = BufWriter::new(File::create(&amp_path).map_err(|e| DrongoError::io_path(&amp_path, e))?);
    writeln!(
        aw,
        "Chrom\tStart\tEnd\tLength_bp\tCall_Type\tGene\tBins_25kb\tOffPeak_Log2R\tAllFrag_Log2R\tFlank_Drop\tEst_CN\tMean_BAF\tHet_SNPs\tRF_Circ_Pairs\tEvidence"
    )?;
    for f in &report.focal_events {
        let baf_s = if f.mean_baf.is_nan() {
            "NA".to_owned()
        } else {
            format!("{:.4}", f.mean_baf)
        };
        writeln!(
            aw,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.2}\t{}\t{}\t{}\t{}",
            f.chrom,
            f.start,
            f.end,
            f.end.saturating_sub(f.start),
            f.call_type,
            f.gene,
            f.bins_25k,
            f.offpeak_log2r,
            f.all_frag_log2r,
            f.flank_drop_log2r,
            f.est_cn,
            baf_s,
            f.het_snps,
            f.rf_circ_pairs,
            f.evidence
        )?;
    }
    aw.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use drongo_index::seq::mix64;
    use drongo_index::{build_didx_from_files, IndexBuildConfig, MmapDidx};
    use std::io::Write;

    #[test]
    fn test_cnv_arm_gain_cnloh_homdel_gating_and_ecdna_vs_super_enhancer() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("cnv_synth.fa");
        let didx_path = dir.path().join("cnv_synth.didx");

        // Three 800 kb synthetic autosomes (32 bins of 25 kb, 8 bins of 100 kb each)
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
        {
            let mut f = File::create(&fa_path).unwrap();
            for (name, seed) in [
                ("chr1", 0x1010_2020_3030_4040u64),
                ("chr2", 0x5050_6060_7070_8080u64),
                ("chr3", 0x9090_A0A0_B0B0_C0C0u64),
            ] {
                writeln!(f, ">{name}").unwrap();
                f.write_all(&make_seq(seed, 800_000)).unwrap();
                writeln!(f).unwrap();
            }
        }
        let icfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        let make_frag = |cid: u16, pos: u32| -> UniqueFragment {
            UniqueFragment::new(cid, pos, pos + 150, 75, 75, 60, false, true, false)
        };

        // Super-enhancer enriched window on chr2: 560_000..640_000 (diploid, NOT an amplicon!)
        let windows = vec![EnrichedWindow {
            chrom_id: 1,
            start: 560_000,
            end: 640_000,
        }];

        // Helper to build synthetic fragments at a given baseline per 25 kb bin
        let build_frags = |base_per_25k: u32| -> Vec<UniqueFragment> {
            let mut frags = Vec::new();
            for cid in 0..3u16 {
                for b in 0..32u32 {
                    let bstart = b * 25_000;
                    // chr1 [200k..275k): focal HomDel (0 frags)
                    if cid == 0 && (8..11).contains(&b) {
                        continue;
                    }
                    // chr2 [150k..250k): focal Putative_ecDNA (10x off-peak copy number!)
                    let n = if cid == 1 && (6..10).contains(&b) {
                        base_per_25k * 10
                    } else if cid == 2 {
                        // chr3: whole-chromosome 2x gain
                        base_per_25k * 2
                    } else {
                        base_per_25k
                    };
                    for k in 0..n {
                        let offset = 100 + ((k * 97) % 24_000);
                        frags.push(make_frag(cid, bstart + offset));
                    }
                }
            }
            // Add 400 fragments tightly inside the chr2 diploid super-enhancer peak (570k..630k)
            for k in 0..400u32 {
                let pos = 570_000 + (k * 140) % 58_000;
                frags.push(make_frag(1, pos));
            }
            frags
        };

        // 3 outward-facing RF circularization discordant pairs spanning the chr2 ecDNA locus
        let rf_pairs = vec![
            CircularDiscordantPair {
                chrom_id: 1,
                left_pos: 150_500,
                right_pos: 249_200,
                mapq: 50,
            },
            CircularDiscordantPair {
                chrom_id: 1,
                left_pos: 151_100,
                right_pos: 248_800,
                mapq: 48,
            },
            CircularDiscordantPair {
                chrom_id: 1,
                left_pos: 150_900,
                right_pos: 249_500,
                mapq: 55,
            },
        ];

        // 1. High-depth run (expected_25kb = 25 >= 15):
        //    - Calls chr1 Focal_HomDel
        //    - Calls chr2 Putative_ecDNA (with RF_circ = 3)
        //    - Does NOT false-call the diploid chr2 super-enhancer as an amplicon!
        //    - Calls chr3 whole-arm gain
        let frags_hi = build_frags(25);
        let rep_hi = call_dna_cnv(
            &didx,
            &frags_hi,
            AssayPreset::Atac,
            &windows,
            None,
            None,
            &rf_pairs,
            &CnvConfig::default(),
        );
        assert!(rep_hi.offpeak_mode);
        assert!(rep_hi.expected_25kb_frags >= 15.0);

        let homdel = rep_hi
            .focal_events
            .iter()
            .find(|e| e.chrom == "chr1" && e.call_type == "Focal_HomDel");
        assert!(
            homdel.is_some(),
            "expected chr1 Focal_HomDel, got {:?}",
            rep_hi.focal_events
        );

        let ecdna = rep_hi
            .focal_events
            .iter()
            .find(|e| e.chrom == "chr2" && e.start < 260_000 && e.call_type == "Putative_ecDNA");
        assert!(
            ecdna.is_some(),
            "expected chr2 Putative_ecDNA, got {:?}",
            rep_hi.focal_events
        );
        assert_eq!(ecdna.unwrap().rf_circ_pairs, 3);
        assert!(ecdna.unwrap().est_cn >= 8.0);

        let false_se_amp = rep_hi
            .focal_events
            .iter()
            .find(|e| e.chrom == "chr2" && e.start >= 500_000);
        assert!(
            false_se_amp.is_none(),
            "diploid super-enhancer must NOT be called as an amplicon: {:?}",
            false_se_amp
        );

        let chr3_arm = rep_hi.arms.iter().find(|a| a.chrom == "chr3").unwrap();
        assert!(chr3_arm.altered, "expected chr3 gain to be altered: {chr3_arm:?}");
        assert!(chr3_arm.median_log2r > 0.7);

        // Write reports and verify files exist
        let out_prefix = dir.path().join("cnv_test");
        write_cnv_reports(&out_prefix, &rep_hi).unwrap();
        assert!(Path::new(&format!("{}.cnv.arms.tsv", out_prefix.display())).exists());
        assert!(Path::new(&format!("{}.cnv.segments.tsv", out_prefix.display())).exists());
        assert!(Path::new(&format!("{}.cnv.amplicons.tsv", out_prefix.display())).exists());

        // 2. Sparse-depth run (expected_25kb = 6 < 15):
        //    Focal_HomDel MUST be suppressed to prevent sparse-CUT&RUN false positives!
        let frags_lo = build_frags(6);
        let rep_lo = call_dna_cnv(
            &didx,
            &frags_lo,
            AssayPreset::CutRun,
            &windows,
            None,
            None,
            &rf_pairs,
            &CnvConfig::default(),
        );
        assert!(rep_lo.expected_25kb_frags < 15.0);
        assert!(
            !rep_lo
                .focal_events
                .iter()
                .any(|e| e.call_type == "Focal_HomDel"),
            "sparse depth must NOT call Focal_HomDel: {:?}",
            rep_lo.focal_events
        );

        // 3. Direct Viterbi cnLOH test: neutral log2R (~0.0) with shifted BAF (maj=38/40) -> CnLoh
        let cnloh_bins: Vec<WorkingBin> = (0..12u32)
            .map(|k| WorkingBin {
                chrom_id: 0,
                start: k * 100_000,
                end: (k + 1) * 100_000,
                gc: 0.45,
                raw_count: 100.0,
                log2r: 0.0,
                baf_snps: if k >= 6 {
                    vec![(40, 38), (40, 37), (40, 39)]
                } else {
                    vec![(40, 20), (40, 21), (40, 20)]
                },
                hom_alt_snps: 0,
                hom_alt_baf_sum: 0.0,
            })
            .collect();
        let (states, _) = run_viterbi(&cnloh_bins, 0.90, 2.0, 0.25, 0.03, 0.99);
        assert_eq!(states[1], CnvState::Neutral);
        assert_eq!(states[9], CnvState::CnLoh);
    }

    #[test]
    fn test_cnv_male_chrx_neutral_pure_cnloh_and_purity_ploidy_focal_cn() {
        use crate::ann::{bind_ann_to_didx, build_gann_from_files, drongo_build_gann_config, BuildGannConfig, MmapAnn};

        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("cnv_audit.fa");
        let didx_path = dir.path().join("cnv_audit.didx");
        let gnomad_path = dir.path().join("gnomad.tsv");
        let gann_path = dir.path().join("cnv_audit.gann");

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
        let chr1_seq = make_seq(0x1111_2222_3333_4444u64, 1_000_000);
        let chr2_seq = make_seq(0x5555_6666_7777_8888u64, 1_000_000);
        let chrx_seq = make_seq(0x9999_AAAA_BBBB_CCCCu64, 1_000_000);
        {
            let mut f = File::create(&fa_path).unwrap();
            for (name, seq) in [("chr1", &chr1_seq), ("chr2", &chr2_seq), ("chrX", &chrx_seq)] {
                writeln!(f, ">{name}").unwrap();
                f.write_all(seq).unwrap();
                writeln!(f).unwrap();
            }
        }
        let icfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        // Populate 20 common-BAF SNPs across chr1 (diploid: 14 het + 6 HomAlt) and
        // 20 common-BAF SNPs across chr2 (pure cnLOH: 0 het + 20 HomAlt with minor == 0!).
        {
            let mut gf = File::create(&gnomad_path).unwrap();
            writeln!(gf, "Chrom\tPos\tRef\tAlt\tAF").unwrap();
            for (cname, seq) in [("chr1", &chr1_seq), ("chr2", &chr2_seq)] {
                for i in 0..20usize {
                    let pos0 = 20_000 + i * 45_000;
                    let r = seq[pos0] as char;
                    let a = if r == 'A' { 'G' } else { 'A' };
                    writeln!(gf, "{cname}\t{}\t{r}\t{a}\t0.30", pos0 + 1).unwrap();
                }
            }
        }
        let gcfg = BuildGannConfig {
            fasta_path: Some(fa_path.clone()),
            gnomad_path: Some(gnomad_path.clone()),
            ..drongo_build_gann_config()
        };
        build_gann_from_files(&gann_path, &gcfg).unwrap();
        let ann = MmapAnn::open(&gann_path).unwrap();
        let binding = bind_ann_to_didx(&ann, &didx).unwrap();
        let tracked = TrackedSiteIndex::build(&didx, &ann, &binding);

        let mut site_counts = vec![TrackedSiteCounts::default(); tracked.num_sites];
        // chr1 (cid 0): diploid mix -> 14 balanced hets (15/15) + 6 HomAlt (0/30)
        for (idx, meta) in tracked.sites_on_chrom(0).iter().enumerate() {
            let sc = &mut site_counts[meta.site_idx as usize];
            if idx % 3 == 0 && idx < 18 {
                sc.alt_fwd = 15;
                sc.alt_rev = 15;
            } else {
                sc.ref_fwd = 8;
                sc.ref_rev = 7;
                sc.alt_fwd = 8;
                sc.alt_rev = 7;
            }
        }
        // chr2 (cid 1): pure cnLOH -> ALL 20 sites HomAlt with minor == 0 (0 ref, 30 alt)
        for meta in tracked.sites_on_chrom(1) {
            let sc = &mut site_counts[meta.site_idx as usize];
            sc.ref_fwd = 0;
            sc.ref_rev = 0;
            sc.alt_fwd = 15;
            sc.alt_rev = 15;
        }

        // Fragments: chr1 = 40/25kb (diploid 2N), chr2 = 40/25kb (neutral log2R, pure cnLOH),
        // chrX = 20/25kb (haploid 1N male XY -> raw log2R ~ -1.0!)
        let make_frag = |cid: u16, pos: u32| -> UniqueFragment {
            UniqueFragment::new(cid, pos, pos + 150, 75, 75, 60, false, true, false)
        };
        let mut frags = Vec::new();
        for cid in 0..3u16 {
            let per_25k = if cid == 2 { 20u32 } else { 40u32 };
            for b in 0..40u32 {
                let bstart = b * 25_000;
                for k in 0..per_25k {
                    frags.push(make_frag(cid, bstart + 100 + ((k * 97) % 24_000)));
                }
            }
        }

        // 1. Male XY (`chrx_haploid: Some(true)`):
        //    - chrX MUST be decoded as Neutral (total_cn = 1, minor_cn = 0), NOT HemDel!
        //    - chr1 MUST stay Neutral (not falsely triggered by 6 diploid HomAlt SNPs)
        //    - chr2 MUST be called as pure CnLoh (altered = true, mean_baf >= 0.95) despite minor == 0!
        let male_cfg = CnvConfig {
            chrx_haploid: Some(is_haploid_chrx_sex("XY")),
            ..CnvConfig::default()
        };
        let rep_male = call_dna_cnv(
            &didx,
            &frags,
            AssayPreset::Wgs,
            &[],
            Some(&tracked),
            Some(&site_counts),
            &[],
            &male_cfg,
        );
        let chrx_segs: Vec<_> = rep_male.segments.iter().filter(|s| s.chrom == "chrX").collect();
        assert!(!chrx_segs.is_empty());
        assert!(
            chrx_segs.iter().all(|s| s.state == CnvState::Neutral && s.total_cn == 1 && s.minor_cn == 0),
            "male chrX must be Neutral (1N), got {chrx_segs:?}"
        );

        let chr1_arm = rep_male.arms.iter().find(|a| a.chrom == "chr1").unwrap();
        assert_eq!(chr1_arm.state, CnvState::Neutral, "diploid chr1 must stay Neutral: {chr1_arm:?}");
        assert!(!chr1_arm.altered);

        let chr2_arm = rep_male.arms.iter().find(|a| a.chrom == "chr2").unwrap();
        assert_eq!(chr2_arm.state, CnvState::CnLoh, "pure cnLOH chr2 must be called CnLoh: {chr2_arm:?}");
        assert!(chr2_arm.altered);
        assert!(chr2_arm.mean_baf >= 0.95);

        // 2. Purity/ploidy-aware focal 25 kb `est_cn`:
        //    On a 4x focal amplicon (`log2R = 2.0`), diploid `(1.0, 2.0)` yields `est_cn = 8.0`,
        //    whereas triploid `(1.0, 3.0)` yields `est_cn = 12.0` (and impure `(0.5, 2.0)` yields `14.0`).
        let bins_25k = didx.cnv_bins_25k();
        let n_chroms = didx.chroms().len();
        let mut chrom_25k_off = vec![(0usize, 0usize); n_chroms];
        for (idx, b) in bins_25k.iter().enumerate() {
            let cid = b.chrom_id as usize;
            if chrom_25k_off[cid].1 == 0 {
                chrom_25k_off[cid].0 = idx;
            }
            chrom_25k_off[cid].1 += 1;
        }
        let mut counts_25k = vec![40u32; bins_25k.len()];
        // 4 bins (100 kb) on chr1 at 162 counts (`(162.5 / 40.5).log2() = 2.004 >= 2.0`)
        let (off0, _) = chrom_25k_off[0];
        for k in 10..14 {
            counts_25k[off0 + k] = 162;
        }
        let empty_baf = vec![Vec::new(); n_chroms];
        let (_, ev_dip) = call_focal_25kb_events(
            &didx,
            bins_25k,
            &chrom_25k_off,
            &counts_25k,
            &counts_25k,
            &empty_baf,
            &[],
            false,
            1.0,
            2.0,
            &CnvConfig::default(),
        );
        let (_, ev_tri) = call_focal_25kb_events(
            &didx,
            bins_25k,
            &chrom_25k_off,
            &counts_25k,
            &counts_25k,
            &empty_baf,
            &[],
            false,
            1.0,
            3.0,
            &CnvConfig::default(),
        );
        let (_, ev_imp) = call_focal_25kb_events(
            &didx,
            bins_25k,
            &chrom_25k_off,
            &counts_25k,
            &counts_25k,
            &empty_baf,
            &[],
            false,
            0.5,
            2.0,
            &CnvConfig::default(),
        );
        assert_eq!(ev_dip.len(), 1);
        assert_eq!(ev_tri.len(), 1);
        assert_eq!(ev_imp.len(), 1);
        assert!((ev_dip[0].est_cn - 8.0).abs() < 0.3, "diploid est_cn={}", ev_dip[0].est_cn);
        assert!((ev_tri[0].est_cn - 12.0).abs() < 0.4, "triploid est_cn={}", ev_tri[0].est_cn);
        assert!((ev_imp[0].est_cn - 14.0).abs() < 0.5, "impure est_cn={}", ev_imp[0].est_cn);

        // 3. Impure high-ploidy tumor (purity=0.5, ploidy=4.0 -> mixture ploidy = 3.0):
        //    On a 4x focal amplicon (`log2R = 2.0`), exact inverse is `(3.0 * 4 - 1.0) / 0.5 = 22.0`
        //    (NOT `(4.0 * 4 - 1.0) / 0.5 = 30.0` from raw tumor ploidy!).
        let (_, ev_imp_tetra) = call_focal_25kb_events(
            &didx,
            bins_25k,
            &chrom_25k_off,
            &counts_25k,
            &counts_25k,
            &empty_baf,
            &[],
            false,
            0.5,
            4.0,
            &CnvConfig::default(),
        );
        assert_eq!(ev_imp_tetra.len(), 1);
        let expected_cn = ((3.0 * 2.0_f64.powf(ev_imp_tetra[0].offpeak_log2r) - 1.0) / 0.5).max(0.0);
        assert!(
            (ev_imp_tetra[0].est_cn - expected_cn).abs() < 1e-6,
            "impure tetraploid focal est_cn={} != exact mixture inverse {}",
            ev_imp_tetra[0].est_cn,
            expected_cn
        );

        // Also verify arm-level `est_cn` matches exact mixture-ploidy inverse when `purity < 1 && ploidy != 2`
        let bins_100k = didx.cnv_bins_100k();
        let mut c100 = vec![0u32; bins_100k.len()];
        for (i, b) in bins_100k.iter().enumerate() {
            c100[i] = match b.chrom_id {
                0 => 133, // HemDel
                1 => 200, // Neutral
                _ => 300, // Gain
            };
        }
        let bg: u64 = c100.iter().map(|&x| x as u64).sum();
        let rep_mix = call_dna_cnv_from_bins(
            &didx,
            &c100,
            &counts_25k,
            &counts_25k,
            bg,
            false,
            None,
            None,
            &[],
            &CnvConfig::default(),
        );
        let eff_p = rep_mix.estimated_purity * rep_mix.estimated_ploidy
            + 2.0 * (1.0 - rep_mix.estimated_purity);
        for arm in &rep_mix.arms {
            let exact = ((eff_p * 2.0_f64.powf(arm.median_log2r)
                - 2.0 * (1.0 - rep_mix.estimated_purity))
                / rep_mix.estimated_purity.max(0.2))
            .clamp(0.0, 20.0);
            assert!(
                (arm.est_cn - exact).abs() < 1e-6,
                "arm {} est_cn={} != exact mixture inverse {}",
                arm.arm,
                arm.est_cn,
                exact
            );
        }
    }
}
