//! Paired Case-vs-Control chromatin profiling comparison (`drongo compare`).
//!
//! Operates directly on two pre-computed `drongo profile` prefixes (`--case` vs `--control`)
//! with zero FASTQ re-reading:
//! 1. Same-donor authentication guard (`.fp_sites.tsv.gz`) catching accidental swaps.
//! 2. Paired variant classification (`Acquired`, `Clonal_Expansion`, `Lost_or_Depleted`,
//!    `Control_Inaccessible`, `Shared`) with exact 2×2 Fisher p-values & BH FDR.
//! 3. Control-anchored arm CNV (`Delta_Log2R`) & `Delta_BAF` LOH (`Acquired_cnLOH`, `Acquired_Del_LOH`).
//! 4. Differential ASCA / ASB (`Delta_Alt_Frac` + 2×2 Fisher + BH FDR).
//! 5. Spike-in-normalized (or CPM-normalized) chromatin signal shift (`Log2FC` + BH FDR)
//!    across `--peaks <bed>` (or 5 kb active tiles).

use crate::asca::benjamini_hochberg;
use crate::variants::fisher_exact_2x2;
use crate::{DrongoError, Result};
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use rustc_hash::FxHashMap;
use genomics_core::stats::erfc;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

/// Configuration for `drongo compare`.
#[derive(Clone, Debug)]
pub struct CompareConfig {
    pub case_prefix: PathBuf,
    pub control_prefix: PathBuf,
    pub out_prefix: PathBuf,
    pub peaks_bed: Option<PathBuf>,
    pub kinship_min_dp: u32,
    pub min_control_dp: u32,
    pub min_delta_vaf: f64,
    pub fdr_cut: f64,
}

impl CompareConfig {
    pub fn new(case_prefix: PathBuf, control_prefix: PathBuf, out_prefix: PathBuf) -> Self {
        Self {
            case_prefix,
            control_prefix,
            out_prefix,
            peaks_bed: None,
            kinship_min_dp: 5,
            min_control_dp: 10,
            min_delta_vaf: 0.15,
            fdr_cut: 0.05,
        }
    }
}

/// Summary statistics returned by `run_compare`.
#[derive(Clone, Debug)]
pub struct CompareSummary {
    pub case_name: String,
    pub control_name: String,
    pub kinship_shared_sites: usize,
    pub kinship_concordance: f64,
    pub kinship_opp_hom_rate: f64,
    pub kinship_relationship: String,
    pub acquired_variants: usize,
    pub expanded_variants: usize,
    pub lost_variants: usize,
    pub shared_variants: usize,
    pub acquired_cnv_arms: usize,
    pub sig_delta_asca: usize,
    pub signal_norm_mode: String,
    pub signal_regions_tested: usize,
    pub signal_regions_gained: usize,
    pub signal_regions_lost: usize,
    /// Median normalized log2FC of the target's top-500 1 kb bins over control (IgG / Input).
    pub top500_log2fc_vs_igg: f64,
    /// Genome-wide Pearson correlation `r(Target, Control)` across covered 1 kb bins.
    pub bin1kb_corr_vs_igg: f64,
    /// Target-vs-IgG/Input equivalence QC status (`PASS`, `FAIL_IGG_EQUIVALENT`, or `NA`).
    pub igg_qc_status: String,
}

fn path_with_suffix(prefix: &Path, suffix: &str) -> PathBuf {
    PathBuf::from(format!("{}{}", prefix.display(), suffix))
}

fn load_kv_tsv(path: &Path) -> FxHashMap<String, String> {
    genomics_qc::cohort::parse_qc_tsv(path)
        .map(|m| m.into_iter().collect())
        .unwrap_or_default()
}

fn load_fp_sites(path: &Path, min_dp: u32) -> FxHashMap<(String, u32), (u8, f64, u32)> {
    let mut map = FxHashMap::default();
    let Ok(f) = File::open(path) else {
        return map;
    };
    let br = BufReader::new(MultiGzDecoder::new(f));
    for (idx, line) in br.lines().map_while(std::result::Result::ok).enumerate() {
        if idx == 0 && line.starts_with("Chrom\t") {
            continue;
        }
        let mut it = line.split('\t');
        let (Some(c), Some(p), Some(gt), Some(vaf), Some(dp)) =
            (it.next(), it.next(), it.next(), it.next(), it.next())
        else {
            continue;
        };
        let (Ok(pos), Ok(gt_v), Ok(vaf_v), Ok(dp_v)) = (
            p.parse::<u32>(),
            gt.parse::<u8>(),
            vaf.parse::<f64>(),
            dp.parse::<u32>(),
        ) else {
            continue;
        };
        if dp_v >= min_dp {
            map.insert((c.to_owned(), pos), (gt_v, vaf_v, dp_v));
        }
    }
    map
}

#[derive(Clone, Debug)]
struct VarRow {
    chrom: String,
    pos: u32,
    ref_a: String,
    alt_a: String,
    var_type: String,
    filter: String,
    dp: u32,
    alt: u32,
    vaf: f64,
    hotspot: String,
}

fn load_variants_tsv_gz(path: &Path) -> FxHashMap<(String, u32, String, String), VarRow> {
    let mut map = FxHashMap::default();
    let Ok(f) = File::open(path) else {
        return map;
    };
    let br = BufReader::new(MultiGzDecoder::new(f));
    for (idx, line) in br.lines().map_while(std::result::Result::ok).enumerate() {
        if idx == 0 || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 20 {
            continue;
        }
        let (Ok(pos), Ok(dp), Ok(alt), Ok(vaf)) = (
            cols[1].parse::<u32>(),
            cols[7].parse::<u32>(),
            cols[9].parse::<u32>(),
            cols[10].parse::<f64>(),
        ) else {
            continue;
        };
        let row = VarRow {
            chrom: cols[0].to_owned(),
            pos,
            ref_a: cols[2].to_owned(),
            alt_a: cols[3].to_owned(),
            var_type: cols[4].to_owned(),
            filter: cols[5].to_owned(),
            dp,
            alt,
            vaf,
            hotspot: cols[19].to_owned(),
        };
        map.insert(
            (row.chrom.clone(), row.pos, row.ref_a.clone(), row.alt_a.clone()),
            row,
        );
    }
    map
}

#[derive(Clone, Debug)]
struct ArmRow {
    arm: String,
    chrom: String,
    median_log2r: f64,
    mean_baf: f64,
    het_snps: usize,
    state: String,
}

fn load_cnv_arms(path: &Path) -> FxHashMap<String, ArmRow> {
    let mut map = FxHashMap::default();
    let Ok(f) = File::open(path) else {
        return map;
    };
    for line in BufReader::new(f).lines().map_while(std::result::Result::ok) {
        if line.starts_with('#') || line.starts_with("Arm\t") || line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 11 {
            continue;
        }
        let Ok(l2r) = cols[5].parse::<f64>() else {
            continue;
        };
        let baf = cols[6].parse::<f64>().unwrap_or(f64::NAN);
        let het = cols[7].parse::<usize>().unwrap_or(0);
        let row = ArmRow {
            arm: cols[0].to_owned(),
            chrom: cols[1].to_owned(),
            median_log2r: l2r,
            mean_baf: baf,
            het_snps: het,
            state: cols[8].to_owned(),
        };
        map.insert(row.arm.clone(), row);
    }
    map
}

#[derive(Clone, Debug)]
struct AscaRow {
    chrom: String,
    pos: u32,
    ref_b: String,
    alt_b: String,
    peak_id: String,
    ref_w: u32,
    alt_w: u32,
    alt_frac: f64,
}

fn load_asca_tsv_gz(path: &Path) -> FxHashMap<(String, u32, String, String), AscaRow> {
    let mut map = FxHashMap::default();
    let Ok(f) = File::open(path) else {
        return map;
    };
    let br = BufReader::new(MultiGzDecoder::new(f));
    for line in br.lines().map_while(std::result::Result::ok) {
        if line.starts_with('#') || line.starts_with("Chrom\t") || line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 9 {
            continue;
        }
        let (Ok(pos), Ok(rw), Ok(aw), Ok(af)) = (
            cols[1].parse::<u32>(),
            cols[5].parse::<u32>(),
            cols[6].parse::<u32>(),
            cols[8].parse::<f64>(),
        ) else {
            continue;
        };
        let row = AscaRow {
            chrom: cols[0].to_owned(),
            pos,
            ref_b: cols[2].to_owned(),
            alt_b: cols[3].to_owned(),
            peak_id: cols[4].to_owned(),
            ref_w: rw,
            alt_w: aw,
            alt_frac: af,
        };
        map.insert(
            (row.chrom.clone(), row.pos, row.ref_b.clone(), row.alt_b.clone()),
            row,
        );
    }
    map
}

fn load_peak_intervals_bed(path: &Path) -> Result<FxHashMap<String, Vec<(u32, u32)>>> {
    let f = File::open(path).map_err(|e| DrongoError::io_path(path, e))?;
    let is_gz = path
        .to_str()
        .is_some_and(|s| s.ends_with(".gz") || s.ends_with(".bgz"));
    let reader: Box<dyn BufRead> = if is_gz {
        Box::new(BufReader::new(MultiGzDecoder::new(f)))
    } else {
        Box::new(BufReader::new(f))
    };
    let mut map: FxHashMap<String, Vec<(u32, u32)>> = FxHashMap::default();
    for line in reader.lines() {
        let line = line?;
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with("track ") || s.starts_with("browser ")
        {
            continue;
        }
        let mut it = s.split('\t');
        let (Some(c), Some(st), Some(en)) = (it.next(), it.next(), it.next()) else {
            continue;
        };
        if let (Ok(start), Ok(end)) = (st.parse::<u32>(), en.parse::<u32>()) {
            if end > start {
                let canon = drongo_index::seq::canonical_chrom_loris(c);
                map.entry(canon).or_default().push((start, end));
            }
        }
    }
    // Sort and merge overlapping/nested BED intervals so `partition_point` has monotonic `end`!
    for v in map.values_mut() {
        v.sort_unstable_by_key(|&(s, e)| (s, e));
        let mut merged: Vec<(u32, u32)> = Vec::with_capacity(v.len());
        for (s, e) in v.drain(..) {
            if let Some(last) = merged.last_mut() {
                if s <= last.1 {
                    last.1 = last.1.max(e);
                    continue;
                }
            }
            merged.push((s, e));
        }
        *v = merged;
    }
    Ok(map)
}

/// Single-pass scan over `<prefix>.fragments.bed.gz` computing:
/// 1. Peak-interval or 5 kb tile fragment counts for normalized signal shift,
/// 2. Exact fragment depth at queried 0-based variant positions, and
/// 3. Canonicalized 1 kb split-half `(odd, even)` counts + 10 kb bin counts & contig spans for
///    winner's-curse-free, collider-bias-free target-vs-IgG/Input equivalence QC.
type RegionCountMap = FxHashMap<(String, u32, u32), u64>;
type SiteDepthMap = FxHashMap<(String, u32), u32>;
type Bin1kbSplitMap = FxHashMap<(String, u32), (u32, u32)>;
type Bin10kbCountMap = FxHashMap<(String, u32), u32>;

struct FragScanSummary {
    region_counts: RegionCountMap,
    var_dps: SiteDepthMap,
    bins_1kb_split: Bin1kbSplitMap,
    bins_10kb: Bin10kbCountMap,
    max_bin_10kb_by_chrom: FxHashMap<String, u32>,
    odd_frags: u64,
    even_frags: u64,
}

fn scan_fragments_bed_gz(
    frag_path: &Path,
    peaks: Option<&FxHashMap<String, Vec<(u32, u32)>>>,
    var_queries: &FxHashMap<String, Vec<u32>>,
) -> FragScanSummary {
    let mut counts: RegionCountMap = FxHashMap::default();
    let mut var_dps: SiteDepthMap = FxHashMap::default();
    let mut bins_1kb_split: Bin1kbSplitMap = FxHashMap::default();
    let mut bins_10kb: Bin10kbCountMap = FxHashMap::default();
    let mut max_bin_10kb_by_chrom: FxHashMap<String, u32> = FxHashMap::default();
    let mut odd_frags = 0u64;
    let mut even_frags = 0u64;
    let Ok(f) = File::open(frag_path) else {
        return FragScanSummary {
            region_counts: counts,
            var_dps,
            bins_1kb_split,
            bins_10kb,
            max_bin_10kb_by_chrom,
            odd_frags,
            even_frags,
        };
    };
    let br = BufReader::new(MultiGzDecoder::new(f));
    let mut frag_idx = 0u64;
    for line in br.lines().map_while(std::result::Result::ok) {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split('\t');
        let (Some(c), Some(st), Some(en)) = (it.next(), it.next(), it.next()) else {
            continue;
        };
        let (Ok(start), Ok(end)) = (st.parse::<u32>(), en.parse::<u32>()) else {
            continue;
        };
        let mid = start.saturating_add(end.saturating_sub(start) / 2);
        let canon = drongo_index::seq::canonical_chrom_loris(c);
        let entry1k = bins_1kb_split.entry((canon.clone(), mid / 1000)).or_insert((0, 0));
        if (frag_idx & 1) == 0 {
            entry1k.0 = entry1k.0.saturating_add(1);
            odd_frags += 1;
        } else {
            entry1k.1 = entry1k.1.saturating_add(1);
            even_frags += 1;
        }
        frag_idx += 1;
        let b10 = mid / 10_000;
        *bins_10kb.entry((canon.clone(), b10)).or_insert(0) += 1;
        let m_entry = max_bin_10kb_by_chrom.entry(canon).or_insert(0);
        if b10 > *m_entry {
            *m_entry = b10;
        }
        if let Some(p_map) = peaks {
            let canon = drongo_index::seq::canonical_chrom_loris(c);
            if let Some(wins) = p_map.get(&canon) {
                let idx = wins.partition_point(|&(_, e)| e <= mid);
                if idx < wins.len() && wins[idx].0 <= mid {
                    let (ws, we) = wins[idx];
                    *counts.entry((c.to_owned(), ws, we)).or_insert(0) += 1;
                }
            }
        } else {
            // Auto 5 kb tiles when no `--peaks` BED is supplied
            let tile_s = (mid / 5_000) * 5_000;
            let tile_e = tile_s + 5_000;
            *counts.entry((c.to_owned(), tile_s, tile_e)).or_insert(0) += 1;
        }
        if let Some(qpos) = var_queries.get(c) {
            // Bound to sequenced mate ends (`<= 150 bp` from each fragment end) so wide
            // mononucleosome/dinucleosome unsequenced gaps do not inflate 0-ALT depth!
            const MAX_MATE_BP: u32 = 150;
            if end.saturating_sub(start) <= MAX_MATE_BP * 2 {
                let lo = qpos.partition_point(|&p| p < start);
                let mut idx = lo;
                while idx < qpos.len() && qpos[idx] < end {
                    *var_dps.entry((c.to_owned(), qpos[idx])).or_insert(0) += 1;
                    idx += 1;
                }
            } else {
                let left_end = start.saturating_add(MAX_MATE_BP);
                let right_start = end.saturating_sub(MAX_MATE_BP);
                let lo1 = qpos.partition_point(|&p| p < start);
                let mut idx = lo1;
                while idx < qpos.len() && qpos[idx] < left_end {
                    *var_dps.entry((c.to_owned(), qpos[idx])).or_insert(0) += 1;
                    idx += 1;
                }
                let lo2 = qpos.partition_point(|&p| p < right_start);
                let mut idx2 = lo2;
                while idx2 < qpos.len() && qpos[idx2] < end {
                    *var_dps.entry((c.to_owned(), qpos[idx2])).or_insert(0) += 1;
                    idx2 += 1;
                }
            }
        }
    }
    FragScanSummary {
        region_counts: counts,
        var_dps,
        bins_1kb_split,
        bins_10kb,
        max_bin_10kb_by_chrom,
        odd_frags,
        even_frags,
    }
}

/// Evaluate Target-vs-Control (IgG / Input) chromatin enrichment & equivalence on canonicalized
/// chromosome coordinates:
/// - **Split-half cross-validation (`Top500_Log2FC_vs_IgG`):** Ranks top-500 1 kb bins on the
///   case's deterministic odd-index half (`odd_cnt`) and computes depth-normalized `Log2FC` on the
///   independent even-index half (`even_cnt`) vs. control, completely eliminating Poisson
///   winner's-curse selection bias across arbitrary `1x/1x`, `10x/1x`, and `1x/10x` depth ratios.
/// - **Collider-bias-free correlation (`Bin1kb_Corr_vs_IgG`):** Computes Pearson `r` across all
///   10 kb bins spanning observed canonical chromosomes including `(0, 0)` empty bins so
///   independent flat libraries give `r ~ 0.0` (eliminating Berkson collider negative bias).
fn evaluate_igg_equivalence(case_scan: &FragScanSummary, ctrl_scan: &FragScanSummary) -> (f64, f64, String) {
    let case_total = case_scan.odd_frags + case_scan.even_frags;
    let ctrl_total = ctrl_scan.odd_frags + ctrl_scan.even_frags;
    if case_total == 0 || ctrl_total == 0 || case_scan.bins_1kb_split.is_empty() {
        return (f64::NAN, f64::NAN, "NA".to_owned());
    }
    let use_split_half = case_scan.even_frags > 0 && case_scan.odd_frags > 0;
    let case_eval_total = if use_split_half {
        case_scan.even_frags
    } else {
        case_total
    };
    let case_scale = 1e6 / (case_eval_total as f64);
    let ctrl_scale = 1e6 / (ctrl_total as f64);
    // Symmetric pseudocount scaled to the coarser library prevents 0-count division inflation under
    // 10x depth asymmetry while preserving full Log2FC on genuine peaks.
    let pseudo = case_scale.max(ctrl_scale).max(1e-3);

    // Deterministic top-500 1 kb bins ranked strictly on odd-half counts `(odd desc, key asc)`
    let mut ranked: Vec<(&(String, u32), u32, u32)> = case_scan
        .bins_1kb_split
        .iter()
        .filter(|&(_, &(odd_c, even_c))| if use_split_half { odd_c > 0 } else { odd_c + even_c > 0 })
        .map(|(k, &(odd_c, even_c))| (k, odd_c, even_c))
        .collect();
    ranked.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(b.0)));
    let k_top = ranked.len().min(500);
    let mut lfcs: Vec<f64> = Vec::with_capacity(k_top);
    let mut eval_case_sum = 0.0f64;
    let mut eval_ctrl_sum = 0.0f64;
    for &(key, odd_c, even_c) in &ranked[..k_top] {
        let c_eval = if use_split_half { even_c } else { odd_c + even_c };
        let n_cnt = ctrl_scan
            .bins_1kb_split
            .get(key)
            .map(|&(o, e)| o.saturating_add(e))
            .unwrap_or(0);
        let cn = c_eval as f64 * case_scale;
        let nn = n_cnt as f64 * ctrl_scale;
        eval_case_sum += cn;
        eval_ctrl_sum += nn;
        lfcs.push(((cn + pseudo) / (nn + pseudo)).log2());
    }
    lfcs.sort_unstable_by(|a, b| a.total_cmp(b));
    let med_lfc = if lfcs.is_empty() {
        0.0
    } else if lfcs.len() % 2 == 1 {
        lfcs[lfcs.len() / 2]
    } else {
        0.5 * (lfcs[lfcs.len() / 2 - 1] + lfcs[lfcs.len() / 2])
    };
    // Pooled aggregate split-half Log2FC over the top-500 bins stays strictly ~0.0 even when
    // ultra-sparse controls have median bin count 0, while remaining identical to med_lfc on peaks.
    let agg_lfc = if k_top > 0 {
        let mean_cn = eval_case_sum / (k_top as f64);
        let mean_nn = eval_ctrl_sum / (k_top as f64);
        ((mean_cn + pseudo) / (mean_nn + pseudo)).log2()
    } else {
        0.0
    };
    // Use the conservative minimum of median and pooled split-half Log2FC when signals are weak
    // so sparse-control 0-median artifacts can never inflate flat IgGs, while enriched peaks stay high.
    let top500_log2fc = if agg_lfc < 0.75 {
        agg_lfc.min(med_lfc)
    } else {
        med_lfc
    };

    // Collider-bias-free Pearson correlation across ALL 10 kb bins spanning observed canonical
    // chromosomes (accounting for all `(0, 0)` empty bins in O(|union_keys|) time).
    let mut chrom_max_10k: FxHashMap<&String, u32> = FxHashMap::default();
    for (c, &mb) in case_scan
        .max_bin_10kb_by_chrom
        .iter()
        .chain(ctrl_scan.max_bin_10kb_by_chrom.iter())
    {
        let e = chrom_max_10k.entry(c).or_insert(0);
        if mb > *e {
            *e = mb;
        }
    }
    let total_bins_10k: u64 = chrom_max_10k.values().map(|&mb| mb as u64 + 1).sum();
    let mut union_keys: Vec<&(String, u32)> = case_scan
        .bins_10kb
        .keys()
        .chain(ctrl_scan.bins_10kb.keys())
        .collect();
    union_keys.sort_unstable();
    union_keys.dedup();
    let n_total = total_bins_10k.max(union_keys.len() as u64) as f64;
    let bin1kb_corr = if n_total >= 2.0 && !union_keys.is_empty() {
        let mut sx = 0.0f64;
        let mut sy = 0.0f64;
        let mut sxx = 0.0f64;
        let mut syy = 0.0f64;
        let mut sxy = 0.0f64;
        for &k in &union_keys {
            let x = case_scan.bins_10kb.get(k).copied().unwrap_or(0) as f64;
            let y = ctrl_scan.bins_10kb.get(k).copied().unwrap_or(0) as f64;
            sx += x;
            sy += y;
            sxx += x * x;
            syy += y * y;
            sxy += x * y;
        }
        let mx = sx / n_total;
        let my = sy / n_total;
        let vx = (sxx / n_total - mx * mx).max(0.0);
        let vy = (syy / n_total - my * my).max(0.0);
        let denom = (vx * vy).sqrt();
        if denom > 1e-12 {
            ((sxy / n_total - mx * my) / denom).clamp(-1.0, 1.0)
        } else {
            0.0
        }
    } else {
        0.0
    };

    let status = if top500_log2fc < 1.0 || (bin1kb_corr >= 0.85 && top500_log2fc < 1.5) {
        "FAIL_IGG_EQUIVALENT"
    } else {
        "PASS"
    }
    .to_owned();
    (top500_log2fc, bin1kb_corr, status)
}

/// Execute paired Case-vs-Control chromatin comparison (`drongo compare`).
pub fn run_compare(cfg: &CompareConfig) -> Result<CompareSummary> {
    // Validate that the supplied `--case` and `--control` prefixes actually exist!
    for (label, pref) in [("case", &cfg.case_prefix), ("control", &cfg.control_prefix)] {
        let cqc = path_with_suffix(pref, ".chromatin_qc.tsv");
        let lqc = path_with_suffix(pref, ".qc.tsv");
        if !cqc.exists() && !lqc.exists() {
            return Err(DrongoError::InvalidParam(format!(
                "--{label} prefix '{}' not found (missing {} / {})",
                pref.display(),
                cqc.display(),
                lqc.display()
            )));
        }
    }
    let case_name = cfg
        .case_prefix
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("CASE")
        .to_owned();
    let ctrl_name = cfg
        .control_prefix
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("CONTROL")
        .to_owned();

    // 1. Same-donor kinship authentication
    let case_fp = load_fp_sites(&path_with_suffix(&cfg.case_prefix, ".fp_sites.tsv.gz"), cfg.kinship_min_dp);
    let ctrl_fp = load_fp_sites(&path_with_suffix(&cfg.control_prefix, ".fp_sites.tsv.gz"), cfg.kinship_min_dp);
    let mut shared_sites = 0usize;
    let mut concordant = 0usize;
    let mut hom_both = 0usize;
    let mut opp_hom = 0usize;
    for (k, &(gt_c, _, _)) in &case_fp {
        if let Some(&(gt_n, _, _)) = ctrl_fp.get(k) {
            shared_sites += 1;
            if gt_c == gt_n {
                concordant += 1;
            }
            if (gt_c == 0 || gt_c == 2) && (gt_n == 0 || gt_n == 2) {
                hom_both += 1;
                if gt_c != gt_n {
                    opp_hom += 1;
                }
            }
        }
    }
    let concordance = if shared_sites > 0 {
        concordant as f64 / shared_sites as f64
    } else {
        0.0
    };
    let opp_hom_rate = if hom_both > 0 {
        opp_hom as f64 / hom_both as f64
    } else {
        0.0
    };
    let relationship = if shared_sites < 10 {
        "Insufficient_Overlap"
    } else if concordance >= 0.90 && opp_hom_rate <= 0.02 {
        "Same_Donor"
    } else if opp_hom_rate >= 0.12 || concordance < 0.65 {
        "Different_Donor_SWAP_ALERT"
    } else {
        "Related_or_Contaminated"
    }
    .to_owned();

    // 2. Load QC & spike-in scale factors (merge `.qc.tsv` for `Inferred_Sex` etc.)
    let mut case_qc = load_kv_tsv(&path_with_suffix(&cfg.case_prefix, ".qc.tsv"));
    case_qc.extend(load_kv_tsv(&path_with_suffix(&cfg.case_prefix, ".chromatin_qc.tsv")));
    let mut ctrl_qc = load_kv_tsv(&path_with_suffix(&cfg.control_prefix, ".qc.tsv"));
    ctrl_qc.extend(load_kv_tsv(&path_with_suffix(&cfg.control_prefix, ".chromatin_qc.tsv")));
    let case_sp = case_qc.get("SpikeIn_Species").cloned().unwrap_or_else(|| "None".to_owned());
    let ctrl_sp = ctrl_qc.get("SpikeIn_Species").cloned().unwrap_or_else(|| "None".to_owned());
    let case_sp_scale = case_qc
        .get("SpikeIn_Scale_Factor")
        .and_then(|s| s.parse::<f64>().ok())
        .unwrap_or(0.0);
    let ctrl_sp_scale = ctrl_qc
        .get("SpikeIn_Scale_Factor")
        .and_then(|s| s.parse::<f64>().ok())
        .unwrap_or(0.0);
    let case_cpm = case_qc
        .get("CPM_Scale_Factor")
        .or_else(|| case_qc.get("CPM_Scale"))
        .and_then(|s| s.parse::<f64>().ok())
        .filter(|v| v.is_finite() && *v > 0.0)
        .unwrap_or(1.0);
    let ctrl_cpm = ctrl_qc
        .get("CPM_Scale_Factor")
        .or_else(|| ctrl_qc.get("CPM_Scale"))
        .and_then(|s| s.parse::<f64>().ok())
        .filter(|v| v.is_finite() && *v > 0.0)
        .unwrap_or(1.0);

    let use_spikein = case_sp != "None"
        && case_sp == ctrl_sp
        && case_sp_scale.is_finite()
        && ctrl_sp_scale.is_finite()
        && case_sp_scale > 0.0
        && ctrl_sp_scale > 0.0;
    let (norm_mode, case_scale, ctrl_scale) = if use_spikein {
        (format!("SpikeIn:{case_sp}"), case_sp_scale, ctrl_sp_scale)
    } else {
        ("CPM".to_owned(), case_cpm, ctrl_cpm)
    };

    // 3. Paired variants comparison -> `<out>.compare_variants.tsv`
    //    (Single-pass scan of `.fragments.bed.gz` feeds both signal shift and exact DP at 0-ALT sites)
    let case_vars = load_variants_tsv_gz(&path_with_suffix(&cfg.case_prefix, ".variants.tsv.gz"));
    let ctrl_vars = load_variants_tsv_gz(&path_with_suffix(&cfg.control_prefix, ".variants.tsv.gz"));
    let mut all_keys: Vec<(String, u32, String, String)> = case_vars
        .keys()
        .chain(ctrl_vars.keys())
        .cloned()
        .collect();
    all_keys.sort();
    all_keys.dedup();

    let mut missing_in_ctrl: FxHashMap<String, Vec<u32>> = FxHashMap::default();
    let mut missing_in_case: FxHashMap<String, Vec<u32>> = FxHashMap::default();
    for key in &all_keys {
        let cv = case_vars.get(key);
        let nv = ctrl_vars.get(key);
        let pos0 = key.1.saturating_sub(1);
        if cv.is_some_and(|v| v.filter == "PASS") && nv.is_none() {
            missing_in_ctrl.entry(key.0.clone()).or_default().push(pos0);
        }
        if nv.is_some_and(|v| v.filter == "PASS") && cv.is_none() {
            missing_in_case.entry(key.0.clone()).or_default().push(pos0);
        }
    }
    for v in missing_in_ctrl.values_mut() {
        v.sort_unstable();
        v.dedup();
    }
    for v in missing_in_case.values_mut() {
        v.sort_unstable();
        v.dedup();
    }

    let peaks_map = match cfg.peaks_bed.as_deref() {
        Some(p) => Some(load_peak_intervals_bed(p)?),
        None => None,
    };
    let case_scan = scan_fragments_bed_gz(
        &path_with_suffix(&cfg.case_prefix, ".fragments.bed.gz"),
        peaks_map.as_ref(),
        &missing_in_case,
    );
    let ctrl_scan = scan_fragments_bed_gz(
        &path_with_suffix(&cfg.control_prefix, ".fragments.bed.gz"),
        peaks_map.as_ref(),
        &missing_in_ctrl,
    );
    let (top500_log2fc_vs_igg, bin1kb_corr_vs_igg, igg_qc_status) =
        evaluate_igg_equivalence(&case_scan, &ctrl_scan);
    let case_frags = case_scan.region_counts;
    let case_missing_dp = case_scan.var_dps;
    let ctrl_frags = ctrl_scan.region_counts;
    let ctrl_missing_dp = ctrl_scan.var_dps;

    struct PairedVarOut {
        chrom: String,
        pos: u32,
        ref_a: String,
        alt_a: String,
        var_type: String,
        hotspot: String,
        case_dp: u32,
        case_alt: u32,
        case_vaf: f64,
        ctrl_dp: u32,
        ctrl_alt: u32,
        ctrl_vaf: f64,
        delta_vaf: f64,
        fisher_p: f64,
        fdr: f64,
        class: &'static str,
    }
    let mut pvars = Vec::new();
    let mut var_pvals = Vec::new();
    let mut n_acq = 0usize;
    let mut n_exp = 0usize;
    let mut n_lost = 0usize;
    let mut n_shared = 0usize;

    for key in &all_keys {
        let cv = case_vars.get(key);
        let nv = ctrl_vars.get(key);
        let case_pass = cv.is_some_and(|v| v.filter == "PASS");
        let ctrl_pass = nv.is_some_and(|v| v.filter == "PASS");
        if !case_pass && !ctrl_pass {
            continue;
        }
        let pos0 = key.1.saturating_sub(1);
        let (c_dp, c_alt, c_vaf) = match cv {
            Some(v) => (v.dp, v.alt, v.vaf),
            None => (
                case_missing_dp.get(&(key.0.clone(), pos0)).copied().unwrap_or(0),
                0,
                0.0,
            ),
        };
        let (n_dp, n_alt, n_vaf) = match nv {
            Some(v) => (v.dp, v.alt, v.vaf),
            None => (
                ctrl_missing_dp.get(&(key.0.clone(), pos0)).copied().unwrap_or(0),
                0,
                0.0,
            ),
        };
        let delta = c_vaf - n_vaf;
        let fp = if c_dp > 0 && n_dp > 0 {
            fisher_exact_2x2(c_alt, c_dp.saturating_sub(c_alt), n_alt, n_dp.saturating_sub(n_alt))
        } else {
            1.0
        };
        let class = if case_pass && !ctrl_pass {
            if n_dp < cfg.min_control_dp {
                "Control_Inaccessible"
            } else if n_alt <= 1 && n_vaf <= 0.015 && delta >= cfg.min_delta_vaf && fp <= 0.05 {
                n_acq += 1;
                "Acquired"
            } else if delta >= cfg.min_delta_vaf && fp <= 0.05 {
                n_exp += 1;
                "Clonal_Expansion"
            } else if n_alt == 0 {
                "Case_Only_LowVAF"
            } else {
                n_shared += 1;
                "Shared"
            }
        } else if !case_pass && ctrl_pass {
            if c_dp < cfg.min_control_dp {
                "Case_Inaccessible"
            } else if delta <= -cfg.min_delta_vaf && fp <= 0.05 {
                n_lost += 1;
                "Lost_or_Depleted"
            } else if c_alt == 0 {
                "Control_Only_LowVAF"
            } else {
                n_shared += 1;
                "Shared"
            }
        } else if delta >= cfg.min_delta_vaf && fp <= 0.05 {
            n_exp += 1;
            "Clonal_Expansion"
        } else if delta <= -cfg.min_delta_vaf && fp <= 0.05 {
            n_lost += 1;
            "Lost_or_Depleted"
        } else {
            n_shared += 1;
            "Shared"
        };
        let meta = cv.or(nv).unwrap();
        var_pvals.push(fp);
        pvars.push(PairedVarOut {
            chrom: meta.chrom.clone(),
            pos: meta.pos,
            ref_a: meta.ref_a.clone(),
            alt_a: meta.alt_a.clone(),
            var_type: meta.var_type.clone(),
            hotspot: meta.hotspot.clone(),
            case_dp: c_dp,
            case_alt: c_alt,
            case_vaf: c_vaf,
            ctrl_dp: n_dp,
            ctrl_alt: n_alt,
            ctrl_vaf: n_vaf,
            delta_vaf: delta,
            fisher_p: fp,
            fdr: 1.0,
            class,
        });
    }
    let var_qs = benjamini_hochberg(&var_pvals);
    for (pv, q) in pvars.iter_mut().zip(var_qs) {
        pv.fdr = q;
    }
    let var_out = path_with_suffix(&cfg.out_prefix, ".compare_variants.tsv");
    let mut vw = BufWriter::new(File::create(&var_out).map_err(|e| DrongoError::io_path(&var_out, e))?);
    writeln!(
        vw,
        "Chrom\tPos\tRef\tAlt\tType\tClass\tHotspot\tCase_DP\tCase_Alt\tCase_VAF\tCtrl_DP\tCtrl_Alt\tCtrl_VAF\tDelta_VAF\tFisher_P\tFDR"
    )?;
    for v in &pvars {
        writeln!(
            vw,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{:.4}\t{:+.4}\t{:.3e}\t{:.3e}",
            v.chrom,
            v.pos,
            v.ref_a,
            v.alt_a,
            v.var_type,
            v.class,
            v.hotspot,
            v.case_dp,
            v.case_alt,
            v.case_vaf,
            v.ctrl_dp,
            v.ctrl_alt,
            v.ctrl_vaf,
            v.delta_vaf,
            v.fisher_p,
            v.fdr
        )?;
    }
    vw.flush()?;

    // 4. Control-anchored CNV arms + Delta_BAF LOH -> `<out>.compare_cnv.tsv`
    let case_arms = load_cnv_arms(&path_with_suffix(&cfg.case_prefix, ".cnv.arms.tsv"));
    let ctrl_arms = load_cnv_arms(&path_with_suffix(&cfg.control_prefix, ".cnv.arms.tsv"));
    let mut arm_names: Vec<String> = case_arms.keys().cloned().collect();
    arm_names.sort();
    let cnv_out = path_with_suffix(&cfg.out_prefix, ".compare_cnv.tsv");
    let mut cw = BufWriter::new(File::create(&cnv_out).map_err(|e| DrongoError::io_path(&cnv_out, e))?);
    writeln!(
        cw,
        "Arm\tChrom\tCase_Log2R\tCtrl_Log2R\tDelta_Log2R\tCase_BAF\tCtrl_BAF\tDelta_BAF\tCase_State\tCtrl_State\tPaired_Call"
    )?;
    let mut acquired_cnv_arms = 0usize;
    for arm in &arm_names {
        let ca = &case_arms[arm];
        let Some(na) = ctrl_arms.get(arm) else {
            continue;
        };
        let dl2r = ca.median_log2r - na.median_log2r;
        let dbaf = if !ca.mean_baf.is_nan() && !na.mean_baf.is_nan() {
            ca.mean_baf - na.mean_baf
        } else {
            f64::NAN
        };
        let both_het_ok = ca.het_snps >= 5 && na.het_snps >= 5;
        let call = if dl2r >= 0.30 {
            acquired_cnv_arms += 1;
            "Acquired_Gain"
        } else if dl2r <= -0.30 && both_het_ok && !dbaf.is_nan() && dbaf >= 0.15 {
            acquired_cnv_arms += 1;
            "Acquired_Del_LOH"
        } else if dl2r <= -0.30 {
            acquired_cnv_arms += 1;
            "Acquired_Loss"
        } else if dl2r.abs() < 0.25 && both_het_ok && !dbaf.is_nan() && dbaf >= 0.18 {
            acquired_cnv_arms += 1;
            "Acquired_cnLOH"
        } else {
            "Stable"
        };
        let fmt_f = |x: f64| if x.is_nan() { "NA".to_owned() } else { format!("{x:.4}") };
        writeln!(
            cw,
            "{}\t{}\t{:.4}\t{:.4}\t{:+.4}\t{}\t{}\t{}\t{}\t{}\t{}",
            arm,
            ca.chrom,
            ca.median_log2r,
            na.median_log2r,
            dl2r,
            fmt_f(ca.mean_baf),
            fmt_f(na.mean_baf),
            fmt_f(dbaf),
            ca.state,
            na.state,
            call
        )?;
    }
    cw.flush()?;

    // 5. Differential ASCA / ASB -> `<out>.compare_asca.tsv`
    let case_asca = load_asca_tsv_gz(&path_with_suffix(&cfg.case_prefix, ".asca.snps.tsv.gz"));
    let ctrl_asca = load_asca_tsv_gz(&path_with_suffix(&cfg.control_prefix, ".asca.snps.tsv.gz"));
    let mut asca_rows = Vec::new();
    for (k, ca) in &case_asca {
        if let Some(na) = ctrl_asca.get(k) {
            let p = fisher_exact_2x2(ca.alt_w, ca.ref_w, na.alt_w, na.ref_w);
            asca_rows.push((ca, na, p));
        }
    }
    // Deterministic coordinate sort before BH FDR and TSV emission
    asca_rows.sort_unstable_by(|a, b| {
        (&a.0.chrom, a.0.pos, &a.0.ref_b, &a.0.alt_b)
            .cmp(&(&b.0.chrom, b.0.pos, &b.0.ref_b, &b.0.alt_b))
    });
    let asca_pvals: Vec<f64> = asca_rows.iter().map(|r| r.2).collect();
    let asca_qs = benjamini_hochberg(&asca_pvals);
    let mut sig_delta_asca = 0usize;
    let asca_out = path_with_suffix(&cfg.out_prefix, ".compare_asca.tsv");
    let mut aw = BufWriter::new(File::create(&asca_out).map_err(|e| DrongoError::io_path(&asca_out, e))?);
    writeln!(
        aw,
        "Chrom\tPos\tRef\tAlt\tPeak_ID\tCase_Ref\tCase_Alt\tCase_AltFrac\tCtrl_Ref\tCtrl_Alt\tCtrl_AltFrac\tDelta_AltFrac\tFisher_P\tFDR\tSignificant"
    )?;
    for ((ca, na, p), q) in asca_rows.into_iter().zip(asca_qs) {
        let delta = ca.alt_frac - na.alt_frac;
        let sig = q <= cfg.fdr_cut && delta.abs() >= 0.15;
        if sig {
            sig_delta_asca += 1;
        }
        writeln!(
            aw,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{:.4}\t{:+.4}\t{:.3e}\t{:.3e}\t{}",
            ca.chrom,
            ca.pos,
            ca.ref_b,
            ca.alt_b,
            ca.peak_id,
            ca.ref_w,
            ca.alt_w,
            ca.alt_frac,
            na.ref_w,
            na.alt_w,
            na.alt_frac,
            delta,
            p,
            q,
            sig
        )?;
    }
    aw.flush()?;

    // 6. Spike-in / CPM normalized chromatin signal shift -> `<out>.compare_signal.tsv.gz`
    //    (Counts already computed in the single pass above!)
    let mut sig_keys: Vec<(String, u32, u32)> = case_frags
        .keys()
        .chain(ctrl_frags.keys())
        .cloned()
        .collect();
    sig_keys.sort();
    sig_keys.dedup();

    let mut sig_entries = Vec::new();
    let mut sig_pvals = Vec::new();
    for (c, s, e) in sig_keys {
        let cr = case_frags.get(&(c.clone(), s, e)).copied().unwrap_or(0);
        let nr = ctrl_frags.get(&(c.clone(), s, e)).copied().unwrap_or(0);
        if cr + nr < 10 {
            continue;
        }
        let cn = cr as f64 * case_scale;
        let nn = nr as f64 * ctrl_scale;
        let pseudo = 0.5 * case_scale.max(ctrl_scale).max(1e-3);
        let l2fc = ((cn + pseudo) / (nn + pseudo)).log2();
        // Scale-adjusted Poisson z-test on raw counts with expected ratio `r = ctrl_scale / case_scale`
        let expected_case_frac = ctrl_scale / (case_scale + ctrl_scale).max(1e-12);
        let tot = (cr + nr) as f64;
        let mu = tot * expected_case_frac;
        let var = (tot * expected_case_frac * (1.0 - expected_case_frac)).max(1.0);
        let z = (cr as f64 - mu) / var.sqrt();
        let p = erfc(z.abs() / std::f64::consts::SQRT_2).clamp(1e-300, 1.0);
        sig_pvals.push(p);
        sig_entries.push((c, s, e, cr, nr, cn, nn, l2fc, z, p));
    }
    let sig_qs = benjamini_hochberg(&sig_pvals);
    let mut n_gained = 0usize;
    let mut n_lost_sig = 0usize;
    let sig_out = path_with_suffix(&cfg.out_prefix, ".compare_signal.tsv.gz");
    let sf = File::create(&sig_out).map_err(|e| DrongoError::io_path(&sig_out, e))?;
    let mut sw = BufWriter::new(GzEncoder::new(sf, Compression::fast()));
    writeln!(
        sw,
        "Chrom\tStart\tEnd\tCase_Raw\tCtrl_Raw\tCase_Norm\tCtrl_Norm\tLog2FC\tZ_Score\tP_Value\tFDR\tDirection\tNorm_Mode"
    )?;
    let sig_tested = sig_entries.len();
    for ((c, s, e, cr, nr, cn, nn, l2fc, z, p), q) in sig_entries.into_iter().zip(sig_qs) {
        let dir = if q <= cfg.fdr_cut && l2fc >= 1.0 {
            n_gained += 1;
            "Gained"
        } else if q <= cfg.fdr_cut && l2fc <= -1.0 {
            n_lost_sig += 1;
            "Lost"
        } else {
            "Unchanged"
        };
        writeln!(
            sw,
            "{c}\t{s}\t{e}\t{cr}\t{nr}\t{cn:.3}\t{nn:.3}\t{l2fc:+.4}\t{z:+.3}\t{p:.3e}\t{q:.3e}\t{dir}\t{norm_mode}"
        )?;
    }
    sw.flush()?;

    // 7. Executive summary -> `<out>.compare_summary.tsv`
    let sum_out = path_with_suffix(&cfg.out_prefix, ".compare_summary.tsv");
    let mut sm = BufWriter::new(File::create(&sum_out).map_err(|e| DrongoError::io_path(&sum_out, e))?);
    writeln!(sm, "Metric\tValue")?;
    writeln!(sm, "Case_Sample\t{case_name}")?;
    writeln!(sm, "Control_Sample\t{ctrl_name}")?;
    writeln!(sm, "Kinship_Shared_Sites\t{shared_sites}")?;
    writeln!(sm, "Kinship_Concordance\t{concordance:.4}")?;
    writeln!(sm, "Kinship_Opp_Hom_Rate\t{opp_hom_rate:.4}")?;
    writeln!(sm, "Kinship_Relationship\t{relationship}")?;
    writeln!(sm, "Case_Sex\t{}", case_qc.get("Inferred_Sex").map(|s| s.as_str()).unwrap_or("NA"))?;
    writeln!(sm, "Control_Sex\t{}", ctrl_qc.get("Inferred_Sex").map(|s| s.as_str()).unwrap_or("NA"))?;
    writeln!(sm, "Case_TSS_Enrichment\t{}", case_qc.get("TSS_Enrichment").map(|s| s.as_str()).unwrap_or("NA"))?;
    writeln!(sm, "Control_TSS_Enrichment\t{}", ctrl_qc.get("TSS_Enrichment").map(|s| s.as_str()).unwrap_or("NA"))?;
    writeln!(sm, "Signal_Norm_Mode\t{norm_mode}")?;
    writeln!(sm, "Case_Scale\t{case_scale:.6}")?;
    writeln!(sm, "Control_Scale\t{ctrl_scale:.6}")?;
    writeln!(sm, "Acquired_Variants\t{n_acq}")?;
    writeln!(sm, "Clonal_Expansion_Variants\t{n_exp}")?;
    writeln!(sm, "Lost_or_Depleted_Variants\t{n_lost}")?;
    writeln!(sm, "Shared_Variants\t{n_shared}")?;
    writeln!(sm, "Acquired_CNV_Arms\t{acquired_cnv_arms}")?;
    writeln!(sm, "Sig_Delta_ASCA_SNPs\t{sig_delta_asca}")?;
    writeln!(sm, "Signal_Regions_Tested\t{sig_tested}")?;
    writeln!(sm, "Signal_Regions_Gained\t{n_gained}")?;
    writeln!(sm, "Signal_Regions_Lost\t{n_lost_sig}")?;
    if top500_log2fc_vs_igg.is_finite() {
        writeln!(sm, "Top500_Log2FC_vs_IgG\t{top500_log2fc_vs_igg:+.4}")?;
    } else {
        writeln!(sm, "Top500_Log2FC_vs_IgG\tNA")?;
    }
    if bin1kb_corr_vs_igg.is_finite() {
        writeln!(sm, "Bin1kb_Corr_vs_IgG\t{bin1kb_corr_vs_igg:.4}")?;
    } else {
        writeln!(sm, "Bin1kb_Corr_vs_IgG\tNA")?;
    }
    writeln!(sm, "IgG_Comparison_Status\t{igg_qc_status}")?;
    sm.flush()?;

    Ok(CompareSummary {
        case_name,
        control_name: ctrl_name,
        kinship_shared_sites: shared_sites,
        kinship_concordance: concordance,
        kinship_opp_hom_rate: opp_hom_rate,
        kinship_relationship: relationship,
        acquired_variants: n_acq,
        expanded_variants: n_exp,
        lost_variants: n_lost,
        shared_variants: n_shared,
        acquired_cnv_arms,
        sig_delta_asca,
        signal_norm_mode: norm_mode,
        signal_regions_tested: sig_tested,
        signal_regions_gained: n_gained,
        signal_regions_lost: n_lost_sig,
        top500_log2fc_vs_igg,
        bin1kb_corr_vs_igg,
        igg_qc_status,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_compare_cpm_scale_factor_and_missing_prefix_error() {
        let dir = tempfile::tempdir().unwrap();
        let bad_cfg = CompareConfig {
            case_prefix: dir.path().join("does_not_exist_case"),
            control_prefix: dir.path().join("does_not_exist_ctrl"),
            out_prefix: dir.path().join("out"),
            peaks_bed: None,
            kinship_min_dp: 5,
            min_control_dp: 10,
            min_delta_vaf: 0.15,
            fdr_cut: 0.05,
        };
        assert!(run_compare(&bad_cfg).is_err(), "missing prefix must error");

        // Build two prefixes with 4x library depth difference (CPM_Scale_Factor = 0.25 vs 1.0)
        // and identical normalized chromatin signal (80 vs 20 raw fragments) -> 0 Gained/Lost!
        let case_pref = dir.path().join("c_4x");
        let ctrl_pref = dir.path().join("n_1x");
        std::fs::write(
            path_with_suffix(&case_pref, ".chromatin_qc.tsv"),
            "Metric\tValue\nSpikeIn_Species\tNone\nCPM_Scale_Factor\t0.250000\n",
        )
        .unwrap();
        std::fs::write(
            path_with_suffix(&ctrl_pref, ".chromatin_qc.tsv"),
            "Metric\tValue\nSpikeIn_Species\tNone\nCPM_Scale_Factor\t1.000000\n",
        )
        .unwrap();

        let write_frags = |p: PathBuf, n: usize| {
            let f = File::create(p).unwrap();
            let mut gz = GzEncoder::new(f, Compression::fast());
            for i in 0..n {
                writeln!(gz, "chr1\t{}\t{}\t.\t60\t+", 10_000 + i * 5, 10_150 + i * 5).unwrap();
            }
            gz.finish().unwrap();
        };
        write_frags(path_with_suffix(&case_pref, ".fragments.bed.gz"), 80);
        write_frags(path_with_suffix(&ctrl_pref, ".fragments.bed.gz"), 20);

        let cmp_out = dir.path().join("cmp");
        let summary = run_compare(&CompareConfig {
            case_prefix: case_pref,
            control_prefix: ctrl_pref,
            out_prefix: cmp_out,
            peaks_bed: None,
            kinship_min_dp: 5,
            min_control_dp: 10,
            min_delta_vaf: 0.15,
            fdr_cut: 0.05,
        })
        .unwrap();
        assert_eq!(summary.signal_norm_mode, "CPM");
        assert_eq!(summary.signal_regions_tested, 1);
        assert_eq!(summary.signal_regions_gained, 0, "CPM_Scale_Factor must cancel 4x depth shift");
        assert_eq!(summary.signal_regions_lost, 0);
        // Identical normalized signal vs control -> Top500_Log2FC_vs_IgG ~ 0.0 -> FAIL_IGG_EQUIVALENT!
        assert!(summary.top500_log2fc_vs_igg.abs() < 0.25);
        assert_eq!(summary.igg_qc_status, "FAIL_IGG_EQUIVALENT");
    }

    #[test]
    fn test_compare_igg_equivalence_fail_vs_enriched_target_pass() {
        let dir = tempfile::tempdir().unwrap();
        let write_qc = |pref: &Path| {
            std::fs::write(
                path_with_suffix(pref, ".chromatin_qc.tsv"),
                "Metric\tValue\nSpikeIn_Species\tNone\nCPM_Scale_Factor\t1.000000\n",
            )
            .unwrap();
        };

        // Control (IgG): uniform background across 100 x 1 kb bins (10 frags/bin = 1000 frags)
        let igg_pref = dir.path().join("igg");
        write_qc(&igg_pref);
        {
            let f = File::create(path_with_suffix(&igg_pref, ".fragments.bed.gz")).unwrap();
            let mut gz = GzEncoder::new(f, Compression::fast());
            for b in 0..100u32 {
                for k in 0..10u32 {
                    let s = b * 1000 + k * 50;
                    writeln!(gz, "chr1\t{s}\t{}\t.\t60\t+", s + 120).unwrap();
                }
            }
            gz.finish().unwrap();
        }

        // Dead antibody mirroring IgG (same distribution across the 100 bins) -> FAIL_IGG_EQUIVALENT
        let dead_pref = dir.path().join("dead_ab");
        write_qc(&dead_pref);
        {
            let f = File::create(path_with_suffix(&dead_pref, ".fragments.bed.gz")).unwrap();
            let mut gz = GzEncoder::new(f, Compression::fast());
            for b in 0..100u32 {
                let n = if b % 5 == 0 { 12u32 } else { 10u32 };
                for k in 0..n {
                    let s = b * 1000 + k * 40;
                    writeln!(gz, "chr1\t{s}\t{}\t.\t60\t+", s + 120).unwrap();
                }
            }
            gz.finish().unwrap();
        }

        let dead_sum = run_compare(&CompareConfig {
            case_prefix: dead_pref,
            control_prefix: igg_pref.clone(),
            out_prefix: dir.path().join("cmp_dead"),
            peaks_bed: None,
            kinship_min_dp: 5,
            min_control_dp: 10,
            min_delta_vaf: 0.15,
            fdr_cut: 0.05,
        })
        .unwrap();
        assert_eq!(
            dead_sum.igg_qc_status, "FAIL_IGG_EQUIVALENT",
            "dead antibody mirroring IgG must fail: {dead_sum:?}"
        );
        assert!(dead_sum.top500_log2fc_vs_igg < 1.0);

        // Enriched target (10x peaks at 20 distinct 1 kb bins over IgG background) -> PASS
        let good_pref = dir.path().join("good_tf");
        write_qc(&good_pref);
        {
            let f = File::create(path_with_suffix(&good_pref, ".fragments.bed.gz")).unwrap();
            let mut gz = GzEncoder::new(f, Compression::fast());
            for b in 0..20u32 {
                let bin_id = b * 5;
                for k in 0..50u32 {
                    let s = bin_id * 1000 + k * 12;
                    writeln!(gz, "chr1\t{s}\t{}\t.\t60\t+", s + 120).unwrap();
                }
            }
            gz.finish().unwrap();
        }
        let good_sum = run_compare(&CompareConfig {
            case_prefix: good_pref,
            control_prefix: igg_pref,
            out_prefix: dir.path().join("cmp_good"),
            peaks_bed: None,
            kinship_min_dp: 5,
            min_control_dp: 10,
            min_delta_vaf: 0.15,
            fdr_cut: 0.05,
        })
        .unwrap();
        assert_eq!(
            good_sum.igg_qc_status, "PASS",
            "enriched target vs IgG must PASS: {good_sum:?}"
        );
        assert!(good_sum.top500_log2fc_vs_igg >= 2.0);
    }

    #[test]
    fn test_compare_p0_2_no_winners_curse_no_collider_bias_and_chrom_canonicalization() {
        use drongo_index::seq::mix64;
        let dir = tempfile::tempdir().unwrap();
        let write_qc = |pref: &Path| {
            std::fs::write(
                path_with_suffix(pref, ".chromatin_qc.tsv"),
                "Metric\tValue\nSpikeIn_Species\tNone\nCPM_Scale_Factor\t1.000000\n",
            )
            .unwrap();
        };
        let write_poisson_frags = |pref: &Path, chrom: &str, n: usize, seed: u64| {
            let f = File::create(path_with_suffix(pref, ".fragments.bed.gz")).unwrap();
            let mut gz = GzEncoder::new(f, Compression::fast());
            let mut st = seed;
            for _ in 0..n {
                st = mix64(st.wrapping_add(0x9E37_79B9_7F4A_7C15));
                let pos = st as u32 % 5_000_000;
                writeln!(gz, "{chrom}\t{pos}\t{}\t.\t60\t+", pos + 150).unwrap();
            }
            gz.finish().unwrap();
        };

        // Independent flat Poisson IgG vs IgG across 1x/1x, 10x/1x, and 1x/10x depth ratios:
        // - Zero winner's curse (Top500_Log2FC_vs_IgG ~ 0.0, strictly < 0.6 -> FAIL_IGG_EQUIVALENT)
        // - Zero Berkson collider bias (Bin1kb_Corr_vs_IgG ~ 0.0, strictly > -0.15)
        for (label, n_case, n_ctrl, c_chr, n_chr, s1, s2) in [
            ("1x_vs_1x", 5_000usize, 5_000usize, "chr1", "chr1", 0xA01u64, 0xB01u64),
            ("10x_vs_1x", 50_000, 5_000, "chr1", "chr1", 0xA02, 0xB02),
            ("1x_vs_10x", 5_000, 50_000, "chr1", "chr1", 0xA03, 0xB03),
            ("chr1_vs_1", 10_000, 10_000, "chr1", "1", 0xA04, 0xB04),
        ] {
            let c_pref = dir.path().join(format!("c_{label}"));
            let n_pref = dir.path().join(format!("n_{label}"));
            write_qc(&c_pref);
            write_qc(&n_pref);
            write_poisson_frags(&c_pref, c_chr, n_case, s1);
            write_poisson_frags(&n_pref, n_chr, n_ctrl, s2);
            let sum = run_compare(&CompareConfig {
                case_prefix: c_pref,
                control_prefix: n_pref,
                out_prefix: dir.path().join(format!("out_{label}")),
                peaks_bed: None,
                kinship_min_dp: 5,
                min_control_dp: 10,
                min_delta_vaf: 0.15,
                fdr_cut: 0.05,
            })
            .unwrap();
            assert_eq!(
                sum.igg_qc_status, "FAIL_IGG_EQUIVALENT",
                "DR-PH2-P0-2 {label}: independent flat IgG vs IgG must FAIL_IGG_EQUIVALENT: {sum:?}"
            );
            assert!(
                sum.top500_log2fc_vs_igg < 0.6,
                "DR-PH2-P0-2 {label}: winner's curse inflated Top500_Log2FC_vs_IgG={:.3}",
                sum.top500_log2fc_vs_igg
            );
            assert!(
                sum.bin1kb_corr_vs_igg.abs() < 0.20,
                "DR-PH2-P0-2 {label}: Berkson collider bias in Bin1kb_Corr_vs_IgG={:.3}",
                sum.bin1kb_corr_vs_igg
            );
        }

        // Identical enriched libraries with `chr1` vs `1` naming -> canonicalized match (Corr > 0.9, FAIL_IGG_EQUIVALENT)
        let c_chr = dir.path().join("canon_chr1");
        let n_bare = dir.path().join("canon_1");
        write_qc(&c_chr);
        write_qc(&n_bare);
        write_poisson_frags(&c_chr, "chr1", 10_000, 0xDEAD);
        write_poisson_frags(&n_bare, "1", 10_000, 0xDEAD);
        let sum_canon = run_compare(&CompareConfig {
            case_prefix: c_chr,
            control_prefix: n_bare,
            out_prefix: dir.path().join("out_canon"),
            peaks_bed: None,
            kinship_min_dp: 5,
            min_control_dp: 10,
            min_delta_vaf: 0.15,
            fdr_cut: 0.05,
        })
        .unwrap();
        assert_eq!(sum_canon.igg_qc_status, "FAIL_IGG_EQUIVALENT");
        assert!(
            sum_canon.bin1kb_corr_vs_igg > 0.95,
            "DR-PH2-P0-2 chr1 vs 1 must canonicalize to Corr > 0.95, got {}",
            sum_canon.bin1kb_corr_vs_igg
        );
    }
}
