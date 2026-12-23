//! 1 Mb × 1 Mb sparse inter-chromosomal (`trans`) structural translocation & ecDNA `trans`-hub
//! screening (`<prefix>.trans_hubs.tsv`) for Hi-C, Micro-C, Omni-C, and HiChIP.
//!
//! Guards against Hi-C `trans` false positives:
//! 1. Strictly gates on `mapq1 >= 30 && mapq2 >= 30`.
//! 2. Masks centromeres (`±2 Mb`), telomeres (`1 Mb`), acrocentric p-arms (`chr13/14/15/21/22`),
//!    `chrX`/`chrY` PAR/XTR, and low-mappability / blacklist bins from `.didx`.
//! 3. Normalizes expected `trans` counts **per chromosome pair `(c1, c2)`** (accounting for nuclear
//!    interior clustering of small gene-rich chromosomes and acrocentric NORs) + requires `>= 3/4`
//!    bins in a `2×2` Mb block individually enriched (`Obs >= 3 && Fold >= 3.0`) AND `Local_Fold
//!    >= 4.0` over the surrounding `6×6` Mb frame.
//! 4. Evaluates ecDNA `trans`-interaction hubs using `trans / cis_ge_2Mb` (avoiding `< 2 Mb`
//!    self-amplicon `cis` dilution) and cross-links focal `cnv.rs` amplicons.

use crate::cnv::FocalCnvCall;
use crate::hic_dedup::HicContact;
use crate::{DrongoError, Result};
use drongo_index::format::BIN_FLAG_BLACKLIST;
use drongo_index::MmapDidx;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

pub const TRANS_BIN_BP: u32 = 1_000_000;
const MIN_SV_MAPQ: u8 = 30;

/// Streaming 1 Mb × 1 Mb sparse `trans` + `cis_ge_2Mb` accumulator (`< 5 MB` RAM on GRCh38).
pub struct TransSvMatrix {
    n_chroms: usize,
    /// Per-chrom `(offset_1mb, n_bins_1mb)` in global 1 Mb bin coordinates.
    chrom_bin_off: Vec<(usize, usize)>,
    total_bins: usize,
    /// Masked 1 Mb bins (centromere ±2 Mb, telomere 1 Mb, acrocentric p, low-map/blacklist).
    bin_usable: Vec<bool>,
    /// Per-1Mb-bin `cis >= 2 Mb` contact count (for ecDNA `trans / cis_ge_2Mb` hub ratio!).
    bin_cis_ge_2m: Vec<u64>,
    /// Per-1Mb-bin total `trans` contact marginal count (`mapq >= 30`, usable bins).
    bin_trans_marg: Vec<u64>,
    /// Sparse upper-triangular `trans` counts `(bin_a, bin_b) -> count` where `chrom(a) < chrom(b)`.
    trans_pairs: FxHashMap<(u32, u32), u32>,
}

impl TransSvMatrix {
    pub fn new(didx: &MmapDidx) -> Self {
        let chroms = didx.chroms();
        let n_chroms = chroms.len();
        let mut chrom_bin_off = vec![(0usize, 0usize); n_chroms];
        let mut total_bins = 0usize;
        for (cid, c) in chroms.iter().enumerate() {
            if !c.is_primary_nuclear() {
                continue;
            }
            let nb = (c.length as usize).div_ceil(TRANS_BIN_BP as usize);
            chrom_bin_off[cid] = (total_bins, nb);
            total_bins += nb;
        }

        // Compute adaptive 100 kb mappability & blacklist stats per 1 Mb bin
        let bins_100k = didx.cnv_bins_100k();
        let mut map_vals: Vec<f64> = bins_100k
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
        let med_map = if map_vals.is_empty() {
            1.0
        } else {
            map_vals.sort_by(|a, b| a.total_cmp(b));
            map_vals[map_vals.len() / 2]
        };
        let min_1mb_map = (0.50 * med_map).clamp(0.15, 0.50);

        let mut map_sum = vec![0.0_f64; total_bins];
        let mut map_cnt = vec![0u32; total_bins];
        let mut bl_cnt = vec![0u32; total_bins];
        for r in bins_100k {
            let cid = r.chrom_id as usize;
            if cid >= n_chroms {
                continue;
            }
            let (off, nb) = chrom_bin_off[cid];
            if nb == 0 {
                continue;
            }
            let b = (r.start / TRANS_BIN_BP) as usize;
            if b < nb {
                let gi = off + b;
                map_sum[gi] += r.mappable_frac();
                map_cnt[gi] += 1;
                if (r.flags & BIN_FLAG_BLACKLIST) != 0 {
                    bl_cnt[gi] += 1;
                }
            }
        }

        let mut bin_usable = vec![true; total_bins];
        for (cid, c) in chroms.iter().enumerate() {
            let (off, nb) = chrom_bin_off[cid];
            if nb == 0 {
                continue;
            }
            let canon = didx.get_str(c.canonical_name);
            let is_acro = matches!(canon, "13" | "14" | "15" | "21" | "22");
            let is_sex = c.is_chrx() || c.is_chry();
            let centro = c.centromere_pos;
            for b in 0..nb {
                let gi = off + b;
                let s = (b as u32) * TRANS_BIN_BP;
                let e = s.saturating_add(TRANS_BIN_BP).min(c.length);
                let mid = s + (e - s) / 2;

                // Mask telomeres (1 Mb on full chromosomes >= 10 Mb)
                if c.length >= 10_000_000 && (s < 1_000_000 || e + 1_000_000 > c.length) {
                    bin_usable[gi] = false;
                    continue;
                }
                // Mask centromeres (±2 Mb) & acrocentric p-arms
                if centro > 0 && (mid.abs_diff(centro) <= 2_000_000 || (is_acro && mid < centro)) {
                    bin_usable[gi] = false;
                    continue;
                }
                // Mask chrX/chrY PAR & XTR homology blocks on GRCh38
                if is_sex && (s < 3_000_000 || (c.is_chrx() && (88_000_000..=94_000_000).contains(&mid))) {
                    bin_usable[gi] = false;
                    continue;
                }
                if map_cnt[gi] > 0 {
                    let mean_m = map_sum[gi] / (map_cnt[gi] as f64);
                    let bl_frac = (bl_cnt[gi] as f64) / (map_cnt[gi] as f64);
                    if mean_m < min_1mb_map || bl_frac > 0.30 {
                        bin_usable[gi] = false;
                    }
                }
            }
        }

        Self {
            n_chroms,
            chrom_bin_off,
            total_bins,
            bin_usable,
            bin_cis_ge_2m: vec![0; total_bins],
            bin_trans_marg: vec![0; total_bins],
            trans_pairs: FxHashMap::default(),
        }
    }

    #[inline]
    pub fn observe_contact(&mut self, c: &HicContact) {
        if c.mapq1 < MIN_SV_MAPQ || c.mapq2 < MIN_SV_MAPQ {
            return;
        }
        let c1 = c.chrom1 as usize;
        let c2 = c.chrom2 as usize;
        if c1 >= self.n_chroms || c2 >= self.n_chroms {
            return;
        }
        let (off1, nb1) = self.chrom_bin_off[c1];
        let (off2, nb2) = self.chrom_bin_off[c2];
        if nb1 == 0 || nb2 == 0 {
            return;
        }
        let b1 = (c.pos1 / TRANS_BIN_BP) as usize;
        let b2 = (c.pos2 / TRANS_BIN_BP) as usize;
        if b1 >= nb1 || b2 >= nb2 {
            return;
        }
        let g1 = off1 + b1;
        let g2 = off2 + b2;

        if c1 == c2 {
            if c.cis_dist() >= 2_000_000 {
                self.bin_cis_ge_2m[g1] += 1;
                if g2 != g1 {
                    self.bin_cis_ge_2m[g2] += 1;
                }
            }
            return;
        }

        if !self.bin_usable[g1] || !self.bin_usable[g2] {
            return;
        }
        self.bin_trans_marg[g1] += 1;
        self.bin_trans_marg[g2] += 1;
        let key = if g1 <= g2 {
            (g1 as u32, g2 as u32)
        } else {
            (g2 as u32, g1 as u32)
        };
        let entry = self.trans_pairs.entry(key).or_insert(0);
        *entry = entry.saturating_add(1);
    }

    /// Create a zeroed shard-local matrix with the same layout/masking for parallel Phase 2.
    pub fn spawn_empty_shard(&self) -> Self {
        Self {
            n_chroms: self.n_chroms,
            chrom_bin_off: self.chrom_bin_off.clone(),
            total_bins: self.total_bins,
            bin_usable: self.bin_usable.clone(),
            bin_cis_ge_2m: vec![0u64; self.total_bins],
            bin_trans_marg: vec![0u64; self.total_bins],
            trans_pairs: FxHashMap::default(),
        }
    }

    /// Deterministically merge shard-local `trans` and `cis >= 2 Mb` counts.
    pub fn merge_from(&mut self, other: Self) {
        for (a, b) in self.bin_cis_ge_2m.iter_mut().zip(other.bin_cis_ge_2m) {
            *a += b;
        }
        for (a, b) in self.bin_trans_marg.iter_mut().zip(other.bin_trans_marg) {
            *a += b;
        }
        for (k, v) in other.trans_pairs {
            let e = self.trans_pairs.entry(k).or_insert(0);
            *e = e.saturating_add(v);
        }
    }

    /// Detect candidate inter-chromosomal translocations (`2×2` Mb blocks with per-chrom-pair
    /// marginal fold >= 8.0, local `6×6` Mb frame fold >= 4.0, >= 3/4 sub-bins enriched) AND
    /// evaluate `trans`-interaction hub enrichment on focal `cnv.rs` amplicons (`ecDNA_TransHub`).
    pub fn call_translocations_and_ecdna_hubs(
        &self,
        didx: &MmapDidx,
        focal_amplicons: &[FocalCnvCall],
    ) -> Vec<TransHubCall> {
        let chroms = didx.chroms();
        let mut calls = Vec::new();

        // 1. Compute autosomal baseline `trans / (cis_ge_2Mb + 1)` ratio for ecDNA hub Z-scores
        let mut ratios: Vec<f64> = Vec::new();
        for (cid, c) in chroms.iter().enumerate() {
            if !c.is_autosome() {
                continue;
            }
            let (off, nb) = self.chrom_bin_off[cid];
            for b in 0..nb {
                let gi = off + b;
                if self.bin_usable[gi] && (self.bin_trans_marg[gi] + self.bin_cis_ge_2m[gi]) >= 10 {
                    ratios.push(
                        (self.bin_trans_marg[gi] as f64) / ((self.bin_cis_ge_2m[gi] as f64) + 1.0),
                    );
                }
            }
        }
        let (med_ratio, mad_ratio) = if ratios.len() >= 10 {
            ratios.sort_by(|a, b| a.total_cmp(b));
            let med = ratios[ratios.len() / 2];
            let mut devs: Vec<f64> = ratios.iter().map(|&x| (x - med).abs()).collect();
            devs.sort_by(|a, b| a.total_cmp(b));
            let mad = (devs[devs.len() / 2] * 1.4826).max(0.05);
            (med, mad)
        } else {
            (0.25, 0.10)
        };

        // Map focal amplicon coordinates for cross-referencing (`ecDNA_TransHub` & co-localization)
        let mut amp_bins: Vec<(usize, usize, usize, &FocalCnvCall)> = Vec::new();
        for f in focal_amplicons {
            if f.call_type == "Focal_HomDel" {
                continue;
            }
            if let Some(cid) = chroms
                .iter()
                .position(|c| didx.get_str(c.name) == f.chrom)
            {
                let (off, nb) = self.chrom_bin_off[cid];
                if nb == 0 {
                    continue;
                }
                let bs = (f.start / TRANS_BIN_BP) as usize;
                let be = (f.end.saturating_sub(1) / TRANS_BIN_BP) as usize;
                if bs < nb {
                    let be_c = be.min(nb - 1);
                    amp_bins.push((cid, off + bs, off + be_c, f));
                    // Score ecDNA `trans` hub enrichment on this amplicon's 1 Mb bins
                    let mut tr_sum = 0u64;
                    let mut c2m_sum = 0u64;
                    for gi in (off + bs)..=(off + be_c) {
                        tr_sum += self.bin_trans_marg[gi];
                        c2m_sum += self.bin_cis_ge_2m[gi];
                    }
                    if tr_sum >= 20 {
                        let obs_r = (tr_sum as f64) / ((c2m_sum as f64) + 1.0);
                        let z = (obs_r - med_ratio) / mad_ratio;
                        if z >= 3.0 {
                            calls.push(TransHubCall {
                                call_type: "ecDNA_TransHub".to_owned(),
                                chrom1: f.chrom.clone(),
                                start1: f.start,
                                end1: f.end,
                                chrom2: "GenomeWide_Trans".to_owned(),
                                start2: 0,
                                end2: 0,
                                obs_contacts: tr_sum,
                                expected_contacts: med_ratio * ((c2m_sum as f64) + 1.0),
                                fold_enrichment: obs_r / med_ratio.max(1e-6),
                                local_fold: z,
                                evidence: format!(
                                    "gene={};cn={:.1}x;trans={tr_sum};cis2m={c2m_sum};trans_Z={z:.2}",
                                    f.gene, f.est_cn
                                ),
                            });
                        }
                    }
                }
            }
        }

        // 2. Per-chromosome-pair 2×2 Mb inter-chromosomal translocation block scan
        // Group non-zero `trans_pairs` by `(cid1, cid2)`
        let mut bin_to_chrom = vec![0usize; self.total_bins];
        for (cid, &(off, nb)) in self.chrom_bin_off.iter().enumerate() {
            for b in 0..nb {
                bin_to_chrom[off + b] = cid;
            }
        }
        type TransBinList = Vec<(usize, usize, u32)>;
        let mut by_cpair: FxHashMap<(usize, usize), TransBinList> = FxHashMap::default();
        for (&(ga, gb), &cnt) in &self.trans_pairs {
            let ca = bin_to_chrom[ga as usize];
            let cb = bin_to_chrom[gb as usize];
            let (off_a, _) = self.chrom_bin_off[ca];
            let (off_b, _) = self.chrom_bin_off[cb];
            by_cpair
                .entry((ca, cb))
                .or_default()
                .push((ga as usize - off_a, gb as usize - off_b, cnt));
        }

        let mut cpairs: Vec<(usize, usize)> = by_cpair.keys().copied().collect();
        cpairs.sort_unstable();

        for (ca, cb) in cpairs {
            let entries = &by_cpair[&(ca, cb)];
            let (off_a, nb_a) = self.chrom_bin_off[ca];
            let (off_b, nb_b) = self.chrom_bin_off[cb];
            if nb_a < 2 || nb_b < 2 {
                continue;
            }
            let total_cpair: u64 = entries.iter().map(|&(_, _, c)| c as u64).sum();
            if total_cpair < 15 {
                continue;
            }

            // Compute per-bin row/col sums inside `(ca, cb)` so marginal visibility `ma`/`mb` is
            // estimated strictly from OTHER chromosome pairs (preventing a true translocation from
            // self-canceling its own enrichment!).
            let mut row_cpair = vec![0u64; nb_a];
            let mut col_cpair = vec![0u64; nb_b];
            for &(ba, bb, cnt) in entries {
                row_cpair[ba] += cnt as u64;
                col_cpair[bb] += cnt as u64;
            }
            let med_other_m = |off: usize, nb: usize, cpair_sum: &[u64]| -> f64 {
                let mut v: Vec<f64> = (0..nb)
                    .filter(|&b| self.bin_usable[off + b])
                    .map(|b| self.bin_trans_marg[off + b].saturating_sub(cpair_sum[b]) as f64)
                    .filter(|&x| x > 0.0)
                    .collect();
                if v.is_empty() {
                    return 0.0;
                }
                v.sort_by(|a, b| a.total_cmp(b));
                v[v.len() / 2]
            };
            let med_ma = med_other_m(off_a, nb_a, &row_cpair);
            let med_mb = med_other_m(off_b, nb_b, &col_cpair);
            let usable_a = (0..nb_a).filter(|&b| self.bin_usable[off_a + b]).count().max(1);
            let usable_b = (0..nb_b).filter(|&b| self.bin_usable[off_b + b]).count().max(1);
            let n_cells = usable_a * usable_b;

            // Trimmed per-chrom-pair cell expectation (drops top max(4, 5%) cells so a 2x2 Mb
            // translocation block cannot inflate its own chromosome-pair background expectation!)
            let mut cell_vals: Vec<u32> = entries.iter().map(|&(_, _, c)| c).collect();
            cell_vals.sort_unstable();
            let trim_top = (n_cells / 20).max(4).min(cell_vals.len().saturating_sub(1));
            let trimmed_sum: u64 = cell_vals[..cell_vals.len().saturating_sub(trim_top)]
                .iter()
                .map(|&c| c as u64)
                .sum();
            let denom_cells = n_cells.saturating_sub(trim_top).max(1);
            let base_cell_exp = (trimmed_sum as f64) / (denom_cells as f64);

            // Sparse cell lookup for `(ba, bb)`
            let mut grid: FxHashMap<(usize, usize), u32> = FxHashMap::default();
            for &(ba, bb, cnt) in entries {
                grid.insert((ba, bb), cnt);
            }

            // Enumerate all 4 candidate `2×2` Mb origins `(ba - da, bb - db)` containing any cell
            // with `cnt >= 3` so 3-of-4 enriched blocks are never missed when the top-left cell is < 3.
            let mut cand_origins: Vec<(usize, usize)> = Vec::new();
            for &(ba, bb, cnt) in entries {
                if cnt < 3 {
                    continue;
                }
                for da in 0..=1usize {
                    for db in 0..=1usize {
                        if let (Some(oa), Some(ob)) = (ba.checked_sub(da), bb.checked_sub(db)) {
                            if oa + 1 < nb_a && ob + 1 < nb_b {
                                cand_origins.push((oa, ob));
                            }
                        }
                    }
                }
            }
            cand_origins.sort_unstable();
            cand_origins.dedup();
            let mut visited_starts: Vec<(usize, usize)> = Vec::new();
            let mut cands: Vec<(usize, usize, u64, f64, f64)> = Vec::new();
            for (ba, bb) in cand_origins {
                let mut block_obs = 0u64;
                let mut block_exp = 0.0_f64;
                let mut enriched_sub = 0u32;
                for da in 0..2 {
                    for db in 0..2 {
                        let a_i = ba + da;
                        let b_i = bb + db;
                        let o = grid.get(&(a_i, b_i)).copied().unwrap_or(0);
                        let ma = if med_ma > 0.0 {
                            let om = self.bin_trans_marg[off_a + a_i]
                                .saturating_sub(row_cpair[a_i]) as f64;
                            (om / med_ma).clamp(0.5, 4.0)
                        } else {
                            1.0
                        };
                        let mb = if med_mb > 0.0 {
                            let om = self.bin_trans_marg[off_b + b_i]
                                .saturating_sub(col_cpair[b_i]) as f64;
                            (om / med_mb).clamp(0.5, 4.0)
                        } else {
                            1.0
                        };
                        let e = (base_cell_exp * ma * mb).max(0.25);
                        block_obs += o as u64;
                        block_exp += e;
                        if o >= 3 && (o as f64) / e >= 3.0 {
                            enriched_sub += 1;
                        }
                    }
                }
                let fold = (block_obs as f64) / block_exp.max(0.5);
                if block_obs < 15 || fold < 8.0 || enriched_sub < 3 {
                    continue;
                }

                // Local 6×6 Mb frame background (excluding the inner 2×2 Mb block)
                let a_lo = ba.saturating_sub(2);
                let a_hi = (ba + 4).min(nb_a);
                let b_lo = bb.saturating_sub(2);
                let b_hi = (bb + 4).min(nb_b);
                let mut frame_obs = 0u64;
                let mut frame_cells = 0u64;
                for ai in a_lo..a_hi {
                    for bi in b_lo..b_hi {
                        if ai >= ba && ai < ba + 2 && bi >= bb && bi < bb + 2 {
                            continue;
                        }
                        if self.bin_usable[off_a + ai] && self.bin_usable[off_b + bi] {
                            frame_obs += grid.get(&(ai, bi)).copied().unwrap_or(0) as u64;
                            frame_cells += 1;
                        }
                    }
                }
                let frame_mean_4 = if frame_cells > 0 {
                    4.0 * (frame_obs as f64) / (frame_cells as f64)
                } else {
                    block_exp
                };
                let local_fold = (block_obs as f64) / frame_mean_4.max(1.0);
                if local_fold >= 4.0 {
                    cands.push((ba, bb, block_obs, block_exp, local_fold));
                }
            }

            // Greedy non-overlapping NMS on `2×2` Mb blocks (highest obs first)
            cands.sort_unstable_by(|a, b| b.2.cmp(&a.2).then_with(|| (a.0, a.1).cmp(&(b.0, b.1))));
            let name_a = didx.get_str(chroms[ca].name).to_owned();
            let name_b = didx.get_str(chroms[cb].name).to_owned();
            for (ba, bb, obs, exp, local_fold) in cands {
                if visited_starts
                    .iter()
                    .any(|&(va, vb)| va.abs_diff(ba) <= 2 && vb.abs_diff(bb) <= 2)
                {
                    continue;
                }
                visited_starts.push((ba, bb));
                let ga0 = off_a + ba;
                let gb0 = off_b + bb;
                let a_is_amp = amp_bins
                    .iter()
                    .any(|&(cid, s, e, _)| cid == ca && ga0 + 1 >= s && ga0 <= e);
                let b_is_amp = amp_bins
                    .iter()
                    .any(|&(cid, s, e, _)| cid == cb && gb0 + 1 >= s && gb0 <= e);
                let ctype = if a_is_amp && b_is_amp {
                    "ecDNA_TransHub_CoLocalization"
                } else {
                    "Translocation_Candidate"
                };
                calls.push(TransHubCall {
                    call_type: ctype.to_owned(),
                    chrom1: name_a.clone(),
                    start1: (ba as u32) * TRANS_BIN_BP,
                    end1: (((ba as u32) + 2) * TRANS_BIN_BP).min(chroms[ca].length),
                    chrom2: name_b.clone(),
                    start2: (bb as u32) * TRANS_BIN_BP,
                    end2: (((bb as u32) + 2) * TRANS_BIN_BP).min(chroms[cb].length),
                    obs_contacts: obs,
                    expected_contacts: exp,
                    fold_enrichment: (obs as f64) / exp.max(0.5),
                    local_fold,
                    evidence: format!(
                        "block=2x2Mb;obs={obs};exp={exp:.2};fold={:.1}x;local_fold={local_fold:.1}x",
                        (obs as f64) / exp.max(0.5)
                    ),
                });
            }
        }

        calls.sort_unstable_by(|a, b| {
            b.obs_contacts
                .cmp(&a.obs_contacts)
                .then_with(|| (&a.chrom1, a.start1, &a.chrom2, a.start2).cmp(&(&b.chrom1, b.start1, &b.chrom2, b.start2)))
        });
        calls
    }
}

/// One detected inter-chromosomal translocation candidate or ecDNA `trans`-interaction hub.
#[derive(Clone, Debug)]
pub struct TransHubCall {
    pub call_type: String,
    pub chrom1: String,
    pub start1: u32,
    pub end1: u32,
    pub chrom2: String,
    pub start2: u32,
    pub end2: u32,
    pub obs_contacts: u64,
    pub expected_contacts: f64,
    pub fold_enrichment: f64,
    pub local_fold: f64,
    pub evidence: String,
}

/// Write `<prefix>.trans_hubs.tsv`.
pub fn write_trans_hubs_tsv(out_prefix: &Path, calls: &[TransHubCall]) -> Result<()> {
    let path = Path::new(&format!("{}.trans_hubs.tsv", out_prefix.display())).to_path_buf();
    let mut w = BufWriter::new(File::create(&path).map_err(|e| DrongoError::io_path(&path, e))?);
    writeln!(
        w,
        "Call_Type\tChrom1\tStart1\tEnd1\tChrom2\tStart2\tEnd2\tObs_Contacts\tExp_Contacts\tFold_Enrichment\tLocal_Fold_or_Z\tEvidence"
    )?;
    for c in calls {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.2}\t{}",
            c.call_type,
            c.chrom1,
            c.start1,
            c.end1,
            c.chrom2,
            c.start2,
            c.end2,
            c.obs_contacts,
            c.expected_contacts,
            c.fold_enrichment,
            c.local_fold,
            c.evidence
        )?;
    }
    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hic_dedup::ALLELE_NONE;
    use drongo_align::PairType;
    use drongo_index::seq::mix64;
    use drongo_index::{build_didx_from_files, IndexBuildConfig, MmapDidx};
    use std::io::Write;

    #[test]
    fn test_translocation_2x2mb_block_and_ecdna_trans_hub_detection() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("sv_synth.fa");
        let didx_path = dir.path().join("sv_synth.didx");

        // Two 12 Mb synthetic autosomes (`chr11` and `chr22` — mimicking EWSR1::FLI1 t(11;22)!)
        // Use a tiny fast 4 Mb per chrom genome? Needs >= 10 Mb to have interior usable bins,
        // OR 8 Mb per chrom (below 10 Mb telomere mask skips end-masking cleanly!).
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
            writeln!(f, ">chr11").unwrap();
            f.write_all(&make_seq(0x1111_2222_3333_4444, 8_000_000)).unwrap();
            writeln!(f).unwrap();
            writeln!(f, ">chr22").unwrap();
            f.write_all(&make_seq(0x5555_6666_7777_8888, 8_000_000)).unwrap();
            writeln!(f).unwrap();
        }
        let icfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        let mut mat = TransSvMatrix::new(&didx);
        // Uniform background `trans` noise: 1 contact per (1Mb, 1Mb) pair across 8x8 = 64 cells
        let mut tie = 0u32;
        for a in 0..8u32 {
            for b in 0..8u32 {
                tie += 1;
                let c = HicContact::new_canonical(
                    0,
                    a * 1_000_000 + 500_000,
                    false,
                    60,
                    ALLELE_NONE,
                    1,
                    b * 1_000_000 + 500_000,
                    true,
                    60,
                    ALLELE_NONE,
                    PairType::UU,
                    false,
                    0,
                    tie,
                );
                mat.observe_contact(&c);
            }
            // Add cis >= 2Mb baseline on chr11 bins
            if a + 3 < 8 {
                for _ in 0..25 {
                    tie += 1;
                    let c = HicContact::new_canonical(
                        0,
                        a * 1_000_000 + 100_000,
                        false,
                        60,
                        ALLELE_NONE,
                        0,
                        (a + 3) * 1_000_000 + 100_000,
                        true,
                        60,
                        ALLELE_NONE,
                        PairType::UU,
                        false,
                        0,
                        tie,
                    );
                    mat.observe_contact(&c);
                }
            }
        }
        // Plant sharp 2×2 Mb t(11;22) translocation block at chr11:3-5 Mb x chr22:4-6 Mb (15 contacts per cell = 60 total!)
        for da in 0..2u32 {
            for db in 0..2u32 {
                for k in 0..15u32 {
                    tie += 1;
                    let c = HicContact::new_canonical(
                        0,
                        (3 + da) * 1_000_000 + k * 10_000,
                        false,
                        60,
                        ALLELE_NONE,
                        1,
                        (4 + db) * 1_000_000 + k * 10_000,
                        true,
                        60,
                        ALLELE_NONE,
                        PairType::UU,
                        false,
                        0,
                        tie,
                    );
                    mat.observe_contact(&c);
                }
            }
        }

        let calls = mat.call_translocations_and_ecdna_hubs(&didx, &[]);
        assert!(
            calls.iter().any(|c| c.call_type == "Translocation_Candidate"
                && c.chrom1 == "chr11"
                && c.chrom2 == "chr22"
                && c.obs_contacts >= 50),
            "expected t(11;22) Translocation_Candidate, got {calls:?}"
        );

        // 3-of-4 enriched 2x2 Mb block where top-left cell (1, 1) has 0 contacts
        // and cells (1, 2), (2, 1), (2, 2) have 25 contacts each (75 total!)
        let mut mat2 = TransSvMatrix::new(&didx);
        let mut tie2 = 0u32;
        for &(ba, bb) in &[(1u32, 2u32), (2, 1), (2, 2)] {
            for k in 0..25u32 {
                tie2 += 1;
                mat2.observe_contact(&HicContact::new_canonical(
                    0,
                    ba * 1_000_000 + k * 10_000,
                    false,
                    60,
                    ALLELE_NONE,
                    1,
                    bb * 1_000_000 + k * 10_000,
                    true,
                    60,
                    ALLELE_NONE,
                    PairType::UU,
                    false,
                    0,
                    tie2,
                ));
            }
        }
        let calls2 = mat2.call_translocations_and_ecdna_hubs(&didx, &[]);
        assert!(
            calls2.iter().any(|c| c.call_type == "Translocation_Candidate"
                && c.start1 == 1_000_000
                && c.start2 == 1_000_000
                && c.obs_contacts == 75),
            "expected 3-of-4 enriched 2x2 Mb block with empty top-left cell to be detected, got {calls2:?}"
        );
    }
}
