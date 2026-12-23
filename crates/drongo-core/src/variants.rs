//! Accessible-region DNA SNVs, left-normalized indels, and curated non-coding regulatory
//! hotspots (`TERT` C228T/C250T, `PLEKHS1`, `WDR74`, `SDHD`, `DPH3`, `LMO1`, `TAL1`) with
//! 256-way sharded singleton promotion, exact post-dedup PE-overlap resolution, Beta-Binomial
//! Phred `QUAL`, DNA orientation-bias (`F1R2`/`F2R1`) & homopolymer filters, and BGZF
//! `.variants.tsv.gz` + VCFv4.2 `.variants.vcf.gz` emission.

use crate::ann::{AnnBinding, MmapAnn};
use crate::bgzf::BgzfWriter;
use crate::chromatin_qc::EnrichedWindow;
use crate::{DrongoError, Result};
use drongo_align::{CigarOp, ReadAlignment, SequencingPlatform, UniqueFragment};
use drongo_index::format::IntervalRecord;
use drongo_index::seq::{base_to_2bit, complement_base};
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
use rustc_hash::{FxHashMap, FxHashSet};
pub use genomics_core::stats::{betabinom_variant_qual, fisher_exact_2x2};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Variant observation captured for a single read pair in Pass 1 (before dedup filtering).
#[derive(Clone, Debug)]
pub struct VarObsEvent {
    pub frag_local_idx: u32,
    pub chrom_id: u16,
    /// 0-based genomic position (for SNVs: mismatch pos; for indels: anchor base immediately before indel).
    pub pos_0based: u32,
    pub kind: VarObsKind,
    pub bq: u8,
    pub end_dist: u8,
    pub mapq: u8,
    pub is_rc: bool,
    pub is_f1r2: bool,
}

#[derive(Clone, Debug, Eq, PartialEq, Hash)]
pub enum VarObsKind {
    Snv { ref_2b: u8, alt_2b: u8 },
    Ins(Vec<u8>),
    Del(u16),
}

/// Curated hotspot metadata indexed by `(chrom_id, pos_0based)`.
#[derive(Clone, Debug)]
pub struct HotspotMeta {
    pub label: String,
    pub is_regulatory: bool,
}

/// Fast read-only index of curated regulatory hotspots (from `.didx`) and optional
/// ClinVar / CancerHotspots / gnomAD AFs (from `.gann`/`.lann`/`.sann`) + optional pre-loaded `--peaks` filter.
pub struct VariantTargetIndex<'a> {
    hotspots: FxHashMap<(u16, u32), HotspotMeta>,
    gnomad_af: FxHashMap<(u16, u32, u8), f32>,
    /// Optional zero-copy mmap annotation DB for on-demand gnomAD indel AF queries (zero Pass-1 RAM).
    ann: Option<&'a MmapAnn>,
    /// Reverse chromosome map from `.didx` chrom_id -> annotation DB chrom_id.
    didx_to_ann_chrom: Vec<Option<u32>>,
    /// Optional sorted `--peaks` windows per chromosome to bound de novo Pass-1 storage.
    pre_peaks: Option<Vec<Vec<(u32, u32)>>>,
}

impl<'a> VariantTargetIndex<'a> {
    pub fn build(
        didx: &MmapDidx,
        ann: Option<&'a MmapAnn>,
        binding: Option<&AnnBinding>,
        external_peaks: Option<&[EnrichedWindow]>,
    ) -> Self {
        let mut hotspots: FxHashMap<(u16, u32), HotspotMeta> = FxHashMap::default();
        let mut gnomad_af: FxHashMap<(u16, u32, u8), f32> = FxHashMap::default();
        let mut didx_to_ann_chrom: Vec<Option<u32>> = vec![None; didx.chroms().len()];

        // 1. Load built-in GRCh38 non-coding regulatory hotspots from `.didx`
        for h in didx.reg_hotspots() {
            let cid = h.chrom_id as u16;
            if h.pos_1based == 0 {
                continue;
            }
            let pos0 = h.pos_1based - 1;
            let gene = didx.get_str(h.gene);
            let label = didx.get_str(h.label);
            let full = if label.is_empty() {
                format!("RegHotspot:{gene}")
            } else {
                format!("RegHotspot:{gene}_{label}")
            };
            hotspots.insert(
                (cid, pos0),
                HotspotMeta {
                    label: full,
                    is_regulatory: true,
                },
            );
        }

        // 2. Load ClinVar / CancerHotspots & gnomAD SNV AFs from `.gann`/`.lann`/`.sann` if provided
        if let Some(ann) = ann {
            if let Some(bind) = binding {
                for (ann_cid, &didx_cid_opt) in bind.ann_to_didx_chrom.iter().enumerate() {
                    if let Some(dcid) = didx_cid_opt {
                        if (dcid as usize) < didx_to_ann_chrom.len() {
                            didx_to_ann_chrom[dcid as usize].get_or_insert(ann_cid as u32);
                        }
                    }
                }
                for hs in ann.hotspots() {
                    if let Some(Some(cid)) = bind.ann_to_didx_chrom.get(hs.chrom_id as usize) {
                        if hs.pos > 0 {
                            let pos0 = hs.pos - 1;
                            let g = ann.get_str(hs.gene_name);
                            let lbl = ann.get_str(hs.label);
                            let full = if lbl.is_empty() {
                                format!("Hotspot:{g}")
                            } else {
                                format!("Hotspot:{g}_{lbl}")
                            };
                            hotspots
                                .entry((*cid as u16, pos0))
                                .or_insert_with(|| HotspotMeta {
                                    label: full,
                                    is_regulatory: false,
                                });
                        }
                    }
                }
                for g in ann.gnomad_snps() {
                    if let Some(Some(cid)) = bind.ann_to_didx_chrom.get(g.chrom_id as usize) {
                        if g.pos > 0 {
                            let a2 = base_to_2bit(g.alt_base());
                            if a2 < 4 {
                                gnomad_af.insert((*cid as u16, g.pos - 1, a2), g.af_popmax);
                            }
                        }
                    }
                }
            } else {
                let mut ann_canon: FxHashMap<&str, u32> = FxHashMap::default();
                for (ann_cid, cn) in ann.chrom_canonical_names().iter().enumerate() {
                    ann_canon.entry(cn.as_str()).or_insert(ann_cid as u32);
                }
                for (dcid, c) in didx.chroms().iter().enumerate() {
                    if c.is_spikein() {
                        continue;
                    }
                    if let Some(&ann_cid) = ann_canon.get(didx.get_str(c.canonical_name)) {
                        didx_to_ann_chrom[dcid] = Some(ann_cid);
                    }
                }
            }
        }

        let pre_peaks = external_peaks.map(|peaks| {
            let mut per_chrom: Vec<Vec<(u32, u32)>> = vec![Vec::new(); didx.chroms().len()];
            for w in peaks {
                let cid = w.chrom_id as usize;
                if cid < per_chrom.len() {
                    per_chrom[cid].push((w.start, w.end));
                }
            }
            for wins in &mut per_chrom {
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
            per_chrom
        });

        Self {
            hotspots,
            gnomad_af,
            ann,
            didx_to_ann_chrom,
            pre_peaks,
        }
    }

    #[inline]
    pub fn hotspot_at(&self, chrom_id: u16, pos_0based: u32) -> Option<&HotspotMeta> {
        self.hotspots.get(&(chrom_id, pos_0based))
    }

    #[inline]
    pub fn gnomad_af_at(&self, chrom_id: u16, pos_0based: u32, alt_2b: u8) -> Option<f32> {
        self.gnomad_af.get(&(chrom_id, pos_0based, alt_2b)).copied()
    }

    /// Query gnomAD population allele frequency (`af_popmax`) for a candidate indel / MNV directly
    /// from the mmap'd `.gann` `GnomadIndels` section (zero Pass-1 RAM overhead).
    ///
    /// Returns `None` cleanly when no annotation DB is attached or the DB has no `GnomadIndels`
    /// section (13-section `.gann`/`.lann`/`.sann` backward compatibility).
    #[inline]
    pub fn gnomad_indel_af_at(
        &self,
        chrom_id: u16,
        pos_1based: u32,
        ref_allele: &[u8],
        alt_allele: &[u8],
    ) -> Option<f32> {
        let ann = self.ann?;
        if ann.gnomad_indels().is_empty() {
            return None;
        }
        let ann_cid = self
            .didx_to_ann_chrom
            .get(chrom_id as usize)
            .copied()
            .flatten()?;
        ann.find_gnomad_variant_af(ann_cid, pos_1based, ref_allele, alt_allele)
    }

    #[inline]
    pub fn is_in_pre_peaks(&self, chrom_id: u16, pos_0based: u32) -> bool {
        let Some(ref per) = self.pre_peaks else {
            return true;
        };
        if self.hotspots.contains_key(&(chrom_id, pos_0based)) {
            return true;
        }
        let cid = chrom_id as usize;
        if cid >= per.len() {
            return false;
        }
        let wins = &per[cid];
        let idx = wins.partition_point(|&(_, e)| e <= pos_0based);
        idx < wins.len() && wins[idx].0 <= pos_0based
    }
}

/// Extract BQ >= 20 mismatches and left-normalized indels from one aligned mate.
#[allow(clippy::too_many_arguments)]
fn extract_mate_var_obs(
    didx: &MmapDidx,
    target_idx: &VariantTargetIndex,
    aln: &ReadAlignment,
    raw_seq: &[u8],
    raw_qual: &[u8],
    frag_local_idx: u32,
    is_f1r2: bool,
    mapq: u8,
    min_bq: u8,
    ref_buf: &mut Vec<u8>,
    out: &mut Vec<VarObsEvent>,
) {
    if aln.mismatches == 0 && aln.indels == 0 {
        return;
    }
    let cid = aln.chrom_id as u16;
    let chrom_len = didx.chroms()[aln.chrom_id as usize].length;
    let read_len = raw_seq.len();
    if read_len == 0 {
        return;
    }

    let ref_end = aln.end_0based().min(chrom_len);
    didx.unpack_chrom_seq_into(
        aln.chrom_id,
        aln.pos_0based,
        ref_end.saturating_sub(aln.pos_0based) as usize,
        ref_buf,
    );

    let mut qpos: usize = 0;
    let mut rpos: u32 = aln.pos_0based;

    for &op in &aln.cigar {
        match op {
            CigarOp::SoftClip(n) => {
                qpos += n as usize;
            }
            CigarOp::Match(n) => {
                for _ in 0..n {
                    let ref_off = (rpos - aln.pos_0based) as usize;
                    if qpos >= read_len || ref_off >= ref_buf.len() {
                        break;
                    }
                    let (q_base, q_bq) = if !aln.is_rc {
                        (
                            raw_seq[qpos].to_ascii_uppercase(),
                            raw_qual.get(qpos).copied().unwrap_or(b'?').saturating_sub(33),
                        )
                    } else {
                        let rev_i = read_len - 1 - qpos;
                        (
                            complement_base(raw_seq[rev_i].to_ascii_uppercase()),
                            raw_qual.get(rev_i).copied().unwrap_or(b'?').saturating_sub(33),
                        )
                    };
                    let r_base = ref_buf[ref_off];
                    if q_base != r_base && q_bq >= min_bq {
                        let r2 = base_to_2bit(r_base);
                        let a2 = base_to_2bit(q_base);
                        if r2 < 4 && a2 < 4 && target_idx.is_in_pre_peaks(cid, rpos) {
                            let ed = qpos.min(read_len.saturating_sub(1 + qpos)).min(255) as u8;
                            out.push(VarObsEvent {
                                frag_local_idx,
                                chrom_id: cid,
                                pos_0based: rpos,
                                kind: VarObsKind::Snv {
                                    ref_2b: r2,
                                    alt_2b: a2,
                                },
                                bq: q_bq,
                                end_dist: ed,
                                mapq,
                                is_rc: aln.is_rc,
                                is_f1r2,
                            });
                        }
                    }
                    qpos += 1;
                    rpos += 1;
                }
            }
            CigarOp::Ins(n) => {
                let ins_len = n as usize;
                if ins_len > 0 && ins_len <= 48 && rpos > 0 && qpos + ins_len <= read_len {
                    let mut seq = Vec::with_capacity(ins_len);
                    let mut bq_sum: u32 = 0;
                    let mut valid = true;
                    for j in 0..ins_len {
                        let qi = qpos + j;
                        let (b, bq) = if !aln.is_rc {
                            (
                                raw_seq[qi].to_ascii_uppercase(),
                                raw_qual.get(qi).copied().unwrap_or(b'?').saturating_sub(33),
                            )
                        } else {
                            let rev_i = read_len - 1 - qi;
                            (
                                complement_base(raw_seq[rev_i].to_ascii_uppercase()),
                                raw_qual.get(rev_i).copied().unwrap_or(b'?').saturating_sub(33),
                            )
                        };
                        if base_to_2bit(b) >= 4 {
                            valid = false;
                            break;
                        }
                        seq.push(b);
                        bq_sum += bq as u32;
                    }
                    let mean_bq = (bq_sum / ins_len as u32) as u8;
                    if valid && mean_bq >= min_bq {
                        let (norm_pos, norm_seq) =
                            left_normalize_ins(didx, aln.chrom_id, rpos - 1, seq);
                        if target_idx.is_in_pre_peaks(cid, norm_pos) {
                            let ed = qpos.min(read_len.saturating_sub(qpos + ins_len)).min(255) as u8;
                            out.push(VarObsEvent {
                                frag_local_idx,
                                chrom_id: cid,
                                pos_0based: norm_pos,
                                kind: VarObsKind::Ins(norm_seq),
                                bq: mean_bq,
                                end_dist: ed,
                                mapq,
                                is_rc: aln.is_rc,
                                is_f1r2,
                            });
                        }
                    }
                }
                qpos += ins_len;
            }
            CigarOp::Del(n) => {
                let del_len = n as u32;
                if del_len > 0 && del_len <= 48 && rpos > 0 && rpos + del_len <= chrom_len {
                    // Average flanking base qualities around the deletion junction instead of hardcoding Q30
                    let flank_bq = {
                        let mut sum = 0u32;
                        let mut cnt = 0u32;
                        for off in [qpos.saturating_sub(1), qpos.min(read_len - 1)] {
                            let ri = if !aln.is_rc { off } else { read_len - 1 - off };
                            if let Some(&q) = raw_qual.get(ri) {
                                sum += q.saturating_sub(33) as u32;
                                cnt += 1;
                            }
                        }
                        sum.checked_div(cnt).map(|v| v as u8).unwrap_or(30)
                    };
                    if flank_bq >= min_bq {
                        let norm_pos = left_normalize_del(didx, aln.chrom_id, rpos - 1, del_len);
                        if target_idx.is_in_pre_peaks(cid, norm_pos) {
                            let ed = qpos.min(read_len.saturating_sub(qpos)).min(255) as u8;
                            out.push(VarObsEvent {
                                frag_local_idx,
                                chrom_id: cid,
                                pos_0based: norm_pos,
                                kind: VarObsKind::Del(n),
                                bq: flank_bq,
                                end_dist: ed,
                                mapq,
                                is_rc: aln.is_rc,
                                is_f1r2,
                            });
                        }
                    }
                }
                rpos += del_len;
            }
        }
    }
}

/// Tan et al. (2015) left-normalization for an insertion anchored at `anchor_pos` (0-based).
fn left_normalize_ins(
    didx: &MmapDidx,
    chrom_id: u32,
    mut anchor_pos: u32,
    mut ins_seq: Vec<u8>,
) -> (u32, Vec<u8>) {
    let win_start = anchor_pos.saturating_sub(64);
    let mut ref_win = Vec::new();
    didx.unpack_chrom_seq_into(
        chrom_id,
        win_start,
        (anchor_pos + 1).saturating_sub(win_start) as usize,
        &mut ref_win,
    );
    while anchor_pos > win_start && !ins_seq.is_empty() {
        let anchor_base = ref_win[(anchor_pos - win_start) as usize];
        if *ins_seq.last().unwrap() == anchor_base {
            let last = ins_seq.pop().unwrap();
            ins_seq.insert(0, last);
            anchor_pos -= 1;
        } else {
            break;
        }
    }
    (anchor_pos, ins_seq)
}

/// Tan et al. (2015) left-normalization for a deletion of `del_len` starting at `anchor_pos + 1`.
fn left_normalize_del(didx: &MmapDidx, chrom_id: u32, mut anchor_pos: u32, del_len: u32) -> u32 {
    let win_start = anchor_pos.saturating_sub(64);
    let win_end = (anchor_pos + 1 + del_len).min(didx.chroms()[chrom_id as usize].length);
    let mut ref_win = Vec::new();
    didx.unpack_chrom_seq_into(
        chrom_id,
        win_start,
        win_end.saturating_sub(win_start) as usize,
        &mut ref_win,
    );
    while anchor_pos > win_start {
        let a_idx = (anchor_pos - win_start) as usize;
        let del_last_idx = a_idx + del_len as usize;
        if del_last_idx < ref_win.len() && ref_win[a_idx] == ref_win[del_last_idx] {
            anchor_pos -= 1;
        } else {
            break;
        }
    }
    anchor_pos
}

/// Collect overlap-resolved variant observations for one concordant paired-end fragment,
/// reusing caller-owned `ref_buf` (zero per-read heap allocations).
#[allow(clippy::too_many_arguments)]
pub fn collect_paired_var_obs_with_buf(
    didx: &MmapDidx,
    target_idx: &VariantTargetIndex,
    frag_local_idx: u32,
    r1: &ReadAlignment,
    s1: &[u8],
    q1: &[u8],
    r2: &ReadAlignment,
    s2: &[u8],
    q2: &[u8],
    pair_mapq: u8,
    is_f1r2: bool,
    ref_buf: &mut Vec<u8>,
    out: &mut Vec<VarObsEvent>,
) {
    if r1.mismatches == 0 && r1.indels == 0 && r2.mismatches == 0 && r2.indels == 0 {
        return;
    }
    let start_len = out.len();
    extract_mate_var_obs(
        didx,
        target_idx,
        r1,
        s1,
        q1,
        frag_local_idx,
        is_f1r2,
        pair_mapq,
        20,
        ref_buf,
        out,
    );
    let mid_len = out.len();
    extract_mate_var_obs(
        didx,
        target_idx,
        r2,
        s2,
        q2,
        frag_local_idx,
        is_f1r2,
        pair_mapq,
        20,
        ref_buf,
        out,
    );

    // PE overlap resolution:
    // 1. If both R1 and R2 observed the exact same `(pos, kind)`, keep higher BQ (dedup).
    // 2. If R1 and R2 observed *conflicting* kinds at the same `pos`, discard both.
    // 3. If a single-mate SNV or indel falls strictly inside the overlapping mate's span where
    //    the overlapping mate did NOT emit a matching call (i.e. observed REF), discard!
    let r1_s = r1.pos_0based;
    let r1_e = r1.end_0based();
    let r2_s = r2.pos_0based;
    let r2_e = r2.end_0based();
    let ov_start = r1_s.max(r2_s);
    let ov_end = r1_e.min(r2_e);
    let has_overlap = ov_end > ov_start;

    if out.len() > start_len && (has_overlap || (mid_len > start_len && out.len() > mid_len)) {
        let n_ev = out.len() - start_len;
        let mut keep: smallvec::SmallVec<[bool; 16]> = smallvec::smallvec![true; n_ev];
        let mut matched: smallvec::SmallVec<[bool; 16]> = smallvec::smallvec![false; n_ev];
        for i in start_len..mid_len {
            for j in mid_len..out.len() {
                if out[i].pos_0based == out[j].pos_0based {
                    matched[i - start_len] = true;
                    matched[j - start_len] = true;
                    if out[i].kind == out[j].kind {
                        if out[i].bq >= out[j].bq {
                            keep[j - start_len] = false;
                        } else {
                            keep[i - start_len] = false;
                        }
                    } else {
                        // Conflicting ALT alleles between overlapping R1 and R2 -> sequencing error
                        keep[i - start_len] = false;
                        keep[j - start_len] = false;
                    }
                }
            }
        }
        if has_overlap {
            for (rel, ev) in out[start_len..].iter().enumerate() {
                if keep[rel] && !matched[rel] {
                    let discordant = match ev.kind {
                        VarObsKind::Snv { .. } => {
                            ev.pos_0based >= ov_start && ev.pos_0based < ov_end
                        }
                        VarObsKind::Ins(_) => {
                            // Require overlapping mate to span both bases flanking the insertion breakpoint
                            ev.pos_0based >= ov_start && ev.pos_0based.saturating_add(1) < ov_end
                        }
                        VarObsKind::Del(dlen) => {
                            // Require overlapping mate to span anchor + entire deleted span + trailing base
                            ev.pos_0based >= ov_start
                                && ev.pos_0based.saturating_add(1 + dlen as u32) < ov_end
                        }
                    };
                    if discordant {
                        keep[rel] = false;
                    }
                }
            }
        }
        let mut w = start_len;
        for r in start_len..out.len() {
            if keep[r - start_len] {
                if w != r {
                    out.swap(w, r);
                }
                w += 1;
            }
        }
        out.truncate(w);
    }
}

/// Collect overlap-resolved variant observations for one concordant paired-end fragment.
#[allow(clippy::too_many_arguments)]
pub fn collect_paired_var_obs(
    didx: &MmapDidx,
    target_idx: &VariantTargetIndex,
    frag_local_idx: u32,
    r1: &ReadAlignment,
    s1: &[u8],
    q1: &[u8],
    r2: &ReadAlignment,
    s2: &[u8],
    q2: &[u8],
    pair_mapq: u8,
    is_f1r2: bool,
    out: &mut Vec<VarObsEvent>,
) {
    let mut ref_buf = Vec::new();
    collect_paired_var_obs_with_buf(
        didx,
        target_idx,
        frag_local_idx,
        r1,
        s1,
        q1,
        r2,
        s2,
        q2,
        pair_mapq,
        is_f1r2,
        &mut ref_buf,
        out,
    );
}

/// Collect variant observations for a single-end aligned read using a reusable `ref_buf`.
#[allow(clippy::too_many_arguments)]
pub fn collect_single_var_obs_with_buf(
    didx: &MmapDidx,
    target_idx: &VariantTargetIndex,
    frag_local_idx: u32,
    aln: &ReadAlignment,
    seq: &[u8],
    qual: &[u8],
    ref_buf: &mut Vec<u8>,
    out: &mut Vec<VarObsEvent>,
) {
    extract_mate_var_obs(
        didx,
        target_idx,
        aln,
        seq,
        qual,
        frag_local_idx,
        !aln.is_rc,
        aln.mapq,
        20,
        ref_buf,
        out,
    );
}

/// Collect variant observations for a single-end aligned read.
#[allow(clippy::too_many_arguments)]
pub fn collect_single_var_obs(
    didx: &MmapDidx,
    target_idx: &VariantTargetIndex,
    frag_local_idx: u32,
    aln: &ReadAlignment,
    seq: &[u8],
    qual: &[u8],
    out: &mut Vec<VarObsEvent>,
) {
    let mut ref_buf = Vec::new();
    collect_single_var_obs_with_buf(didx, target_idx, frag_local_idx, aln, seq, qual, &mut ref_buf, out);
}

/// Compact 64-bit key for SNV singleton promotion: `(chrom_id:16 | pos:32 | ref:2 | alt:2)`.
#[inline]
fn pack_snv_key(chrom_id: u16, pos_0based: u32, ref_2b: u8, alt_2b: u8) -> u64 {
    ((chrom_id as u64) << 48)
        | ((pos_0based as u64) << 16)
        | (((ref_2b & 3) as u64) << 2)
        | ((alt_2b & 3) as u64)
}

#[inline]
fn unpack_snv_key(key: u64) -> (u16, u32, u8, u8) {
    let cid = (key >> 48) as u16;
    let pos = ((key >> 16) & 0xFFFF_FFFF) as u32;
    let r2 = ((key >> 2) & 3) as u8;
    let a2 = (key & 3) as u8;
    (cid, pos, r2, a2)
}

/// Compact packed first observation stored in the 256-way singleton table (8 bytes).
#[inline]
fn pack_singleton_obs(ev: &VarObsEvent, frag_start: u32) -> u64 {
    ((frag_start as u64) << 32)
        | ((ev.bq as u64) << 24)
        | ((ev.end_dist as u64) << 16)
        | ((ev.mapq as u64) << 8)
        | ((ev.is_rc as u64) << 1)
        | (ev.is_f1r2 as u64)
}

/// Full allele observation accumulator (allocated only for promoted `ALT >= 2` or hotspot sites).
#[derive(Clone, Debug, Default)]
pub struct VariantAlleleObs {
    pub alt_fwd: u32,
    pub alt_rev: u32,
    pub f1r2_alt: u32,
    pub f2r1_alt: u32,
    pub bq_sum: u64,
    pub end_dist_sum: u64,
    pub mapq_sum: u64,
    /// Small 64-bit hash bitset counting distinct fragment start positions (PCR-stack guard).
    pub start_bits: u64,
}

impl VariantAlleleObs {
    #[inline]
    pub fn alt_total(&self) -> u32 {
        self.alt_fwd.saturating_add(self.alt_rev)
    }

    #[inline]
    pub fn unique_starts(&self) -> u32 {
        self.start_bits.count_ones()
    }

    #[inline]
    fn add_obs(&mut self, bq: u8, end_dist: u8, mapq: u8, is_rc: bool, is_f1r2: bool, frag_start: u32) {
        if is_rc {
            self.alt_rev = self.alt_rev.saturating_add(1);
        } else {
            self.alt_fwd = self.alt_fwd.saturating_add(1);
        }
        if is_f1r2 {
            self.f1r2_alt = self.f1r2_alt.saturating_add(1);
        } else {
            self.f2r1_alt = self.f2r1_alt.saturating_add(1);
        }
        self.bq_sum += bq as u64;
        self.end_dist_sum += end_dist as u64;
        self.mapq_sum += mapq as u64;
        let bit = (frag_start.wrapping_mul(0x9E37_79B1) >> 26) & 63;
        self.start_bits |= 1u64 << bit;
    }

    fn add_packed_singleton(&mut self, packed: u64) {
        let frag_start = (packed >> 32) as u32;
        let bq = ((packed >> 24) & 0xFF) as u8;
        let end_dist = ((packed >> 16) & 0xFF) as u8;
        let mapq = ((packed >> 8) & 0xFF) as u8;
        let is_rc = ((packed >> 1) & 1) != 0;
        let is_f1r2 = (packed & 1) != 0;
        self.add_obs(bq, end_dist, mapq, is_rc, is_f1r2, frag_start);
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Hash)]
pub enum IndelKey {
    Ins { chrom_id: u16, pos_0based: u32, seq: Vec<u8> },
    Del { chrom_id: u16, pos_0based: u32, len: u16 },
}

/// Memory-bounded 256-way sharded singleton-promoting DNA variant pileup.
pub struct VariantPileup {
    snv_singletons: Vec<FxHashMap<u64, u64>>,
    snv_promoted: FxHashMap<u64, VariantAlleleObs>,
    indels: FxHashMap<IndelKey, VariantAlleleObs>,
}

impl VariantPileup {
    pub fn new() -> Self {
        Self {
            snv_singletons: (0..256).map(|_| FxHashMap::default()).collect(),
            snv_promoted: FxHashMap::default(),
            indels: FxHashMap::default(),
        }
    }

    #[inline]
    pub fn observe(&mut self, ev: &VarObsEvent, frag_start: u32, is_hotspot: bool) {
        match &ev.kind {
            VarObsKind::Snv { ref_2b, alt_2b } => {
                let key = pack_snv_key(ev.chrom_id, ev.pos_0based, *ref_2b, *alt_2b);
                if let Some(obs) = self.snv_promoted.get_mut(&key) {
                    obs.add_obs(ev.bq, ev.end_dist, ev.mapq, ev.is_rc, ev.is_f1r2, frag_start);
                    return;
                }
                if is_hotspot {
                    let obs = self.snv_promoted.entry(key).or_default();
                    obs.add_obs(ev.bq, ev.end_dist, ev.mapq, ev.is_rc, ev.is_f1r2, frag_start);
                    return;
                }
                let shard = ((key >> 16) as usize) & 255;
                if let Some(prev_packed) = self.snv_singletons[shard].remove(&key) {
                    let mut obs = VariantAlleleObs::default();
                    obs.add_packed_singleton(prev_packed);
                    obs.add_obs(ev.bq, ev.end_dist, ev.mapq, ev.is_rc, ev.is_f1r2, frag_start);
                    self.snv_promoted.insert(key, obs);
                } else {
                    self.snv_singletons[shard].insert(key, pack_singleton_obs(ev, frag_start));
                }
            }
            VarObsKind::Ins(seq) => {
                let key = IndelKey::Ins {
                    chrom_id: ev.chrom_id,
                    pos_0based: ev.pos_0based,
                    seq: seq.clone(),
                };
                self.indels.entry(key).or_default().add_obs(
                    ev.bq,
                    ev.end_dist,
                    ev.mapq,
                    ev.is_rc,
                    ev.is_f1r2,
                    frag_start,
                );
            }
            VarObsKind::Del(len) => {
                let key = IndelKey::Del {
                    chrom_id: ev.chrom_id,
                    pos_0based: ev.pos_0based,
                    len: *len,
                };
                self.indels.entry(key).or_default().add_obs(
                    ev.bq,
                    ev.end_dist,
                    ev.mapq,
                    ev.is_rc,
                    ev.is_f1r2,
                    frag_start,
                );
            }
        }
    }

    /// Drop the 256-way singleton table immediately after Pass 1 to reclaim RAM.
    pub fn drop_singletons(&mut self) {
        self.snv_singletons.clear();
        self.snv_singletons.shrink_to_fit();
    }

    /// Return deduplicated, sorted candidate variant positions per chromosome so a streaming
    /// pass (such as Hi-C/Micro-C dedup) can compute exact reference+alt depth without
    /// materializing `Vec<UniqueFragment>`.
    pub fn candidate_positions_by_chrom(&self, n_chroms: usize) -> Vec<Vec<u32>> {
        let mut out: Vec<Vec<u32>> = vec![Vec::new(); n_chroms];
        for &key in self.snv_promoted.keys() {
            let (cid, pos0, _, _) = unpack_snv_key(key);
            if (cid as usize) < n_chroms {
                out[cid as usize].push(pos0);
            }
        }
        for ikey in self.indels.keys() {
            let (cid, pos0) = match ikey {
                IndelKey::Ins {
                    chrom_id,
                    pos_0based,
                    ..
                }
                | IndelKey::Del {
                    chrom_id,
                    pos_0based,
                    ..
                } => (*chrom_id, *pos_0based),
            };
            if (cid as usize) < n_chroms {
                out[cid as usize].push(pos0);
            }
        }
        for v in &mut out {
            v.sort_unstable();
            v.dedup();
        }
        out
    }
}

impl Default for VariantPileup {
    fn default() -> Self {
        Self::new()
    }
}

/// Configuration for accessible-region DNA variant calling.
#[derive(Clone, Debug)]
pub struct VariantCallConfig {
    pub min_dp: u32,
    pub min_alt: u32,
    pub min_vaf: f64,
    pub min_qual: f64,
    pub min_mean_bq: f64,
    pub min_mean_end_dist: f64,
    pub min_unique_starts: u32,
    pub hotspot_min_dp: u32,
    pub hotspot_min_alt: u32,
    pub hotspot_min_vaf: f64,
    /// Minimum adjacent homopolymer length to flag low-VAF indels (`vaf < homopolymer_indel_vaf_cap`).
    pub homopolymer_indel_min_run: usize,
    /// VAF ceiling below which indels in `>= homopolymer_indel_min_run` homopolymers are flagged `Homopolymer`.
    pub homopolymer_indel_vaf_cap: f64,
    /// Hard homopolymer length at/above which indels are flagged `Homopolymer` regardless of VAF (`usize::MAX` disables).
    pub homopolymer_indel_hard_run: usize,
}

impl Default for VariantCallConfig {
    fn default() -> Self {
        Self {
            min_dp: 10,
            min_alt: 3,
            min_vaf: 0.05,
            min_qual: 20.0,
            min_mean_bq: 22.0,
            min_mean_end_dist: 5.0,
            min_unique_starts: 2,
            hotspot_min_dp: 6,
            hotspot_min_alt: 2,
            hotspot_min_vaf: 0.02,
            homopolymer_indel_min_run: 8,
            homopolymer_indel_vaf_cap: 0.15,
            homopolymer_indel_hard_run: usize::MAX,
        }
    }
}

impl VariantCallConfig {
    /// Platform-aware variant calling thresholds: preserves full SNV sensitivity on Ultima
    /// while tightening homopolymer-length indel guards (`>= 5 bp` below 35% VAF, `>= 8 bp` hard).
    pub fn for_platform(platform: SequencingPlatform) -> Self {
        let mut cfg = Self::default();
        if platform == SequencingPlatform::Ultima {
            cfg.homopolymer_indel_min_run = 5;
            cfg.homopolymer_indel_vaf_cap = 0.35;
            cfg.homopolymer_indel_hard_run = 8;
        }
        cfg
    }
}

#[derive(Clone, Debug)]
pub struct VariantCall {
    pub chrom: String,
    pub chrom_id: u16,
    /// 1-based VCF/TSV genomic coordinate.
    pub pos_1based: u32,
    pub ref_allele: String,
    pub alt_allele: String,
    pub var_type: &'static str, // "SNV", "INS", "DEL"
    pub filter: String,
    pub qual: f64,
    pub dp: u32,
    pub ref_count: u32,
    pub alt_count: u32,
    pub vaf: f64,
    pub alt_fwd: u32,
    pub alt_rev: u32,
    pub f1r2_alt: u32,
    pub f2r1_alt: u32,
    pub mean_bq: f64,
    pub mean_end_dist: f64,
    pub unique_starts: u32,
    pub region_context: String,
    pub hotspot: String,
    pub gnomad_af: Option<f32>,
}

impl VariantCall {
    #[inline]
    pub fn is_pass(&self) -> bool {
        self.filter == "PASS"
    }
}

#[inline]
fn is_blacklisted(pos0: u32, bl: &[IntervalRecord]) -> bool {
    if bl.is_empty() {
        return false;
    }
    let idx = bl.partition_point(|r| r.end <= pos0);
    idx < bl.len() && bl[idx].start <= pos0
}

/// Return the length of the longest homopolymer run touching/adjacent to the indel anchor
/// (`[pos0 - 2, pos0 + 2]`), avoiding false flags from unrelated homopolymers further away.
#[inline]
fn homopolymer_len_around(didx: &MmapDidx, chrom_id: u32, pos0: u32) -> usize {
    let clen = didx.chroms()[chrom_id as usize].length;
    let s = pos0.saturating_sub(20);
    let e = (pos0 + 21).min(clen);
    let mut buf = Vec::new();
    didx.unpack_chrom_seq_into(chrom_id, s, e.saturating_sub(s) as usize, &mut buf);
    let local_lo = pos0.saturating_sub(2);
    let local_hi = pos0.saturating_add(2);
    let mut best = 1usize;
    let mut i = 0usize;
    while i < buf.len() {
        let base = buf[i];
        let mut j = i + 1;
        while j < buf.len() && buf[j] == base {
            j += 1;
        }
        if base != b'N' {
            let g_start = s + i as u32;
            let g_end = s + j as u32; // half-open [g_start, g_end)
            if g_start <= local_hi && g_end > local_lo {
                let run_len = j - i;
                if run_len > best {
                    best = run_len;
                }
            }
        }
        i = j;
    }
    best
}

/// Compute exact sequenced-base depth (`MAPQ >= 20`, PE overlap counted once) at a sorted slice
/// of 0-based query positions on one chromosome via a linear sweep over sorted `UniqueFragment`s.
fn compute_exact_dp_for_chrom(
    frags: &[UniqueFragment],
    query_positions: &[u32],
) -> Vec<u32> {
    let mut dps = vec![0u32; query_positions.len()];
    if query_positions.is_empty() || frags.is_empty() {
        return dps;
    }
    // `frags` is sorted by `f.start` and `query_positions` is sorted ascending:
    // advance a monotonic `q_lo` cursor (`O(F + Q)`) instead of repeated binary searches!
    let mut q_lo = 0usize;
    let qlen = query_positions.len();
    for f in frags {
        if f.mapq() < 20 {
            continue;
        }
        while q_lo < qlen && query_positions[q_lo] < f.start {
            q_lo += 1;
        }
        if q_lo >= qlen {
            break;
        }
        if query_positions[q_lo] >= f.end {
            continue;
        }
        let r1_end = f.start.saturating_add(f.r1_ref_len()).min(f.end);
        let r2_len = f.r2_ref_len();
        if r2_len == 0 || f.end.saturating_sub(r2_len) <= r1_end {
            let mut idx = q_lo;
            while idx < qlen && query_positions[idx] < f.end {
                dps[idx] = dps[idx].saturating_add(1);
                idx += 1;
            }
        } else {
            let r2_start = f.end - r2_len;
            let mut idx = q_lo;
            while idx < qlen && query_positions[idx] < r1_end {
                dps[idx] = dps[idx].saturating_add(1);
                idx += 1;
            }
            if idx < qlen && query_positions[idx] < f.end {
                let mut idx2 = if query_positions[idx] < r2_start {
                    idx + query_positions[idx..].partition_point(|&p| p < r2_start)
                } else {
                    idx
                };
                while idx2 < qlen && query_positions[idx2] < f.end {
                    dps[idx2] = dps[idx2].saturating_add(1);
                    idx2 += 1;
                }
            }
        }
    }
    dps
}

/// Call accessible-region SNVs, indels, and regulatory hotspots from `VariantPileup` and
/// coordinate-sorted `UniqueFragment`s.
pub fn call_accessible_variants(
    didx: &MmapDidx,
    pileup: &VariantPileup,
    target_idx: &VariantTargetIndex,
    frags: &[UniqueFragment],
    target_windows: &[EnrichedWindow],
    window_source_label: &str,
    cfg: &VariantCallConfig,
) -> Vec<VariantCall> {
    call_accessible_variants_inner(
        didx,
        pileup,
        target_idx,
        Some(frags),
        None,
        target_windows,
        window_source_label,
        cfg,
    )
}

/// Call accessible-region SNVs, indels, and regulatory hotspots using pre-computed per-site DP
/// tables `(sorted_pos, dp)` accumulated during a streaming dedup pass (e.g. deep Hi-C/Micro-C).
#[allow(clippy::too_many_arguments)]
pub fn call_accessible_variants_with_streaming_dp(
    didx: &MmapDidx,
    pileup: &VariantPileup,
    target_idx: &VariantTargetIndex,
    streaming_pos_by_chrom: &[Vec<u32>],
    streaming_dp_by_chrom: &[Vec<u32>],
    target_windows: &[EnrichedWindow],
    window_source_label: &str,
    cfg: &VariantCallConfig,
) -> Vec<VariantCall> {
    call_accessible_variants_inner(
        didx,
        pileup,
        target_idx,
        None,
        Some((streaming_pos_by_chrom, streaming_dp_by_chrom)),
        target_windows,
        window_source_label,
        cfg,
    )
}

type StreamingDpTables<'a> = (&'a [Vec<u32>], &'a [Vec<u32>]);

#[allow(clippy::too_many_arguments)]
fn call_accessible_variants_inner(
    didx: &MmapDidx,
    pileup: &VariantPileup,
    target_idx: &VariantTargetIndex,
    frags_opt: Option<&[UniqueFragment]>,
    streaming_dp_opt: Option<StreamingDpTables<'_>>,
    target_windows: &[EnrichedWindow],
    window_source_label: &str,
    cfg: &VariantCallConfig,
) -> Vec<VariantCall> {
    let chroms = didx.chroms();
    let n_chroms = chroms.len();

    // Organize target windows & blacklist per chromosome
    let mut win_by_chrom: Vec<Vec<(u32, u32)>> = vec![Vec::new(); n_chroms];
    for w in target_windows {
        let cid = w.chrom_id as usize;
        if cid < n_chroms {
            win_by_chrom[cid].push((w.start, w.end));
        }
    }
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

    // Group candidate sites by chromosome so we compute exact DP in one fast sweep per chrom
    enum RawCand {
        Snv {
            pos0: u32,
            r2: u8,
            a2: u8,
            obs: VariantAlleleObs,
        },
        Ins {
            pos0: u32,
            seq: Vec<u8>,
            obs: VariantAlleleObs,
        },
        Del {
            pos0: u32,
            len: u16,
            obs: VariantAlleleObs,
        },
    }
    impl RawCand {
        fn pos0(&self) -> u32 {
            match self {
                Self::Snv { pos0, .. } | Self::Ins { pos0, .. } | Self::Del { pos0, .. } => *pos0,
            }
        }
    }

    let in_win = |cid: usize, p: u32| -> bool {
        let wins = &win_by_chrom[cid];
        let idx = wins.partition_point(|&(_, e)| e <= p);
        idx < wins.len() && wins[idx].0 <= p
    };

    let mut cands_by_chrom: Vec<Vec<RawCand>> = (0..n_chroms).map(|_| Vec::new()).collect();
    for (&key, obs) in &pileup.snv_promoted {
        let (cid, pos0, r2, a2) = unpack_snv_key(key);
        let cidx = cid as usize;
        if cidx >= n_chroms || !chroms[cidx].is_primary_nuclear() {
            continue;
        }
        let is_hs = target_idx.hotspot_at(cid, pos0).is_some();
        if !is_hs && !in_win(cidx, pos0) {
            continue;
        }
        let min_alt = if is_hs { cfg.hotspot_min_alt } else { cfg.min_alt };
        if obs.alt_total() < min_alt {
            continue;
        }
        cands_by_chrom[cidx].push(RawCand::Snv {
            pos0,
            r2,
            a2,
            obs: obs.clone(),
        });
    }
    for (ikey, obs) in &pileup.indels {
        let (cid, pos0) = match ikey {
            IndelKey::Ins { chrom_id, pos_0based, .. }
            | IndelKey::Del { chrom_id, pos_0based, .. } => (*chrom_id, *pos_0based),
        };
        let cidx = cid as usize;
        if cidx >= n_chroms || !chroms[cidx].is_primary_nuclear() {
            continue;
        }
        let is_hs = target_idx.hotspot_at(cid, pos0).is_some();
        if !is_hs && !in_win(cidx, pos0) {
            continue;
        }
        let min_alt = if is_hs { cfg.hotspot_min_alt } else { cfg.min_alt };
        if obs.alt_total() < min_alt {
            continue;
        }
        match ikey {
            IndelKey::Ins { seq, .. } => cands_by_chrom[cidx].push(RawCand::Ins {
                pos0,
                seq: seq.clone(),
                obs: obs.clone(),
            }),
            IndelKey::Del { len, .. } => cands_by_chrom[cidx].push(RawCand::Del {
                pos0,
                len: *len,
                obs: obs.clone(),
            }),
        }
    }

    // Partition sorted `frags` ranges per chromosome (when using materialized fragments)
    let mut frag_ranges = vec![(0usize, 0usize); n_chroms];
    if let Some(frags) = frags_opt {
        let mut fi = 0;
        while fi < frags.len() {
            let cid = frags[fi].chrom_id as usize;
            let mut fj = fi + 1;
            while fj < frags.len() && frags[fj].chrom_id as usize == cid {
                fj += 1;
            }
            if cid < n_chroms {
                frag_ranges[cid] = (fi, fj);
            }
            fi = fj;
        }
    }

    let mut calls = Vec::new();
    let mut ref_tmp = Vec::new();

    for cid in 0..n_chroms {
        if cands_by_chrom[cid].is_empty() {
            continue;
        }
        cands_by_chrom[cid].sort_unstable_by_key(|c| c.pos0());

        // Deduplicated sorted query positions for exact DP sweep
        let mut qpos: Vec<u32> = cands_by_chrom[cid].iter().map(|c| c.pos0()).collect();
        qpos.dedup();
        let dps: Vec<u32> = if let Some(frags) = frags_opt {
            let (fs, fe) = frag_ranges[cid];
            compute_exact_dp_for_chrom(&frags[fs..fe], &qpos)
        } else if let Some((s_pos, s_dp)) = streaming_dp_opt {
            let sp = s_pos.get(cid).map_or(&[][..], Vec::as_slice);
            let sd = s_dp.get(cid).map_or(&[][..], Vec::as_slice);
            qpos.iter()
                .map(|p| {
                    sp.binary_search(p)
                        .ok()
                        .and_then(|idx| sd.get(idx).copied())
                        .unwrap_or(0)
                })
                .collect()
        } else {
            vec![0u32; qpos.len()]
        };
        let cname = didx.get_str(chroms[cid].name).to_owned();

        for cand in &cands_by_chrom[cid] {
            let pos0 = cand.pos0();
            let dp_idx = qpos.binary_search(&pos0).unwrap();
            let (obs, ref_allele, alt_allele, var_type, gnomad_af) = match cand {
                RawCand::Snv { r2, a2, obs, .. } => (
                    obs,
                    (twobit_to_base(*r2) as char).to_string(),
                    (twobit_to_base(*a2) as char).to_string(),
                    "SNV",
                    target_idx.gnomad_af_at(cid as u16, pos0, *a2),
                ),
                RawCand::Ins { seq, obs, .. } => {
                    ref_tmp.clear();
                    didx.unpack_chrom_seq_into(cid as u32, pos0, 1, &mut ref_tmp);
                    let anchor = ref_tmp.first().copied().unwrap_or(b'N');
                    let ref_s = (anchor as char).to_string();
                    let mut alt_s = String::with_capacity(1 + seq.len());
                    alt_s.push(anchor as char);
                    for &b in seq {
                        alt_s.push(b as char);
                    }
                    let gmaf = target_idx.gnomad_indel_af_at(
                        cid as u16,
                        pos0 + 1,
                        ref_s.as_bytes(),
                        alt_s.as_bytes(),
                    );
                    (obs, ref_s, alt_s, "INS", gmaf)
                }
                RawCand::Del { len, obs, .. } => {
                    ref_tmp.clear();
                    let end = (pos0 + 1 + *len as u32).min(chroms[cid].length);
                    didx.unpack_chrom_seq_into(
                        cid as u32,
                        pos0,
                        end.saturating_sub(pos0) as usize,
                        &mut ref_tmp,
                    );
                    let anchor = ref_tmp.first().copied().unwrap_or(b'N');
                    let ref_s: String = ref_tmp.iter().map(|&b| b as char).collect();
                    let alt_s = (anchor as char).to_string();
                    let gmaf = target_idx.gnomad_indel_af_at(
                        cid as u16,
                        pos0 + 1,
                        ref_s.as_bytes(),
                        alt_s.as_bytes(),
                    );
                    (obs, ref_s, alt_s, "DEL", gmaf)
                }
            };

            let alt_count = obs.alt_total();
            let dp = dps[dp_idx].max(alt_count);
            let ref_count = dp.saturating_sub(alt_count);
            let vaf = if dp > 0 {
                alt_count as f64 / dp as f64
            } else {
                0.0
            };
            let qual = betabinom_variant_qual(dp, alt_count);
            let mean_bq = obs.bq_sum as f64 / alt_count.max(1) as f64;
            let mean_end_dist = obs.end_dist_sum as f64 / alt_count.max(1) as f64;
            let uniq_starts = obs.unique_starts();

            let hs_meta = target_idx.hotspot_at(cid as u16, pos0);
            let is_hs = hs_meta.is_some();
            let in_target = in_win(cid, pos0);

            let min_dp = if is_hs { cfg.hotspot_min_dp } else { cfg.min_dp };
            let min_vaf = if is_hs { cfg.hotspot_min_vaf } else { cfg.min_vaf };

            let mut filters: Vec<&'static str> = Vec::new();
            if is_blacklisted(pos0, &bl_by_chrom[cid]) {
                filters.push("Blacklist");
            }
            if dp < min_dp {
                filters.push("LowDepth");
            }
            if vaf < min_vaf {
                filters.push("LowVaf");
            }
            if qual < cfg.min_qual {
                filters.push("LowQual");
            }
            if mean_bq < cfg.min_mean_bq {
                filters.push("LowBQ");
            }
            if mean_end_dist < cfg.min_mean_end_dist && !is_hs {
                filters.push("EndDistBias");
            }
            if uniq_starts < cfg.min_unique_starts && !is_hs {
                filters.push("LowFragDiv");
            }
            // Orientation bias guard for C>T / G>A oxidative/FFPE damage
            let is_ct_ga = (ref_allele == "C" && alt_allele == "T")
                || (ref_allele == "G" && alt_allele == "A");
            if is_ct_ga && alt_count >= 6 {
                let maj_ori = obs.f1r2_alt.max(obs.f2r1_alt) as f64 / alt_count as f64;
                if maj_ori >= 0.95 {
                    filters.push("OrientationBias");
                }
            }
            // Homopolymer indel artifact guard (platform-aware for Illumina vs Ultima flow indels)
            if var_type != "SNV" {
                let hp = homopolymer_len_around(didx, cid as u32, pos0);
                if hp >= cfg.homopolymer_indel_hard_run
                    || (vaf < cfg.homopolymer_indel_vaf_cap && hp >= cfg.homopolymer_indel_min_run)
                {
                    filters.push("Homopolymer");
                }
            }

            let filter = if filters.is_empty() {
                "PASS".to_owned()
            } else {
                filters.join(";")
            };
            let region_context = match (in_target, hs_meta) {
                (true, Some(m)) if m.is_regulatory => format!("{window_source_label}+RegHotspot"),
                (true, Some(_)) => format!("{window_source_label}+Hotspot"),
                (true, None) => window_source_label.to_owned(),
                (false, Some(m)) if m.is_regulatory => "RegHotspot".to_owned(),
                (false, Some(_)) => "Hotspot".to_owned(),
                (false, None) => "OffPeak".to_owned(),
            };

            calls.push(VariantCall {
                chrom: cname.clone(),
                chrom_id: cid as u16,
                pos_1based: pos0 + 1,
                ref_allele,
                alt_allele,
                var_type,
                filter,
                qual,
                dp,
                ref_count,
                alt_count,
                vaf,
                alt_fwd: obs.alt_fwd,
                alt_rev: obs.alt_rev,
                f1r2_alt: obs.f1r2_alt,
                f2r1_alt: obs.f2r1_alt,
                mean_bq,
                mean_end_dist,
                unique_starts: uniq_starts,
                region_context,
                hotspot: hs_meta.map(|m| m.label.clone()).unwrap_or_else(|| ".".to_owned()),
                gnomad_af,
            });
        }
    }

    // Deterministic genomic coordinate sort
    calls.sort_unstable_by(|a, b| {
        (a.chrom_id, a.pos_1based, &a.ref_allele, &a.alt_allele)
            .cmp(&(b.chrom_id, b.pos_1based, &b.ref_allele, &b.alt_allele))
    });
    calls
}

/// Write `<prefix>.variants.tsv.gz` and BGZF VCFv4.2 `<prefix>.variants.vcf.gz`.
pub fn write_variant_outputs(
    out_prefix: &Path,
    sample_name: &str,
    didx: &MmapDidx,
    calls: &[VariantCall],
) -> Result<()> {
    // 1. `.variants.tsv.gz`
    let tsv_path = Path::new(&format!("{}.variants.tsv.gz", out_prefix.display())).to_path_buf();
    let f = File::create(&tsv_path).map_err(|e| DrongoError::io_path(&tsv_path, e))?;
    let mut w = BufWriter::new(GzEncoder::new(f, Compression::fast()));
    writeln!(
        w,
        "Chrom\tPos\tRef\tAlt\tType\tFilter\tQUAL\tDP\tRef_Count\tAlt_Count\tVAF\tAlt_Fwd\tAlt_Rev\tF1R2\tF2R1\tMean_BQ\tMean_EndDist\tUnique_Starts\tRegion_Context\tHotspot\tGnomad_AF"
    )?;
    for c in calls {
        let gmaf = c
            .gnomad_af
            .map(|x| format!("{x:.5}"))
            .unwrap_or_else(|| ".".to_owned());
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{}\t{}\t{}\t{}",
            c.chrom,
            c.pos_1based,
            c.ref_allele,
            c.alt_allele,
            c.var_type,
            c.filter,
            c.qual,
            c.dp,
            c.ref_count,
            c.alt_count,
            c.vaf,
            c.alt_fwd,
            c.alt_rev,
            c.f1r2_alt,
            c.f2r1_alt,
            c.mean_bq,
            c.mean_end_dist,
            c.unique_starts,
            c.region_context,
            c.hotspot,
            gmaf
        )?;
    }
    w.flush()?;

    // 2. BGZF VCFv4.2 `.variants.vcf.gz`
    let vcf_path = Path::new(&format!("{}.variants.vcf.gz", out_prefix.display())).to_path_buf();
    let vf = File::create(&vcf_path).map_err(|e| DrongoError::io_path(&vcf_path, e))?;
    let mut vw = BgzfWriter::new(vf, Compression::fast());
    writeln!(vw, "##fileformat=VCFv4.2")?;
    writeln!(vw, "##source=Drongo")?;
    let mut emitted_contigs: FxHashSet<u16> = FxHashSet::default();
    for c in calls {
        emitted_contigs.insert(c.chrom_id);
    }
    for (cid, rec) in didx.chroms().iter().enumerate() {
        if rec.is_primary_nuclear() || emitted_contigs.contains(&(cid as u16)) {
            writeln!(
                vw,
                "##contig=<ID={},length={}>",
                didx.get_str(rec.name),
                rec.length
            )?;
        }
    }
    writeln!(vw, "##FILTER=<ID=PASS,Description=\"All filters passed\">")?;
    writeln!(vw, "##FILTER=<ID=Blacklist,Description=\"Overlaps ENCODE blacklist\">")?;
    writeln!(vw, "##FILTER=<ID=LowDepth,Description=\"Sequenced depth below threshold\">")?;
    writeln!(vw, "##FILTER=<ID=LowVaf,Description=\"Variant allele fraction below threshold\">")?;
    writeln!(vw, "##FILTER=<ID=LowQual,Description=\"Beta-Binomial Phred QUAL < 20\">")?;
    writeln!(vw, "##FILTER=<ID=LowBQ,Description=\"Mean ALT base quality below threshold\">")?;
    writeln!(vw, "##FILTER=<ID=EndDistBias,Description=\"Mean distance from read end < 5 bp\">")?;
    writeln!(vw, "##FILTER=<ID=LowFragDiv,Description=\"Insufficient unique fragment start positions\">")?;
    writeln!(vw, "##FILTER=<ID=OrientationBias,Description=\"Single-orientation C>T/G>A artifact\">")?;
    writeln!(vw, "##FILTER=<ID=Homopolymer,Description=\"Low-VAF indel in >=8bp homopolymer\">")?;
    writeln!(vw, "##INFO=<ID=VTYPE,Number=1,Type=String,Description=\"Variant type (SNV/INS/DEL)\">")?;
    writeln!(vw, "##INFO=<ID=CTX,Number=1,Type=String,Description=\"Chromatin region context\">")?;
    writeln!(vw, "##INFO=<ID=HOTSPOT,Number=1,Type=String,Description=\"Curated regulatory/cancer hotspot\">")?;
    writeln!(vw, "##INFO=<ID=GNOMAD_AF,Number=1,Type=Float,Description=\"gnomAD popmax allele frequency\">")?;
    writeln!(vw, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")?;
    writeln!(vw, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">")?;
    writeln!(vw, "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths (REF,ALT)\">")?;
    writeln!(vw, "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Allele fraction\">")?;
    writeln!(vw, "##FORMAT=<ID=SB,Number=2,Type=Integer,Description=\"ALT strand counts (fwd,rev)\">")?;
    writeln!(
        vw,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}"
    )?;

    for c in calls {
        let gt = if c.vaf >= 0.85 { "1/1" } else { "0/1" };
        let mut info = format!("VTYPE={};CTX={}", c.var_type, c.region_context);
        if c.hotspot != "." {
            let clean_hs: String = c
                .hotspot
                .chars()
                .map(|ch| {
                    if ch.is_ascii_whitespace() || ch == ';' || ch == '=' || ch == ',' {
                        '_'
                    } else {
                        ch
                    }
                })
                .collect();
            info.push_str(&format!(";HOTSPOT={clean_hs}"));
        }
        if let Some(af) = c.gnomad_af {
            info.push_str(&format!(";GNOMAD_AF={af:.5}"));
        }
        writeln!(
            vw,
            "{}\t{}\t.\t{}\t{}\t{:.1}\t{}\t{}\tGT:DP:AD:AF:SB\t{}:{}:{},{}:{:.4}:{},{}",
            c.chrom,
            c.pos_1based,
            c.ref_allele,
            c.alt_allele,
            c.qual,
            c.filter,
            info,
            gt,
            c.dp,
            c.ref_count,
            c.alt_count,
            c.vaf,
            c.alt_fwd,
            c.alt_rev
        )?;
    }
    vw.finish()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use drongo_index::seq::mix64;
    use drongo_index::{build_didx_from_files, IndexBuildConfig, MmapDidx};
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    #[test]
    fn test_accessible_snv_reg_hotspot_orientation_bias_and_leftnorm_del() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("var_synth.fa");
        let didx_path = dir.path().join("var_synth.didx");

        // 40 kb synthetic chr5 with an embedded tandem repeat around 22_000 for DEL left-normalization
        let bases = *b"ACGT";
        let mut st = 0xABCD_1234_5678_EF01u64;
        let mut chr5: Vec<u8> = (0..40_000)
            .map(|_| {
                st = mix64(st);
                bases[(st & 3) as usize]
            })
            .collect();
        // Force known bases at our test sites:
        // 1. pos 10_000: 'C' (regulatory hotspot outside enriched windows)
        chr5[10_000] = b'C';
        // 2. pos 20_500: 'A' (clean accessible SNV)
        chr5[20_500] = b'A';
        // 3. pos 21_000: 'C' (C>T orientation-bias artifact)
        chr5[21_000] = b'C';
        // 4. pos 22_000..22_012: "TATATATATATG" -> 2bp AT deletion right-aligned at 22_008 must left-normalize to anchor 21_999/22_000
        let rep_pat = b"GTATATATATATG";
        chr5[21_999..21_999 + rep_pat.len()].copy_from_slice(rep_pat);
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr5").unwrap();
            f.write_all(&chr5).unwrap();
            writeln!(f).unwrap();
        }
        let icfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        // Test left-normalization of 2bp deletion inside tandem repeat
        let norm_del_pos = left_normalize_del(&didx, 0, 22_008, 2);
        assert_eq!(
            norm_del_pos, 21_999,
            "2bp AT deletion in GTATATATATATG must left-normalize to anchor G at 21_999"
        );

        // Build target index with synthetic regulatory hotspot at 10_000
        let mut target_idx = VariantTargetIndex::build(&didx, None, None, None);
        target_idx.hotspots.insert(
            (0, 10_000),
            HotspotMeta {
                label: "TERT:C228T_synth".to_owned(),
                is_regulatory: true,
            },
        );

        // Enriched window covering 20_000..23_000 (does NOT cover 10_000!)
        let windows = vec![EnrichedWindow {
            chrom_id: 0,
            start: 20_000,
            end: 23_000,
        }];

        // Build 30 sorted UniqueFragments covering each locus (10_000, 20_500, 21_000, 22_000)
        let mut frags = Vec::new();
        for &center in &[10_000u32, 20_500, 21_000, 22_000] {
            for k in 0..30u32 {
                let s = center - 50 + (k % 15);
                frags.push(UniqueFragment::new(0, s, s + 120, 75, 75, 60, false, true, false));
            }
        }
        frags.sort_unstable_by_key(|f| (f.chrom_id, f.start, f.end));

        let mut pileup = VariantPileup::new();
        // 1. Regulatory hotspot C>T at 10_000: 4/30 (VAF 13.3%), balanced orientation -> PASS RegHotspot
        for k in 0..4u32 {
            let ev = VarObsEvent {
                frag_local_idx: k,
                chrom_id: 0,
                pos_0based: 10_000,
                kind: VarObsKind::Snv { ref_2b: 1, alt_2b: 3 },
                bq: 35,
                end_dist: 30,
                mapq: 60,
                is_rc: k % 2 == 1,
                is_f1r2: k % 2 == 0,
            };
            pileup.observe(&ev, 9_950 + k * 5, true);
        }
        // 2. Clean accessible SNV A>G at 20_500: 15/30 (VAF 50%), balanced orientation -> PASS
        for k in 0..15u32 {
            let ev = VarObsEvent {
                frag_local_idx: k,
                chrom_id: 0,
                pos_0based: 20_500,
                kind: VarObsKind::Snv { ref_2b: 0, alt_2b: 2 },
                bq: 35,
                end_dist: 28,
                mapq: 60,
                is_rc: k % 2 == 1,
                is_f1r2: k % 2 == 0,
            };
            pileup.observe(&ev, 20_450 + k * 3, false);
        }
        // 3. Oxidative C>T artifact at 21_000: 10/30 all F1R2 (0 F2R1) -> OrientationBias!
        for k in 0..10u32 {
            let ev = VarObsEvent {
                frag_local_idx: k,
                chrom_id: 0,
                pos_0based: 21_000,
                kind: VarObsKind::Snv { ref_2b: 1, alt_2b: 3 },
                bq: 35,
                end_dist: 25,
                mapq: 60,
                is_rc: false,
                is_f1r2: true,
            };
            pileup.observe(&ev, 20_950 + k * 3, false);
        }
        // 4. Left-normalized 2bp deletion at 21_999: 12/30 -> PASS DEL (REF=GTA, ALT=G)
        for k in 0..12u32 {
            let ev = VarObsEvent {
                frag_local_idx: k,
                chrom_id: 0,
                pos_0based: norm_del_pos,
                kind: VarObsKind::Del(2),
                bq: 35,
                end_dist: 30,
                mapq: 60,
                is_rc: k % 2 == 1,
                is_f1r2: k % 2 == 0,
            };
            pileup.observe(&ev, 21_950 + k * 3, false);
        }
        pileup.drop_singletons();

        let calls = call_accessible_variants(
            &didx,
            &pileup,
            &target_idx,
            &frags,
            &windows,
            "InternalWindow",
            &VariantCallConfig::default(),
        );
        assert_eq!(calls.len(), 4, "expected 4 candidate variants, got {calls:?}");

        let hs = calls.iter().find(|c| c.pos_1based == 10_001).unwrap();
        assert_eq!(hs.filter, "PASS");
        assert_eq!(hs.region_context, "RegHotspot");
        assert_eq!(hs.hotspot, "TERT:C228T_synth");

        let snv = calls.iter().find(|c| c.pos_1based == 20_501).unwrap();
        assert_eq!(snv.filter, "PASS");
        assert_eq!(snv.dp, 30);
        assert_eq!(snv.alt_count, 15);
        assert!(snv.qual >= 40.0);

        let ori = calls.iter().find(|c| c.pos_1based == 21_001).unwrap();
        assert!(
            ori.filter.contains("OrientationBias"),
            "expected OrientationBias filter, got {}",
            ori.filter
        );

        let del = calls.iter().find(|c| c.pos_1based == 22_000).unwrap();
        assert_eq!(del.var_type, "DEL");
        assert_eq!(del.ref_allele, "GTA");
        assert_eq!(del.alt_allele, "G");
        assert_eq!(del.filter, "PASS");

        // Verify VCFv4.2 and TSV.gz emission round-trips cleanly
        let out_prefix = dir.path().join("var_test");
        write_variant_outputs(&out_prefix, "S1", &didx, &calls).unwrap();
        let vcf_path = Path::new(&format!("{}.variants.vcf.gz", out_prefix.display())).to_path_buf();
        let mut vcf_txt = String::new();
        MultiGzDecoder::new(File::open(&vcf_path).unwrap())
            .read_to_string(&mut vcf_txt)
            .unwrap();
        assert!(vcf_txt.contains("##fileformat=VCFv4.2"));
        assert!(vcf_txt.contains("HOTSPOT=TERT:C228T_synth"));
        assert!(vcf_txt.contains("chr5\t22000\t.\tGTA\tG\t"));

        // Fisher exact sanity check
        assert!(fisher_exact_2x2(20, 0, 0, 20) < 1e-8);
        assert!((fisher_exact_2x2(10, 10, 10, 10) - 1.0).abs() < 1e-6);
    }

    #[test]
    fn test_accessible_indel_gnomad_af_lookup_and_novel_none() {
        use crate::ann::{bind_ann_to_didx, build_gann_from_files, drongo_build_gann_config, BuildGannConfig};

        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("indel_gann.fa");
        let didx_path = dir.path().join("indel_gann.didx");
        let gnomad_path = dir.path().join("gnomad.tsv");
        let gann_path = dir.path().join("indel_gann.gann");

        // 30 kb synthetic chr5 with known anchor bases for 2 deletions + 2 insertions
        let bases = *b"ACGT";
        let mut st = 0x1357_2468_ABCD_EF99u64;
        let mut chr5: Vec<u8> = (0..30_000)
            .map(|_| {
                st = mix64(st);
                bases[(st & 3) as usize]
            })
            .collect();
        // DEL1 (known gnomAD): 0-based 10_000 -> 1-based 10_001, REF="GTC", ALT="G"
        chr5[10_000..10_003].copy_from_slice(b"GTC");
        // DEL2 (novel): 0-based 10_200 -> 1-based 10_201, REF="CAG", ALT="C"
        chr5[10_200..10_203].copy_from_slice(b"CAG");
        // INS1 (known gnomAD): 0-based 10_400 -> 1-based 10_401, REF="A", ALT="ACG"
        chr5[10_400] = b'A';
        // INS2 (novel): 0-based 10_600 -> 1-based 10_601, REF="T", ALT="TGG"
        chr5[10_600] = b'T';
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr5").unwrap();
            f.write_all(&chr5).unwrap();
            writeln!(f).unwrap();
        }
        // Build .didx
        let icfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        // Build .gann with gnomAD DEL1 (AF=0.12345) and INS1 (AF=0.04500)
        {
            let mut gf = File::create(&gnomad_path).unwrap();
            writeln!(gf, "Chrom\tPos\tRef\tAlt\tAF").unwrap();
            writeln!(gf, "chr5\t10001\tGTC\tG\t0.12345").unwrap();
            writeln!(gf, "chr5\t10401\tA\tACG\t0.04500").unwrap();
        }
        let gcfg = BuildGannConfig {
            fasta_path: Some(fa_path.clone()),
            gnomad_path: Some(gnomad_path.clone()),
            ..drongo_build_gann_config()
        };
        let stats = build_gann_from_files(&gann_path, &gcfg).unwrap();
        assert_eq!(stats.num_gnomad_indels, 2);

        let ann = MmapAnn::open(&gann_path).unwrap();
        assert_eq!(ann.gnomad_indels().len(), 2);
        let binding = bind_ann_to_didx(&ann, &didx).unwrap();
        let target_idx = VariantTargetIndex::build(&didx, Some(&ann), Some(&binding), None);

        let windows = vec![EnrichedWindow {
            chrom_id: 0,
            start: 9_900,
            end: 10_800,
        }];
        let mut frags = Vec::new();
        for &center in &[10_000u32, 10_200, 10_400, 10_600] {
            for k in 0..30u32 {
                let s = center - 50 + (k % 15);
                frags.push(UniqueFragment::new(0, s, s + 120, 75, 75, 60, false, true, false));
            }
        }
        frags.sort_unstable_by_key(|f| (f.chrom_id, f.start, f.end));

        let mut pileup = VariantPileup::new();
        for &(pos0, ref kind) in &[
            (10_000u32, VarObsKind::Del(2)),
            (10_200u32, VarObsKind::Del(2)),
            (10_400u32, VarObsKind::Ins(b"CG".to_vec())),
            (10_600u32, VarObsKind::Ins(b"GG".to_vec())),
        ] {
            for k in 0..12u32 {
                let ev = VarObsEvent {
                    frag_local_idx: k,
                    chrom_id: 0,
                    pos_0based: pos0,
                    kind: kind.clone(),
                    bq: 35,
                    end_dist: 30,
                    mapq: 60,
                    is_rc: k % 2 == 1,
                    is_f1r2: k % 2 == 0,
                };
                pileup.observe(&ev, pos0 - 50 + k * 3, false);
            }
        }
        pileup.drop_singletons();

        let calls = call_accessible_variants(
            &didx,
            &pileup,
            &target_idx,
            &frags,
            &windows,
            "InternalWindow",
            &VariantCallConfig::default(),
        );
        assert_eq!(calls.len(), 4);

        let del_known = calls.iter().find(|c| c.pos_1based == 10_001).unwrap();
        assert_eq!(del_known.var_type, "DEL");
        assert_eq!(del_known.ref_allele, "GTC");
        assert_eq!(del_known.alt_allele, "G");
        assert!(
            (del_known.gnomad_af.expect("expected gnomAD DEL AF") - 0.12345).abs() < 1e-5,
            "unexpected AF: {:?}",
            del_known.gnomad_af
        );

        let del_novel = calls.iter().find(|c| c.pos_1based == 10_201).unwrap();
        assert_eq!(del_novel.var_type, "DEL");
        assert_eq!(del_novel.gnomad_af, None);

        let ins_known = calls.iter().find(|c| c.pos_1based == 10_401).unwrap();
        assert_eq!(ins_known.var_type, "INS");
        assert_eq!(ins_known.ref_allele, "A");
        assert_eq!(ins_known.alt_allele, "ACG");
        assert!(
            (ins_known.gnomad_af.expect("expected gnomAD INS AF") - 0.04500).abs() < 1e-5,
            "unexpected AF: {:?}",
            ins_known.gnomad_af
        );

        let ins_novel = calls.iter().find(|c| c.pos_1based == 10_601).unwrap();
        assert_eq!(ins_novel.var_type, "INS");
        assert_eq!(ins_novel.gnomad_af, None);

        // Confirm VCF INFO/GNOMAD_AF tag emitted for gnomAD indels and absent for novel indels
        let out_prefix = dir.path().join("indel_out");
        write_variant_outputs(&out_prefix, "S1", &didx, &calls).unwrap();
        let vcf_path = Path::new(&format!("{}.variants.vcf.gz", out_prefix.display())).to_path_buf();
        let mut vcf_txt = String::new();
        MultiGzDecoder::new(File::open(&vcf_path).unwrap())
            .read_to_string(&mut vcf_txt)
            .unwrap();
        assert!(vcf_txt.contains("chr5\t10001\t.\tGTC\tG\t"));
        assert!(vcf_txt.contains("GNOMAD_AF=0.12345"));
        assert!(vcf_txt.contains("GNOMAD_AF=0.04500"));
        let novel_line = vcf_txt
            .lines()
            .find(|l| l.starts_with("chr5\t10201\t"))
            .unwrap();
        assert!(!novel_line.contains("GNOMAD_AF="));

        // Confirm `ann = None` cleanly leaves all indel gnomad_af as None
        let no_ann_target = VariantTargetIndex::build(&didx, None, None, None);
        let calls_no_ann = call_accessible_variants(
            &didx,
            &pileup,
            &no_ann_target,
            &frags,
            &windows,
            "InternalWindow",
            &VariantCallConfig::default(),
        );
        assert!(calls_no_ann.iter().all(|c| c.gnomad_af.is_none()));
    }

    #[test]
    fn test_pe_overlap_discordant_indel_rejected_and_local_homopolymer_scope() {
        use drongo_index::seq::revcomp;

        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("var_audit.fa");
        let didx_path = dir.path().join("var_audit.didx");

        let bases = *b"ACGT";
        let mut st = 0xF00D_CAFE_9876_5432u64;
        let mut seq: Vec<u8> = (0..10_000)
            .map(|_| {
                st = mix64(st);
                bases[(st & 3) as usize]
            })
            .collect();
        // Locus A (pos 2_000): adjacent 10-bp poly-A homopolymer right at pos 2_001..2_011
        seq[2_000] = b'G';
        seq[2_001..2_011].copy_from_slice(b"AAAAAAAAAA");
        // Locus B (pos 3_000): clean non-homopolymer around 2_995..3_008, unrelated 10-bp poly-T at 3_008..3_018
        seq[2_995..3_008].copy_from_slice(b"ACGTACGTACGTA");
        seq[3_008..3_018].copy_from_slice(b"TTTTTTTTTT");
        // Locus C (pos 4_050): non-repetitive sequence for discordant/concordant PE DEL test
        seq[4_040..4_065].copy_from_slice(b"ACGTCGATGCTAGCTAGCATCGATC");
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&seq).unwrap();
            writeln!(f).unwrap();
        }
        let icfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();
        let vt = VariantTargetIndex::build(&didx, None, None, None);

        // 1. Anchor-local homopolymer check:
        assert_eq!(
            homopolymer_len_around(&didx, 0, 2_000),
            10,
            "adjacent 10-bp poly-A must be detected"
        );
        assert!(
            homopolymer_len_around(&didx, 0, 3_000) < 8,
            "distant poly-T 8 bp away must NOT flag pos 3_000 (got {})",
            homopolymer_len_around(&didx, 0, 3_000)
        );

        // 2. Discordant single-mate DEL inside overlapping R1/R2 span MUST be rejected:
        //    R1 [4000..4102) has a 2-bp deletion at pos 4050..4052 (CIGAR 50M2D50M)
        //    R2 [4020..4120) cleanly covers [4020..4120) as REF (100M, 0 indels)
        let mut r1_del_seq = Vec::with_capacity(100);
        r1_del_seq.extend_from_slice(&seq[4_000..4_050]);
        r1_del_seq.extend_from_slice(&seq[4_052..4_102]);
        let r2_ref_seq = revcomp(&seq[4_020..4_120]);
        let q_hi = vec![b'I'; 100];
        let r1_del_aln = ReadAlignment {
            chrom_id: 0,
            pos_0based: 4_000,
            ref_len: 102,
            is_rc: false,
            mapq: 60,
            score: 190,
            second_best_score: 0,
            mismatches: 0,
            indels: 1,
            left_clip: 0,
            right_clip: 0,
            cigar: smallvec::smallvec![CigarOp::Match(50), CigarOp::Del(2), CigarOp::Match(50)],
        };
        let r2_ref_aln = ReadAlignment {
            chrom_id: 0,
            pos_0based: 4_020,
            ref_len: 100,
            is_rc: true,
            mapq: 60,
            score: 200,
            second_best_score: 0,
            mismatches: 0,
            indels: 0,
            left_clip: 0,
            right_clip: 0,
            cigar: smallvec::smallvec![CigarOp::Match(100)],
        };
        let mut out_disc = Vec::new();
        collect_paired_var_obs(
            &didx,
            &vt,
            0,
            &r1_del_aln,
            &r1_del_seq,
            &q_hi,
            &r2_ref_aln,
            &r2_ref_seq,
            &q_hi,
            60,
            true,
            &mut out_disc,
        );
        assert!(
            out_disc.is_empty(),
            "discordant single-mate DEL inside overlapping REF mate must be dropped, got {out_disc:?}"
        );

        // 3. Concordant DEL observed by BOTH overlapping mates MUST be kept once (deduped):
        let mut r2_del_genomic = Vec::with_capacity(100);
        r2_del_genomic.extend_from_slice(&seq[4_020..4_050]);
        r2_del_genomic.extend_from_slice(&seq[4_052..4_122]);
        let r2_del_seq = revcomp(&r2_del_genomic);
        let r2_del_aln = ReadAlignment {
            chrom_id: 0,
            pos_0based: 4_020,
            ref_len: 102,
            is_rc: true,
            mapq: 60,
            score: 190,
            second_best_score: 0,
            mismatches: 0,
            indels: 1,
            left_clip: 0,
            right_clip: 0,
            cigar: smallvec::smallvec![CigarOp::Match(30), CigarOp::Del(2), CigarOp::Match(70)],
        };
        let mut out_conc = Vec::new();
        collect_paired_var_obs(
            &didx,
            &vt,
            0,
            &r1_del_aln,
            &r1_del_seq,
            &q_hi,
            &r2_del_aln,
            &r2_del_seq,
            &q_hi,
            60,
            true,
            &mut out_conc,
        );
        assert_eq!(
            out_conc.len(),
            1,
            "concordant overlapping DEL must be kept once, got {out_conc:?}"
        );
        assert_eq!(out_conc[0].kind, VarObsKind::Del(2));
    }
}
