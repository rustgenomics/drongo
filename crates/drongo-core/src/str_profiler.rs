//! Single-pass 18-locus forensic STR profiler (`AMEL` + 17 ATCC/PowerPlex/CODIS autosomal STRs):
//! - Direct spanning-read repeat-length genotyping using `.didx`'s 12 bp flanking anchors (`<= 1` mm)
//! - Overlapping paired-end fragment stitching (extends max spannable repeat length up to ~250 bp)
//! - Microvariant resolution (e.g. `TH01 9.3`, `D21S11 30.2`, `FGA 21.2`)
//! - `-1 / +1` repeat PCR-stutter-aware ML diploid & 3+-allele mixture/aneuploidy caller
//! - `Max_Spanable_Allele` dropout guard
//! - Multi-library pooling (`drongo str-merge`) + optional Cellosaurus/ATCC Tanabe `--str-db` matching

use crate::{DrongoError, Result};
use drongo_align::ReadAlignment;
use drongo_index::format::{StrLocusRecord, STR_FLAG_AMEL};
use drongo_index::seq::base_to_2bit;
use drongo_index::MmapDidx;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

/// Pre-indexed 18-locus STR lookup table bound to `.didx` chromosome IDs.
pub struct StrProfilerIndex {
    pub loci: Vec<StrLocusInfo>,
    chrom_loci: Vec<Vec<usize>>,
    /// Optional `chrY` AMELY coordinates for capturing low-MAPQ `AMELY` reads alongside `AMELX`.
    amely_chrom: Option<u32>,
}

#[derive(Clone, Debug)]
pub struct StrLocusInfo {
    pub locus_idx: usize,
    pub name: String,
    pub chrom_name: String,
    pub chrom_id: u32,
    pub repeat_start: u32,
    pub repeat_end: u32,
    pub ref_repeat_bp: u16,
    pub motif_len: u8,
    pub anchor_len: u8,
    pub left_anchor_2bit: u64,
    pub right_anchor_2bit: u64,
    pub ref_allele_int: u8,
    pub ref_allele_micro: u8,
    pub is_amel: bool,
}

impl StrProfilerIndex {
    pub fn from_didx(didx: &MmapDidx) -> Self {
        let chroms = didx.chroms();
        let mut chrom_loci = vec![Vec::new(); chroms.len()];
        let mut loci = Vec::new();
        for (li, rec) in didx.str_loci().iter().enumerate() {
            let cid = rec.chrom_id as usize;
            if cid >= chroms.len() {
                continue;
            }
            let info = StrLocusInfo {
                locus_idx: li,
                name: didx.get_str(rec.name).to_owned(),
                chrom_name: didx.get_str(chroms[cid].name).to_owned(),
                chrom_id: rec.chrom_id,
                repeat_start: rec.repeat_start,
                repeat_end: rec.repeat_end,
                ref_repeat_bp: rec.ref_repeat_bp,
                motif_len: rec.motif_len,
                anchor_len: rec.anchor_len,
                left_anchor_2bit: rec.left_anchor_2bit,
                right_anchor_2bit: rec.right_anchor_2bit,
                ref_allele_int: rec.ref_allele_int,
                ref_allele_micro: rec.ref_allele_micro,
                is_amel: (rec.flags & STR_FLAG_AMEL) != 0,
            };
            chrom_loci[cid].push(loci.len());
            loci.push(info);
        }
        let amely_chrom = chroms
            .iter()
            .position(|c| c.is_chry())
            .map(|i| i as u32);
        Self {
            loci,
            chrom_loci,
            amely_chrom,
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.loci.is_empty()
    }

    /// Inspect an aligned paired-end fragment for overlap with any of the 18 STR loci.
    /// Zero overhead on >99.999% of fragments (single chrom check + 0–2 integer bounds checks).
    #[allow(clippy::too_many_arguments)]
    pub fn observe_paired_fragment(
        &self,
        r1: &ReadAlignment,
        r1_seq: &[u8],
        r1_qual: &[u8],
        r2: &ReadAlignment,
        r2_seq: &[u8],
        r2_qual: &[u8],
        pair_mapq: u8,
        acc: &mut StrAccum,
    ) {
        let cid = r1.chrom_id;
        let f_start = r1.pos_0based.min(r2.pos_0based);
        let f_end = r1.end_0based().max(r2.end_0based());

        // Check AMELY on chrY (`chrY:6,869,600..6,870,600` GRCh38) -> route to AMEL locus!
        if self.amely_chrom == Some(cid) && f_start <= 6_870_600 && f_end >= 6_869_600 {
            if let Some(amel_idx) = self.loci.iter().position(|l| l.is_amel) {
                self.extract_from_pair(
                    &self.loci[amel_idx],
                    r1,
                    r1_seq,
                    r1_qual,
                    r2,
                    r2_seq,
                    r2_qual,
                    acc,
                );
            }
            return;
        }

        let Some(cand_loci) = self.chrom_loci.get(cid as usize) else {
            return;
        };
        if cand_loci.is_empty() {
            return;
        }
        for &li in cand_loci {
            let loc = &self.loci[li];
            if f_end + 40 < loc.repeat_start || f_start > loc.repeat_end + 40 {
                continue;
            }
            if !loc.is_amel && pair_mapq < 10 {
                continue;
            }
            self.extract_from_pair(loc, r1, r1_seq, r1_qual, r2, r2_seq, r2_qual, acc);
        }
    }

    pub fn observe_single_read(
        &self,
        aln: &ReadAlignment,
        seq: &[u8],
        acc: &mut StrAccum,
    ) {
        let cid = aln.chrom_id;
        let f_start = aln.pos_0based;
        let f_end = aln.end_0based();

        if self.amely_chrom == Some(cid) && f_start <= 6_870_600 && f_end >= 6_869_600 {
            if let Some(amel_idx) = self.loci.iter().position(|l| l.is_amel) {
                let mut oriented = Vec::with_capacity(seq.len());
                orient_to_ref_fwd(seq, aln.is_rc, &mut oriented);
                self.match_anchors_and_record(&self.loci[amel_idx], &oriented, acc);
            }
            return;
        }
        let Some(cand_loci) = self.chrom_loci.get(cid as usize) else {
            return;
        };
        for &li in cand_loci {
            let loc = &self.loci[li];
            if f_end + 40 < loc.repeat_start || f_start > loc.repeat_end + 40 {
                continue;
            }
            if !loc.is_amel && aln.mapq < 10 {
                continue;
            }
            let mut oriented = Vec::with_capacity(seq.len());
            orient_to_ref_fwd(seq, aln.is_rc, &mut oriented);
            self.match_anchors_and_record(loc, &oriented, acc);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn extract_from_pair(
        &self,
        loc: &StrLocusInfo,
        r1: &ReadAlignment,
        r1_seq: &[u8],
        r1_qual: &[u8],
        r2: &ReadAlignment,
        r2_seq: &[u8],
        r2_qual: &[u8],
        acc: &mut StrAccum,
    ) {
        let mut s1 = Vec::with_capacity(r1_seq.len());
        let mut q1 = Vec::with_capacity(r1_seq.len());
        orient_with_qual(r1_seq, r1_qual, r1.is_rc, &mut s1, &mut q1);

        let mut s2 = Vec::with_capacity(r2_seq.len());
        let mut q2 = Vec::with_capacity(r2_seq.len());
        orient_with_qual(r2_seq, r2_qual, r2.is_rc, &mut s2, &mut q2);

        let (left_s, left_q, right_s, right_q) = if r1.pos_0based <= r2.pos_0based {
            (&s1, &q1, &s2, &q2)
        } else {
            (&s2, &q2, &s1, &q1)
        };

        // Try overlapping PE consensus stitching first (extends spannable alleles up to ~250 bp!)
        if let Some(stitched) = stitch_overlapping_pair(left_s, left_q, right_s, right_q) {
            let cur_max = acc.max_frag_len[loc.locus_idx];
            if stitched.len() as u16 > cur_max {
                acc.max_frag_len[loc.locus_idx] = stitched.len().min(u16::MAX as usize) as u16;
            }
            if self.match_anchors_and_record(loc, &stitched, acc) {
                return;
            }
        }
        let max_single = s1.len().max(s2.len()).min(u16::MAX as usize) as u16;
        if max_single > acc.max_frag_len[loc.locus_idx] {
            acc.max_frag_len[loc.locus_idx] = max_single;
        }
        // Fallback: evaluate R1 first, then R2 (at most 1 observation per fragment!)
        if !self.match_anchors_and_record(loc, &s1, acc) {
            let _ = self.match_anchors_and_record(loc, &s2, acc);
        }
    }

    fn match_anchors_and_record(
        &self,
        loc: &StrLocusInfo,
        seq_fwd: &[u8],
        acc: &mut StrAccum,
    ) -> bool {
        let alen = loc.anchor_len as usize;
        if seq_fwd.len() < alen * 2 + 4 {
            return false;
        }
        let Some(lpos) = find_anchor_2bit(seq_fwd, loc.left_anchor_2bit, alen, 1) else {
            return false;
        };
        let search_start = lpos + alen;
        if search_start + alen > seq_fwd.len() {
            return false;
        }
        let Some(r_rel) = find_anchor_2bit(&seq_fwd[search_start..], loc.right_anchor_2bit, alen, 1)
        else {
            return false;
        };
        let obs_bp = r_rel as u16;
        if obs_bp > 240 {
            return false;
        }
        // Convert observed repeat span to forensic allele key:
        // - For AMEL: `0` = X (6 bp del = ref_repeat_bp ± 1), `1` = Y (ref_repeat_bp + 6 ± 1)
        // - For autosomal STRs: `allele_code = allele_int * 10 + allele_micro` (e.g. `TH01 9.3` -> `93`)
        if loc.is_amel {
            let ref_bp = loc.ref_repeat_bp as i32;
            let diff = (obs_bp as i32) - ref_bp;
            if diff.abs() <= 1 {
                *acc.allele_counts[loc.locus_idx].entry(0).or_insert(0) += 1;
                return true;
            } else if (diff - 6).abs() <= 1 {
                *acc.allele_counts[loc.locus_idx].entry(1).or_insert(0) += 1;
                return true;
            }
            return false;
        }

        let mlen = loc.motif_len as i32;
        if mlen == 0 {
            return false;
        }
        let ref_units_bp = (loc.ref_allele_int as i32) * mlen + (loc.ref_allele_micro as i32);
        let total_bp = ref_units_bp + ((obs_bp as i32) - (loc.ref_repeat_bp as i32));
        if total_bp < mlen * 3 || total_bp > mlen * 60 {
            return false;
        }
        let a_int = (total_bp / mlen) as u16;
        let a_micro = (total_bp % mlen) as u16;
        let code = a_int * 10 + a_micro;
        *acc.allele_counts[loc.locus_idx].entry(code).or_insert(0) += 1;
        true
    }
}

#[inline]
fn orient_to_ref_fwd(seq: &[u8], is_rc: bool, out: &mut Vec<u8>) {
    out.clear();
    if !is_rc {
        out.extend(seq.iter().map(|b| b.to_ascii_uppercase()));
    } else {
        out.extend(seq.iter().rev().map(|&b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        }));
    }
}

#[inline]
fn orient_with_qual(seq: &[u8], qual: &[u8], is_rc: bool, out_s: &mut Vec<u8>, out_q: &mut Vec<u8>) {
    orient_to_ref_fwd(seq, is_rc, out_s);
    out_q.clear();
    if !is_rc {
        out_q.extend_from_slice(qual);
    } else {
        out_q.extend(qual.iter().rev().copied());
    }
    if out_q.len() < out_s.len() {
        out_q.resize(out_s.len(), b'I');
    }
}

/// Stitch two `+`-oriented overlapping PE mates (`left_s`, `right_s`) into a single consensus fragment
/// when they share an exact/near-exact `>= 15 bp` overlap (`<= 1` mismatch in 15 bp).
fn stitch_overlapping_pair(
    left_s: &[u8],
    left_q: &[u8],
    right_s: &[u8],
    right_q: &[u8],
) -> Option<Vec<u8>> {
    const MIN_OV: usize = 15;
    if left_s.len() < MIN_OV || right_s.len() < MIN_OV {
        return None;
    }
    let max_ov = left_s.len().min(right_s.len());
    let mut best_ov: Option<usize> = None;
    // Try longest overlap down to MIN_OV (require <= 5% mismatch)
    for ov in (MIN_OV..=max_ov).rev() {
        let l_off = left_s.len() - ov;
        let max_mm = (ov / 20).max(1);
        let mut mm = 0usize;
        for i in 0..ov {
            if left_s[l_off + i] != right_s[i] {
                mm += 1;
                if mm > max_mm {
                    break;
                }
            }
        }
        if mm <= max_mm {
            best_ov = Some(ov);
            break;
        }
    }
    let ov = best_ov?;
    let l_off = left_s.len() - ov;
    let total_len = l_off + right_s.len();
    let mut out = Vec::with_capacity(total_len);
    out.extend_from_slice(&left_s[..l_off]);
    for i in 0..ov {
        let lb = left_s[l_off + i];
        let rb = right_s[i];
        if lb == rb || left_q[l_off + i] >= right_q[i] {
            out.push(lb);
        } else {
            out.push(rb);
        }
    }
    out.extend_from_slice(&right_s[ov..]);
    Some(out)
}

/// Find the 12-bp 2-bit packed anchor inside `seq` with `<= max_mm` mismatches (LSB-first 2-bit).
fn find_anchor_2bit(seq: &[u8], anchor_2bit: u64, anchor_len: usize, max_mm: u32) -> Option<usize> {
    if seq.len() < anchor_len || anchor_len == 0 || anchor_len > 32 {
        return None;
    }
    let mask = if anchor_len == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * anchor_len)) - 1
    };
    let mut best_pos: Option<usize> = None;
    let mut best_mm = max_mm + 1;

    for pos in 0..=(seq.len() - anchor_len) {
        let mut code = 0u64;
        let mut n_cnt = 0u32;
        for i in 0..anchor_len {
            let v = base_to_2bit(seq[pos + i]);
            if v >= 4 {
                n_cnt += 1;
                if n_cnt > max_mm {
                    break;
                }
            } else {
                code |= (v as u64) << (2 * i);
            }
        }
        if n_cnt > max_mm {
            continue;
        }
        let xor = (code ^ anchor_2bit) & mask;
        let diff_bits = (xor | (xor >> 1)) & 0x5555_5555_5555_5555u64;
        let mm = diff_bits.count_ones() + n_cnt;
        if mm < best_mm {
            best_mm = mm;
            best_pos = Some(pos);
            if mm == 0 {
                return best_pos;
            }
        }
    }
    if best_mm <= max_mm {
        best_pos
    } else {
        None
    }
}

/// Format an encoded allele code (`int*10 + micro`, or `0=X`/`1=Y` for AMEL).
pub fn format_str_allele(code: u16, is_amel: bool) -> String {
    if is_amel {
        return if code == 0 {
            "X".to_owned()
        } else {
            "Y".to_owned()
        };
    }
    let a_int = code / 10;
    let a_micro = code % 10;
    if a_micro == 0 {
        format!("{a_int}")
    } else {
        format!("{a_int}.{a_micro}")
    }
}

pub fn parse_str_allele(s: &str, is_amel: bool) -> Option<u16> {
    let t = s.trim();
    if is_amel {
        return match t.to_ascii_uppercase().as_str() {
            "X" => Some(0),
            "Y" => Some(1),
            _ => None,
        };
    }
    if let Some((i_s, m_s)) = t.split_once('.') {
        let a_int: u16 = i_s.parse().ok()?;
        let a_micro: u16 = m_s.parse().ok()?;
        Some(a_int * 10 + a_micro)
    } else {
        let a_int: u16 = t.parse().ok()?;
        Some(a_int * 10)
    }
}

/// Deterministic per-worker / merged spanning-read histogram accumulator across the 18 STR loci.
#[derive(Clone, Debug, Default)]
pub struct StrAccum {
    pub allele_counts: Vec<FxHashMap<u16, u32>>,
    pub max_frag_len: Vec<u16>,
}

impl StrAccum {
    pub fn new(num_loci: usize) -> Self {
        Self {
            allele_counts: vec![FxHashMap::default(); num_loci],
            max_frag_len: vec![0u16; num_loci],
        }
    }

    pub fn merge_from(&mut self, other: &Self) {
        for (dst, src) in self.allele_counts.iter_mut().zip(&other.allele_counts) {
            for (&code, &cnt) in src {
                *dst.entry(code).or_insert(0) += cnt;
            }
        }
        for (dm, &sm) in self.max_frag_len.iter_mut().zip(&other.max_frag_len) {
            if sm > *dm {
                *dm = sm;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct StrLocusCall {
    pub name: String,
    pub chrom: String,
    pub call_str: String,
    pub allele1: String,
    pub allele2: String,
    pub extra_alleles: String,
    pub spanning_reads: u32,
    pub support_a1: u32,
    pub support_a2: u32,
    pub max_spanable_allele: String,
    pub status: &'static str,
    pub histogram: String,
}

#[derive(Clone, Debug)]
pub struct StrProfileReport {
    pub calls: Vec<StrLocusCall>,
    pub loci_called: usize,
    pub total_spanning_reads: u64,
    pub multi_allelic_loci: usize,
    pub amel_call: String,
}

/// Stutter-aware ML diploid & 3+-allele mixture caller across all 18 forensic STR loci.
pub fn call_str_genotypes(index: &StrProfilerIndex, acc: &StrAccum) -> StrProfileReport {
    const P_MAIN: f64 = 0.90;
    const P_STUTTER_M1: f64 = 0.08;
    const P_STUTTER_P1: f64 = 0.015;
    const P_OTHER: f64 = 0.005;

    let mut calls = Vec::with_capacity(index.loci.len());
    let mut loci_called = 0usize;
    let mut total_spanning = 0u64;
    let mut multi_allelic_loci = 0usize;
    let mut amel_call = "Uncalled".to_owned();

    for loc in &index.loci {
        let counts = &acc.allele_counts[loc.locus_idx];
        let mut hist: Vec<(u16, u32)> = counts.iter().map(|(&k, &v)| (k, v)).collect();
        hist.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        let total: u32 = hist.iter().map(|&(_, c)| c).sum();
        total_spanning += total as u64;

        let hist_str = if hist.is_empty() {
            ".".to_owned()
        } else {
            hist.iter()
                .map(|&(k, c)| format!("{}:{c}", format_str_allele(k, loc.is_amel)))
                .collect::<Vec<_>>()
                .join(",")
        };

        let max_span_str = if loc.is_amel {
            "X,Y".to_owned()
        } else if acc.max_frag_len[loc.locus_idx] > (loc.anchor_len as u16) * 2 && loc.motif_len > 0
        {
            let span_bp = (acc.max_frag_len[loc.locus_idx] as i32) - (loc.anchor_len as i32) * 2;
            let mlen = loc.motif_len as i32;
            let ref_units = (loc.ref_allele_int as i32) * mlen + (loc.ref_allele_micro as i32);
            let max_bp = ref_units + (span_bp - (loc.ref_repeat_bp as i32));
            if max_bp > 0 {
                format!("{}", max_bp / mlen)
            } else {
                "NA".to_owned()
            }
        } else {
            "NA".to_owned()
        };

        if total < 2 {
            calls.push(StrLocusCall {
                name: loc.name.clone(),
                chrom: loc.chrom_name.clone(),
                call_str: "Uncalled".to_owned(),
                allele1: ".".to_owned(),
                allele2: ".".to_owned(),
                extra_alleles: ".".to_owned(),
                spanning_reads: total,
                support_a1: hist.first().map_or(0, |h| h.1),
                support_a2: 0,
                max_spanable_allele: max_span_str,
                status: "Insufficient_Depth",
                histogram: hist_str,
            });
            continue;
        }

        if loc.is_amel {
            let nx = *counts.get(&0).unwrap_or(&0);
            let ny = *counts.get(&1).unwrap_or(&0);
            let (call_s, a1, a2, s1, s2, st) = if nx >= 2 && ny >= 2 {
                ("X,Y".to_owned(), "X".to_owned(), "Y".to_owned(), nx, ny, "Called")
            } else if nx >= 2 && ny == 0 {
                ("X,X".to_owned(), "X".to_owned(), "X".to_owned(), nx, 0, "Called")
            } else if ny >= 2 && nx == 0 {
                ("Y,Y".to_owned(), "Y".to_owned(), "Y".to_owned(), ny, 0, "Called")
            } else if nx >= 1 && ny >= 1 {
                ("X,Y".to_owned(), "X".to_owned(), "Y".to_owned(), nx, ny, "Low_Depth")
            } else {
                ("Uncalled".to_owned(), ".".to_owned(), ".".to_owned(), nx.max(ny), 0, "Insufficient_Depth")
            };
            if st == "Called" || st == "Low_Depth" {
                loci_called += 1;
                amel_call = call_s.clone();
            }
            calls.push(StrLocusCall {
                name: loc.name.clone(),
                chrom: loc.chrom_name.clone(),
                call_str: call_s,
                allele1: a1,
                allele2: a2,
                extra_alleles: ".".to_owned(),
                spanning_reads: total,
                support_a1: s1,
                support_a2: s2,
                max_spanable_allele: max_span_str,
                status: st,
                histogram: hist_str,
            });
            continue;
        }

        // Autosomal STR stutter-aware ML genotype selection over top-6 observed alleles
        let cands: Vec<u16> = hist.iter().take(6).map(|&(k, _)| k).collect();
        let prob_from = |obs: u16, true_a: u16| -> f64 {
            if obs == true_a {
                P_MAIN
            } else if obs + 10 == true_a {
                P_STUTTER_M1
            } else if obs == true_a + 10 {
                P_STUTTER_P1
            } else {
                P_OTHER
            }
        };

        let mut best_gt = (cands[0], cands[0]);
        let mut best_ll = f64::NEG_INFINITY;
        for (i, &a) in cands.iter().enumerate() {
            for &b in &cands[i..] {
                let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
                let mut ll = 0.0f64;
                for &(obs, cnt) in &hist {
                    let p = if lo == hi {
                        prob_from(obs, lo)
                    } else {
                        0.5 * prob_from(obs, lo) + 0.5 * prob_from(obs, hi)
                    };
                    ll += (cnt as f64) * p.max(1e-6).ln();
                }
                // Mild parsimony penalty (BIC-like) so a single stutter read doesn't split a homozygote
                if lo != hi {
                    ll -= 1.5;
                }
                if ll > best_ll {
                    best_ll = ll;
                    best_gt = (lo, hi);
                }
            }
        }

        let (mut a1_c, mut a2_c) = best_gt;

        // Check for genuine additional alleles above stutter expectation
        let mut extra_codes: Vec<(u16, u32)> = Vec::new();
        for &(obs, cnt) in &hist {
            if obs == a1_c || obs == a2_c {
                continue;
            }
            let exp_stutter = if obs + 10 == a1_c || obs + 10 == a2_c {
                ((total as f64) * 0.10).ceil() as u32
            } else {
                1
            };
            if cnt >= 2 && cnt > exp_stutter * 2 && (cnt as f64) / (total as f64) >= 0.10 {
                extra_codes.push((obs, cnt));
            }
        }

        // If the diploid balanced-0.5/0.5 model collapsed an imbalanced 2-allele het (e.g., long-allele
        // dropout) to homozygous `a1_c == a2_c`, promote the strongest non-stutter extra allele into
        // `a2_c` rather than misreporting `"A,A,B"` as a 3-allele `MultiAllelic_Mixture`.
        if a1_c == a2_c && !extra_codes.is_empty() {
            let (promoted, _) = extra_codes.remove(0);
            if promoted < a1_c {
                a2_c = a1_c;
                a1_c = promoted;
            } else {
                a2_c = promoted;
            }
            // Re-filter remaining extras in case one is minus-1 stutter of the newly promoted allele
            let stutter_cap = (((total as f64) * 0.10).ceil() as u32) * 2;
            extra_codes.retain(|&(obs, cnt)| obs + 10 != promoted || cnt > stutter_cap);
        }

        let s1 = *counts.get(&a1_c).unwrap_or(&0);
        let s2 = if a1_c == a2_c {
            0
        } else {
            *counts.get(&a2_c).unwrap_or(&0)
        };
        let extras: Vec<String> = extra_codes
            .iter()
            .map(|&(obs, _)| format_str_allele(obs, false))
            .collect();

        // Only flag `MultiAllelic_Mixture` when >= 3 distinct non-stutter alleles are present
        let is_multi = a1_c != a2_c && !extras.is_empty();
        if is_multi {
            multi_allelic_loci += 1;
        }
        let a1_s = format_str_allele(a1_c, false);
        let a2_s = format_str_allele(a2_c, false);
        let call_str = if is_multi {
            format!("{a1_s},{a2_s},{}", extras.join(","))
        } else if a1_c == a2_c {
            format!("{a1_s},{a1_s}")
        } else {
            format!("{a1_s},{a2_s}")
        };
        let status = if is_multi {
            "MultiAllelic_Mixture"
        } else if total >= 5 {
            "Called"
        } else {
            "Low_Depth"
        };
        loci_called += 1;

        calls.push(StrLocusCall {
            name: loc.name.clone(),
            chrom: loc.chrom_name.clone(),
            call_str,
            allele1: a1_s,
            allele2: a2_s,
            extra_alleles: if extras.is_empty() {
                ".".to_owned()
            } else {
                extras.join(",")
            },
            spanning_reads: total,
            support_a1: s1,
            support_a2: s2,
            max_spanable_allele: max_span_str,
            status,
            histogram: hist_str,
        });
    }

    StrProfileReport {
        calls,
        loci_called,
        total_spanning_reads: total_spanning,
        multi_allelic_loci,
        amel_call,
    }
}

/// Write `<prefix>.str.tsv` forensic 18-locus STR report.
pub fn write_str_tsv(path: &Path, sample_name: &str, rep: &StrProfileReport) -> Result<()> {
    let f = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut w = BufWriter::new(f);
    writeln!(w, "#Sample\t{sample_name}")?;
    writeln!(
        w,
        "#Loci_Called\t{}/{} | Spanning_Reads={} | AMEL={} | MultiAllelic_Loci={}",
        rep.loci_called,
        rep.calls.len(),
        rep.total_spanning_reads,
        rep.amel_call,
        rep.multi_allelic_loci
    )?;
    writeln!(
        w,
        "Locus\tChrom\tCall\tAllele1\tAllele2\tExtra_Alleles\tSpanning_Reads\tSupport_A1\tSupport_A2\tMax_Spanable_Allele\tStatus\tAllele_Histogram"
    )?;
    for c in &rep.calls {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.name,
            c.chrom,
            c.call_str,
            c.allele1,
            c.allele2,
            c.extra_alleles,
            c.spanning_reads,
            c.support_a1,
            c.support_a2,
            c.max_spanable_allele,
            c.status,
            c.histogram
        )?;
    }
    w.flush()?;
    Ok(())
}

/// One ranked Cellosaurus/ATCC STR database similarity hit.
#[derive(Clone, Debug)]
pub struct StrDbMatch {
    pub cell_line: String,
    pub tanabe_score: f64,
    pub loci_compared: usize,
}

/// Pool raw spanning-read STR histograms across multiple `.str.tsv` libraries (`drongo str-merge`)
/// and re-call stutter-aware diploid/mixture genotypes on the pooled reads (plus optional Tanabe `--str-db` match).
pub fn run_str_merge(
    didx: &MmapDidx,
    str_tsvs: &[PathBuf],
    out_path: &Path,
    sample_name: &str,
    str_db_path: Option<&Path>,
) -> Result<(StrProfileReport, Vec<StrDbMatch>)> {
    let idx = StrProfilerIndex::from_didx(didx);
    let name_to_li: FxHashMap<&str, usize> = idx
        .loci
        .iter()
        .map(|l| (l.name.as_str(), l.locus_idx))
        .collect();
    let mut pooled = StrAccum::new(idx.loci.len());
    let mut max_spanable_by_locus: Vec<Option<u32>> = vec![None; idx.loci.len()];

    for p in str_tsvs {
        let f = File::open(p).map_err(|e| DrongoError::io_path(p, e))?;
        let br = BufReader::new(f);
        for line in br.lines().map_while(std::result::Result::ok) {
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') || s.starts_with("Locus\t") {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() < 12 {
                continue;
            }
            let Some(&li) = name_to_li.get(cols[0]) else {
                continue;
            };
            let is_amel = idx.loci[li].is_amel;
            if !is_amel {
                let ms_tok = cols[9].trim();
                if ms_tok != "NA" {
                    if let Ok(v) = ms_tok.parse::<u32>() {
                        max_spanable_by_locus[li] =
                            Some(max_spanable_by_locus[li].map_or(v, |prev| prev.max(v)));
                    }
                }
            }
            if cols[11] != "." {
                for tok in cols[11].split(',') {
                    if let Some((al_s, cnt_s)) = tok.split_once(':') {
                        if let (Some(code), Ok(cnt)) =
                            (parse_str_allele(al_s, is_amel), cnt_s.parse::<u32>())
                        {
                            *pooled.allele_counts[li].entry(code).or_insert(0) += cnt;
                        }
                    }
                }
            }
        }
    }

    let mut rep = call_str_genotypes(&idx, &pooled);
    for (call, &mx_opt) in rep.calls.iter_mut().zip(max_spanable_by_locus.iter()) {
        if let Some(mx) = mx_opt {
            call.max_spanable_allele = mx.to_string();
        }
    }
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    write_str_tsv(out_path, sample_name, &rep)?;

    let mut db_matches = Vec::new();
    if let Some(dbp) = str_db_path {
        db_matches = match_against_str_db(&rep, dbp)?;
    }
    Ok((rep, db_matches))
}

/// Optional CLASTR/ATCC Tanabe similarity score (`2 * shared / (q + r)`) against a user TSV (`CellLine\tLocus1\tLocus2...`).
pub fn match_against_str_db(
    rep: &StrProfileReport,
    db_path: &Path,
) -> Result<Vec<StrDbMatch>> {
    let f = File::open(db_path).map_err(|e| DrongoError::io_path(db_path, e))?;
    let mut br = BufReader::new(f);
    let mut hdr_line = String::new();
    while br.read_line(&mut hdr_line)? > 0 {
        let s = hdr_line.trim();
        if !s.is_empty() && !s.starts_with('#') {
            break;
        }
        hdr_line.clear();
    }
    let headers: Vec<String> = hdr_line
        .trim()
        .split('\t')
        .map(|s| s.trim().to_ascii_uppercase())
        .collect();
    if headers.len() < 2 {
        return Ok(Vec::new());
    }

    let mut query_by_locus: FxHashMap<String, Vec<String>> = FxHashMap::default();
    for c in &rep.calls {
        if c.status == "Insufficient_Depth" || c.call_str == "Uncalled" {
            continue;
        }
        let mut als: Vec<String> = c
            .call_str
            .split(',')
            .map(|x| x.trim().to_ascii_uppercase())
            .filter(|x| !x.is_empty() && x != ".")
            .collect();
        als.sort_unstable();
        als.dedup();
        query_by_locus.insert(c.name.to_ascii_uppercase(), als);
    }

    let mut matches: Vec<StrDbMatch> = Vec::new();
    let mut line = String::new();
    while br.read_line(&mut line)? > 0 {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() >= 2 {
            let line_name = cols[0].trim().to_owned();
            let mut shared = 0usize;
            let mut q_tot = 0usize;
            let mut r_tot = 0usize;
            let mut loci_cmp = 0usize;
            for (ci, h) in headers.iter().enumerate().skip(1) {
                let Some(q_als) = query_by_locus.get(h) else {
                    continue;
                };
                let Some(r_str) = cols.get(ci) else {
                    continue;
                };
                let mut r_als: Vec<String> = r_str
                    .split([',', '/', ' '])
                    .map(|x| x.trim().to_ascii_uppercase())
                    .filter(|x| !x.is_empty() && x != "." && x != "NA")
                    .collect();
                if r_als.is_empty() {
                    continue;
                }
                r_als.sort_unstable();
                r_als.dedup();
                loci_cmp += 1;
                q_tot += q_als.len();
                r_tot += r_als.len();
                for a in q_als {
                    if r_als.contains(a) {
                        shared += 1;
                    }
                }
            }
            if loci_cmp >= 4 && (q_tot + r_tot) > 0 {
                let tanabe = (2.0 * (shared as f64)) / ((q_tot + r_tot) as f64);
                matches.push(StrDbMatch {
                    cell_line: line_name,
                    tanabe_score: tanabe,
                    loci_compared: loci_cmp,
                });
            }
        }
        line.clear();
    }
    matches.sort_unstable_by(|a, b| {
        b.tanabe_score
            .total_cmp(&a.tanabe_score)
            .then_with(|| a.cell_line.cmp(&b.cell_line))
    });
    matches.truncate(10);
    Ok(matches)
}

/// Helper to inspect whether a `.didx` has `StrLocusRecord`s embedded.
pub fn didx_str_locus_count(didx: &MmapDidx) -> usize {
    let _: &[StrLocusRecord] = didx.str_loci();
    didx.str_loci().len()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_str_microvariant_and_stutter_calling() {
        // Synthesize TH01 (motif=4, ref 7 -> 28 bp) with het 6 / 9.3 + 1 stutter read on 8.3
        let loc = StrLocusInfo {
            locus_idx: 0,
            name: "TH01".to_owned(),
            chrom_name: "chr11".to_owned(),
            chrom_id: 0,
            repeat_start: 1000,
            repeat_end: 1028,
            ref_repeat_bp: 28,
            motif_len: 4,
            anchor_len: 12,
            left_anchor_2bit: 0,
            right_anchor_2bit: 0,
            ref_allele_int: 7,
            ref_allele_micro: 0,
            is_amel: false,
        };
        let idx = StrProfilerIndex {
            loci: vec![loc],
            chrom_loci: vec![vec![0]],
            amely_chrom: None,
        };
        let mut acc = StrAccum::new(1);
        acc.max_frag_len[0] = 150;
        acc.allele_counts[0].insert(60, 12); // allele 6 (12 reads)
        acc.allele_counts[0].insert(93, 11); // allele 9.3 (11 reads)
        acc.allele_counts[0].insert(83, 1); // -1 stutter of 9.3
        let rep = call_str_genotypes(&idx, &acc);
        assert_eq!(rep.loci_called, 1);
        assert_eq!(rep.calls[0].call_str, "6,9.3");
        assert_eq!(rep.calls[0].status, "Called");
        assert_eq!(rep.multi_allelic_loci, 0);

        // Add a genuine 3rd allele (8 reads of allele 8) -> MUST flag MultiAllelic_Mixture!
        acc.allele_counts[0].insert(80, 8);
        let rep_mix = call_str_genotypes(&idx, &acc);
        assert_eq!(rep_mix.calls[0].status, "MultiAllelic_Mixture");
        assert_eq!(rep_mix.multi_allelic_loci, 1);

        // Imbalanced 2-allele het (length dropout) must promote minor allele into `a2` rather than
        // calling `"10,10,14"` `MultiAllelic_Mixture`!
        for &(pairs, exp_call, exp_s1, exp_s2) in &[
            (&[(100u16, 88u32), (140, 12)][..], "10,14", 88u32, 12u32),
            (&[(140, 25), (150, 75)][..], "14,15", 25, 75),
            (&[(120, 22), (180, 3)][..], "12,18", 22, 3),
        ] {
            let mut imb = StrAccum::new(1);
            imb.max_frag_len[0] = 150;
            for &(k, v) in pairs {
                imb.allele_counts[0].insert(k, v);
            }
            let r = call_str_genotypes(&idx, &imb);
            assert_eq!(r.calls[0].call_str, exp_call);
            assert_eq!(r.calls[0].status, "Called");
            assert_eq!(r.calls[0].extra_alleles, ".");
            assert_eq!(r.calls[0].support_a1, exp_s1);
            assert_eq!(r.calls[0].support_a2, exp_s2);
            assert_eq!(r.multi_allelic_loci, 0);
        }

        // Imbalanced 3-allele mixture (even if ML picks hom 10,10) must promote 14 and still flag 18!
        let mut tri = StrAccum::new(1);
        tri.max_frag_len[0] = 150;
        tri.allele_counts[0].insert(100, 74);
        tri.allele_counts[0].insert(140, 13);
        tri.allele_counts[0].insert(180, 13);
        let r_tri = call_str_genotypes(&idx, &tri);
        assert_eq!(r_tri.calls[0].call_str, "10,14,18");
        assert_eq!(r_tri.calls[0].status, "MultiAllelic_Mixture");
        assert_eq!(r_tri.multi_allelic_loci, 1);
        assert_eq!(rep_mix.multi_allelic_loci, 1);
    }

    #[test]
    fn test_pe_stitching_extends_str_span() {
        let frag = b"ACGTACGTACGTTTTTGGGGCCCCAAAATTTTGGGGCCCCAAAACGTACGTACGT";
        let left = &frag[..36];
        let right = &frag[18..];
        let q_l = vec![b'I'; left.len()];
        let q_r = vec![b'I'; right.len()];
        let stitched = stitch_overlapping_pair(left, &q_l, right, &q_r).unwrap();
        assert_eq!(stitched.as_slice(), frag);
    }

    #[test]
    fn test_str_merge_preserves_max_spanable_allele() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("chr11_merge.fa");
        let didx_path = dir.path().join("chr11_merge.didx");
        let bases = *b"ACGT";
        let mut chr11 = Vec::with_capacity(2_200_000);
        let mut st = 0x1234_5678_9ABC_DEF0u64;
        for _ in 0..2_200_000 {
            st = drongo_index::seq::mix64(st);
            chr11.push(bases[(st & 3) as usize]);
        }
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr11").unwrap();
            f.write_all(&chr11).unwrap();
            writeln!(f).unwrap();
        }
        drongo_index::build_didx_from_files(
            &fa_path,
            None,
            None,
            &didx_path,
            &drongo_index::IndexBuildConfig {
                embed_grch38_metadata: true,
                ..drongo_index::IndexBuildConfig::default()
            },
        )
        .unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();
        let t1 = dir.path().join("lib1.str.tsv");
        let t2 = dir.path().join("lib2.str.tsv");
        let t3 = dir.path().join("lib3.str.tsv");
        let tm = dir.path().join("merged.str.tsv");
        std::fs::write(
            &t1,
            "#Sample\tL1\nLocus\tChrom\tCall\tAllele1\tAllele2\tExtra_Alleles\tSpanning_Reads\tSupport_A1\tSupport_A2\tMax_Spanable_Allele\tStatus\tAllele_Histogram\nTH01\tchr11\t6,6\t6\t6\t.\t5\t5\t0\t42\tCalled\t6:5\n",
        )
        .unwrap();
        std::fs::write(
            &t2,
            "#Sample\tL2\nLocus\tChrom\tCall\tAllele1\tAllele2\tExtra_Alleles\tSpanning_Reads\tSupport_A1\tSupport_A2\tMax_Spanable_Allele\tStatus\tAllele_Histogram\nTH01\tchr11\t9.3,9.3\t9.3\t9.3\t.\t5\t5\t0\t48\tCalled\t9.3:5\n",
        )
        .unwrap();
        std::fs::write(
            &t3,
            "#Sample\tL3\nLocus\tChrom\tCall\tAllele1\tAllele2\tExtra_Alleles\tSpanning_Reads\tSupport_A1\tSupport_A2\tMax_Spanable_Allele\tStatus\tAllele_Histogram\nTH01\tchr11\tUncalled\t.\t.\t.\t0\t0\t0\tNA\tInsufficient_Depth\t.\n",
        )
        .unwrap();
        let (rep_m, _) = run_str_merge(&didx, &[t1, t2, t3], &tm, "MERGED", None).unwrap();
        let th01 = rep_m.calls.iter().find(|c| c.name == "TH01").unwrap();
        assert_eq!(th01.call_str, "6,9.3");
        assert_eq!(th01.max_spanable_allele, "48");
        let txt = std::fs::read_to_string(&tm).unwrap();
        assert!(txt.contains("TH01\tchr11\t6,9.3\t6\t9.3\t.\t10\t5\t5\t48\tCalled"));
    }
}
