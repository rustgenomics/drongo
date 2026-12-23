//! Wave-parallel, bounded-RAM, bit-for-bit deterministic single-pass 3D chromatin profiling
//! pipeline (`--assay hic | microc | hichip`):
//! - Wave-0 adapter / NovaSeq poly-G / dovetail profiling + double-buffered parallel FASTQ reading
//! - Single-pass chimeric split-read alignment & 4DN walk resolution (`5unique`/`5any`/`all`/`mask`)
//! - Bounded-RAM Pass-1 exact-5' gating for zero-duplicate-bias tracked SNPs, WASP allele tags,
//!   accessible variants, and 18-locus forensic STRs
//! - External k-way merge sort (`HicContactSorter`, flat RAM even on 1B-pair Micro-C) + `O(1)`
//!   bucketed `±wobble` bp non-transitive greedy 2D dedup -> 4 MiB parallel BGZF `.pairs.gz`
//! - Streaming `.hic_qc.tsv`, `.ps_curve.tsv`, `.trans_hubs.tsv`, 1D HiChIP `.bw`/FRiP/TSS,
//!   streaming DNA sex & CNV/LOH/HomDel/ecDNA (zero `UniqueFragment` materialization for Hi-C/Micro-C),
//!   DepMap authentication + Loris-compatible `.fp_sites.tsv.gz`, 17-cassette vector screen, and `.qc.tsv`.

use crate::ann::{bind_ann_to_didx, MmapAnn};
use crate::asca::{call_asca, write_asca_tsv_gz, AscaConfig};
use crate::chromatin_qc::{
    compute_signal_qc, compute_tss_enrichment, count_blacklist_fragments,
    count_fragments_in_windows, find_internal_enriched_windows, load_peaks_bed,
    write_unified_qc_tsv, ChromatinQcReport, EnrichedWindow, InsertSizeQc,
};
use crate::cnv::{
    call_dna_cnv, call_dna_cnv_from_bins, is_haploid_chrx_sex, write_cnv_reports, CnvConfig,
};
use crate::fingerprint::{
    authenticate_panel_with_sex, authenticate_sample_with_sex, builtin_depmap_panel,
    infer_dna_sex_from_100k_bins, write_fingerprint_tsv, write_fp_sites_tsv_gz,
    write_fp_sites_tsv_gz_for_panel, AssayProfile, FingerprintConfig, SiteObsEvent,
    TrackedSiteCounts, TrackedSiteIndex,
};
use crate::hic_dedup::{
    merge_anchor_allele, HicContact, HicContactSorter, HicWobbleDeduper, PairsGzWriter,
    PairsShardWriter, Pass1ExactPairGate, ALLELE_NONE,
};
use crate::hic_qc::{write_hic_qc_reports, BaitIntervalIndex, HicQcAccum, HicQcReport};
use crate::hic_sv::{write_trans_hubs_tsv, TransSvMatrix};
use crate::microbial::{
    build_microbial_screen, builtin_microbial_panel, builtin_microbial_screen, summarize_microbial,
    write_microbial_tsv, MicrobialAccum, MicrobialScreenIndex, SpikeInSpecies,
};
use crate::pipeline::{ProfileConfig, ProfileOutputs};
use crate::str_profiler::{call_str_genotypes, write_str_tsv, StrAccum, StrProfilerIndex};
use crate::tracks::{
    build_bedgraph_tracks, write_bedgraph_gz, write_bigwig_track, TrackNormMode,
};
use crate::variants::{
    call_accessible_variants, call_accessible_variants_with_streaming_dp,
    collect_paired_var_obs_with_buf, collect_single_var_obs_with_buf, write_variant_outputs,
    VarObsEvent, VariantCallConfig, VariantPileup, VariantTargetIndex,
};
use crate::{DrongoError, Result};
use drongo_align::{
    align_hic_pair, align_hic_single, compute_paired_trim, compute_single_trim,
    probe_adapter_profile_paired, probe_adapter_profile_single, single_fragment_key, AlignScratch,
    AssayPreset, FastqReader, HicAlignScratch, LibraryComplexity, PairedFastqReader,
    PairedQualChunk, QualFastqChunk, SePairPosMode, Tn5ShiftMode, UmiMode, UniqueFragment,
    DEFAULT_CHUNK_SIZE,
};
use drongo_index::seq::mix64;
use drongo_index::MmapDidx;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::path::PathBuf;
use std::sync::mpsc;
use std::time::Instant;

#[derive(Default)]
struct NativeHicSpikeInAcc {
    mapped_pairs: u64,
    unique_keys: FxHashSet<u64>,
}

/// Deferred STR observation from Pass 1 (emitted only on the ~0.0001% of pairs overlapping 18 loci)
/// so Pass-1 exact-5' dedup gating prevents PCR-duplicate STR inflation.
struct HicStrEvent {
    contact_local_idx: u32,
    locus_idx: usize,
    allele_code: u16,
    max_len: u16,
}

/// Unligated single-segment nuclear alignment from single-end Hi-C / Micro-C (e.g. Ultima UG 100),
/// carried into Pass-1 dedup so unligated reads still contribute to DNA sex, CNV bins, and DepMap SNPs.
struct SeLinearRead {
    chrom_id: u16,
    start: u32,
    end: u32,
    mapq: u8,
    dedup_key: u64,
}

struct HicChunkResult {
    total_pairs: u64,
    mapped_pairs: u64,
    adapter_trimmed: u64,
    polyg_trimmed: u64,
    hic_qc: HicQcAccum,
    /// Emitted nuclear contacts paired with whether each is the primary (`sub_idx == 0`) contact of a pair.
    contacts: Vec<(HicContact, bool)>,
    /// Native `.didx` spike-in hits `(chrom_id, dedup_key)`.
    spikein_hits: Vec<(u16, u64)>,
    /// Primary-contact-indexed tracked-site observations (with WASP verification on clip-stripped segments).
    site_events: Vec<SiteObsEvent>,
    /// Primary-contact-indexed SNV/indel observations on clip-stripped segments.
    var_events: Vec<VarObsEvent>,
    /// Primary-contact-indexed STR observations.
    str_events: Vec<HicStrEvent>,
    /// Single-end unligated linear nuclear reads (empty in PE mode).
    se_linear_reads: Vec<SeLinearRead>,
    /// Tracked-site observations indexed by `se_linear_reads` (empty in PE mode).
    se_site_events: Vec<SiteObsEvent>,
    microbial_acc: MicrobialAccum,
}

/// Deduplicate overlapping tracked-SNP observations from both mates of a primary Hi-C contact,
/// requiring allele agreement and ANDing `wasp_pass` so a WASP failure on either mate is honored.
fn merge_hic_overlapping_site_events(
    ev1s: &[SiteObsEvent],
    ev2s: &[SiteObsEvent],
    out: &mut Vec<SiteObsEvent>,
) {
    for ev1 in ev1s {
        if let Some(ev2) = ev2s.iter().find(|e| e.site_idx == ev1.site_idx) {
            if ev1.is_alt == ev2.is_alt {
                let mut merged = *ev1;
                merged.wasp_pass = ev1.wasp_pass && ev2.wasp_pass;
                out.push(merged);
            }
        } else {
            out.push(*ev1);
        }
    }
    for ev2 in ev2s {
        if !ev1s.iter().any(|e| e.site_idx == ev2.site_idx) {
            out.push(*ev2);
        }
    }
}

/// Collect variant observations for both mates of a primary Hi-C contact, collapsing overlapping
/// same-chromosome FR mates via [`collect_paired_var_obs_with_buf`] to prevent double-counting.
#[allow(clippy::too_many_arguments)]
fn collect_hic_pair_var_obs(
    didx: &MmapDidx,
    vt: &VariantTargetIndex<'_>,
    contact_local_idx: u32,
    sub_aln1: &drongo_align::ReadAlignment,
    sub_s1: &[u8],
    sub_q1: &[u8],
    c1_is_chrm: bool,
    sub_aln2: &drongo_align::ReadAlignment,
    sub_s2: &[u8],
    sub_q2: &[u8],
    c2_is_chrm: bool,
    var_ref_buf: &mut Vec<u8>,
    out: &mut Vec<VarObsEvent>,
) {
    let ok1 = sub_aln1.mapq >= 20 && !c1_is_chrm;
    let ok2 = sub_aln2.mapq >= 20 && !c2_is_chrm;
    let same_chrom_overlap = ok1
        && ok2
        && sub_aln1.chrom_id == sub_aln2.chrom_id
        && sub_aln1.pos_0based.max(sub_aln2.pos_0based)
            < sub_aln1.end_0based().min(sub_aln2.end_0based());
    if same_chrom_overlap {
        collect_paired_var_obs_with_buf(
            didx,
            vt,
            contact_local_idx,
            sub_aln1,
            sub_s1,
            sub_q1,
            sub_aln2,
            sub_s2,
            sub_q2,
            sub_aln1.mapq.min(sub_aln2.mapq),
            !sub_aln1.is_rc,
            var_ref_buf,
            out,
        );
    } else {
        if ok1 {
            collect_single_var_obs_with_buf(
                didx,
                vt,
                contact_local_idx,
                sub_aln1,
                sub_s1,
                sub_q1,
                var_ref_buf,
                out,
            );
        }
        if ok2 {
            collect_single_var_obs_with_buf(
                didx,
                vt,
                contact_local_idx,
                sub_aln2,
                sub_s2,
                sub_q2,
                var_ref_buf,
                out,
            );
        }
    }
}

/// Fine-grained Rayon sub-chunk size so every 4-chunk wave produces 64 balanced tasks (saturating 16+ cores).
const HIC_SUB_CHUNK: usize = 512;

#[allow(clippy::too_many_arguments)]
fn process_hic_subchunk(
    chunk: &PairedQualChunk,
    start: usize,
    end: usize,
    base_pair_idx: u64,
    didx: &MmapDidx,
    adp: &drongo_align::AdapterProfile,
    cfg: &ProfileConfig,
    tracked: Option<&TrackedSiteIndex>,
    var_target: Option<&VariantTargetIndex>,
    microbial: Option<&MicrobialScreenIndex<'_>>,
    str_idx: &StrProfilerIndex,
    num_taxa: usize,
    hic_scratch: &mut HicAlignScratch,
    wasp_scratch: &mut AlignScratch,
    var_ref_buf: &mut Vec<u8>,
    tmp_ev1: &mut Vec<SiteObsEvent>,
    tmp_ev2: &mut Vec<SiteObsEvent>,
    tmp_str: &mut StrAccum,
) -> HicChunkResult {
    let n = end - start;
    let mut res = HicChunkResult {
        total_pairs: n as u64,
        mapped_pairs: 0,
        adapter_trimmed: 0,
        polyg_trimmed: 0,
        hic_qc: HicQcAccum::new(),
        contacts: Vec::with_capacity(n),
        spikein_hits: Vec::new(),
        site_events: Vec::new(),
        var_events: Vec::new(),
        str_events: Vec::new(),
        se_linear_reads: Vec::new(),
        se_site_events: Vec::new(),
        microbial_acc: MicrobialAccum::new(num_taxa),
    };
    let chroms = didx.chroms();

    for i in start..end {
        let r1_raw = chunk.r1.seq(i);
        let r2_raw = chunk.r2.seq(i);
        let q1_raw = chunk.r1.qual(i);
        let q2_raw = chunk.r2.qual(i);
        let (s1, q1, s2, q2) = if cfg.enable_adapter_trim {
            let tr = compute_paired_trim(r1_raw, r2_raw, adp);
            if tr.trimmed_adapter || tr.trimmed_dovetail {
                res.adapter_trimmed += 1;
            }
            if tr.trimmed_polyg {
                res.polyg_trimmed += 1;
            }
            (
                &r1_raw[..tr.r1_len],
                &q1_raw[..tr.r1_len.min(q1_raw.len())],
                &r2_raw[..tr.r2_len],
                &q2_raw[..tr.r2_len.min(q2_raw.len())],
            )
        } else {
            (r1_raw, q1_raw, r2_raw, q2_raw)
        };

        let out = align_hic_pair(
            didx,
            s1,
            s2,
            &cfg.align,
            cfg.walks_policy,
            cfg.min_mapq,
            hic_scratch,
        );
        res.hic_qc.record_raw_pair_type(out.qc_pair_type);

        // Screen unmapped mates (`NN` / `NU` / `UN`) for microbial/viral/spike-in/17-cassette vectors
        if out.r1_segs.is_empty() && out.r2_segs.is_empty() {
            if let Some(mic) = microbial {
                mic.screen_unmapped_pair(s1, s2, &mut res.microbial_acc);
            }
            continue;
        } else if out.r1_segs.is_empty() {
            res.mapped_pairs += 1;
            if let Some(mic) = microbial {
                mic.screen_unmapped_pair(s1, &[], &mut res.microbial_acc);
            }
            continue;
        } else if out.r2_segs.is_empty() {
            res.mapped_pairs += 1;
            if let Some(mic) = microbial {
                mic.screen_unmapped_pair(s2, &[], &mut res.microbial_acc);
            }
            continue;
        }
        res.mapped_pairs += 1;

        if out.contacts.is_empty() {
            continue;
        }

        let umi = chunk.r1.umi(i);
        let global_pair_idx = base_pair_idx + (i as u64);
        let mut counted_chrm = false;
        let mut collected_primary_obs = false;

        for (sub_idx, hc) in out.contacts.iter().enumerate() {
            let seg1 = if hc.seg1_from_r1 {
                &out.r1_segs[hc.seg1_idx as usize]
            } else {
                &out.r2_segs[hc.seg1_idx as usize]
            };
            let seg2 = if hc.seg2_from_r1 {
                &out.r1_segs[hc.seg2_idx as usize]
            } else {
                &out.r2_segs[hc.seg2_idx as usize]
            };

            let cid1 = seg1.aln.chrom_id as usize;
            let cid2 = seg2.aln.chrom_id as usize;
            let c1 = &chroms[cid1];
            let c2 = &chroms[cid2];

            // Competitive native `.didx` spike-in counting (never pollutes nuclear `.pairs.gz`)
            if c1.is_spikein() || c2.is_spikein() {
                if c1.is_spikein()
                    && c2.is_spikein()
                    && seg1.aln.mapq.min(seg2.aln.mapq) >= cfg.min_mapq.min(20)
                {
                    let sp_key = mix64(
                        ((cid1 as u64) << 48)
                            ^ ((cid2 as u64) << 32)
                            ^ ((seg1.aligned_5p() as u64) << 16)
                            ^ (seg2.aligned_5p() as u64)
                            ^ umi,
                    );
                    res.spikein_hits.push((cid1 as u16, sp_key));
                }
                continue;
            }

            if c1.is_chrm() || c2.is_chrm() {
                if !counted_chrm {
                    res.hic_qc.chrm_pairs += 1;
                    counted_chrm = true;
                }
                if !cfg.keep_chrm {
                    continue;
                }
            }

            // MAPQ filter for valid contacts (`FiveAny` retains `MU`/`UM`/`MM` regardless of MAPQ)
            if hc.pair_type.is_valid_contact()
                && (seg1.aln.mapq < cfg.min_mapq || seg2.aln.mapq < cfg.min_mapq)
            {
                continue;
            }

            let contact_local_idx = res.contacts.len() as u32;
            let is_primary = !collected_primary_obs;

            // Clip-stripped sub-slices for accurate base-level WASP / variant / STR calling
            let (raw_s1, raw_q1) = if hc.seg1_from_r1 {
                (s1, q1)
            } else {
                (s2, q2)
            };
            let (raw_s2, raw_q2) = if hc.seg2_from_r1 {
                (s1, q1)
            } else {
                (s2, q2)
            };

            let need_sub1 = is_primary || (cfg.emit_allele_pairs && tracked.is_some());
            let mut allele1 = ALLELE_NONE;
            let mut allele2 = ALLELE_NONE;

            if need_sub1 {
                let (sub_s1, sub_q1, sub_aln1) = seg1.subslice_for_downstream(raw_s1, raw_q1);
                let (sub_s2, sub_q2, sub_aln2) = seg2.subslice_for_downstream(raw_s2, raw_q2);

                // Tracked SNPs + WASP allele tags (on clip-stripped segments!)
                if let Some(tr) = tracked {
                    tmp_ev1.clear();
                    tmp_ev2.clear();
                    if sub_aln1.mapq >= 20 && !c1.is_chrm() {
                        let wasp_opt = if cfg.enable_wasp {
                            Some((&cfg.align, &mut *wasp_scratch))
                        } else {
                            None
                        };
                        tr.collect_single_site_events(
                            didx,
                            contact_local_idx,
                            &sub_aln1,
                            sub_s1,
                            sub_q1,
                            20,
                            wasp_opt,
                            tmp_ev1,
                        );
                        for ev in tmp_ev1.iter() {
                            if ev.wasp_pass {
                                allele1 = merge_anchor_allele(allele1, ev.is_alt);
                            }
                        }
                    }
                    if sub_aln2.mapq >= 20 && !c2.is_chrm() {
                        let wasp_opt = if cfg.enable_wasp {
                            Some((&cfg.align, &mut *wasp_scratch))
                        } else {
                            None
                        };
                        tr.collect_single_site_events(
                            didx,
                            contact_local_idx,
                            &sub_aln2,
                            sub_s2,
                            sub_q2,
                            20,
                            wasp_opt,
                            tmp_ev2,
                        );
                        for ev in tmp_ev2.iter() {
                            if ev.wasp_pass {
                                allele2 = merge_anchor_allele(allele2, ev.is_alt);
                            }
                        }
                    }
                    if is_primary {
                        // Avoid double-counting overlapping tracked SNPs on short FR pairs and
                        // AND `wasp_pass` so a WASP failure on either mate is preserved.
                        merge_hic_overlapping_site_events(tmp_ev1, tmp_ev2, &mut res.site_events);
                    }
                }

                // Accessible-region SNV/indel pileup (only on primary contact per read pair;
                // collapses overlapping short FR mates via paired overlap resolution).
                if is_primary {
                    if let Some(vt) = var_target {
                        collect_hic_pair_var_obs(
                            didx,
                            vt,
                            contact_local_idx,
                            &sub_aln1,
                            sub_s1,
                            sub_q1,
                            c1.is_chrm(),
                            &sub_aln2,
                            sub_s2,
                            sub_q2,
                            c2.is_chrm(),
                            var_ref_buf,
                            &mut res.var_events,
                        );
                    }

                    // 18-locus forensic STR profiling (PE stitching on short FR, single-segment otherwise)
                    if cfg.emit_str && !str_idx.is_empty() {
                        if hc.is_short_fr {
                            let pmq = sub_aln1.mapq.min(sub_aln2.mapq);
                            str_idx.observe_paired_fragment(
                                &sub_aln1,
                                sub_s1,
                                sub_q1,
                                &sub_aln2,
                                sub_s2,
                                sub_q2,
                                pmq,
                                tmp_str,
                            );
                        } else {
                            if !c1.is_chrm() {
                                str_idx.observe_single_read(&sub_aln1, sub_s1, tmp_str);
                            }
                            if !c2.is_chrm() {
                                str_idx.observe_single_read(&sub_aln2, sub_s2, tmp_str);
                            }
                        }
                        for (li, map) in tmp_str.allele_counts.iter_mut().enumerate() {
                            if !map.is_empty() {
                                let mlen = tmp_str.max_frag_len[li];
                                for (&code, &cnt) in map.iter() {
                                    for _ in 0..cnt {
                                        res.str_events.push(HicStrEvent {
                                            contact_local_idx,
                                            locus_idx: li,
                                            allele_code: code,
                                            max_len: mlen,
                                        });
                                    }
                                }
                                map.clear();
                                tmp_str.max_frag_len[li] = 0;
                            }
                        }
                    }
                }
            }

            let sort_tie = (((global_pair_idx as u32) & 0x3FFF_FFFF) << 2) | ((sub_idx as u32) & 3);
            let contact = HicContact::new_canonical(
                cid1 as u16,
                seg1.aligned_5p(),
                seg1.aln.is_rc,
                seg1.aln.mapq,
                allele1,
                cid2 as u16,
                seg2.aligned_5p(),
                seg2.aln.is_rc,
                seg2.aln.mapq,
                allele2,
                hc.pair_type,
                hc.is_short_fr,
                umi,
                sort_tie,
            );
            res.contacts.push((contact, is_primary));
            if is_primary {
                collected_primary_obs = true;
            }
        }
    }

    res
}

/// Process a sub-chunk of single-end chimeric Hi-C / Micro-C / HiChIP reads (e.g. Ultima UG 100).
#[allow(clippy::too_many_arguments)]
fn process_hic_subchunk_se(
    chunk: &QualFastqChunk,
    start: usize,
    end: usize,
    base_read_idx: u64,
    didx: &MmapDidx,
    adp: &drongo_align::AdapterProfile,
    cfg: &ProfileConfig,
    tracked: Option<&TrackedSiteIndex>,
    var_target: Option<&VariantTargetIndex>,
    microbial: Option<&MicrobialScreenIndex<'_>>,
    str_idx: &StrProfilerIndex,
    num_taxa: usize,
    hic_scratch: &mut HicAlignScratch,
    wasp_scratch: &mut AlignScratch,
    var_ref_buf: &mut Vec<u8>,
    tmp_ev1: &mut Vec<SiteObsEvent>,
    tmp_ev2: &mut Vec<SiteObsEvent>,
    tmp_str: &mut StrAccum,
) -> HicChunkResult {
    let n = end - start;
    let mut res = HicChunkResult {
        total_pairs: n as u64,
        mapped_pairs: 0,
        adapter_trimmed: 0,
        polyg_trimmed: 0,
        hic_qc: HicQcAccum::new(),
        contacts: Vec::with_capacity(n),
        spikein_hits: Vec::new(),
        site_events: Vec::new(),
        var_events: Vec::new(),
        str_events: Vec::new(),
        se_linear_reads: Vec::new(),
        se_site_events: Vec::new(),
        microbial_acc: MicrobialAccum::new(num_taxa),
    };
    let chroms = didx.chroms();

    for i in start..end {
        let r1_raw = chunk.seq(i);
        let q1_raw = chunk.qual(i);
        let (s1, q1) = if cfg.enable_adapter_trim {
            let tr = compute_single_trim(r1_raw, adp);
            if tr.trimmed_adapter {
                res.adapter_trimmed += 1;
            }
            if tr.trimmed_polyg {
                res.polyg_trimmed += 1;
            }
            (&r1_raw[..tr.len], &q1_raw[..tr.len.min(q1_raw.len())])
        } else {
            (r1_raw, q1_raw)
        };

        let out = align_hic_single(
            didx,
            s1,
            &cfg.align,
            cfg.walks_policy,
            cfg.min_mapq,
            hic_scratch,
        );
        res.hic_qc.record_raw_pair_type(out.qc_pair_type);

        if out.r1_segs.is_empty() {
            if let Some(mic) = microbial {
                mic.screen_unmapped_pair(s1, &[], &mut res.microbial_acc);
            }
            continue;
        }
        res.mapped_pairs += 1;

        let umi = chunk.umi(i);
        if out.contacts.is_empty() {
            // Unligated 1-segment linear read: still harvest spike-in, chrM, CNV/sex depth, and DepMap SNPs!
            if out.r1_segs.len() == 1 {
                let seg = &out.r1_segs[0];
                let cid = seg.aln.chrom_id as usize;
                let c = &chroms[cid];
                if c.is_spikein() {
                    if seg.aln.mapq >= cfg.min_mapq.min(20) {
                        let sp_key = single_fragment_key(
                            seg.aln.chrom_id,
                            seg.aligned_5p(),
                            seg.aln.is_rc,
                            umi,
                        );
                        res.spikein_hits.push((cid as u16, sp_key));
                    }
                } else if c.is_chrm() {
                    res.hic_qc.chrm_pairs += 1;
                } else if seg.aln.mapq >= 20 {
                    let se_idx = res.se_linear_reads.len() as u32;
                    let dedup_key = single_fragment_key(
                        seg.aln.chrom_id,
                        seg.aligned_5p(),
                        seg.aln.is_rc,
                        umi,
                    );
                    res.se_linear_reads.push(SeLinearRead {
                        chrom_id: cid as u16,
                        start: seg.aln.pos_0based,
                        end: seg.aln.end_0based(),
                        mapq: seg.aln.mapq,
                        dedup_key,
                    });
                    if let Some(tr) = tracked {
                        let (sub_s, sub_q, sub_aln) = seg.subslice_for_downstream(s1, q1);
                        let wasp_opt = if cfg.enable_wasp {
                            Some((&cfg.align, &mut *wasp_scratch))
                        } else {
                            None
                        };
                        tr.collect_single_site_events(
                            didx,
                            se_idx,
                            &sub_aln,
                            sub_s,
                            sub_q,
                            20,
                            wasp_opt,
                            &mut res.se_site_events,
                        );
                    }
                }
            }
            continue;
        }

        let global_pair_idx = base_read_idx + (i as u64);
        let mut counted_chrm = false;
        let mut collected_primary_obs = false;

        for (sub_idx, hc) in out.contacts.iter().enumerate() {
            let seg1 = &out.r1_segs[hc.seg1_idx as usize];
            let seg2 = &out.r1_segs[hc.seg2_idx as usize];
            let cid1 = seg1.aln.chrom_id as usize;
            let cid2 = seg2.aln.chrom_id as usize;
            let c1 = &chroms[cid1];
            let c2 = &chroms[cid2];

            if c1.is_spikein() || c2.is_spikein() {
                if c1.is_spikein()
                    && c2.is_spikein()
                    && seg1.aln.mapq.min(seg2.aln.mapq) >= cfg.min_mapq.min(20)
                {
                    let sp_key = mix64(
                        ((cid1 as u64) << 48)
                            ^ ((cid2 as u64) << 32)
                            ^ ((seg1.aligned_3p() as u64) << 16)
                            ^ (seg2.aligned_5p() as u64)
                            ^ umi,
                    );
                    res.spikein_hits.push((cid1 as u16, sp_key));
                }
                continue;
            }

            if c1.is_chrm() || c2.is_chrm() {
                if !counted_chrm {
                    res.hic_qc.chrm_pairs += 1;
                    counted_chrm = true;
                }
                if !cfg.keep_chrm {
                    continue;
                }
            }

            if hc.pair_type.is_valid_contact()
                && (seg1.aln.mapq < cfg.min_mapq || seg2.aln.mapq < cfg.min_mapq)
            {
                continue;
            }

            let contact_local_idx = res.contacts.len() as u32;
            let is_primary = !collected_primary_obs;
            let need_sub = is_primary || (cfg.emit_allele_pairs && tracked.is_some());
            let mut allele1 = ALLELE_NONE;
            let mut allele2 = ALLELE_NONE;

            if need_sub {
                let (sub_s1, sub_q1, sub_aln1) = seg1.subslice_for_downstream(s1, q1);
                let (sub_s2, sub_q2, sub_aln2) = seg2.subslice_for_downstream(s1, q1);

                if let Some(tr) = tracked {
                    tmp_ev1.clear();
                    tmp_ev2.clear();
                    if sub_aln1.mapq >= 20 && !c1.is_chrm() {
                        let wasp_opt = if cfg.enable_wasp {
                            Some((&cfg.align, &mut *wasp_scratch))
                        } else {
                            None
                        };
                        tr.collect_single_site_events(
                            didx,
                            contact_local_idx,
                            &sub_aln1,
                            sub_s1,
                            sub_q1,
                            20,
                            wasp_opt,
                            tmp_ev1,
                        );
                        for ev in tmp_ev1.iter() {
                            if ev.wasp_pass {
                                allele1 = merge_anchor_allele(allele1, ev.is_alt);
                            }
                        }
                    }
                    if sub_aln2.mapq >= 20 && !c2.is_chrm() {
                        let wasp_opt = if cfg.enable_wasp {
                            Some((&cfg.align, &mut *wasp_scratch))
                        } else {
                            None
                        };
                        tr.collect_single_site_events(
                            didx,
                            contact_local_idx,
                            &sub_aln2,
                            sub_s2,
                            sub_q2,
                            20,
                            wasp_opt,
                            tmp_ev2,
                        );
                        for ev in tmp_ev2.iter() {
                            if ev.wasp_pass {
                                allele2 = merge_anchor_allele(allele2, ev.is_alt);
                            }
                        }
                    }
                    if is_primary {
                        merge_hic_overlapping_site_events(tmp_ev1, tmp_ev2, &mut res.site_events);
                    }
                }

                if is_primary {
                    if let Some(vt) = var_target {
                        collect_hic_pair_var_obs(
                            didx,
                            vt,
                            contact_local_idx,
                            &sub_aln1,
                            sub_s1,
                            sub_q1,
                            c1.is_chrm(),
                            &sub_aln2,
                            sub_s2,
                            sub_q2,
                            c2.is_chrm(),
                            var_ref_buf,
                            &mut res.var_events,
                        );
                    }
                    if cfg.emit_str && !str_idx.is_empty() {
                        if !c1.is_chrm() {
                            str_idx.observe_single_read(&sub_aln1, sub_s1, tmp_str);
                        }
                        if !c2.is_chrm() {
                            str_idx.observe_single_read(&sub_aln2, sub_s2, tmp_str);
                        }
                        for (li, map) in tmp_str.allele_counts.iter_mut().enumerate() {
                            if !map.is_empty() {
                                let mlen = tmp_str.max_frag_len[li];
                                for (&code, &cnt) in map.iter() {
                                    for _ in 0..cnt {
                                        res.str_events.push(HicStrEvent {
                                            contact_local_idx,
                                            locus_idx: li,
                                            allele_code: code,
                                            max_len: mlen,
                                        });
                                    }
                                }
                                map.clear();
                                tmp_str.max_frag_len[li] = 0;
                            }
                        }
                    }
                }
            }

            let rc1 = seg1.aln.is_rc;
            let rc2 = if hc.flip_seg2_strand {
                !seg2.aln.is_rc
            } else {
                seg2.aln.is_rc
            };
            let (p1, p2) = match cfg.se_pair_pos {
                SePairPosMode::Junction => (seg1.aligned_3p(), seg2.aligned_5p()),
                SePairPosMode::Outer => (seg1.aligned_5p(), seg2.aligned_3p()),
            };
            let sort_tie = (((global_pair_idx as u32) & 0x3FFF_FFFF) << 2) | ((sub_idx as u32) & 3);
            let contact = HicContact::new_canonical(
                cid1 as u16,
                p1,
                rc1,
                seg1.aln.mapq,
                allele1,
                cid2 as u16,
                p2,
                rc2,
                seg2.aln.mapq,
                allele2,
                hc.pair_type,
                hc.is_short_fr,
                umi,
                sort_tie,
            );
            res.contacts.push((contact, is_primary));
            if is_primary {
                collected_primary_obs = true;
            }
        }
    }

    res
}

/// Run the single-pass 3D chromatin profiling pipeline for `--assay hic | microc | hichip`
/// (supports both paired-end and single-end chimeric reads such as Ultima Genomics UG 100).
pub fn run_hic_profile(didx: &MmapDidx, cfg: &ProfileConfig) -> Result<ProfileOutputs> {
    let t0 = Instant::now();
    let is_single_end = cfg.r2.is_none() && !cfg.interleaved;
    if let Some(parent) = cfg.out_prefix.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }

    let external_peaks = match cfg.peaks_bed.as_deref() {
        Some(p) => Some(load_peaks_bed(p, didx)?),
        None => None,
    };
    let bait_idx = match cfg.bait_bed.as_deref() {
        Some(p) => Some(BaitIntervalIndex::load(p, didx, cfg.bait_pad)?),
        None => None,
    };

    let ann_opt = match cfg.ann_db.as_deref() {
        Some(p) => Some(MmapAnn::open(p)?),
        None => None,
    };
    let use_builtin_qc = ann_opt.is_none() && cfg.enable_builtin_qc;
    let qc_skipped = ann_opt.is_none() && !cfg.enable_builtin_qc;
    let builtin_fp_opt = use_builtin_qc.then(builtin_depmap_panel);
    let (ann_binding_opt, tracked_opt) = if let Some(ref ann) = ann_opt {
        let binding = bind_ann_to_didx(ann, didx)?;
        if binding.ref_sites_checked > 0
            && binding.ref_sites_mismatched * 20 > binding.ref_sites_checked
        {
            eprintln!(
                "warning: .gann/.lann/.sann REF-base mismatch rate high ({}/{}) against .didx — verify genome build match!",
                binding.ref_sites_mismatched, binding.ref_sites_checked
            );
        }
        let tr = TrackedSiteIndex::build(didx, ann, &binding);
        (Some(binding), Some(tr))
    } else if let Some(builtin_fp) = builtin_fp_opt {
        let tr = TrackedSiteIndex::build_from_fp_panel(didx, builtin_fp);
        (None, Some(tr))
    } else {
        (None, None)
    };
    let var_target_opt = if cfg.emit_variants {
        Some(VariantTargetIndex::build(
            didx,
            ann_opt.as_ref(),
            ann_binding_opt.as_ref(),
            external_peaks.as_deref(),
        ))
    } else {
        None
    };
    let custom_microbial_screen = ann_opt.as_ref().map(|a| build_microbial_screen(Some(a)));
    let microbial_screen_opt: Option<&MicrobialScreenIndex<'_>> =
        match custom_microbial_screen.as_ref() {
            Some(s) => Some(s),
            None if use_builtin_qc => Some(builtin_microbial_screen()),
            None => None,
        };
    let num_taxa = if let Some(ref a) = ann_opt {
        a.microbial_taxa().len()
    } else if use_builtin_qc {
        builtin_microbial_panel().taxa.len()
    } else {
        0
    };
    let str_idx = StrProfilerIndex::from_didx(didx);

    let n_threads = rayon::current_num_threads().max(1);
    // Scale chunks/wave with thread count (`4` on <=16 cores = 64 tasks/wave; `16` on 64 cores = 256 tasks/wave)
    // so high-core hosts (e.g. 64-vCPU Graviton4) maintain ~4 balanced 512-read sub-chunks per core per wave.
    let wave_chunks = (n_threads / 4).clamp(4, 16);
    let use_merge_thread = n_threads > 1;
    let store_umis = cfg.umi_mode != UmiMode::None;

    let mut sorter = HicContactSorter::new(didx, &cfg.out_prefix, cfg.max_hic_mem_mb);
    let mut pass1_gate = Pass1ExactPairGate::new();
    let mut hic_qc = HicQcAccum::new();
    let mut site_counts: Vec<TrackedSiteCounts> = tracked_opt
        .as_ref()
        .map_or_else(Vec::new, |t| vec![TrackedSiteCounts::default(); t.num_sites]);
    let mut var_pileup = VariantPileup::new();
    let mut microbial_acc = MicrobialAccum::new(num_taxa);
    let mut str_acc = StrAccum::new(str_idx.loci.len());
    let mut native_spikein: FxHashMap<String, NativeHicSpikeInAcc> = FxHashMap::default();

    let mut total_pairs = 0u64;
    let mut mapped_pairs = 0u64;
    let mut adapter_trimmed = 0u64;
    let mut polyg_trimmed = 0u64;
    let chroms = didx.chroms();

    // Prepare streaming 100 kb / 25 kb bin tables (zero-UniqueFragment DNA sex & CNV for Hi-C/Micro-C!)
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
    let mut counts_100k_mq20 = vec![0u32; bins_100k.len()];
    let mut counts_100k_mq30 = vec![0u32; bins_100k.len()];
    let mut counts_25k_all = vec![0u32; bins_25k.len()];
    let mut total_cnv_anchors = 0u64;
    let mut se_linear_gate = Pass1ExactPairGate::new();

    struct ReduceState<'a> {
        sorter: &'a mut HicContactSorter,
        pass1_gate: &'a mut Pass1ExactPairGate,
        se_linear_gate: &'a mut Pass1ExactPairGate,
        hic_qc: &'a mut HicQcAccum,
        native_spikein: &'a mut FxHashMap<String, NativeHicSpikeInAcc>,
        site_counts: &'a mut [TrackedSiteCounts],
        var_pileup: &'a mut VariantPileup,
        microbial_acc: &'a mut MicrobialAccum,
        str_acc: &'a mut StrAccum,
        counts_100k_mq20: &'a mut [u32],
        counts_100k_mq30: &'a mut [u32],
        counts_25k_all: &'a mut [u32],
        total_cnv_anchors: &'a mut u64,
    }

    let mut reduce_hic_chunk = |cr: HicChunkResult, st: &mut ReduceState<'_>| -> Result<()> {
        total_pairs += cr.total_pairs;
        mapped_pairs += cr.mapped_pairs;
        adapter_trimmed += cr.adapter_trimmed;
        polyg_trimmed += cr.polyg_trimmed;
        st.hic_qc.merge_raw(&cr.hic_qc);
        st.microbial_acc.merge_from(cr.microbial_acc);

        for (cid, sp_key) in cr.spikein_hits {
            let sp = didx.get_str(chroms[cid as usize].canonical_name);
            let acc = if let Some(existing) = st.native_spikein.get_mut(sp) {
                existing
            } else {
                st.native_spikein.entry(sp.to_owned()).or_default()
            };
            acc.mapped_pairs += 1;
            if cfg.enable_dedup {
                acc.unique_keys.insert(sp_key);
            }
        }

        // Single-end unligated linear nuclear reads (empty in PE mode): dedup into CNV/sex bins + DepMap SNPs
        if !cr.se_linear_reads.is_empty() {
            let need_se_sites = !cr.se_site_events.is_empty();
            let mut se_kept: Vec<bool> = if need_se_sites {
                vec![false; cr.se_linear_reads.len()]
            } else {
                Vec::new()
            };
            for (si, lr) in cr.se_linear_reads.iter().enumerate() {
                let pass = !cfg.enable_dedup || st.se_linear_gate.check_and_insert_key(lr.dedup_key);
                if pass {
                    if need_se_sites {
                        se_kept[si] = true;
                    }
                    let cidx = lr.chrom_id as usize;
                    if cidx < n_chroms && lr.end > lr.start && chroms[cidx].is_primary_nuclear() {
                        let mid = lr.start + (lr.end - lr.start) / 2;
                        let (off100, cnt100) = chrom_100k_off[cidx];
                        if cnt100 > 0 {
                            let bi = (mid / 100_000) as usize;
                            if bi < cnt100 {
                                st.counts_100k_mq20[off100 + bi] =
                                    st.counts_100k_mq20[off100 + bi].saturating_add(1);
                                if lr.mapq >= 30 {
                                    st.counts_100k_mq30[off100 + bi] =
                                        st.counts_100k_mq30[off100 + bi].saturating_add(1);
                                }
                            }
                        }
                        let (off25, cnt25) = chrom_25k_off[cidx];
                        if cnt25 > 0 {
                            let bi = (mid / 25_000) as usize;
                            if bi < cnt25 {
                                st.counts_25k_all[off25 + bi] =
                                    st.counts_25k_all[off25 + bi].saturating_add(1);
                            }
                        }
                        *st.total_cnv_anchors += 1;
                    }
                }
            }
            if need_se_sites {
                for ev in cr.se_site_events {
                    if se_kept[ev.frag_local_idx as usize] {
                        let sc = &mut st.site_counts[ev.site_idx as usize];
                        match (ev.is_alt, ev.is_rc) {
                            (false, false) => sc.ref_fwd = sc.ref_fwd.saturating_add(1),
                            (false, true) => sc.ref_rev = sc.ref_rev.saturating_add(1),
                            (true, false) => sc.alt_fwd = sc.alt_fwd.saturating_add(1),
                            (true, true) => sc.alt_rev = sc.alt_rev.saturating_add(1),
                        }
                        if ev.wasp_pass {
                            if ev.is_alt {
                                sc.wasp_alt = sc.wasp_alt.saturating_add(1);
                            } else {
                                sc.wasp_ref = sc.wasp_ref.saturating_add(1);
                            }
                        } else {
                            sc.wasp_dropped = sc.wasp_dropped.saturating_add(1);
                        }
                    }
                }
            }
        }

        let need_gate_mask = !cr.site_events.is_empty()
            || !cr.var_events.is_empty()
            || !cr.str_events.is_empty();
        let mut kept_pos: Vec<u32> = if need_gate_mask {
            vec![u32::MAX; cr.contacts.len()]
        } else {
            Vec::new()
        };

        for (ci, (contact, is_primary)) in cr.contacts.into_iter().enumerate() {
            if need_gate_mask && is_primary {
                let pass = !cfg.enable_dedup || st.pass1_gate.check_and_insert(&contact);
                if pass {
                    kept_pos[ci] = contact.pos1;
                }
            }
            st.sorter.push(contact)?;
        }

        if !cr.site_events.is_empty() {
            for ev in cr.site_events {
                if kept_pos[ev.frag_local_idx as usize] != u32::MAX {
                    let sc = &mut st.site_counts[ev.site_idx as usize];
                    match (ev.is_alt, ev.is_rc) {
                        (false, false) => sc.ref_fwd = sc.ref_fwd.saturating_add(1),
                        (false, true) => sc.ref_rev = sc.ref_rev.saturating_add(1),
                        (true, false) => sc.alt_fwd = sc.alt_fwd.saturating_add(1),
                        (true, true) => sc.alt_rev = sc.alt_rev.saturating_add(1),
                    }
                    if ev.wasp_pass {
                        if ev.is_alt {
                            sc.wasp_alt = sc.wasp_alt.saturating_add(1);
                        } else {
                            sc.wasp_ref = sc.wasp_ref.saturating_add(1);
                        }
                    } else {
                        sc.wasp_dropped = sc.wasp_dropped.saturating_add(1);
                    }
                }
            }
        }
        if !cr.var_events.is_empty() {
            if let Some(vt) = var_target_opt.as_ref() {
                for ev in &cr.var_events {
                    let fs = kept_pos[ev.frag_local_idx as usize];
                    if fs != u32::MAX {
                        let is_hs = vt.hotspot_at(ev.chrom_id, ev.pos_0based).is_some();
                        st.var_pileup.observe(ev, fs, is_hs);
                    }
                }
            }
        }
        if !cr.str_events.is_empty() {
            for se in cr.str_events {
                if kept_pos[se.contact_local_idx as usize] != u32::MAX {
                    *st.str_acc.allele_counts[se.locus_idx]
                        .entry(se.allele_code)
                        .or_insert(0) += 1;
                    if se.max_len > st.str_acc.max_frag_len[se.locus_idx] {
                        st.str_acc.max_frag_len[se.locus_idx] = se.max_len;
                    }
                }
            }
        }
        Ok(())
    };

    let mut io_err: Option<DrongoError> = None;
    let mut merge_err: Option<DrongoError> = None;

    if is_single_end {
        // Single-end FASTQ reader (parallel multi-lane decompression when 2..=8 lanes are passed,
        // drained in strict deterministic round-robin chunk order so `-t 1 == -t 64` is bit-identical)
        // -> Rayon parallel chimeric alignment -> deterministic reduce.
        let se_lane_paths = genomics_core::io::fastq::split_lane_paths(&cfg.r1);
        let use_parallel_lanes = se_lane_paths.len() > 1 && se_lane_paths.len() <= 8;
        let mut lane_readers: Vec<FastqReader> = if use_parallel_lanes {
            let mut v = Vec::with_capacity(se_lane_paths.len());
            for lp in &se_lane_paths {
                v.push(FastqReader::open(lp, cfg.umi_mode)?);
            }
            v
        } else {
            vec![FastqReader::open(&cfg.r1, cfg.umi_mode)?]
        };
        let mut pool_a: Vec<QualFastqChunk> = (0..wave_chunks)
            .map(|_| QualFastqChunk::with_capacity(DEFAULT_CHUNK_SIZE, store_umis))
            .collect();
        let mut global_read_cursor = 0u64;

        let w0_cap = 3.min(wave_chunks);
        let mut w0_len = 0usize;
        let mut rr_lane = 0usize;
        for slot in pool_a.iter_mut().take(w0_cap) {
            let mut got = false;
            while !lane_readers.is_empty() {
                if rr_lane >= lane_readers.len() {
                    rr_lane = 0;
                }
                if lane_readers[rr_lane].fill_chunk(slot, DEFAULT_CHUNK_SIZE)? {
                    rr_lane = (rr_lane + 1) % lane_readers.len();
                    got = true;
                    break;
                } else {
                    lane_readers.remove(rr_lane);
                }
            }
            if !got {
                break;
            }
            w0_len += 1;
        }
        let mut w0_bases: Vec<u64> = Vec::with_capacity(w0_len);
        for slot in &pool_a[..w0_len] {
            w0_bases.push(global_read_cursor);
            global_read_cursor += slot.len() as u64;
        }
        let adp = if cfg.enable_adapter_trim && w0_len > 0 {
            probe_adapter_profile_single(&pool_a[..w0_len])
        } else {
            drongo_align::chromatin_default_profile()
        };

        let pool_b: Vec<QualFastqChunk> = (0..wave_chunks)
            .map(|_| QualFastqChunk::with_capacity(DEFAULT_CHUNK_SIZE, store_umis))
            .collect();
        let pool_c: Vec<QualFastqChunk> = (0..wave_chunks)
            .map(|_| QualFastqChunk::with_capacity(DEFAULT_CHUNK_SIZE, store_umis))
            .collect();
        let (free_tx, free_rx) = mpsc::sync_channel::<Vec<QualFastqChunk>>(3);
        let (work_tx, work_rx) = mpsc::sync_channel::<
            std::result::Result<(Vec<QualFastqChunk>, Vec<u64>), genomics_core::CoreError>,
        >(3);
        let _ = free_tx.send(pool_b);
        let _ = free_tx.send(pool_c);

        let align_hic_wave_se = |chunks: &[QualFastqChunk], bases: &[u64]| -> Vec<HicChunkResult> {
            let mut tasks: Vec<(usize, usize, usize, u64)> = Vec::with_capacity(chunks.len() * 16);
            for (ci, ch) in chunks.iter().enumerate() {
                let len = ch.len();
                let base = bases[ci];
                let mut s = 0usize;
                while s < len {
                    let e = (s + HIC_SUB_CHUNK).min(len);
                    tasks.push((ci, s, e, base));
                    s = e;
                }
            }
            tasks
                .into_par_iter()
                .map_init(
                    || {
                        (
                            HicAlignScratch::new(),
                            AlignScratch::new(),
                            Vec::with_capacity(256),
                            Vec::with_capacity(8),
                            Vec::with_capacity(8),
                            StrAccum::new(str_idx.loci.len()),
                        )
                    },
                    |(hic_sc, wasp_sc, var_ref_buf, ev1, ev2, tmp_str), (ci, s, e, base)| {
                        process_hic_subchunk_se(
                            &chunks[ci],
                            s,
                            e,
                            base,
                            didx,
                            &adp,
                            cfg,
                            tracked_opt.as_ref(),
                            var_target_opt.as_ref(),
                            microbial_screen_opt,
                            &str_idx,
                            num_taxa,
                            hic_sc,
                            wasp_sc,
                            var_ref_buf,
                            ev1,
                            ev2,
                            tmp_str,
                        )
                    },
                )
                .collect()
        };

        std::thread::scope(|s| {
            let reader_handle = s.spawn(move || {
                if lane_readers.len() <= 1 {
                    let Some(mut reader) = lane_readers.pop() else {
                        return;
                    };
                    while let Ok(mut buf) = free_rx.recv() {
                        let mut filled = 0usize;
                        let mut read_err: Option<genomics_core::CoreError> = None;
                        for slot in &mut buf {
                            match reader.fill_chunk(slot, DEFAULT_CHUNK_SIZE) {
                                Ok(true) => filled += 1,
                                Ok(false) => break,
                                Err(e) => {
                                    read_err = Some(e);
                                    break;
                                }
                            }
                        }
                        if let Some(e) = read_err {
                            let _ = work_tx.send(Err(e));
                            break;
                        }
                        if filled == 0 {
                            break;
                        }
                        let mut bases = Vec::with_capacity(filled);
                        for slot in &buf[..filled] {
                            bases.push(global_read_cursor);
                            global_read_cursor += slot.len() as u64;
                        }
                        if work_tx.send(Ok((buf, bases))).is_err() {
                            break;
                        }
                    }
                } else {
                    // Multi-lane parallel gzip decompression: 1 dedicated reader thread per active lane,
                    // merged in strict deterministic round-robin chunk order.
                    type LaneMsg = std::result::Result<Option<QualFastqChunk>, genomics_core::CoreError>;
                    std::thread::scope(|lane_scope| {
                        let mut active_lanes: Vec<(
                            mpsc::SyncSender<QualFastqChunk>,
                            mpsc::Receiver<LaneMsg>,
                        )> = Vec::with_capacity(lane_readers.len());
                        for mut lr in lane_readers {
                            let (l_free_tx, l_free_rx) = mpsc::sync_channel::<QualFastqChunk>(4);
                            let (l_out_tx, l_out_rx) = mpsc::sync_channel::<LaneMsg>(4);
                            for _ in 0..4 {
                                let _ = l_free_tx.send(QualFastqChunk::with_capacity(
                                    DEFAULT_CHUNK_SIZE,
                                    store_umis,
                                ));
                            }
                            lane_scope.spawn(move || {
                                while let Ok(mut ch) = l_free_rx.recv() {
                                    match lr.fill_chunk(&mut ch, DEFAULT_CHUNK_SIZE) {
                                        Ok(true) => {
                                            if l_out_tx.send(Ok(Some(ch))).is_err() {
                                                break;
                                            }
                                        }
                                        Ok(false) => {
                                            let _ = l_out_tx.send(Ok(None));
                                            break;
                                        }
                                        Err(e) => {
                                            let _ = l_out_tx.send(Err(e));
                                            break;
                                        }
                                    }
                                }
                            });
                            active_lanes.push((l_free_tx, l_out_rx));
                        }

                        let mut rr = if active_lanes.is_empty() {
                            0
                        } else {
                            rr_lane % active_lanes.len()
                        };
                        while let Ok(mut buf) = free_rx.recv() {
                            let mut filled = 0usize;
                            let mut read_err: Option<genomics_core::CoreError> = None;
                            for slot in &mut buf {
                                let mut got = false;
                                while !active_lanes.is_empty() {
                                    if rr >= active_lanes.len() {
                                        rr = 0;
                                    }
                                    match active_lanes[rr].1.recv() {
                                        Ok(Ok(Some(mut ch))) => {
                                            std::mem::swap(slot, &mut ch);
                                            let _ = active_lanes[rr].0.send(ch);
                                            rr = (rr + 1) % active_lanes.len();
                                            got = true;
                                            break;
                                        }
                                        Ok(Ok(None)) | Err(_) => {
                                            active_lanes.remove(rr);
                                        }
                                        Ok(Err(e)) => {
                                            read_err = Some(e);
                                            break;
                                        }
                                    }
                                }
                                if read_err.is_some() || !got {
                                    break;
                                }
                                filled += 1;
                            }
                            if let Some(e) = read_err {
                                let _ = work_tx.send(Err(e));
                                break;
                            }
                            if filled == 0 {
                                break;
                            }
                            let mut bases = Vec::with_capacity(filled);
                            for slot in &buf[..filled] {
                                bases.push(global_read_cursor);
                                global_read_cursor += slot.len() as u64;
                            }
                            if work_tx.send(Ok((buf, bases))).is_err() {
                                break;
                            }
                        }
                        // Drop channel endpoints so all lane reader threads exit immediately before scope join.
                        drop(active_lanes);
                    });
                }
            });

            let mut rstate = ReduceState {
                sorter: &mut sorter,
                pass1_gate: &mut pass1_gate,
                se_linear_gate: &mut se_linear_gate,
                hic_qc: &mut hic_qc,
                native_spikein: &mut native_spikein,
                site_counts: &mut site_counts,
                var_pileup: &mut var_pileup,
                microbial_acc: &mut microbial_acc,
                str_acc: &mut str_acc,
                counts_100k_mq20: &mut counts_100k_mq20,
                counts_100k_mq30: &mut counts_100k_mq30,
                counts_25k_all: &mut counts_25k_all,
                total_cnv_anchors: &mut total_cnv_anchors,
            };

            if use_merge_thread {
                let (merge_tx, merge_rx) = mpsc::sync_channel::<Vec<HicChunkResult>>(2);
                let reduce_ref = &mut reduce_hic_chunk;
                let merge_handle = s.spawn(move || -> Option<DrongoError> {
                    while let Ok(wave_res) = merge_rx.recv() {
                        for cr in wave_res {
                            if let Err(e) = reduce_ref(cr, &mut rstate) {
                                return Some(e);
                            }
                        }
                    }
                    None
                });

                if w0_len > 0 {
                    let results = align_hic_wave_se(&pool_a[..w0_len], &w0_bases[..w0_len]);
                    let _ = merge_tx.send(results);
                }
                let _ = free_tx.send(pool_a);

                while let Ok(msg) = work_rx.recv() {
                    match msg {
                        Ok((buf, bases)) => {
                            let filled = bases.len();
                            let results = align_hic_wave_se(&buf[..filled], &bases[..filled]);
                            if merge_tx.send(results).is_err() {
                                break;
                            }
                            let _ = free_tx.send(buf);
                        }
                        Err(e) => {
                            io_err = Some(e.into());
                            break;
                        }
                    }
                }
                drop(free_tx);
                drop(merge_tx);
                let _ = reader_handle.join();
                merge_err = merge_handle.join().expect("Hi-C SE merge thread panicked");
            } else {
                if w0_len > 0 {
                    for cr in align_hic_wave_se(&pool_a[..w0_len], &w0_bases[..w0_len]) {
                        if let Err(e) = reduce_hic_chunk(cr, &mut rstate) {
                            io_err = Some(e);
                            break;
                        }
                    }
                }
                let _ = free_tx.send(pool_a);

                if io_err.is_none() {
                    while let Ok(msg) = work_rx.recv() {
                        match msg {
                            Ok((buf, bases)) => {
                                let filled = bases.len();
                                for cr in align_hic_wave_se(&buf[..filled], &bases[..filled]) {
                                    if let Err(e) = reduce_hic_chunk(cr, &mut rstate) {
                                        io_err = Some(e);
                                        break;
                                    }
                                }
                                if io_err.is_some() {
                                    break;
                                }
                                let _ = free_tx.send(buf);
                            }
                            Err(e) => {
                                io_err = Some(e.into());
                                break;
                            }
                        }
                    }
                }
                drop(free_tx);
                let _ = reader_handle.join();
            }
        });
    } else {
        // Double-buffered paired-end FASTQ reader -> Rayon parallel chimeric alignment -> deterministic reduce
        let mut reader = if cfg.interleaved {
            PairedFastqReader::open_interleaved(&cfg.r1, cfg.umi_mode)?
        } else {
            PairedFastqReader::open_separate(
                &cfg.r1,
                cfg.r2.as_ref().expect("r2 checked"),
                cfg.umi_mode,
            )?
        };
        let mut pool_a: Vec<PairedQualChunk> = (0..wave_chunks)
            .map(|_| PairedQualChunk::with_capacity(DEFAULT_CHUNK_SIZE, store_umis))
            .collect();
        let mut chunk_id = 0u64;
        let mut global_pair_cursor = 0u64;

        // Wave-0: synchronous load of up to 3 chunks for deterministic adapter/poly-G profiling
        let w0_cap = 3.min(wave_chunks);
        let w0_len = reader.fill_wave(&mut pool_a[..w0_cap], &mut chunk_id, DEFAULT_CHUNK_SIZE)?;
        let mut w0_bases: Vec<u64> = Vec::with_capacity(w0_len);
        for slot in &pool_a[..w0_len] {
            w0_bases.push(global_pair_cursor);
            global_pair_cursor += slot.len() as u64;
        }
        let adp = if cfg.enable_adapter_trim && w0_len > 0 {
            probe_adapter_profile_paired(&pool_a[..w0_len])
        } else {
            drongo_align::chromatin_default_profile()
        };

        let pool_b: Vec<PairedQualChunk> = (0..wave_chunks)
            .map(|_| PairedQualChunk::with_capacity(DEFAULT_CHUNK_SIZE, store_umis))
            .collect();
        let pool_c: Vec<PairedQualChunk> = (0..wave_chunks)
            .map(|_| PairedQualChunk::with_capacity(DEFAULT_CHUNK_SIZE, store_umis))
            .collect();
        let (free_tx, free_rx) = mpsc::sync_channel::<Vec<PairedQualChunk>>(3);
        let (work_tx, work_rx) = mpsc::sync_channel::<
            std::result::Result<(Vec<PairedQualChunk>, Vec<u64>), genomics_core::CoreError>,
        >(3);
        let _ = free_tx.send(pool_b);
        let _ = free_tx.send(pool_c);

        let align_hic_wave = |chunks: &[PairedQualChunk], bases: &[u64]| -> Vec<HicChunkResult> {
            let mut tasks: Vec<(usize, usize, usize, u64)> = Vec::with_capacity(chunks.len() * 16);
            for (ci, ch) in chunks.iter().enumerate() {
                let len = ch.len();
                let base = bases[ci];
                let mut s = 0usize;
                while s < len {
                    let e = (s + HIC_SUB_CHUNK).min(len);
                    tasks.push((ci, s, e, base));
                    s = e;
                }
            }
            tasks
                .into_par_iter()
                .map_init(
                    || {
                        (
                            HicAlignScratch::new(),
                            AlignScratch::new(),
                            Vec::with_capacity(256),
                            Vec::with_capacity(8),
                            Vec::with_capacity(8),
                            StrAccum::new(str_idx.loci.len()),
                        )
                    },
                    |(hic_sc, wasp_sc, var_ref_buf, ev1, ev2, tmp_str), (ci, s, e, base)| {
                        process_hic_subchunk(
                            &chunks[ci],
                            s,
                            e,
                            base,
                            didx,
                            &adp,
                            cfg,
                            tracked_opt.as_ref(),
                            var_target_opt.as_ref(),
                            microbial_screen_opt,
                            &str_idx,
                            num_taxa,
                            hic_sc,
                            wasp_sc,
                            var_ref_buf,
                            ev1,
                            ev2,
                            tmp_str,
                        )
                    },
                )
                .collect()
        };

        std::thread::scope(|s| {
            let reader_handle = s.spawn(move || {
                while let Ok(mut buf) = free_rx.recv() {
                    match reader.fill_wave(&mut buf, &mut chunk_id, DEFAULT_CHUNK_SIZE) {
                        Ok(0) => break,
                        Ok(filled) => {
                            let mut bases = Vec::with_capacity(filled);
                            for slot in &buf[..filled] {
                                bases.push(global_pair_cursor);
                                global_pair_cursor += slot.len() as u64;
                            }
                            if work_tx.send(Ok((buf, bases))).is_err() {
                                break;
                            }
                        }
                        Err(e) => {
                            let _ = work_tx.send(Err(e));
                            break;
                        }
                    }
                }
            });

            let mut rstate = ReduceState {
                sorter: &mut sorter,
                pass1_gate: &mut pass1_gate,
                se_linear_gate: &mut se_linear_gate,
                hic_qc: &mut hic_qc,
                native_spikein: &mut native_spikein,
                site_counts: &mut site_counts,
                var_pileup: &mut var_pileup,
                microbial_acc: &mut microbial_acc,
                str_acc: &mut str_acc,
                counts_100k_mq20: &mut counts_100k_mq20,
                counts_100k_mq30: &mut counts_100k_mq30,
                counts_25k_all: &mut counts_25k_all,
                total_cnv_anchors: &mut total_cnv_anchors,
            };

            if use_merge_thread {
                let (merge_tx, merge_rx) = mpsc::sync_channel::<Vec<HicChunkResult>>(2);
                let reduce_ref = &mut reduce_hic_chunk;
                let merge_handle = s.spawn(move || -> Option<DrongoError> {
                    while let Ok(wave_res) = merge_rx.recv() {
                        for cr in wave_res {
                            if let Err(e) = reduce_ref(cr, &mut rstate) {
                                return Some(e);
                            }
                        }
                    }
                    None
                });

                if w0_len > 0 {
                    let results = align_hic_wave(&pool_a[..w0_len], &w0_bases[..w0_len]);
                    let _ = merge_tx.send(results);
                }
                let _ = free_tx.send(pool_a);

                while let Ok(msg) = work_rx.recv() {
                    match msg {
                        Ok((buf, bases)) => {
                            let filled = bases.len();
                            let results = align_hic_wave(&buf[..filled], &bases[..filled]);
                            if merge_tx.send(results).is_err() {
                                break;
                            }
                            let _ = free_tx.send(buf);
                        }
                        Err(e) => {
                            io_err = Some(e.into());
                            break;
                        }
                    }
                }
                drop(free_tx);
                drop(merge_tx);
                let _ = reader_handle.join();
                merge_err = merge_handle.join().expect("Hi-C merge thread panicked");
            } else {
                if w0_len > 0 {
                    for cr in align_hic_wave(&pool_a[..w0_len], &w0_bases[..w0_len]) {
                        if let Err(e) = reduce_hic_chunk(cr, &mut rstate) {
                            io_err = Some(e);
                            break;
                        }
                    }
                }
                let _ = free_tx.send(pool_a);

                if io_err.is_none() {
                    while let Ok(msg) = work_rx.recv() {
                        match msg {
                            Ok((buf, bases)) => {
                                let filled = bases.len();
                                for cr in align_hic_wave(&buf[..filled], &bases[..filled]) {
                                    if let Err(e) = reduce_hic_chunk(cr, &mut rstate) {
                                        io_err = Some(e);
                                        break;
                                    }
                                }
                                if io_err.is_some() {
                                    break;
                                }
                                let _ = free_tx.send(buf);
                            }
                            Err(e) => {
                                io_err = Some(e.into());
                                break;
                            }
                        }
                    }
                }
                drop(free_tx);
                let _ = reader_handle.join();
            }
        });
    }
    if let Some(e) = io_err.or(merge_err) {
        return Err(e);
    }

    // Reclaim Pass-1 exact gates and variant singleton tables before sort/dedup stream!
    drop(pass1_gate);
    drop(se_linear_gate);
    var_pileup.drop_singletons();

    let materialize_1d_frags =
        cfg.assay == AssayPreset::HiChip || cfg.emit_bigwig || cfg.emit_bedgraph;
    let mut anchor_frags: Vec<UniqueFragment> = Vec::new();
    let streaming_var_pos: Vec<Vec<u32>> = if cfg.emit_variants && !materialize_1d_frags {
        var_pileup.candidate_positions_by_chrom(n_chroms)
    } else {
        Vec::new()
    };
    let streaming_var_dp: Vec<Vec<u32>> = streaming_var_pos
        .iter()
        .map(|v| vec![0u32; v.len()])
        .collect();

    let trans_sv = TransSvMatrix::new(didx);
    let chrom_names: Vec<String> = chroms
        .iter()
        .map(|c| didx.get_str(c.name).to_owned())
        .collect();
    let shard_dir_opt = if cfg.emit_pairs {
        Some(sorter.ensure_temp_dir()?)
    } else {
        None
    };
    let se_junction_coords = is_single_end && cfg.se_pair_pos == SePairPosMode::Junction;
    let total_bins_100k = counts_100k_mq20.len();
    let total_bins_25k = counts_25k_all.len();
    let bait_template = bait_idx.as_ref().map(BaitIntervalIndex::spawn_empty_shard);
    let trans_template = trans_sv.spawn_empty_shard();

    struct Phase2Merged {
        hic_qc: HicQcAccum,
        duplicate_contacts: u64,
        trans_sv: TransSvMatrix,
        bait_idx: Option<BaitIntervalIndex>,
        counts_100k_mq20: Vec<u32>,
        counts_100k_mq30: Vec<u32>,
        counts_25k_all: Vec<u32>,
        total_cnv_anchors: u64,
        streaming_var_dp: Vec<Vec<u32>>,
    }
    let merged = std::sync::Mutex::new(Phase2Merged {
        hic_qc,
        duplicate_contacts: 0,
        trans_sv,
        bait_idx,
        counts_100k_mq20,
        counts_100k_mq30,
        counts_25k_all,
        total_cnv_anchors,
        streaming_var_dp,
    });

    struct Phase2ShardOut {
        anchor_frags: Vec<UniqueFragment>,
        pairs_shard_path: Option<PathBuf>,
        pairs_written: u64,
    }

    // Parallel `3 * lex_rank[chrom1] + {0, 1, 2}`-sharded Phase 2:
    // Every shard independently runs k-way merge -> O(1) ±wobble 2D dedup -> QC + SV + CNV/var-DP
    // + zero-alloc `.pairs` formatting + SAMv1 BGZF block compression, merges commutative/associative
    // accumulators immediately under `merged` (eliminating O(num_shards) peak RAM), and concatenates
    // raw BGZF shards in exact lexicographical `(chrom1, chrom2)` order with `-t 1 == -t 64` determinism!
    let shard_results = sorter.finish_sharded_parallel(|sid, stream| {
        let mut local_deduper = HicWobbleDeduper::new(cfg.hic_dedup_wobble);
        let mut local_qc = HicQcAccum::new();
        let mut local_bait = bait_template.as_ref().map(BaitIntervalIndex::spawn_empty_shard);
        let mut local_trans = if bait_template.is_none() {
            Some(trans_template.spawn_empty_shard())
        } else {
            None
        };
        let mut local_100k_mq20 = vec![0u32; total_bins_100k];
        let mut local_100k_mq30 = vec![0u32; total_bins_100k];
        let mut local_25k_all = vec![0u32; total_bins_25k];
        let mut local_cnv_anchors = 0u64;
        let mut local_var_dp: Vec<Vec<u32>> = streaming_var_pos
            .iter()
            .map(|v| vec![0u32; v.len()])
            .collect();
        let mut local_anchor_frags: Vec<UniqueFragment> = Vec::new();

        let shard_path_opt = shard_dir_opt
            .as_ref()
            .map(|d| d.join(format!("pairs_shard_{sid:05}.bgzf")));
        let mut local_pw = match shard_path_opt.as_deref() {
            Some(p) => Some(PairsShardWriter::create(p, &chrom_names, cfg.emit_allele_pairs)?),
            None => None,
        };

        stream.for_each_contact(|c| {
            if cfg.enable_dedup && !local_deduper.observe_sorted(&c) {
                return Ok(());
            }
            local_qc.observe_dedup_contact(&c);

            let clen1 = chroms[c.chrom1 as usize].length;
            let clen2 = chroms[c.chrom2 as usize].length;

            // Compute the two 150 bp read-anchor intervals in read direction for capture bait overlap
            // (and for ligated 1D anchor projection below).
            let extend_right1 = if se_junction_coords {
                c.strand1_rc()
            } else {
                !c.strand1_rc()
            };
            let (s1, e1) = if extend_right1 {
                (c.pos1, c.pos1.saturating_add(150).min(clen1))
            } else {
                (
                    c.pos1.saturating_sub(149),
                    c.pos1.saturating_add(1).min(clen1),
                )
            };
            let extend_right2 = if se_junction_coords {
                c.strand2_rc()
            } else {
                !c.strand2_rc()
            };
            let (s2, e2) = if extend_right2 {
                (c.pos2, c.pos2.saturating_add(150).min(clen2))
            } else {
                (
                    c.pos2.saturating_sub(149),
                    c.pos2.saturating_add(1).min(clen2),
                )
            };

            let mut emit_this_pair = true;
            if let Some(ref mut bi) = local_bait {
                let (h1, h2) = bi.observe_pair_overlap(c.chrom1, s1, e1, c.chrom2, s2, e2);
                if cfg.keep_on_bait_only && !(h1 || h2) {
                    emit_this_pair = false;
                }
            } else if let Some(ref mut ts) = local_trans {
                ts.observe_contact(&c);
            }
            if emit_this_pair {
                if let Some(ref mut pw) = local_pw {
                    pw.write_contact(&c)?;
                }
            }

            // 1D anchor projection:
            // - Short linear FR molecules (`is_short_fr`) emit ONE merged interval `[pos1, pos2+1)`.
            // - Ligated contacts emit two 150 bp downstream intervals in 3' strand direction.
            let mut observe_anchor =
                |cid: u16, start: u32, end: u32, mapq: u8, is_rc: bool, is_paired: bool| {
                    let cidx = cid as usize;
                    if cidx >= n_chroms || end <= start {
                        return;
                    }
                    if mapq >= 20 && chroms[cidx].is_primary_nuclear() {
                        let mid = start + (end - start) / 2;
                        let (off100, cnt100) = chrom_100k_off[cidx];
                        if cnt100 > 0 {
                            let bi = (mid / 100_000) as usize;
                            if bi < cnt100 {
                                local_100k_mq20[off100 + bi] =
                                    local_100k_mq20[off100 + bi].saturating_add(1);
                                if mapq >= 30 {
                                    local_100k_mq30[off100 + bi] =
                                        local_100k_mq30[off100 + bi].saturating_add(1);
                                }
                            }
                        }
                        let (off25, cnt25) = chrom_25k_off[cidx];
                        if cnt25 > 0 {
                            let bi = (mid / 25_000) as usize;
                            if bi < cnt25 {
                                local_25k_all[off25 + bi] =
                                    local_25k_all[off25 + bi].saturating_add(1);
                            }
                        }
                        local_cnv_anchors += 1;

                        if !materialize_1d_frags && !streaming_var_pos.is_empty() {
                            let vp = &streaming_var_pos[cidx];
                            if !vp.is_empty() {
                                let mut k = vp.partition_point(|&p| p < start);
                                while k < vp.len() && vp[k] < end {
                                    local_var_dp[cidx][k] =
                                        local_var_dp[cidx][k].saturating_add(1);
                                    k += 1;
                                }
                            }
                        }
                    }
                    if materialize_1d_frags {
                        let rlen = (end - start).min(u16::MAX as u32) as u16;
                        local_anchor_frags.push(UniqueFragment::new(
                            cid, start, end, rlen, 0, mapq, is_rc, is_paired, false,
                        ));
                    }
                };

            if c.is_short_fr() && c.is_cis() && !se_junction_coords {
                let s = c.pos1.min(clen1.saturating_sub(1));
                let e = c.pos2.saturating_add(1).min(clen1);
                observe_anchor(c.chrom1, s, e, c.mapq1.min(c.mapq2), false, true);
            } else {
                observe_anchor(c.chrom1, s1, e1, c.mapq1, c.strand1_rc(), false);
                observe_anchor(c.chrom2, s2, e2, c.mapq2, c.strand2_rc(), false);
            }
            Ok(())
        })?;

        let written = match local_pw {
            Some(pw) => pw.finish()?,
            None => 0,
        };
        let keep_path = if written > 0 { shard_path_opt } else { None };
        // Merge commutative/associative shard accumulators immediately before dropping local Vecs
        {
            let mut g = merged.lock().expect("phase2 merged mutex poisoned");
            g.hic_qc.merge_dedup(&local_qc);
            g.duplicate_contacts += local_deduper.duplicate_contacts;
            if let Some(ts) = local_trans {
                g.trans_sv.merge_from(ts);
            }
            if let (Some(ref mut dst_b), Some(ref src_b)) = (&mut g.bait_idx, &local_bait) {
                dst_b.merge_from(src_b);
            }
            for (d, s) in g.counts_100k_mq20.iter_mut().zip(local_100k_mq20) {
                *d = d.saturating_add(s);
            }
            for (d, s) in g.counts_100k_mq30.iter_mut().zip(local_100k_mq30) {
                *d = d.saturating_add(s);
            }
            for (d, s) in g.counts_25k_all.iter_mut().zip(local_25k_all) {
                *d = d.saturating_add(s);
            }
            g.total_cnv_anchors += local_cnv_anchors;
            for (dst_c, src_c) in g.streaming_var_dp.iter_mut().zip(local_var_dp) {
                for (d, s) in dst_c.iter_mut().zip(src_c) {
                    *d = d.saturating_add(s);
                }
            }
        }
        Ok(Phase2ShardOut {
            anchor_frags: local_anchor_frags,
            pairs_shard_path: keep_path,
            pairs_written: written,
        })
    })?;

    let Phase2Merged {
        hic_qc,
        duplicate_contacts: total_duplicate_contacts,
        trans_sv,
        bait_idx,
        counts_100k_mq20,
        counts_100k_mq30,
        counts_25k_all,
        total_cnv_anchors,
        streaming_var_dp,
    } = merged.into_inner().expect("phase2 merged mutex poisoned");
    drop(bait_template);
    drop(trans_template);

    // Deterministically assemble 1D anchor fragments & BGZF shards in ascending `shard_id` order
    let mut pairs_written = 0u64;
    let mut bgzf_shard_paths: Vec<PathBuf> = Vec::with_capacity(shard_results.len());
    for (_sid, so) in shard_results {
        if materialize_1d_frags {
            anchor_frags.extend(so.anchor_frags);
        }
        pairs_written += so.pairs_written;
        if let Some(sp) = so.pairs_shard_path {
            bgzf_shard_paths.push(sp);
        }
    }

    if cfg.emit_pairs {
        let pairs_path = PathBuf::from(format!("{}.pairs.gz", cfg.out_prefix.display()));
        PairsGzWriter::assemble_from_bgzf_shards(
            &pairs_path,
            didx,
            cfg.emit_allele_pairs,
            cfg.keep_chrm,
            &bgzf_shard_paths,
        )?;
    }
    // Reclaim RAII temp spill & shard BGZF directory immediately!
    drop(sorter);

    // Phase 2: Summarize microbial / viral / 17-cassette vectors / spike-ins
    let requested_kmer_spikein =
        SpikeInSpecies::parse(&cfg.spikein_species).unwrap_or(SpikeInSpecies::Auto);
    let microbial_report_opt = microbial_screen_opt.map(|screen| {
        summarize_microbial(
            screen,
            &microbial_acc,
            total_pairs,
            requested_kmer_spikein,
            cfg.min_spikein_reads,
        )
    });
    if let Some(ref rep) = microbial_report_opt {
        let mic_path = PathBuf::from(format!("{}.microbial.tsv", cfg.out_prefix.display()));
        write_microbial_tsv(&mic_path, rep)?;
    }

    // Resolve spike-in counts & scale factor (native `.didx` > `.lann` k-mer)
    let spikein_req = cfg.spikein_species.trim().to_ascii_lowercase();
    let (native_sp_name, native_sp_unique, native_sp_scale) =
        if spikein_req == "none" || native_spikein.is_empty() {
            ("None".to_owned(), 0u64, None)
        } else {
            let mut cands: Vec<(&String, u64)> = native_spikein
                .iter()
                .map(|(k, v)| {
                    let u = if cfg.enable_dedup {
                        v.unique_keys.len() as u64
                    } else {
                        v.mapped_pairs
                    };
                    (k, u)
                })
                .filter(|&(_, u)| u >= cfg.min_spikein_reads)
                .collect();
            let chosen = if spikein_req != "auto" && !spikein_req.is_empty() {
                cands
                    .into_iter()
                    .find(|(k, _)| k.eq_ignore_ascii_case(&spikein_req) || k.contains(&spikein_req))
            } else {
                cands.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(b.0)));
                cands.into_iter().next()
            };
            if let Some((sp, u)) = chosen {
                (sp.clone(), u, Some(10_000.0 / (u as f64)))
            } else {
                ("None".to_owned(), 0u64, None)
            }
        };
    let (spikein_species, spikein_unique_reads, spikein_scale_factor) =
        if native_sp_scale.is_some() {
            (native_sp_name, native_sp_unique, native_sp_scale)
        } else if let Some(mr) = microbial_report_opt
            .as_ref()
            .filter(|m| m.spikein_scale_factor.is_some())
        {
            (
                mr.spikein_species.clone(),
                mr.spikein_unique_reads,
                mr.spikein_scale_factor,
            )
        } else {
            ("None".to_owned(), 0u64, None)
        };

    // Optional 1D HiChIP / BigWig / bedGraph anchor profiling
    let mut internal_windows: Vec<EnrichedWindow> = Vec::new();
    let mut tss_enrichment = 0.0;
    let mut tss_sites_evaluated = 0usize;
    let mut internal_window_frip = 0.0;
    let mut blacklist_frags = 0u64;
    let mut bedgraph_intervals = 0u64;
    let mut bigwig_written = false;
    let mut external_peaks_count = external_peaks.as_ref().map(|v| v.len());
    let mut external_peak_frip = None;

    let cpm_denom = if materialize_1d_frags {
        anchor_frags.len() as u64
    } else {
        hic_qc.unique_contacts
    };
    let cpm_scale = if cpm_denom > 0 {
        1_000_000.0 / (cpm_denom as f64)
    } else {
        1.0
    };
    let (resolved_norm, track_scale) = match cfg.track_norm {
        TrackNormMode::Raw => ("raw".to_owned(), 1.0),
        TrackNormMode::Cpm => ("cpm".to_owned(), cpm_scale),
        TrackNormMode::Auto => {
            if let Some(sc) = spikein_scale_factor {
                ("spikein".to_owned(), sc)
            } else {
                ("cpm".to_owned(), cpm_scale)
            }
        }
        TrackNormMode::SpikeIn => {
            if let Some(sc) = spikein_scale_factor {
                ("spikein".to_owned(), sc)
            } else {
                ("cpm(spikein_fallback)".to_owned(), cpm_scale)
            }
        }
    };

    if materialize_1d_frags {
        anchor_frags
            .par_sort_unstable_by_key(|f| (f.chrom_id, f.start, f.end, f.meta, f.dup_count));
        blacklist_frags = count_blacklist_fragments(&anchor_frags, didx.blacklist());
        let (tss_e, tss_n) = compute_tss_enrichment(didx, &anchor_frags, Tn5ShiftMode::None);
        tss_enrichment = tss_e;
        tss_sites_evaluated = tss_n;
        internal_windows =
            find_internal_enriched_windows(didx, &anchor_frags, cfg.assay, Tn5ShiftMode::None);
        if !anchor_frags.is_empty() {
            let in_int = count_fragments_in_windows(
                didx,
                &anchor_frags,
                &internal_windows,
                Tn5ShiftMode::None,
            );
            internal_window_frip = (in_int as f64) / (anchor_frags.len() as f64);
            if let Some(ref ext) = external_peaks {
                let in_ext =
                    count_fragments_in_windows(didx, &anchor_frags, ext, Tn5ShiftMode::None);
                external_peaks_count = Some(ext.len());
                external_peak_frip = Some((in_ext as f64) / (anchor_frags.len() as f64));
            }
        }

        if cfg.emit_bedgraph || cfg.emit_bigwig {
            let tracks = build_bedgraph_tracks(
                didx,
                &anchor_frags,
                Tn5ShiftMode::None,
                cfg.signal_mode,
                track_scale,
            );
            let (bg_res, bw_res) = rayon::join(
                || -> Result<u64> {
                    if cfg.emit_bedgraph {
                        let bg_path =
                            PathBuf::from(format!("{}.bedGraph.gz", cfg.out_prefix.display()));
                        write_bedgraph_gz(&bg_path, &tracks)
                    } else {
                        Ok(0)
                    }
                },
                || -> Result<bool> {
                    if cfg.emit_bigwig {
                        let bw_path = PathBuf::from(format!("{}.bw", cfg.out_prefix.display()));
                        write_bigwig_track(&bw_path, &tracks)?;
                        Ok(true)
                    } else {
                        Ok(false)
                    }
                },
            );
            bedgraph_intervals = bg_res?;
            bigwig_written = bw_res?;
        }
    }

    // Phase 2: Streaming DNA sex dosage & DepMap authentication + Loris-compatible `.fp_sites.tsv.gz`
    let sex_qc = infer_dna_sex_from_100k_bins(
        didx,
        &counts_100k_mq20,
        &counts_100k_mq30,
        tracked_opt.as_ref(),
        &site_counts,
    );
    let fingerprint_report = match (ann_opt.as_ref(), builtin_fp_opt, tracked_opt.as_ref()) {
        (Some(ann), _, Some(tr)) => {
            let mut fp_cfg = FingerprintConfig::for_profile(AssayProfile::Chromatin);
            fp_cfg.min_dp = cfg.fp_min_dp;
            let rep = authenticate_sample_with_sex(ann, tr, &site_counts, sex_qc.clone(), &fp_cfg);
            let fp_path = PathBuf::from(format!("{}.fingerprint.tsv", cfg.out_prefix.display()));
            write_fingerprint_tsv(&fp_path, &cfg.sample_name, &rep)?;
            let sites_path = PathBuf::from(format!("{}.fp_sites.tsv.gz", cfg.out_prefix.display()));
            let _ = write_fp_sites_tsv_gz(&sites_path, didx, ann, tr, &site_counts, 1)?;
            Some(rep)
        }
        (None, Some(builtin_fp), Some(tr)) => {
            let mut fp_cfg = FingerprintConfig::for_profile(AssayProfile::Chromatin);
            fp_cfg.min_dp = cfg.fp_min_dp;
            let rep = authenticate_panel_with_sex(
                builtin_fp,
                tr,
                &site_counts,
                sex_qc.clone(),
                &fp_cfg,
            );
            let fp_path = PathBuf::from(format!("{}.fingerprint.tsv", cfg.out_prefix.display()));
            write_fingerprint_tsv(&fp_path, &cfg.sample_name, &rep)?;
            let sites_path = PathBuf::from(format!("{}.fp_sites.tsv.gz", cfg.out_prefix.display()));
            let _ = write_fp_sites_tsv_gz_for_panel(&sites_path, builtin_fp, tr, &site_counts, 1)?;
            Some(rep)
        }
        _ => None,
    };

    // Phase 2: 18-locus forensic STR profiling
    let str_report = if cfg.emit_str && !str_idx.is_empty() {
        let rep = call_str_genotypes(&str_idx, &str_acc);
        let str_path = PathBuf::from(format!("{}.str.tsv", cfg.out_prefix.display()));
        write_str_tsv(&str_path, &cfg.sample_name, &rep)?;
        Some(rep)
    } else {
        None
    };

    // Phase 3: DNA CNV/LOH/HomDel/ecDNA (automatically skipped when --bait-bed is active,
    // because targeted bait enrichment breaks uniform whole-genome background assumptions).
    let (active_windows, window_label): (&[EnrichedWindow], &str) = match external_peaks.as_deref()
    {
        Some(ext) => (ext, "ExternalPeak"),
        None => (&internal_windows, "InternalWindow"),
    };
    let cnv_report = if cfg.emit_cnv && bait_idx.is_none() {
        let sc_opt = if site_counts.is_empty() {
            None
        } else {
            Some(site_counts.as_slice())
        };
        let cnv_cfg = CnvConfig {
            chrx_haploid: Some(is_haploid_chrx_sex(sex_qc.inferred_sex)),
            ..CnvConfig::default()
        };
        let rep = if cfg.assay == AssayPreset::HiChip {
            call_dna_cnv(
                didx,
                &anchor_frags,
                cfg.assay,
                active_windows,
                tracked_opt.as_ref(),
                sc_opt,
                &[],
                &cnv_cfg,
            )
        } else {
            call_dna_cnv_from_bins(
                didx,
                &counts_100k_mq20,
                &counts_25k_all,
                &counts_25k_all,
                total_cnv_anchors,
                false,
                tracked_opt.as_ref(),
                sc_opt,
                &[],
                &cnv_cfg,
            )
        };
        write_cnv_reports(&cfg.out_prefix, &rep)?;
        Some(rep)
    } else {
        None
    };

    // Phase 4C: 1 Mb x 1 Mb Translocation & ecDNA trans-hub screening
    // (skipped when --bait-bed is active; still writes header-only `.trans_hubs.tsv` for schema stability).
    let trans_hubs = if bait_idx.is_some() {
        Vec::new()
    } else {
        let focal_calls = cnv_report
            .as_ref()
            .map_or(&[][..], |r| r.focal_events.as_slice());
        trans_sv.call_translocations_and_ecdna_hubs(didx, focal_calls)
    };
    write_trans_hubs_tsv(&cfg.out_prefix, &trans_hubs)?;

    // Phase 3: Accessible-region / hotspot variants
    let var_cfg = VariantCallConfig::for_platform(cfg.platform);
    let variants = if let Some(ref vt) = var_target_opt {
        let calls = if materialize_1d_frags {
            call_accessible_variants(
                didx,
                &var_pileup,
                vt,
                &anchor_frags,
                active_windows,
                window_label,
                &var_cfg,
            )
        } else {
            call_accessible_variants_with_streaming_dp(
                didx,
                &var_pileup,
                vt,
                &streaming_var_pos,
                &streaming_var_dp,
                active_windows,
                window_label,
                &var_cfg,
            )
        };
        write_variant_outputs(&cfg.out_prefix, &cfg.sample_name, didx, &calls)?;
        calls
    } else {
        Vec::new()
    };

    // Phase 3: WASP-verified ASCA / ASB
    let asca_report = if let Some(ref tr) = tracked_opt {
        let asca_cfg = AscaConfig {
            wasp_enabled: cfg.enable_wasp,
            ..AscaConfig::default()
        };
        let rep = call_asca(didx, tr, &site_counts, active_windows, &asca_cfg);
        write_asca_tsv_gz(&cfg.out_prefix, &rep)?;
        Some(rep)
    } else {
        None
    };

    let elapsed_secs = t0.elapsed().as_secs_f64();
    let hic_qc_report = HicQcReport::from_accum(
        cfg.sample_name.clone(),
        cfg.assay,
        cfg.walks_policy.as_str().to_owned(),
        cfg.hic_dedup_wobble,
        hic_qc,
        total_duplicate_contacts,
        if materialize_1d_frags {
            Some(internal_window_frip)
        } else {
            None
        },
        if materialize_1d_frags && tss_sites_evaluated > 0 {
            Some(tss_enrichment)
        } else {
            None
        },
        elapsed_secs,
    )
    .with_bait_capture(bait_idx.as_ref().map(|b| b.finalize(cfg.keep_on_bait_only)));
    write_hic_qc_reports(&cfg.out_prefix, &hic_qc_report)?;

    // Build unified 2-line horizontal `.qc.tsv` summary
    let tot_contacts = hic_qc_report.accum.unique_contacts + hic_qc_report.accum.duplicate_contacts;
    let nrf = if tot_contacts > 0 {
        (hic_qc_report.accum.unique_contacts as f64) / (tot_contacts as f64)
    } else {
        0.0
    };
    let complexity = LibraryComplexity {
        total_fragments: tot_contacts,
        distinct_fragments: hic_qc_report.accum.unique_contacts,
        duplicate_fragments: hic_qc_report.accum.duplicate_contacts,
        m1: hic_qc_report.accum.unique_contacts,
        m2: 0,
        nrf,
        pbc1: nrf,
        pbc2: 0.0,
    };
    let insert_qc = InsertSizeQc::default();
    let signal_qc = compute_signal_qc(
        didx,
        &anchor_frags,
        cfg.assay,
        tss_enrichment,
        tss_sites_evaluated,
        &insert_qc,
        &complexity,
    );
    let qc = ChromatinQcReport {
        sample_name: cfg.sample_name.clone(),
        assay: cfg.assay,
        total_read_pairs: total_pairs,
        mapped_pairs,
        concordant_pairs: hic_qc_report.accum.unique_contacts + hic_qc_report.accum.duplicate_contacts,
        chrm_pairs: hic_qc_report.accum.chrm_pairs,
        chrm_pct: hic_qc_report.chrm_pct,
        blacklist_frags,
        blacklist_pct: if !anchor_frags.is_empty() {
            100.0 * (blacklist_frags as f64) / (anchor_frags.len() as f64)
        } else {
            0.0
        },
        adapter_trimmed_pct: if total_pairs > 0 {
            100.0 * (adapter_trimmed as f64) / (total_pairs as f64)
        } else {
            0.0
        },
        polyg_trimmed_pct: if total_pairs > 0 {
            100.0 * (polyg_trimmed as f64) / (total_pairs as f64)
        } else {
            0.0
        },
        complexity,
        insert_qc,
        tss_enrichment,
        tss_sites_evaluated,
        internal_windows_count: internal_windows.len(),
        internal_windows_bp: internal_windows
            .iter()
            .map(|w| (w.end - w.start) as u64)
            .sum(),
        internal_window_frip,
        external_peaks_count,
        external_peak_frip,
        track_norm_mode: resolved_norm,
        track_scale_factor: track_scale,
        cpm_scale_factor: cpm_scale,
        spikein_species,
        spikein_unique_reads,
        spikein_scale_factor,
        signal_qc,
        elapsed_secs,
    };
    let lqc_path = PathBuf::from(format!("{}.qc.tsv", cfg.out_prefix.display()));
    write_unified_qc_tsv(
        &lqc_path,
        &qc,
        &sex_qc,
        fingerprint_report.as_ref(),
        microbial_report_opt.as_ref(),
        cnv_report.as_ref(),
        if cfg.emit_variants {
            Some(&variants)
        } else {
            None
        },
        asca_report.as_ref(),
        qc_skipped,
    )?;

    Ok(ProfileOutputs {
        qc,
        fragments_written: 0,
        bedgraph_intervals,
        bigwig_written,
        internal_windows,
        circular_rf_pairs: Vec::new(),
        sex_qc,
        fingerprint: fingerprint_report,
        microbial: microbial_report_opt,
        str_report,
        cnv_report,
        variants,
        asca_report,
        hic_qc: Some(hic_qc_report),
        pairs_written,
        trans_hubs,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ann::{build_gann_from_files, drongo_build_gann_config, BuildGannConfig};
    use crate::pipeline::run_profile;
    use drongo_align::WalksPolicy;
    use drongo_index::seq::revcomp;
    use drongo_index::{build_didx_from_files, IndexBuildConfig};
    use flate2::read::MultiGzDecoder;
    use std::fs::File;
    use std::io::{Read, Write};

    #[test]
    fn test_phase4_hic_and_hichip_end_to_end_sv_alleles_and_determinism() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("hic_e2e.fa");
        let didx_path = dir.path().join("hic_e2e.didx");
        let lann_path = dir.path().join("hic_e2e.lann");
        let fp_path = dir.path().join("fp.tsv");

        // Build 2 synthetic 8 Mb chromosomes so 1 Mb x 1 Mb translocation matrix has >= 6x6 Mb frame!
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
        let chr1 = make_seq(0x1111_2222_3333_4444, 6_000_000);
        let chr2 = make_seq(0x5555_6666_7777_8888, 6_000_000);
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
                minimizer_k: 17,
                minimizer_w: 10,
                max_occ: 500,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        // Plant a tracked SNP at chr1:1_500_050 (0-based) -> 1-based 1_500_051
        let snp_pos0 = 1_500_050usize;
        let ref_b = chr1[snp_pos0];
        let alt_b = match ref_b {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        };
        {
            let mut f = File::create(&fp_path).unwrap();
            writeln!(f, "Chrom\tPos\tRef\tAlt\tMAF").unwrap();
            writeln!(
                f,
                "chr1\t{}\t{}\t{}\t0.40",
                snp_pos0 + 1,
                ref_b as char,
                alt_b as char
            )
            .unwrap();
        }
        build_gann_from_files(
            &lann_path,
            &BuildGannConfig {
                fp_snps_path: Some(fp_path),
                ..drongo_build_gann_config()
            },
        )
        .unwrap();

        // Synthesize Hi-C FASTQ pairs covering:
        // 1. Short FR (< 750 bp) + RF self-circle (< 1 kb)
        // 2. Long-range cis (>= 20 kb & >= 1 Mb) including chimeric 75+75 RU rescue
        // 3. Wobble duplicates (+2 bp shift on pos1/pos2)
        // 4. Translocation cluster in chr1:[2..4 Mb] x chr2:[2..4 Mb] + uniform trans background
        // 5. Allele-tagged cis contacts overlapping chr1:1_500_050 (REF and ALT)
        let r1_fq = dir.path().join("r1.fq");
        let r2_fq = dir.path().join("r2.fq");
        {
            let mut f1 = File::create(&r1_fq).unwrap();
            let mut f2 = File::create(&r2_fq).unwrap();
            let q150 = "I".repeat(150);
            let mut rid = 0usize;
            let mut write_pair = |s1: &[u8], s2: &[u8]| {
                rid += 1;
                writeln!(f1, "@read_{rid}/1").unwrap();
                f1.write_all(s1).unwrap();
                writeln!(f1, "\n+\n{}", &q150[..s1.len()]).unwrap();
                writeln!(f2, "@read_{rid}/2").unwrap();
                f2.write_all(s2).unwrap();
                writeln!(f2, "\n+\n{}", &q150[..s2.len()]).unwrap();
            };

            // (a) 20 short FR pairs (< 500 bp)
            for k in 0..20 {
                let p = 50_000 + k * 500;
                write_pair(&chr1[p..p + 120], &revcomp(&chr1[p + 200..p + 320]));
            }
            // (b) 10 RF self-circle pairs (< 1 kb)
            for k in 0..10 {
                let p = 100_000 + k * 500;
                write_pair(&revcomp(&chr1[p..p + 120]), &chr1[p + 250..p + 370]);
            }
            // (c) 15 long-range cis (>= 100 kb) + 10 exact/wobble duplicates (+2 bp)
            for k in 0..15 {
                let p1 = 500_000 + k * 2_000;
                let p2 = 750_000 + k * 2_000;
                write_pair(&chr1[p1..p1 + 120], &revcomp(&chr1[p2..p2 + 120]));
                if k < 10 {
                    // +2 bp wobble duplicate -> must be collapsed!
                    write_pair(&chr1[p1 + 2..p1 + 122], &revcomp(&chr1[p2 + 2..p2 + 122]));
                }
            }
            // (d) 5 chimeric 75+75 RU-rescued pairs
            for k in 0..5 {
                let a = 900_000 + k * 1_000;
                let b = 1_200_000 + k * 1_000;
                let mut chim_r1 = Vec::with_capacity(150);
                chim_r1.extend_from_slice(&chr1[a..a + 75]);
                chim_r1.extend_from_slice(&chr1[b..b + 75]);
                let mate_r2 = revcomp(&chr1[b + 120..b + 240]);
                write_pair(&chim_r1, &mate_r2);
            }
            // (e) 6 allele-tagged contacts (3 REF, 3 ALT) at chr1:1_500_050 <-> chr1:1_800_000
            for k in 0..6 {
                let p1 = snp_pos0 - 40 - k * 10;
                let mut seg = chr1[p1..p1 + 120].to_vec();
                if k >= 3 {
                    seg[snp_pos0 - p1] = alt_b;
                }
                let p2 = 1_800_000 + k * 500;
                write_pair(&seg, &revcomp(&chr1[p2..p2 + 120]));
            }
            // (f) Uniform trans background across all 6x6 Mb (1 pair per bin pair) + strong 2x2 Mb
            //     t(chr1;chr2) translocation block at chr1:[2..4 Mb] x chr2:[2..4 Mb]
            for b1 in 0..6usize {
                for b2 in 0..6usize {
                    let p1 = b1 * 1_000_000 + 200_000 + b2 * 1_000;
                    let p2 = b2 * 1_000_000 + 200_000 + b1 * 1_000;
                    write_pair(&chr1[p1..p1 + 120], &revcomp(&chr2[p2..p2 + 120]));
                }
            }
            for &b1 in &[2usize, 3] {
                for &b2 in &[2usize, 3] {
                    for j in 0..12usize {
                        let p1 = b1 * 1_000_000 + 300_000 + j * 1_500;
                        let p2 = b2 * 1_000_000 + 300_000 + j * 1_500;
                        write_pair(&chr1[p1..p1 + 120], &revcomp(&chr2[p2..p2 + 120]));
                    }
                }
            }
        }

        // 1. Run Hi-C with allele pairs + `.lann` DB on 1 thread vs 4 threads -> bitwise identical!
        let out_t1 = dir.path().join("hic_t1");
        let out_t4 = dir.path().join("hic_t4");
        let mut cfg_t1 = ProfileConfig::for_assay(
            r1_fq.clone(),
            Some(r2_fq.clone()),
            out_t1.clone(),
            AssayPreset::Hic,
        );
        cfg_t1.ann_db = Some(lann_path.clone());
        cfg_t1.emit_allele_pairs = true;
        cfg_t1.walks_policy = WalksPolicy::FiveUnique;
        cfg_t1.hic_dedup_wobble = 3;
        cfg_t1.enable_adapter_trim = false;

        let mut cfg_t4 = cfg_t1.clone();
        cfg_t4.out_prefix = out_t4.clone();
        cfg_t4.sample_name = cfg_t1.sample_name.clone();

        let pool1 = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let res1 = pool1.install(|| run_profile(&didx, &cfg_t1).unwrap());
        let pool4 = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let res4 = pool4.install(|| run_profile(&didx, &cfg_t4).unwrap());

        assert_eq!(res1.pairs_written, res4.pairs_written);
        assert!(res1.pairs_written > 100);
        let hqc = res1.hic_qc.as_ref().unwrap();
        assert_eq!(hqc.accum.pair_type_counts[drongo_align::PairType::RU as usize], 5);
        assert!(hqc.accum.duplicate_contacts >= 10, "expected >= 10 wobble dups dropped, got {}", hqc.accum.duplicate_contacts);
        assert!(hqc.accum.cis_lt_1k_fr >= 15);
        assert!(hqc.accum.cis_lt_1k_rf >= 8);
        assert!(hqc.accum.cis_ge_20k() >= 20);
        assert!(hqc.accum.trans_contacts >= 60);

        // Verify translocation detection in `.trans_hubs.tsv`
        assert!(
            res1.trans_hubs.iter().any(|h| h.call_type.contains("Translocation")),
            "expected t(chr1;chr2) translocation call, got {:?}",
            res1.trans_hubs
        );

        // Verify bitwise identity of `.pairs.gz` decompressed payload, `.ps_curve.tsv`, `.trans_hubs.tsv`
        let read_gz = |p: PathBuf| -> String {
            let mut s = String::new();
            MultiGzDecoder::new(File::open(p).unwrap())
                .read_to_string(&mut s)
                .unwrap();
            s
        };
        let pairs_t1 = read_gz(PathBuf::from(format!("{}.pairs.gz", out_t1.display())));
        let pairs_t4 = read_gz(PathBuf::from(format!("{}.pairs.gz", out_t4.display())));
        assert_eq!(pairs_t1, pairs_t4, "-t 1 and -t 4 .pairs.gz must be bitwise identical!");
        assert!(pairs_t1.contains("\tR\t."));
        assert!(pairs_t1.contains("\tA\t."));
        assert_eq!(
            std::fs::read_to_string(format!("{}.ps_curve.tsv", out_t1.display())).unwrap(),
            std::fs::read_to_string(format!("{}.ps_curve.tsv", out_t4.display())).unwrap()
        );
        assert_eq!(
            std::fs::read_to_string(format!("{}.trans_hubs.tsv", out_t1.display())).unwrap(),
            std::fs::read_to_string(format!("{}.trans_hubs.tsv", out_t4.display())).unwrap()
        );

        // 2. Run HiChIP with `--emit-bigwig` -> verifies 1D anchor track & BigWig emission + Loris `.fp_sites.tsv.gz`
        let out_hc = dir.path().join("hichip");
        let mut cfg_hc = ProfileConfig::for_assay(r1_fq, Some(r2_fq), out_hc.clone(), AssayPreset::HiChip);
        cfg_hc.ann_db = Some(lann_path);
        cfg_hc.emit_bigwig = true;
        cfg_hc.enable_adapter_trim = false;
        let res_hc = run_profile(&didx, &cfg_hc).unwrap();
        assert!(res_hc.bigwig_written);
        assert!(PathBuf::from(format!("{}.bw", out_hc.display())).exists());
        assert!(PathBuf::from(format!("{}.pairs.gz", out_hc.display())).exists());
        assert!(PathBuf::from(format!("{}.fp_sites.tsv.gz", out_hc.display())).exists());
    }

    #[test]
    fn test_hic_overlapping_fr_variant_dedup_and_wasp_pass_and() {
        use drongo_align::{CigarOp, ReadAlignment};
        use drongo_index::seq::revcomp;
        use drongo_index::{build_didx_from_files, IndexBuildConfig, MmapDidx};
        use std::io::Write;

        // 1. Overlapping site_events merge MUST AND `wasp_pass` (true && false => false)
        let ev1s = vec![
            SiteObsEvent {
                frag_local_idx: 0,
                site_idx: 7,
                is_alt: true,
                is_rc: false,
                wasp_pass: true,
            },
            SiteObsEvent {
                frag_local_idx: 0,
                site_idx: 8,
                is_alt: false,
                is_rc: false,
                wasp_pass: true,
            },
        ];
        let ev2s = vec![
            SiteObsEvent {
                frag_local_idx: 0,
                site_idx: 7,
                is_alt: true,
                is_rc: true,
                wasp_pass: false,
            },
            SiteObsEvent {
                frag_local_idx: 0,
                site_idx: 8,
                is_alt: false,
                is_rc: true,
                wasp_pass: true,
            },
        ];
        let mut merged = Vec::new();
        merge_hic_overlapping_site_events(&ev1s, &ev2s, &mut merged);
        assert_eq!(merged.len(), 2);
        let s7 = merged.iter().find(|e| e.site_idx == 7).unwrap();
        let s8 = merged.iter().find(|e| e.site_idx == 8).unwrap();
        assert!(!s7.wasp_pass, "overlapping mate WASP failure must propagate via AND");
        assert!(s8.wasp_pass);

        // 2. Short FR overlapping Hi-C mates carrying the same SNV must emit ONE VarObsEvent (not 2!)
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("hic_ov.fa");
        let didx_path = dir.path().join("hic_ov.didx");
        let bases = *b"ACGT";
        let mut st = 0xCAFE_1234_5678_ABCDu64;
        let mut seq: Vec<u8> = (0..10_000)
            .map(|_| {
                st = mix64(st);
                bases[(st & 3) as usize]
            })
            .collect();
        seq[1_050] = b'A';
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

        // R1 covers [1000..1100), R2 (rc) covers [1020..1120); both have A>G at pos 1050
        let mut r1_seq = seq[1_000..1_100].to_vec();
        r1_seq[50] = b'G';
        let mut r2_genomic = seq[1_020..1_120].to_vec();
        r2_genomic[30] = b'G';
        let r2_seq = revcomp(&r2_genomic);
        let q_hi = vec![b'I'; 100];
        let aln1 = ReadAlignment {
            chrom_id: 0,
            pos_0based: 1_000,
            ref_len: 100,
            is_rc: false,
            mapq: 60,
            score: 194,
            second_best_score: 0,
            mismatches: 1,
            indels: 0,
            left_clip: 0,
            right_clip: 0,
            cigar: smallvec::smallvec![CigarOp::Match(100)],
        };
        let aln2 = ReadAlignment {
            chrom_id: 0,
            pos_0based: 1_020,
            ref_len: 100,
            is_rc: true,
            mapq: 60,
            score: 194,
            second_best_score: 0,
            mismatches: 1,
            indels: 0,
            left_clip: 0,
            right_clip: 0,
            cigar: smallvec::smallvec![CigarOp::Match(100)],
        };
        let mut ref_buf = Vec::new();
        let mut out = Vec::new();
        collect_hic_pair_var_obs(
            &didx,
            &vt,
            0,
            &aln1,
            &r1_seq,
            &q_hi,
            false,
            &aln2,
            &r2_seq,
            &q_hi,
            false,
            &mut ref_buf,
            &mut out,
        );
        assert_eq!(
            out.len(),
            1,
            "overlapping short FR Hi-C mates must collapse to 1 variant obs, got {out:?}"
        );
        assert_eq!(out[0].pos_0based, 1_050);
    }

    #[test]
    fn test_ultima_se_microc_pipeline_e2e_dedup_and_determinism() {
        use drongo_align::{SePairPosMode, SequencingPlatform};
        use drongo_index::{build_didx_from_files, IndexBuildConfig, MmapDidx};
        use drongo_index::seq::{mix64, revcomp};
        use flate2::read::MultiGzDecoder;
        use std::fs::File;
        use std::io::{Read, Write};

        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("ultima_e2e.fa");
        let didx_path = dir.path().join("ultima_e2e.didx");
        let fq_path = dir.path().join("ultima_se.fq");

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
        let chr1 = make_seq(0x1111_2222_3333_4444, 150_000);
        let chr2 = make_seq(0x5555_6666_7777_8888, 150_000);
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

        // Build synthetic Ultima SE Micro-C FASTQ:
        // - 20 unique trans ligation reads + 20 RC PCR duplicates (different 3' read-length caps -> must dedup in Junction mode!)
        // - 10 unique cis long-range reads (chr1:10k..10.07k + chr1:90k..90.07k)
        // - 15 unligated linear single-segment reads
        {
            let mut f = File::create(&fq_path).unwrap();
            let mut rid = 0usize;
            let mut emit = |seq: &[u8]| {
                rid += 1;
                let qual = vec![b'I'; seq.len()];
                writeln!(f, "@UG_{rid}").unwrap();
                f.write_all(seq).unwrap();
                writeln!(f, "\n+").unwrap();
                f.write_all(&qual).unwrap();
                writeln!(f).unwrap();
            };

            for k in 0..20usize {
                let p1 = 5_000 + k * 500;
                let p2 = 10_000 + k * 500;
                let mut fwd = Vec::with_capacity(140);
                fwd.extend_from_slice(&chr1[p1..p1 + 70]);
                fwd.extend_from_slice(&chr2[p2..p2 + 70]);
                emit(&fwd);
                // RC duplicate with 15 bp shorter outer 3' end (simulating variable Ultima read length!)
                let mut rc_dup = Vec::with_capacity(125);
                rc_dup.extend_from_slice(&revcomp(&chr2[p2..p2 + 70]));
                rc_dup.extend_from_slice(&revcomp(&chr1[p1 + 15..p1 + 70]));
                emit(&rc_dup);
            }
            for k in 0..10usize {
                let p1 = 30_000 + k * 500;
                let p2 = 90_000 + k * 500;
                let mut cis = Vec::with_capacity(140);
                cis.extend_from_slice(&chr1[p1..p1 + 70]);
                cis.extend_from_slice(&chr1[p2..p2 + 70]);
                emit(&cis);
            }
            for k in 0..15usize {
                let p = 110_000 + k * 400;
                emit(&chr1[p..p + 130]);
            }
        }

        let run_once = |prefix: &str, threads: usize| -> (ProfileOutputs, Vec<u8>) {
            let out_p = dir.path().join(prefix);
            let mut cfg = ProfileConfig::for_assay(
                fq_path.clone(),
                None,
                out_p.clone(),
                AssayPreset::MicroC,
            );
            cfg.apply_platform(SequencingPlatform::Ultima);
            cfg.se_pair_pos = SePairPosMode::Junction;
            cfg.enable_builtin_qc = false;
            cfg.emit_cnv = false;
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            let res = pool.install(|| run_hic_profile(&didx, &cfg).unwrap());
            let mut gz = MultiGzDecoder::new(
                File::open(format!("{}.pairs.gz", out_p.display())).unwrap(),
            );
            let mut pairs_txt = Vec::new();
            gz.read_to_end(&mut pairs_txt).unwrap();
            (res, pairs_txt)
        };

        let (res1, pairs1) = run_once("se_t1", 1);
        let (_res4, pairs4) = run_once("se_t4", 4);

        let hqc = res1.hic_qc.as_ref().unwrap();
        assert_eq!(hqc.accum.total_pairs, 65);
        assert_eq!(
            hqc.accum.unique_contacts, 30,
            "20 trans (+20 variable-length RC dups collapsed!) + 10 cis = 30 unique contacts, got {}",
            hqc.accum.unique_contacts
        );
        assert_eq!(hqc.accum.trans_contacts, 20);
        assert_eq!(hqc.accum.cis_contacts, 10);
        assert_eq!(res1.pairs_written, 30);
        assert_eq!(
            pairs1, pairs4,
            "SE Ultima Micro-C .pairs.gz must be byte-for-bit identical between -t 1 and -t 4!"
        );

        // Also verify parallel multi-lane SE gzip reading (`lane1.fq.gz,lane2.fq.gz,lane3.fq.gz`)
        // produces exact contact counts and bit-for-bit identical .pairs.gz across -t 1 vs -t 4!
        {
            use flate2::write::GzEncoder;
            use flate2::Compression;
            let raw_lines: Vec<String> = std::fs::read_to_string(&fq_path)
                .unwrap()
                .lines()
                .map(str::to_owned)
                .collect();
            let n_rec = raw_lines.len() / 4;
            let mut lane_paths = Vec::new();
            for li in 0..3usize {
                let lp = dir.path().join(format!("se_lane_{li}.fq.gz"));
                let mut gz = GzEncoder::new(File::create(&lp).unwrap(), Compression::fast());
                for r in (li..n_rec).step_by(3) {
                    for k in 0..4 {
                        writeln!(gz, "{}", raw_lines[r * 4 + k]).unwrap();
                    }
                }
                gz.finish().unwrap();
                lane_paths.push(lp.to_string_lossy().into_owned());
            }
            let joined = PathBuf::from(lane_paths.join(","));
            let run_ml = |prefix: &str, threads: usize| {
                let out_p = dir.path().join(prefix);
                let mut cfg = ProfileConfig::for_assay(
                    joined.clone(),
                    None,
                    out_p.clone(),
                    AssayPreset::MicroC,
                );
                cfg.apply_platform(SequencingPlatform::Ultima);
                cfg.se_pair_pos = SePairPosMode::Junction;
                cfg.enable_builtin_qc = false;
                cfg.emit_cnv = false;
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .unwrap();
                let res = pool.install(|| run_hic_profile(&didx, &cfg).unwrap());
                let mut gz = MultiGzDecoder::new(
                    File::open(format!("{}.pairs.gz", out_p.display())).unwrap(),
                );
                let mut txt = Vec::new();
                gz.read_to_end(&mut txt).unwrap();
                (res, txt)
            };
            let (ml1, p_ml1) = run_ml("ml_se_t1", 1);
            let (_ml4, p_ml4) = run_ml("ml_se_t4", 4);
            assert_eq!(ml1.hic_qc.as_ref().unwrap().accum.total_pairs, 65);
            assert_eq!(ml1.hic_qc.as_ref().unwrap().accum.unique_contacts, 30);
            assert_eq!(p_ml1, p_ml4, "Multi-lane SE .pairs.gz must be deterministic (-t 1 == -t 4)");
        }
    }

    #[test]
    fn test_capture_hic_bait_bed_qc_filtering_and_guardrails() {
        use drongo_index::{build_didx_from_files, IndexBuildConfig, MmapDidx};
        use flate2::read::MultiGzDecoder;
        use std::fs::File;
        use std::io::{Read, Write};

        let dir = tempfile::tempdir().unwrap();
        let make_chr = |len: usize, seed: u64| -> Vec<u8> {
            let mut x = seed;
            let mut seq = vec![0u8; len];
            for b in &mut seq {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                *b = b"ACGT"[((x >> 62) & 3) as usize];
            }
            seq
        };
        let chr1 = make_chr(60_000, 0x1234_5678_9abc_def1);
        let chr2 = make_chr(60_000, 0xfeed_face_cafe_babe);
        let fa_path = dir.path().join("cap.fa");
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&chr1).unwrap();
            writeln!(f, "\n>chr2").unwrap();
            f.write_all(&chr2).unwrap();
            writeln!(f).unwrap();
        }
        let didx_path = dir.path().join("cap.didx");
        build_didx_from_files(
            &fa_path,
            None,
            None,
            &didx_path,
            &IndexBuildConfig {
                minimizer_k: 15,
                minimizer_w: 5,
                embed_grch38_metadata: false,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        // Bait BED: 2 regions on chr1 (10000..11000, 20000..21000) and 1 unused region on chr2 (45000..46000)
        let bait_bed = dir.path().join("baits.bed");
        {
            let mut bf = File::create(&bait_bed).unwrap();
            writeln!(bf, "chr1\t10000\t11000").unwrap();
            writeln!(bf, "chr1\t20000\t21000").unwrap();
            writeln!(bf, "chr2\t45000\t46000").unwrap();
        }

        // Synthesize 30 PE pairs:
        //  - 10 bait-bait (chr1:10200.. <-> chr1:20200..)
        //  - 10 bait-other (chr1:10400.. <-> chr2:15000..)
        //  - 10 off-bait (chr1:40000.. <-> chr2:25000..)
        let r1_path = dir.path().join("cap_R1.fq");
        let r2_path = dir.path().join("cap_R2.fq");
        {
            let mut f1 = File::create(&r1_path).unwrap();
            let mut f2 = File::create(&r2_path).unwrap();
            let q = "I".repeat(100);
            for i in 0..10usize {
                let p1 = 10_100 + i * 30;
                let p2 = 20_100 + i * 30;
                writeln!(f1, "@bb_{i}/1\n{}\n+\n{q}", std::str::from_utf8(&chr1[p1..p1 + 100]).unwrap()).unwrap();
                writeln!(f2, "@bb_{i}/2\n{}\n+\n{q}", std::str::from_utf8(&chr1[p2..p2 + 100]).unwrap()).unwrap();
            }
            for i in 0..10usize {
                let p1 = 10_500 + i * 30;
                let p2 = 15_000 + i * 30;
                writeln!(f1, "@bo_{i}/1\n{}\n+\n{q}", std::str::from_utf8(&chr1[p1..p1 + 100]).unwrap()).unwrap();
                writeln!(f2, "@bo_{i}/2\n{}\n+\n{q}", std::str::from_utf8(&chr2[p2..p2 + 100]).unwrap()).unwrap();
            }
            for i in 0..10usize {
                let p1 = 40_000 + i * 30;
                let p2 = 25_000 + i * 30;
                writeln!(f1, "@off_{i}/1\n{}\n+\n{q}", std::str::from_utf8(&chr1[p1..p1 + 100]).unwrap()).unwrap();
                writeln!(f2, "@off_{i}/2\n{}\n+\n{q}", std::str::from_utf8(&chr2[p2..p2 + 100]).unwrap()).unwrap();
            }
        }

        // 1. Run with --bait-bed (unfiltered .pairs.gz) -> all 30 pairs written, exact 20/30 = 66.67% capture QC, CNV & trans_hubs auto-skipped!
        let out_all = dir.path().join("cap_all");
        let mut cfg_all = ProfileConfig::for_assay(
            r1_path.clone(),
            Some(r2_path.clone()),
            out_all.clone(),
            AssayPreset::Hic,
        );
        cfg_all.bait_bed = Some(bait_bed.clone());
        cfg_all.enable_builtin_qc = false;
        cfg_all.enable_adapter_trim = false;
        cfg_all.emit_cnv = true; // Must still be auto-skipped by bait guardrail!
        let res_all = run_hic_profile(&didx, &cfg_all).unwrap();
        assert!(res_all.cnv_report.is_none(), "CNV must be auto-skipped when --bait-bed is active");
        assert!(res_all.trans_hubs.is_empty(), "trans_hubs must be auto-skipped when --bait-bed is active");
        assert_eq!(res_all.pairs_written, 30);
        let bc_all = res_all.hic_qc.as_ref().unwrap().bait_capture.as_ref().unwrap();
        assert_eq!(bc_all.bait_regions, 3);
        assert_eq!(bc_all.bait_total_bp, 3000);
        assert_eq!(bc_all.bait_regions_covered, 2);
        assert_eq!(bc_all.bait_bait_pairs, 10);
        assert_eq!(bc_all.bait_other_pairs, 10);
        assert_eq!(bc_all.off_bait_pairs, 10);
        assert_eq!(bc_all.on_bait_pairs, 20);
        assert!((bc_all.capture_efficiency_pct - 66.6667).abs() < 0.05);
        assert!(!bc_all.filtered_pairs_emitted);

        // 2. Run with --bait-bed + --keep-on-bait-only (-t 1 vs -t 4) -> only 20 on-bait pairs emitted, bit-exact!
        let run_filt = |name: &str, threads: usize| {
            let out_p = dir.path().join(name);
            let mut cfg = ProfileConfig::for_assay(
                r1_path.clone(),
                Some(r2_path.clone()),
                out_p.clone(),
                AssayPreset::Hic,
            );
            cfg.bait_bed = Some(bait_bed.clone());
            cfg.keep_on_bait_only = true;
            cfg.enable_builtin_qc = false;
            cfg.enable_adapter_trim = false;
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            let res = pool.install(|| run_hic_profile(&didx, &cfg).unwrap());
            let mut gz = MultiGzDecoder::new(File::open(format!("{}.pairs.gz", out_p.display())).unwrap());
            let mut txt = Vec::new();
            gz.read_to_end(&mut txt).unwrap();
            let qc_txt = std::fs::read_to_string(format!("{}.hic_qc.tsv", out_p.display())).unwrap();
            (res, txt, qc_txt)
        };
        let (rf1, p1, q1) = run_filt("filt_t1", 1);
        let (_rf4, p4, q4) = run_filt("filt_t4", 4);
        assert_eq!(rf1.pairs_written, 20);
        let bc_f = rf1.hic_qc.as_ref().unwrap().bait_capture.as_ref().unwrap();
        assert!(bc_f.filtered_pairs_emitted);
        assert_eq!(bc_f.on_bait_pairs, 20);
        assert_eq!(bc_f.off_bait_pairs, 10);
        assert_eq!(p1, p4, "Filtered Capture Hi-C .pairs.gz must be deterministic across threads");
        assert!(q1.contains("Capture_Efficiency_Pct\t66.67"));
        assert!(q1.contains("Pairs_Filtered_To_Baits\ttrue"));
        assert_eq!(
            q1.replace("filt_t1", "S"),
            q4.replace("filt_t4", "S"),
            ".hic_qc.tsv must be deterministic across threads"
        );
    }
}
