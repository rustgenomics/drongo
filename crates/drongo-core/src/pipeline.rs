//! Wave-parallel, bit-for-bit deterministic single-pass chromatin profiling pipeline
//! (`drongo profile`): Wave-0 adapter/poly-G/dovetail detection -> parallel alignment ->
//! deterministic 256-way unclipped-5' dedup -> coordinate-sorted BGZF `.fragments.bed.gz`,
//! optional `.bedGraph.gz` & BigWig v4 `.bw`, internal enriched-window FRiP, and chromatin QC.

use crate::ann::{bind_ann_to_didx, MmapAnn};
use crate::asca::{call_asca, write_asca_tsv_gz, AscaConfig, AscaReport};
use crate::chromatin_qc::{
    compute_signal_qc, compute_tss_enrichment, count_blacklist_fragments,
    count_fragments_in_windows, find_internal_enriched_windows, load_peaks_bed,
    write_chromatin_qc_tsv, write_unified_qc_tsv, ChromatinQcReport, EnrichedWindow, InsertSizeQc,
};
use crate::cnv::{call_dna_cnv, is_haploid_chrx_sex, write_cnv_reports, CnvConfig, CnvReport};
use crate::fingerprint::{
    authenticate_panel_with_sex, authenticate_sample, builtin_depmap_panel, infer_dna_sex,
    write_fingerprint_tsv, write_fp_sites_tsv_gz, write_fp_sites_tsv_gz_for_panel, AssayProfile,
    DnaSexQcReport, FingerprintConfig, SampleFingerprintReport, SiteObsEvent, TrackedSiteCounts,
    TrackedSiteIndex,
};
use crate::hic_qc::HicQcReport;
use crate::hic_sv::TransHubCall;
use crate::microbial::{
    build_microbial_screen, builtin_microbial_panel, builtin_microbial_screen, summarize_microbial,
    write_microbial_tsv, MicrobialAccum, MicrobialQcReport, MicrobialScreenIndex, SpikeInSpecies,
};
use crate::str_profiler::{
    call_str_genotypes, write_str_tsv, StrAccum, StrProfileReport, StrProfilerIndex,
};
use crate::tracks::{
    build_bedgraph_tracks, write_bedgraph_gz, write_bigwig_track, write_fragments_bed_gz,
    SignalMode, TrackNormMode,
};
use crate::variants::{
    call_accessible_variants, collect_paired_var_obs_with_buf, collect_single_var_obs_with_buf,
    write_variant_outputs, VarObsEvent, VariantCall, VariantCallConfig, VariantPileup,
    VariantTargetIndex,
};
use crate::Result;
use drongo_align::{
    align_paired_reads, align_single_read, compute_paired_trim, compute_single_trim,
    paired_fragment_key, probe_adapter_profile_paired, probe_adapter_profile_single,
    single_fragment_key, AlignConfig, AlignScratch, AssayPreset, CircularDiscordantPair,
    DedupDecision, FastqReader, FragmentDeduper, LibraryComplexity, PairedAlignOutcome,
    PairedFastqReader, PairedQualChunk, QualFastqChunk, SePairPosMode, SequencingPlatform,
    SingleAlignOutcome, Tn5ShiftMode, UmiMode, UniqueFragment, WalksPolicy, DEFAULT_CHUNK_SIZE,
};
use drongo_index::MmapDidx;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::path::PathBuf;
use std::sync::mpsc;
use std::time::Instant;

/// Configuration for `drongo profile`.
#[derive(Clone, Debug)]
pub struct ProfileConfig {
    pub r1: PathBuf,
    pub r2: Option<PathBuf>,
    pub interleaved: bool,
    pub out_prefix: PathBuf,
    pub sample_name: String,
    pub assay: AssayPreset,
    /// Sequencing chemistry preset (`Illumina` default; `Ultima` adjusts homopolymer gap/Gotoh,
    /// skips NovaSeq poly-G trimming, filters homopolymer indels, and disables STRs by default).
    pub platform: SequencingPlatform,
    pub tn5_mode: Tn5ShiftMode,
    pub umi_mode: UmiMode,
    pub enable_dedup: bool,
    pub enable_adapter_trim: bool,
    pub keep_chrm: bool,
    pub min_mapq: u8,
    pub emit_fragments: bool,
    pub emit_bedgraph: bool,
    pub emit_bigwig: bool,
    pub signal_mode: SignalMode,
    pub track_norm: TrackNormMode,
    pub spikein_species: String,
    pub min_spikein_reads: u64,
    pub ann_db: Option<PathBuf>,
    /// Enable zero-setup built-in DepMap (8,000 SNPs × 1,069 lines) + 35-taxon microbial/viral/cross-species & 17-cassette
    /// vector QC when `ann_db` is `None` (default `true`; disable via `--no-qc`).
    pub enable_builtin_qc: bool,
    pub fp_min_dp: u32,
    pub emit_str: bool,
    pub emit_cnv: bool,
    pub emit_variants: bool,
    pub enable_wasp: bool,
    pub peaks_bed: Option<PathBuf>,
    /// 3D Hi-C / Micro-C / HiChIP walk resolution policy (`5unique`, `5any`, `all`, `mask`).
    pub walks_policy: WalksPolicy,
    /// Single-end chimeric 3D coordinate mode (`junction` (default) or `outer`).
    pub se_pair_pos: SePairPosMode,
    /// 3D 2D-coordinate PCR/optical dedup wobble tolerance in bp (default `3`).
    pub hic_dedup_wobble: u32,
    /// Emit 4DN BGZF `.pairs.gz` in 3D conformation modes (default `true` for `hic`/`microc`/`hichip`).
    pub emit_pairs: bool,
    /// Append WASP-verified `allele1` / `allele2` columns (`R`/`A`/`.`) to `.pairs.gz`.
    pub emit_allele_pairs: bool,
    /// In-memory contact buffer cap (MB) before spilling sorted runs to disk (default `2048`).
    pub max_hic_mem_mb: usize,
    /// Optional Capture Hi-C / PCHi-C / RCMC bait BED (`plain` or `.gz`) for capture efficiency QC
    /// and automatic uniform-background CNV/trans-hub guardrails.
    pub bait_bed: Option<PathBuf>,
    /// Optional symmetric padding (bp) applied to `--bait-bed` intervals (default `0`).
    pub bait_pad: u32,
    /// When `bait_bed` is set, emit only contacts with >= 1 anchor overlapping a bait into `.pairs.gz`.
    pub keep_on_bait_only: bool,
    pub align: AlignConfig,
}

impl ProfileConfig {
    pub fn for_assay(r1: PathBuf, r2: Option<PathBuf>, out_prefix: PathBuf, assay: AssayPreset) -> Self {
        let sample_name = out_prefix
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("SAMPLE")
            .to_owned();
        let align = AlignConfig {
            max_insert_size: assay.default_max_insert(),
            min_read_len: assay.default_min_read_len(),
            ..AlignConfig::default()
        };
        let is_3d = assay.is_3d_conformation();
        Self {
            r1,
            r2,
            interleaved: false,
            out_prefix,
            sample_name,
            assay,
            platform: SequencingPlatform::Illumina,
            tn5_mode: Tn5ShiftMode::for_assay(assay),
            umi_mode: UmiMode::None,
            enable_dedup: true,
            enable_adapter_trim: true,
            keep_chrm: false,
            min_mapq: assay.default_min_mapq(),
            emit_fragments: !is_3d,
            emit_bedgraph: false,
            emit_bigwig: false,
            signal_mode: SignalMode::Fragment,
            track_norm: if assay.default_auto_spikein_norm() {
                TrackNormMode::Auto
            } else {
                TrackNormMode::Cpm
            },
            spikein_species: "auto".to_owned(),
            min_spikein_reads: 500,
            ann_db: None,
            enable_builtin_qc: true,
            fp_min_dp: 3,
            emit_str: true,
            emit_cnv: true,
            emit_variants: true,
            enable_wasp: true,
            peaks_bed: None,
            walks_policy: WalksPolicy::FiveUnique,
            se_pair_pos: SePairPosMode::Junction,
            hic_dedup_wobble: 3,
            emit_pairs: is_3d,
            emit_allele_pairs: false,
            max_hic_mem_mb: 2048,
            bait_bed: None,
            bait_pad: 0,
            keep_on_bait_only: false,
            align,
        }
    }

    /// Apply sequencing-platform defaults (`Ultima` skips Illumina/NovaSeq poly-G trimming,
    /// lowers `gap_open` to `-4`, enforces Gotoh on clipped hits to bridge homopolymer indels,
    /// and disables homopolymer-sensitive 18-locus STR calling by default).
    pub fn apply_platform(&mut self, platform: SequencingPlatform) {
        self.platform = platform;
        if platform == SequencingPlatform::Ultima {
            self.enable_adapter_trim = false;
            self.align.gap_open = -4;
            self.align.require_gotoh_on_clips = true;
            self.emit_str = false;
        }
    }
}

/// Output summary of one `drongo profile` execution.
#[derive(Clone, Debug)]
pub struct ProfileOutputs {
    pub qc: ChromatinQcReport,
    pub fragments_written: u64,
    pub bedgraph_intervals: u64,
    pub bigwig_written: bool,
    pub internal_windows: Vec<EnrichedWindow>,
    pub circular_rf_pairs: Vec<CircularDiscordantPair>,
    pub sex_qc: DnaSexQcReport,
    pub fingerprint: Option<SampleFingerprintReport>,
    pub microbial: Option<MicrobialQcReport>,
    pub str_report: Option<StrProfileReport>,
    pub cnv_report: Option<CnvReport>,
    pub variants: Vec<VariantCall>,
    pub asca_report: Option<AscaReport>,
    pub hic_qc: Option<HicQcReport>,
    pub pairs_written: u64,
    pub trans_hubs: Vec<TransHubCall>,
}

struct ChunkFragment {
    dedup_key: u64,
    has_umi: bool,
    frag: UniqueFragment,
}

#[derive(Default)]
struct NativeSpikeInAcc {
    mapped_pairs: u64,
    unique_keys: FxHashSet<u64>,
    insert_sum: u64,
}

/// Deduplicatable 18-locus forensic STR observation collected during Pass 1.
#[derive(Copy, Clone, Debug)]
struct StrObsEvent {
    /// Local index in `ChunkResult::frags`, or `u32::MAX` for low-MAPQ AMEL reads gated by `dedup_key`.
    frag_local_idx: u32,
    dedup_key: u64,
    locus_idx: u16,
    allele_code: u16,
    max_len: u16,
}

#[inline]
fn drain_str_events(
    str_idx: &StrProfilerIndex,
    tmp_str: &mut StrAccum,
    frag_local_idx: u32,
    dedup_key: u64,
    amel_only: bool,
    out: &mut Vec<StrObsEvent>,
) {
    for (li, map) in tmp_str.allele_counts.iter_mut().enumerate() {
        let mlen = tmp_str.max_frag_len[li];
        if !map.is_empty() {
            if !amel_only || str_idx.loci[li].is_amel {
                for (&code, &cnt) in map.iter() {
                    for _ in 0..cnt {
                        out.push(StrObsEvent {
                            frag_local_idx,
                            dedup_key,
                            locus_idx: li as u16,
                            allele_code: code,
                            max_len: mlen,
                        });
                    }
                }
            }
            map.clear();
        }
        tmp_str.max_frag_len[li] = 0;
    }
}

struct ChunkResult {
    total_pairs: u64,
    mapped_pairs: u64,
    concordant_pairs: u64,
    chrm_pairs: u64,
    adapter_trimmed: u64,
    polyg_trimmed: u64,
    frags: Vec<ChunkFragment>,
    spikein_frags: Vec<(u16, u64, u32)>,
    circular_rf: Vec<CircularDiscordantPair>,
    /// Deduplicatable tracked-site observations (with optional WASP flag).
    site_events: Vec<SiteObsEvent>,
    /// Deduplicatable SNV/indel observations collected during Pass 1.
    var_events: Vec<VarObsEvent>,
    /// Deduplicatable 18-locus STR observations gated on PCR dedup in `reduce_chunk`.
    str_events: Vec<StrObsEvent>,
    microbial_acc: MicrobialAccum,
}

/// Fixed Rayon sub-chunk granularity (independent of thread count -> strict `-t 1 == -t 16`!).
const ALIGN_SUB_CHUNK: usize = 512;

struct MergeState {
    deduper: FragmentDeduper,
    nuclear_frags: Vec<UniqueFragment>,
    insert_hist: Vec<u64>,
    circular_rf_pairs: Vec<CircularDiscordantPair>,
    site_counts: Vec<TrackedSiteCounts>,
    var_pileup: VariantPileup,
    microbial_acc: MicrobialAccum,
    str_acc: StrAccum,
    /// Unified STR molecule dedup set `(locus_idx, dedup_key)` across all MAPQ bands
    /// so PCR duplicates spanning `cfg.min_mapq` are never double-counted.
    str_seen_keys: FxHashSet<(u16, u64)>,
    total_pairs: u64,
    mapped_pairs: u64,
    concordant_pairs: u64,
    chrm_pairs: u64,
    adapter_trimmed: u64,
    polyg_trimmed: u64,
    native_spikein: FxHashMap<String, NativeSpikeInAcc>,
    kept_starts_buf: Vec<u32>,
}

impl MergeState {
    fn reduce_chunk(
        &mut self,
        cr: ChunkResult,
        didx: &MmapDidx,
        enable_dedup: bool,
        var_target_opt: Option<&VariantTargetIndex>,
    ) {
        let chroms = didx.chroms();
        self.total_pairs += cr.total_pairs;
        self.mapped_pairs += cr.mapped_pairs;
        self.concordant_pairs += cr.concordant_pairs;
        self.chrm_pairs += cr.chrm_pairs;
        self.adapter_trimmed += cr.adapter_trimmed;
        self.polyg_trimmed += cr.polyg_trimmed;
        self.microbial_acc.merge_from(cr.microbial_acc);
        for (cid, dkey, flen) in cr.spikein_frags {
            let sp = didx.get_str(chroms[cid as usize].canonical_name);
            let acc = if let Some(existing) = self.native_spikein.get_mut(sp) {
                existing
            } else {
                self.native_spikein.entry(sp.to_owned()).or_default()
            };
            acc.mapped_pairs += 1;
            if !enable_dedup || acc.unique_keys.insert(dkey) {
                acc.insert_sum += flen as u64;
            }
        }
        // Cap circular discordant buffer at 250k pairs (~3 MB)
        if self.circular_rf_pairs.len() < 250_000 {
            let room = 250_000 - self.circular_rf_pairs.len();
            self.circular_rf_pairs
                .extend(cr.circular_rf.into_iter().take(room));
        }
        // Track which local fragments survived dedup so site_events, var_events & str_events have ZERO dup bias
        let has_ev = !cr.site_events.is_empty()
            || !cr.var_events.is_empty()
            || !cr.str_events.is_empty();
        if has_ev {
            self.kept_starts_buf.clear();
            self.kept_starts_buf.resize(cr.frags.len(), u32::MAX);
        }
        for (fi, cf) in cr.frags.into_iter().enumerate() {
            let new_idx = self.nuclear_frags.len() as u32;
            match self.deduper.insert_or_dup(cf.dedup_key, new_idx, cf.has_umi) {
                DedupDecision::Unique => {
                    if has_ev {
                        self.kept_starts_buf[fi] = cf.frag.start;
                    }
                    if cf.frag.is_paired() {
                        let len = (cf.frag.raw_len() as usize).min(2000);
                        self.insert_hist[len] += 1;
                    }
                    self.nuclear_frags.push(cf.frag);
                }
                DedupDecision::Duplicate(existing) => {
                    let f = &mut self.nuclear_frags[existing as usize];
                    f.dup_count = f.dup_count.saturating_add(1);
                }
            }
        }
        if !cr.site_events.is_empty() {
            for ev in cr.site_events {
                if self.kept_starts_buf[ev.frag_local_idx as usize] != u32::MAX {
                    let sc = &mut self.site_counts[ev.site_idx as usize];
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
            if let Some(vt) = var_target_opt {
                for ev in &cr.var_events {
                    let fs = self.kept_starts_buf[ev.frag_local_idx as usize];
                    if fs != u32::MAX {
                        let is_hs = vt.hotspot_at(ev.chrom_id, ev.pos_0based).is_some();
                        self.var_pileup.observe(ev, fs, is_hs);
                    }
                }
            }
        }
        if !cr.str_events.is_empty() {
            for se in cr.str_events {
                let keep = if !enable_dedup {
                    true
                } else {
                    let main_ok = se.frag_local_idx == u32::MAX
                        || self.kept_starts_buf[se.frag_local_idx as usize] != u32::MAX;
                    main_ok && self.str_seen_keys.insert((se.locus_idx, se.dedup_key))
                };
                if keep {
                    let li = se.locus_idx as usize;
                    *self.str_acc.allele_counts[li]
                        .entry(se.allele_code)
                        .or_insert(0) += 1;
                    if se.max_len > self.str_acc.max_frag_len[li] {
                        self.str_acc.max_frag_len[li] = se.max_len;
                    }
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn process_paired_subchunk(
    chunk: &PairedQualChunk,
    start: usize,
    end: usize,
    didx: &MmapDidx,
    adp: &drongo_align::AdapterProfile,
    cfg: &ProfileConfig,
    tracked: Option<&TrackedSiteIndex>,
    var_target: Option<&VariantTargetIndex>,
    microbial: Option<&MicrobialScreenIndex<'_>>,
    str_idx: &StrProfilerIndex,
    num_taxa: usize,
    scratch: &mut AlignScratch,
    wasp_scratch: &mut AlignScratch,
    var_ref_buf: &mut Vec<u8>,
) -> ChunkResult {
    let n = end - start;
    let mut res = ChunkResult {
        total_pairs: n as u64,
        mapped_pairs: 0,
        concordant_pairs: 0,
        chrm_pairs: 0,
        adapter_trimmed: 0,
        polyg_trimmed: 0,
        frags: Vec::with_capacity(n),
        spikein_frags: Vec::new(),
        circular_rf: Vec::new(),
        site_events: Vec::new(),
        var_events: Vec::new(),
        str_events: Vec::new(),
        microbial_acc: MicrobialAccum::new(num_taxa),
    };
    let mut tmp_str = StrAccum::new(str_idx.loci.len());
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

        match align_paired_reads(didx, s1, s2, &cfg.align, scratch) {
            PairedAlignOutcome::Concordant {
                r1,
                r2,
                pair_score,
                pair_second_best,
                pair_mapq,
                frag_start,
                frag_end,
                is_f1r2,
            } => {
                let c = &chroms[r1.chrom_id as usize];
                if c.is_spikein() {
                    if pair_mapq >= cfg.min_mapq.min(20) {
                        let umi = chunk.r1.umi(i);
                        let dedup_key = paired_fragment_key(
                            r1.chrom_id,
                            r1.unclipped_5p(),
                            r2.unclipped_5p(),
                            is_f1r2,
                            umi,
                        );
                        res.spikein_frags.push((
                            r1.chrom_id as u16,
                            dedup_key,
                            frag_end.saturating_sub(frag_start),
                        ));
                    }
                    continue;
                }
                res.mapped_pairs += 1;
                res.concordant_pairs += 1;
                if c.is_chrm() {
                    res.chrm_pairs += 1;
                    if !cfg.keep_chrm {
                        continue;
                    }
                }
                let umi = chunk.r1.umi(i);
                let dedup_key = paired_fragment_key(
                    r1.chrom_id,
                    r1.unclipped_5p(),
                    r2.unclipped_5p(),
                    is_f1r2,
                    umi,
                );
                if pair_mapq < cfg.min_mapq {
                    // Preserve documented STR MAPQ floors (AMEL >= 0, autosomal >= 10) without
                    // admitting sub-`min_mapq` fragments to `nuclear_frags`; deduplicated via
                    // the shared `str_seen_keys` set in `reduce_chunk`.
                    if cfg.emit_str && !str_idx.is_empty() && !c.is_chrm() {
                        str_idx.observe_paired_fragment(
                            &r1,
                            s1,
                            q1,
                            &r2,
                            s2,
                            q2,
                            pair_mapq,
                            &mut tmp_str,
                        );
                        drain_str_events(
                            str_idx,
                            &mut tmp_str,
                            u32::MAX,
                            dedup_key,
                            pair_mapq < 10,
                            &mut res.str_events,
                        );
                    }
                    continue;
                }
                let (left_len, right_len) = if r1.pos_0based <= r2.pos_0based {
                    (r1.ref_len as u16, r2.ref_len as u16)
                } else {
                    (r2.ref_len as u16, r1.ref_len as u16)
                };
                let frag_local_idx = res.frags.len() as u32;
                // Observe 18 forensic STR loci (deferred & gated on shared PCR dedup in `reduce_chunk`)
                if cfg.emit_str && !str_idx.is_empty() && !c.is_chrm() {
                    str_idx.observe_paired_fragment(
                        &r1,
                        s1,
                        q1,
                        &r2,
                        s2,
                        q2,
                        pair_mapq,
                        &mut tmp_str,
                    );
                    drain_str_events(
                        str_idx,
                        &mut tmp_str,
                        frag_local_idx,
                        dedup_key,
                        pair_mapq < 10,
                        &mut res.str_events,
                    );
                }
                if let Some(tr) = tracked {
                    if pair_mapq >= 20 && !c.is_chrm() {
                        let wasp_opt = if cfg.enable_wasp {
                            Some((&cfg.align, &mut *wasp_scratch))
                        } else {
                            None
                        };
                        tr.collect_paired_site_events(
                            didx,
                            frag_local_idx,
                            &r1,
                            s1,
                            q1,
                            &r2,
                            s2,
                            q2,
                            pair_score,
                            pair_second_best,
                            pair_mapq,
                            20,
                            wasp_opt,
                            &mut res.site_events,
                        );
                    }
                }
                if let Some(vt) = var_target {
                    if pair_mapq >= 20 && !c.is_chrm() {
                        collect_paired_var_obs_with_buf(
                            didx,
                            vt,
                            frag_local_idx,
                            &r1,
                            s1,
                            q1,
                            &r2,
                            s2,
                            q2,
                            pair_mapq,
                            is_f1r2,
                            var_ref_buf,
                            &mut res.var_events,
                        );
                    }
                }
                let frag = UniqueFragment::new(
                    r1.chrom_id as u16,
                    frag_start,
                    frag_end,
                    left_len,
                    right_len,
                    pair_mapq,
                    false,
                    is_f1r2,
                    r1.indels > 0 || r2.indels > 0,
                );
                res.frags.push(ChunkFragment {
                    dedup_key,
                    has_umi: umi != 0,
                    frag,
                });
            }
            PairedAlignOutcome::Discordant { r1, circular_rf, .. } => {
                let c = &chroms[r1.chrom_id as usize];
                if !c.is_spikein() {
                    res.mapped_pairs += 1;
                    if c.is_chrm() {
                        res.chrm_pairs += 1;
                    }
                    if let Some(crf) = circular_rf {
                        res.circular_rf.push(crf);
                    }
                }
            }
            PairedAlignOutcome::SingleMapped { r1, r2 } => {
                let (has_r1, has_r2) = (r1.is_some(), r2.is_some());
                if let Some(a) = r1.or(r2) {
                    let c = &chroms[a.chrom_id as usize];
                    if !c.is_spikein() {
                        res.mapped_pairs += 1;
                        if c.is_chrm() {
                            res.chrm_pairs += 1;
                        }
                    }
                }
                // Screen the unmapped mate for viruses/vectors/microbes
                if let Some(mic) = microbial {
                    if !has_r1 {
                        mic.screen_unmapped_pair(s1, &[], &mut res.microbial_acc);
                    } else if !has_r2 {
                        mic.screen_unmapped_pair(s2, &[], &mut res.microbial_acc);
                    }
                }
            }
            PairedAlignOutcome::Unmapped => {
                if let Some(mic) = microbial {
                    mic.screen_unmapped_pair(s1, s2, &mut res.microbial_acc);
                }
            }
        }
    }
    res
}

#[allow(clippy::too_many_arguments)]
fn process_single_subchunk(
    chunk: &QualFastqChunk,
    start: usize,
    end: usize,
    didx: &MmapDidx,
    adp: &drongo_align::AdapterProfile,
    cfg: &ProfileConfig,
    tracked: Option<&TrackedSiteIndex>,
    var_target: Option<&VariantTargetIndex>,
    microbial: Option<&MicrobialScreenIndex<'_>>,
    str_idx: &StrProfilerIndex,
    num_taxa: usize,
    scratch: &mut AlignScratch,
    wasp_scratch: &mut AlignScratch,
    var_ref_buf: &mut Vec<u8>,
) -> ChunkResult {
    let n = end - start;
    let mut res = ChunkResult {
        total_pairs: n as u64,
        mapped_pairs: 0,
        concordant_pairs: 0,
        chrm_pairs: 0,
        adapter_trimmed: 0,
        polyg_trimmed: 0,
        frags: Vec::with_capacity(n),
        spikein_frags: Vec::new(),
        circular_rf: Vec::new(),
        site_events: Vec::new(),
        var_events: Vec::new(),
        str_events: Vec::new(),
        microbial_acc: MicrobialAccum::new(num_taxa),
    };
    let mut tmp_str = StrAccum::new(str_idx.loci.len());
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

        if let SingleAlignOutcome::Mapped(a) = align_single_read(didx, s1, &cfg.align, scratch) {
            let c = &chroms[a.chrom_id as usize];
            if c.is_spikein() {
                if a.mapq >= cfg.min_mapq.min(20) {
                    let umi = chunk.umi(i);
                    let dedup_key = single_fragment_key(a.chrom_id, a.unclipped_5p(), a.is_rc, umi);
                    res.spikein_frags
                        .push((a.chrom_id as u16, dedup_key, a.ref_len));
                }
                continue;
            }
            res.mapped_pairs += 1;
            res.concordant_pairs += 1;
            if c.is_chrm() {
                res.chrm_pairs += 1;
                if !cfg.keep_chrm {
                    continue;
                }
            }
            let umi = chunk.umi(i);
            let dedup_key = single_fragment_key(a.chrom_id, a.unclipped_5p(), a.is_rc, umi);
            if a.mapq < cfg.min_mapq {
                if cfg.emit_str && !str_idx.is_empty() && !c.is_chrm() {
                    str_idx.observe_single_read(&a, s1, &mut tmp_str);
                    drain_str_events(
                        str_idx,
                        &mut tmp_str,
                        u32::MAX,
                        dedup_key,
                        a.mapq < 10,
                        &mut res.str_events,
                    );
                }
                continue;
            }
            let frag_local_idx = res.frags.len() as u32;
            if cfg.emit_str && !str_idx.is_empty() && !c.is_chrm() {
                str_idx.observe_single_read(&a, s1, &mut tmp_str);
                drain_str_events(
                    str_idx,
                    &mut tmp_str,
                    frag_local_idx,
                    dedup_key,
                    a.mapq < 10,
                    &mut res.str_events,
                );
            }
            if let Some(tr) = tracked {
                if a.mapq >= 20 && !c.is_chrm() {
                    let wasp_opt = if cfg.enable_wasp {
                        Some((&cfg.align, &mut *wasp_scratch))
                    } else {
                        None
                    };
                    tr.collect_single_site_events(
                        didx,
                        frag_local_idx,
                        &a,
                        s1,
                        q1,
                        20,
                        wasp_opt,
                        &mut res.site_events,
                    );
                }
            }
            if let Some(vt) = var_target {
                if a.mapq >= 20 && !c.is_chrm() {
                    collect_single_var_obs_with_buf(
                        didx,
                        vt,
                        frag_local_idx,
                        &a,
                        s1,
                        q1,
                        var_ref_buf,
                        &mut res.var_events,
                    );
                }
            }
            let frag = UniqueFragment::new(
                a.chrom_id as u16,
                a.pos_0based,
                a.end_0based(),
                a.ref_len as u16,
                0,
                a.mapq,
                a.is_rc,
                !a.is_rc,
                a.indels > 0,
            );
            res.frags.push(ChunkFragment {
                dedup_key,
                has_umi: umi != 0,
                frag,
            });
        } else if let Some(mic) = microbial {
            mic.screen_unmapped_pair(s1, &[], &mut res.microbial_acc);
        }
    }
    res
}

/// Run the single-pass chromatin profiling pipeline (dispatches 3D `hic`/`microc`/`hichip`
/// assays to `run_hic_profile` and 1D `atac`/`cutrun`/`cuttag`/`chip`/`wgs` assays below).
pub fn run_profile(didx: &MmapDidx, cfg: &ProfileConfig) -> Result<ProfileOutputs> {
    if cfg.assay.is_3d_conformation() {
        return crate::hic_pipeline::run_hic_profile(didx, cfg);
    }
    let t0 = Instant::now();
    if let Some(parent) = cfg.out_prefix.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }

    let external_peaks = match cfg.peaks_bed.as_deref() {
        Some(p) => Some(load_peaks_bed(p, didx)?),
        None => None,
    };

    // Optional external `.gann`/`.lann`/`.sann` DB override; otherwise use lazy built-in
    // GRCh38 DepMap (8,000 SNPs × 1,069 lines) + 35-taxon microbial/viral/cross-species & 17-cassette vector QC by default
    // (unless `--no-qc` is passed).
    let ann_opt = match cfg.ann_db.as_deref() {
        Some(p) => Some(MmapAnn::open(p)?),
        None => None,
    };
    let use_builtin_qc = ann_opt.is_none() && cfg.enable_builtin_qc;
    let qc_skipped = ann_opt.is_none() && !cfg.enable_builtin_qc;
    let builtin_fp_opt = use_builtin_qc.then(builtin_depmap_panel);
    let (ann_binding_opt, tracked_opt) = if let Some(ref ann) = ann_opt {
        let binding = bind_ann_to_didx(ann, didx)?;
        if binding.ref_sites_checked > 0 && binding.ref_sites_mismatched * 20 > binding.ref_sites_checked {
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
    // so every core gets ~4 balanced 512-pair sub-chunks per wave without straggler tail stalls.
    let wave_chunks = (n_threads / 4).clamp(4, 16);
    let store_umis = cfg.umi_mode != UmiMode::None;

    let mut merge_state = MergeState {
        deduper: FragmentDeduper::new(cfg.enable_dedup),
        nuclear_frags: Vec::new(),
        insert_hist: vec![0u64; 2001],
        circular_rf_pairs: Vec::new(),
        site_counts: tracked_opt
            .as_ref()
            .map_or_else(Vec::new, |t| vec![TrackedSiteCounts::default(); t.num_sites]),
        var_pileup: VariantPileup::new(),
        microbial_acc: MicrobialAccum::new(num_taxa),
        str_acc: StrAccum::new(str_idx.loci.len()),
        str_seen_keys: FxHashSet::default(),
        total_pairs: 0,
        mapped_pairs: 0,
        concordant_pairs: 0,
        chrm_pairs: 0,
        adapter_trimmed: 0,
        polyg_trimmed: 0,
        native_spikein: FxHashMap::default(),
        kept_starts_buf: Vec::with_capacity(ALIGN_SUB_CHUNK),
    };
    let use_merge_thread = n_threads > 1;
    let vt_ref = var_target_opt.as_ref();

    if cfg.interleaved || cfg.r2.is_some() {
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

        // Wave-0: load up to 3 chunks (24,576 pairs) synchronously for deterministic adapter profiling
        let w0_cap = 3.min(wave_chunks);
        let w0_len = reader.fill_wave(&mut pool_a[..w0_cap], &mut chunk_id, DEFAULT_CHUNK_SIZE)?;
        let adp = if cfg.enable_adapter_trim && w0_len > 0 {
            probe_adapter_profile_paired(&pool_a[..w0_len])
        } else {
            drongo_align::chromatin_default_profile()
        };

        // 3-Stage Triple-Buffered Wave Pipeline: Parallel R1/R2 Reader -> Rayon Align (512-pair sub-chunks) -> Dedicated Merge
        let pool_b: Vec<PairedQualChunk> = (0..wave_chunks)
            .map(|_| PairedQualChunk::with_capacity(DEFAULT_CHUNK_SIZE, store_umis))
            .collect();
        let pool_c: Vec<PairedQualChunk> = (0..wave_chunks)
            .map(|_| PairedQualChunk::with_capacity(DEFAULT_CHUNK_SIZE, store_umis))
            .collect();
        let (free_tx, free_rx) = mpsc::sync_channel::<Vec<PairedQualChunk>>(3);
        let (work_tx, work_rx) = mpsc::sync_channel::<
            std::result::Result<(Vec<PairedQualChunk>, usize), genomics_core::CoreError>,
        >(3);
        let _ = free_tx.send(pool_b);
        let _ = free_tx.send(pool_c);

        let align_paired_wave = |chunks: &[PairedQualChunk]| -> Vec<ChunkResult> {
            let mut tasks: Vec<(usize, usize, usize)> = Vec::with_capacity(chunks.len() * 16);
            for (ci, ch) in chunks.iter().enumerate() {
                let len = ch.len();
                let mut s = 0usize;
                while s < len {
                    let e = (s + ALIGN_SUB_CHUNK).min(len);
                    tasks.push((ci, s, e));
                    s = e;
                }
            }
            tasks
                .into_par_iter()
                .map_init(
                    || (AlignScratch::new(), AlignScratch::new(), Vec::with_capacity(256)),
                    |(scratch, wasp_scratch, var_ref_buf), (ci, s, e)| {
                        process_paired_subchunk(
                            &chunks[ci],
                            s,
                            e,
                            didx,
                            &adp,
                            cfg,
                            tracked_opt.as_ref(),
                            vt_ref,
                            microbial_screen_opt,
                            &str_idx,
                            num_taxa,
                            scratch,
                            wasp_scratch,
                            var_ref_buf,
                        )
                    },
                )
                .collect()
        };

        let mut io_err: Option<genomics_core::CoreError> = None;
        std::thread::scope(|s| {
            let reader_handle = s.spawn(move || {
                while let Ok(mut buf) = free_rx.recv() {
                    match reader.fill_wave(&mut buf, &mut chunk_id, DEFAULT_CHUNK_SIZE) {
                        Ok(0) => break,
                        Ok(filled) => {
                            if work_tx.send(Ok((buf, filled))).is_err() {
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

            if use_merge_thread {
                let (merge_tx, merge_rx) = mpsc::sync_channel::<Vec<ChunkResult>>(2);
                let merge_state_ref = &mut merge_state;
                let merge_handle = s.spawn(move || {
                    while let Ok(wave_res) = merge_rx.recv() {
                        for cr in wave_res {
                            merge_state_ref.reduce_chunk(cr, didx, cfg.enable_dedup, vt_ref);
                        }
                    }
                });

                if w0_len > 0 {
                    let results = align_paired_wave(&pool_a[..w0_len]);
                    let _ = merge_tx.send(results);
                }
                let _ = free_tx.send(pool_a);

                while let Ok(msg) = work_rx.recv() {
                    match msg {
                        Ok((buf, filled)) => {
                            let results = align_paired_wave(&buf[..filled]);
                            let _ = merge_tx.send(results);
                            // Ignore SendError: reader_handle drops `free_rx` on EOF while final
                            // waves may still be queued in `work_rx`!
                            let _ = free_tx.send(buf);
                        }
                        Err(e) => {
                            io_err = Some(e);
                            break;
                        }
                    }
                }
                drop(free_tx);
                drop(merge_tx);
                let _ = reader_handle.join();
                let _ = merge_handle.join();
            } else {
                if w0_len > 0 {
                    for cr in align_paired_wave(&pool_a[..w0_len]) {
                        merge_state.reduce_chunk(cr, didx, cfg.enable_dedup, vt_ref);
                    }
                }
                let _ = free_tx.send(pool_a);

                while let Ok(msg) = work_rx.recv() {
                    match msg {
                        Ok((buf, filled)) => {
                            for cr in align_paired_wave(&buf[..filled]) {
                                merge_state.reduce_chunk(cr, didx, cfg.enable_dedup, vt_ref);
                            }
                            let _ = free_tx.send(buf);
                        }
                        Err(e) => {
                            io_err = Some(e);
                            break;
                        }
                    }
                }
                drop(free_tx);
                let _ = reader_handle.join();
            }
        });
        if let Some(e) = io_err {
            return Err(e.into());
        }
    } else {
        let mut reader = FastqReader::open(&cfg.r1, cfg.umi_mode)?;
        let mut pool_a: Vec<QualFastqChunk> = (0..wave_chunks)
            .map(|_| QualFastqChunk::with_capacity(DEFAULT_CHUNK_SIZE, store_umis))
            .collect();

        let mut w0_len = 0usize;
        for slot in pool_a.iter_mut().take(3.min(wave_chunks)) {
            if !reader.fill_chunk(slot, DEFAULT_CHUNK_SIZE)? {
                break;
            }
            w0_len += 1;
        }
        let adp = if cfg.enable_adapter_trim && w0_len > 0 {
            probe_adapter_profile_single(&pool_a[..w0_len])
        } else {
            drongo_align::chromatin_default_profile()
        };

        let pool_b: Vec<QualFastqChunk> = (0..wave_chunks)
            .map(|_| QualFastqChunk::with_capacity(DEFAULT_CHUNK_SIZE, store_umis))
            .collect();
        let (free_tx, free_rx) = mpsc::sync_channel::<Vec<QualFastqChunk>>(2);
        let (work_tx, work_rx) = mpsc::sync_channel::<
            std::result::Result<(Vec<QualFastqChunk>, usize), genomics_core::CoreError>,
        >(2);
        let _ = free_tx.send(pool_b);

        let align_single_wave = |chunks: &[QualFastqChunk]| -> Vec<ChunkResult> {
            let mut tasks: Vec<(usize, usize, usize)> = Vec::with_capacity(chunks.len() * 16);
            for (ci, ch) in chunks.iter().enumerate() {
                let len = ch.len();
                let mut s = 0usize;
                while s < len {
                    let e = (s + ALIGN_SUB_CHUNK).min(len);
                    tasks.push((ci, s, e));
                    s = e;
                }
            }
            tasks
                .into_par_iter()
                .map_init(
                    || (AlignScratch::new(), AlignScratch::new(), Vec::with_capacity(256)),
                    |(scratch, wasp_scratch, var_ref_buf), (ci, s, e)| {
                        process_single_subchunk(
                            &chunks[ci],
                            s,
                            e,
                            didx,
                            &adp,
                            cfg,
                            tracked_opt.as_ref(),
                            vt_ref,
                            microbial_screen_opt,
                            &str_idx,
                            num_taxa,
                            scratch,
                            wasp_scratch,
                            var_ref_buf,
                        )
                    },
                )
                .collect()
        };

        let mut io_err: Option<genomics_core::CoreError> = None;
        std::thread::scope(|s| {
            let reader_handle = s.spawn(move || {
                while let Ok(mut buf) = free_rx.recv() {
                    let mut filled = 0usize;
                    let mut err = None;
                    for slot in &mut buf {
                        match reader.fill_chunk(slot, DEFAULT_CHUNK_SIZE) {
                            Ok(true) => filled += 1,
                            Ok(false) => break,
                            Err(e) => {
                                err = Some(e);
                                break;
                            }
                        }
                    }
                    if let Some(e) = err {
                        let _ = work_tx.send(Err(e));
                        break;
                    }
                    if filled == 0 {
                        break;
                    }
                    if work_tx.send(Ok((buf, filled))).is_err() {
                        break;
                    }
                }
            });

            if use_merge_thread {
                let (merge_tx, merge_rx) = mpsc::sync_channel::<Vec<ChunkResult>>(2);
                let merge_state_ref = &mut merge_state;
                let merge_handle = s.spawn(move || {
                    while let Ok(wave_res) = merge_rx.recv() {
                        for cr in wave_res {
                            merge_state_ref.reduce_chunk(cr, didx, cfg.enable_dedup, vt_ref);
                        }
                    }
                });

                if w0_len > 0 {
                    let results = align_single_wave(&pool_a[..w0_len]);
                    let _ = merge_tx.send(results);
                }
                let _ = free_tx.send(pool_a);

                while let Ok(msg) = work_rx.recv() {
                    match msg {
                        Ok((buf, filled)) => {
                            let results = align_single_wave(&buf[..filled]);
                            let _ = merge_tx.send(results);
                            let _ = free_tx.send(buf);
                        }
                        Err(e) => {
                            io_err = Some(e);
                            break;
                        }
                    }
                }
                drop(free_tx);
                drop(merge_tx);
                let _ = reader_handle.join();
                let _ = merge_handle.join();
            } else {
                if w0_len > 0 {
                    for cr in align_single_wave(&pool_a[..w0_len]) {
                        merge_state.reduce_chunk(cr, didx, cfg.enable_dedup, vt_ref);
                    }
                }
                let _ = free_tx.send(pool_a);

                while let Ok(msg) = work_rx.recv() {
                    match msg {
                        Ok((buf, filled)) => {
                            for cr in align_single_wave(&buf[..filled]) {
                                merge_state.reduce_chunk(cr, didx, cfg.enable_dedup, vt_ref);
                            }
                            let _ = free_tx.send(buf);
                        }
                        Err(e) => {
                            io_err = Some(e);
                            break;
                        }
                    }
                }
                drop(free_tx);
                let _ = reader_handle.join();
            }
        });
        if let Some(e) = io_err {
            return Err(e.into());
        }
    }

    let MergeState {
        deduper,
        mut nuclear_frags,
        insert_hist,
        circular_rf_pairs,
        site_counts,
        mut var_pileup,
        microbial_acc,
        str_acc,
        str_seen_keys: _,
        total_pairs,
        mapped_pairs,
        concordant_pairs,
        chrm_pairs,
        adapter_trimmed,
        polyg_trimmed,
        native_spikein,
        kept_starts_buf: _,
    } = merge_state;
    // Free 256-way dedup & SNV singleton tables immediately after Pass 1!
    drop(deduper);
    var_pileup.drop_singletons();

    // Coordinate-sort unique fragments in parallel with full deterministic tie-breakers
    nuclear_frags.par_sort_unstable_by_key(|f| (f.chrom_id, f.start, f.end, f.meta, f.dup_count));

    // Compute complexity, insert-size QC, blacklist %, TSS enrichment, and internal enriched-window FRiP
    let complexity = LibraryComplexity::from_fragments(&nuclear_frags);
    let insert_qc = InsertSizeQc::from_histogram(&insert_hist);
    let blacklist_frags = count_blacklist_fragments(&nuclear_frags, didx.blacklist());
    let blacklist_pct = if !nuclear_frags.is_empty() {
        100.0 * (blacklist_frags as f64) / (nuclear_frags.len() as f64)
    } else {
        0.0
    };
    let (tss_enrichment, tss_sites_evaluated) =
        compute_tss_enrichment(didx, &nuclear_frags, cfg.tn5_mode);

    let internal_windows =
        find_internal_enriched_windows(didx, &nuclear_frags, cfg.assay, cfg.tn5_mode);
    let internal_windows_bp: u64 = internal_windows
        .iter()
        .map(|w| (w.end - w.start) as u64)
        .sum();
    let in_internal =
        count_fragments_in_windows(didx, &nuclear_frags, &internal_windows, cfg.tn5_mode);
    let internal_window_frip = if !nuclear_frags.is_empty() {
        (in_internal as f64) / (nuclear_frags.len() as f64)
    } else {
        0.0
    };

    let (external_peaks_count, external_peak_frip) = if let Some(ref ext) = external_peaks {
        let in_ext = count_fragments_in_windows(didx, &nuclear_frags, ext, cfg.tn5_mode);
        let frip = if !nuclear_frags.is_empty() {
            (in_ext as f64) / (nuclear_frags.len() as f64)
        } else {
            0.0
        };
        (Some(ext.len()), Some(frip))
    } else {
        (None, None)
    };

    // Phase 2: Summarize microbial / viral / selection-vector / k-mer spike-in detections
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

    // Resolve spike-in counts & scale factor:
    // Priority 1: Native competitive `.didx` `CHROM_FLAG_SPIKEIN` coordinate-deduped count.
    // Priority 2: Graceful fallback to `.lann`/`.sann` k-mer deduplicated spike-in count!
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
                let rank = |s: &str| -> u8 {
                    if s.contains("dm6") || s.contains("dros") || s.contains("fly") {
                        0
                    } else if s.contains("yeast") || s.contains("saccer") || s.contains("cerev") {
                        1
                    } else if s.contains("ecoli") || s.contains("coli") {
                        2
                    } else {
                        3
                    }
                };
                cands.sort_unstable_by(|a, b| {
                    rank(a.0)
                        .cmp(&rank(b.0))
                        .then_with(|| b.1.cmp(&a.1))
                        .then_with(|| a.0.cmp(b.0))
                });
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

    // Scale factor for bedGraph / BigWig tracks
    let cpm_scale = if !nuclear_frags.is_empty() {
        1_000_000.0 / (nuclear_frags.len() as f64)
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
                ("cpm(spikein_fallback)".to_owned(), cpm_scale)
            }
        }
        TrackNormMode::SpikeIn => {
            if let Some(sc) = spikein_scale_factor {
                ("spikein".to_owned(), sc)
            } else {
                eprintln!(
                    "warning: --track-norm spikein requested but < {} unique spike-in fragments found; falling back to CPM",
                    cfg.min_spikein_reads
                );
                ("cpm(spikein_fallback)".to_owned(), cpm_scale)
            }
        }
    };

    // Emit `.fragments.bed.gz`, optional `.bedGraph.gz`, optional `.bw` in parallel
    let (frag_res, track_res) = rayon::join(
        || -> Result<u64> {
            if cfg.emit_fragments {
                let path = PathBuf::from(format!("{}.fragments.bed.gz", cfg.out_prefix.display()));
                write_fragments_bed_gz(&path, didx, &nuclear_frags, cfg.tn5_mode)
            } else {
                Ok(0)
            }
        },
        || -> Result<(u64, bool)> {
            if !cfg.emit_bedgraph && !cfg.emit_bigwig {
                return Ok((0, false));
            }
            let tracks = build_bedgraph_tracks(
                didx,
                &nuclear_frags,
                cfg.tn5_mode,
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
            Ok((bg_res?, bw_res?))
        },
    );
    let fragments_written = frag_res?;
    let (bedgraph_intervals, bigwig_written) = track_res?;

    let elapsed_secs = t0.elapsed().as_secs_f64();
    let chrm_pct = if mapped_pairs > 0 {
        100.0 * (chrm_pairs as f64) / (mapped_pairs as f64)
    } else {
        0.0
    };
    let adapter_trimmed_pct = if total_pairs > 0 {
        100.0 * (adapter_trimmed as f64) / (total_pairs as f64)
    } else {
        0.0
    };
    let polyg_trimmed_pct = if total_pairs > 0 {
        100.0 * (polyg_trimmed as f64) / (total_pairs as f64)
    } else {
        0.0
    };

    let signal_qc = compute_signal_qc(
        didx,
        &nuclear_frags,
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
        concordant_pairs,
        chrm_pairs,
        chrm_pct,
        blacklist_frags,
        blacklist_pct,
        adapter_trimmed_pct,
        polyg_trimmed_pct,
        complexity,
        insert_qc,
        tss_enrichment,
        tss_sites_evaluated,
        internal_windows_count: internal_windows.len(),
        internal_windows_bp,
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

    // Phase 2: Cell-line authentication, standardized BGZF `.fp_sites.tsv.gz`, DNA sex dosage, and 18-locus STR
    let (sex_qc, fingerprint_report) = match (ann_opt.as_ref(), builtin_fp_opt, tracked_opt.as_ref()) {
        (Some(ann), _, Some(tr)) => {
            let mut fp_cfg = FingerprintConfig::for_profile(AssayProfile::Chromatin);
            fp_cfg.min_dp = cfg.fp_min_dp;
            let rep = authenticate_sample(didx, ann, tr, &site_counts, &nuclear_frags, &fp_cfg);
            let fp_path = PathBuf::from(format!("{}.fingerprint.tsv", cfg.out_prefix.display()));
            write_fingerprint_tsv(&fp_path, &cfg.sample_name, &rep)?;
            let sites_path = PathBuf::from(format!("{}.fp_sites.tsv.gz", cfg.out_prefix.display()));
            let _ = write_fp_sites_tsv_gz(&sites_path, didx, ann, tr, &site_counts, 1)?;
            let sex = rep.sex_qc.clone().unwrap_or_default();
            (sex, Some(rep))
        }
        (None, Some(builtin_fp), Some(tr)) => {
            let mut fp_cfg = FingerprintConfig::for_profile(AssayProfile::Chromatin);
            fp_cfg.min_dp = cfg.fp_min_dp;
            let sex = infer_dna_sex(didx, &nuclear_frags, Some(tr), &site_counts);
            let rep = authenticate_panel_with_sex(
                builtin_fp,
                tr,
                &site_counts,
                sex.clone(),
                &fp_cfg,
            );
            let fp_path = PathBuf::from(format!("{}.fingerprint.tsv", cfg.out_prefix.display()));
            write_fingerprint_tsv(&fp_path, &cfg.sample_name, &rep)?;
            let sites_path = PathBuf::from(format!("{}.fp_sites.tsv.gz", cfg.out_prefix.display()));
            let _ = write_fp_sites_tsv_gz_for_panel(&sites_path, builtin_fp, tr, &site_counts, 1)?;
            (sex, Some(rep))
        }
        _ => (infer_dna_sex(didx, &nuclear_frags, None, &[]), None),
    };

    let str_report = if cfg.emit_str && !str_idx.is_empty() {
        let rep = call_str_genotypes(&str_idx, &str_acc);
        let str_path = PathBuf::from(format!("{}.str.tsv", cfg.out_prefix.display()));
        write_str_tsv(&str_path, &cfg.sample_name, &rep)?;
        Some(rep)
    } else {
        None
    };

    // Phase 3: DNA CNV/LOH/HomDel/ecDNA, accessible-region SNVs/indels + regulatory hotspots, & WASP ASCA/ASB
    let (active_windows, window_label): (&[EnrichedWindow], &str) = match external_peaks.as_deref()
    {
        Some(ext) => (ext, "ExternalPeak"),
        None => (&internal_windows, "InternalWindow"),
    };

    let cnv_report = if cfg.emit_cnv {
        let cnv_cfg = CnvConfig {
            chrx_haploid: Some(is_haploid_chrx_sex(sex_qc.inferred_sex)),
            ..CnvConfig::default()
        };
        let rep = call_dna_cnv(
            didx,
            &nuclear_frags,
            cfg.assay,
            active_windows,
            tracked_opt.as_ref(),
            if site_counts.is_empty() {
                None
            } else {
                Some(&site_counts)
            },
            &circular_rf_pairs,
            &cnv_cfg,
        );
        write_cnv_reports(&cfg.out_prefix, &rep)?;
        Some(rep)
    } else {
        None
    };

    let variants = if let Some(ref vt) = var_target_opt {
        let calls = call_accessible_variants(
            didx,
            &var_pileup,
            vt,
            &nuclear_frags,
            active_windows,
            window_label,
            &VariantCallConfig::for_platform(cfg.platform),
        );
        write_variant_outputs(&cfg.out_prefix, &cfg.sample_name, didx, &calls)?;
        calls
    } else {
        Vec::new()
    };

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

    let cqc_path = PathBuf::from(format!("{}.chromatin_qc.tsv", cfg.out_prefix.display()));
    write_chromatin_qc_tsv(&cqc_path, &qc)?;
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
        fragments_written,
        bedgraph_intervals,
        bigwig_written,
        internal_windows,
        circular_rf_pairs,
        sex_qc,
        fingerprint: fingerprint_report,
        microbial: microbial_report_opt,
        str_report,
        cnv_report,
        variants,
        asca_report,
        hic_qc: None,
        pairs_written: 0,
        trans_hubs: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use drongo_index::seq::{mix64, revcomp};
    use drongo_index::{build_didx_from_files, IndexBuildConfig, MmapDidx};
    use std::fs::File;
    use std::io::Write;

    #[test]
    fn test_end_to_end_phase1_profile_atac_frip_tss_tracks() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("genome.fa");
        let gtf_path = dir.path().join("genes.gtf");
        let r1_path = dir.path().join("atac_R1.fastq");
        let r2_path = dir.path().join("atac_R2.fastq");
        let didx_path = dir.path().join("genome.didx");
        let out_prefix = dir.path().join("sample1");

        // 100 kb synthetic chr1 + 16.5 kb chrM
        let bases = *b"ACGT";
        let mut chr1 = Vec::with_capacity(100_000);
        let mut chrm = Vec::with_capacity(16_500);
        let mut st = 0xCAFE_BABE_1234_9876u64;
        for _ in 0..100_000 {
            st = mix64(st);
            chr1.push(bases[(st & 3) as usize]);
        }
        for _ in 0..16_500 {
            st = mix64(st);
            chrm.push(bases[(st & 3) as usize]);
        }
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&chr1).unwrap();
            writeln!(f).unwrap();
            writeln!(f, ">chrM").unwrap();
            f.write_all(&chrm).unwrap();
            writeln!(f).unwrap();
        }
        {
            let mut f = File::create(&gtf_path).unwrap();
            // Place a TSS at 0-based 20_000 (1-based 20_001) on '+' strand
            writeln!(
                f,
                "chr1\tGENCODE\ttranscript\t20001\t25000\t.\t+\t.\tgene_id \"G1\"; gene_name \"ACTB\";"
            )
            .unwrap();
        }

        build_didx_from_files(&fa_path, Some(&gtf_path), None, &didx_path, &IndexBuildConfig::default())
            .unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        // Simulate 400 PE 2x50 ATAC pairs:
        // - 200 enriched around TSS 20_000 (±80 bp, insert 60..90 bp -> NFR peak + high TSS enrichment!)
        // - 100 uniform background across chr1 (insert 195 bp -> mononucleosome)
        // - 50 exact PCR duplicates of TSS fragments
        // - 50 chrM fragments (excluded from nuclear outputs!)
        {
            let mut f1 = File::create(&r1_path).unwrap();
            let mut f2 = File::create(&r2_path).unwrap();
            let qual = "I".repeat(50);
            let mut rid = 0u32;
            let mut emit_pair = |seq: &[u8], start: usize, ins: usize| {
                let s1 = &seq[start..start + 50];
                let s2 = revcomp(&seq[start + ins - 50..start + ins]);
                writeln!(f1, "@R{rid}/1").unwrap();
                f1.write_all(s1).unwrap();
                writeln!(f1, "\n+\n{qual}").unwrap();
                writeln!(f2, "@R{rid}/2").unwrap();
                f2.write_all(&s2).unwrap();
                writeln!(f2, "\n+\n{qual}").unwrap();
                rid += 1;
            };

            for i in 0..200usize {
                let st_pos = 19_920 + (i % 90);
                let ins = 65 + (i % 25);
                emit_pair(&chr1, st_pos, ins);
            }
            // 50 exact PCR duplicates
            for i in 0..50usize {
                let st_pos = 19_920 + (i % 10);
                let ins = 65 + (i % 10);
                emit_pair(&chr1, st_pos, ins);
            }
            // 100 uniform mononucleosome background fragments across chr1 (incl. TSS flanks ±1950 bp)
            for i in 0..100usize {
                let st_pos = 1_000 + i * 950;
                emit_pair(&chr1, st_pos, 200);
            }
            // Plus 10 fragments in TSS distal flanks (±1950 bp) so bg_mean > 0
            for i in 0..5usize {
                emit_pair(&chr1, 18_040 + i * 10, 180);
                emit_pair(&chr1, 21_910 + i * 10, 180);
            }
            // 50 chrM fragments
            for i in 0..50usize {
                emit_pair(&chrm, 500 + i * 200, 150);
            }
        }

        let mut cfg = ProfileConfig::for_assay(
            r1_path,
            Some(r2_path),
            out_prefix.clone(),
            AssayPreset::Atac,
        );
        cfg.emit_bedgraph = true;
        cfg.emit_bigwig = true;

        let out = run_profile(&didx, &cfg).unwrap();
        assert_eq!(out.qc.total_read_pairs, 410);
        assert_eq!(out.qc.concordant_pairs, 410);
        assert_eq!(out.qc.chrm_pairs, 50);
        assert!(out.qc.complexity.duplicate_fragments >= 50);
        assert!(out.qc.complexity.nrf > 0.7 && out.qc.complexity.nrf < 0.92);
        assert!(out.qc.insert_qc.nfr_frac > 0.5);
        assert!(out.qc.insert_qc.mono_nuc_frac > 0.2);
        assert!(out.qc.tss_enrichment > 5.0, "expected strong TSS enrichment, got {}", out.qc.tss_enrichment);
        assert!(!out.internal_windows.is_empty(), "expected TSS enriched window");
        assert!(out.qc.internal_window_frip > 0.5, "expected FRiP > 0.5, got {}", out.qc.internal_window_frip);
        assert!(out.fragments_written > 250);
        assert!(out.bedgraph_intervals > 0);
        assert!(out.bigwig_written);

        // Verify all output files exist
        assert!(PathBuf::from(format!("{}.fragments.bed.gz", out_prefix.display())).exists());
        assert!(PathBuf::from(format!("{}.bedGraph.gz", out_prefix.display())).exists());
        assert!(PathBuf::from(format!("{}.bw", out_prefix.display())).exists());
        assert!(PathBuf::from(format!("{}.chromatin_qc.tsv", out_prefix.display())).exists());
        let qc_path = PathBuf::from(format!("{}.qc.tsv", out_prefix.display()));
        assert!(qc_path.exists());
        let qc_txt = std::fs::read_to_string(&qc_path).unwrap();
        let qc_lines: Vec<&str> = qc_txt.lines().collect();
        assert_eq!(qc_lines.len(), 2, "unified .qc.tsv must be 2-line horizontal TSV");
        assert!(qc_lines[0].starts_with(
            "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\t"
        ));
    }

    #[test]
    fn test_end_to_end_phase2_spikein_auth_vector_and_cohort_qc() {
        use crate::ann::{build_gann_from_files, drongo_build_gann_config, BuildGannConfig};
        use crate::fingerprint::{run_cohort_qc, CohortQcConfig, FingerprintStatus};
        use crate::microbial::BUILTIN_VECTOR_CASSETTES;

        let dir = tempfile::tempdir().unwrap();
        let target_fa = dir.path().join("target.fa");
        let ecoli_fa = dir.path().join("ecoli.fa");
        let didx_path = dir.path().join("combined.didx");
        let fp_snps_tsv = dir.path().join("fp_snps.tsv");
        let gt_tsv = dir.path().join("depmap_gt.tsv");
        let meta_csv = dir.path().join("Model.csv");
        let lann_path = dir.path().join("test.lann");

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
        let chr1 = make_seq(0x1111_2222_3333_4444, 100_000);
        let ecoli = make_seq(0x9999_8888_7777_6666, 40_000);
        {
            let mut f = File::create(&target_fa).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&chr1).unwrap();
            writeln!(f).unwrap();
        }
        {
            let mut f = File::create(&ecoli_fa).unwrap();
            writeln!(f, ">NC_000913.3").unwrap();
            f.write_all(&ecoli).unwrap();
            writeln!(f).unwrap();
        }

        let icfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            spikein_fastas: vec![("ecoli".to_owned(), ecoli_fa)],
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&target_fa, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        // Plant 40 fingerprint SNPs along chr1 with 3 synthetic cell lines: TC32 (target), A673, HEK293T
        let alt_of = |b: u8| match b {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        };
        let mut snp_pos: Vec<(usize, u8, u8, u8)> = Vec::new(); // (pos0, ref, alt, tc32_gt)
        {
            let mut fs = File::create(&fp_snps_tsv).unwrap();
            let mut fg = File::create(&gt_tsv).unwrap();
            writeln!(fs, "Chrom\tPos\tRef\tAlt\tMAF").unwrap();
            writeln!(fg, "Chrom\tPos\tRef\tAlt\tACH-TC32\tACH-A673\tACH-HEK").unwrap();
            for i in 0..40usize {
                let pos0 = 2_000 + i * 2_000;
                let rb = chr1[pos0];
                let ab = alt_of(rb);
                let g_tc32 = (i % 3) as u8;
                let g_a673 = ((i + 1) % 3) as u8;
                let g_hek = ((i + 2) % 3) as u8;
                snp_pos.push((pos0, rb, ab, g_tc32));
                writeln!(fs, "chr1\t{}\t{}\t{}\t0.40", pos0 + 1, rb as char, ab as char).unwrap();
                writeln!(
                    fg,
                    "chr1\t{}\t{}\t{}\t{g_tc32}\t{g_a673}\t{g_hek}",
                    pos0 + 1,
                    rb as char,
                    ab as char
                )
                .unwrap();
            }
        }
        {
            let mut fm = File::create(&meta_csv).unwrap();
            writeln!(fm, "ModelID,CellLineName,PatientID,OncotreeLineage").unwrap();
            writeln!(fm, "ACH-TC32,TC32,PT-1,Bone").unwrap();
            writeln!(fm, "ACH-A673,A673,PT-2,Bone").unwrap();
            writeln!(fm, "ACH-HEK,HEK293T,PT-3,Kidney").unwrap();
        }
        let bcfg = BuildGannConfig {
            fp_snps_path: Some(fp_snps_tsv),
            cell_lines_gt_path: Some(gt_tsv),
            cell_lines_meta_path: Some(meta_csv),
            ..drongo_build_gann_config()
        };
        build_gann_from_files(&lann_path, &bcfg).unwrap();

        // Synthesize CUT&RUN reads for TC32:
        // - 8 unique fragments spanning each of the 40 FP SNPs (carrying exact TC32 genotypes!)
        // - 25 unique ecoli spike-in fragments (+ 10 duplicates)
        // - 10 unmapped PuroR_pac selection vector fragments!
        let write_sample_fqs = |r1_p: &PathBuf, r2_p: &PathBuf, shift_off: usize| {
            let mut f1 = File::create(r1_p).unwrap();
            let mut f2 = File::create(r2_p).unwrap();
            let mut rid = 0usize;
            let q75 = "I".repeat(75);
            let mut emit = |frag_fwd: &[u8]| {
                rid += 1;
                let s1 = &frag_fwd[..75];
                let s2 = revcomp(&frag_fwd[frag_fwd.len() - 75..]);
                writeln!(f1, "@r{rid}/1\n{}\n+\n{q75}", std::str::from_utf8(s1).unwrap()).unwrap();
                writeln!(f2, "@r{rid}/2\n{}\n+\n{q75}", std::str::from_utf8(&s2).unwrap()).unwrap();
            };

            for &(pos0, rb, ab, gt) in &snp_pos {
                for rep in 0..8usize {
                    let start = pos0 - 30 - rep * 3 - shift_off;
                    let mut frag = chr1[start..start + 130].to_vec();
                    let base = match gt {
                        0 => rb,
                        2 => ab,
                        _ => if rep % 2 == 0 { rb } else { ab },
                    };
                    frag[pos0 - start] = base;
                    emit(&frag);
                }
            }
            // 25 unique ecoli spike-in fragments + 10 exact duplicates
            for i in 0..25usize {
                let s = 1_000 + i * 1_000;
                emit(&ecoli[s..s + 140]);
            }
            for i in 0..10usize {
                let s = 1_000 + i * 1_000;
                emit(&ecoli[s..s + 140]);
            }
            // 10 unmapped PuroR_pac cassette reads
            let puro = BUILTIN_VECTOR_CASSETTES[0].2;
            for i in 0..10usize {
                let s = i * 15;
                emit(&puro[s..s + 120]);
            }
        };

        let r1_a = dir.path().join("s1_R1.fq");
        let r2_a = dir.path().join("s1_R2.fq");
        write_sample_fqs(&r1_a, &r2_a, 0);
        let r1_b = dir.path().join("s2_R1.fq");
        let r2_b = dir.path().join("s2_R2.fq");
        write_sample_fqs(&r1_b, &r2_b, 1);

        let prof_dir = dir.path().join("profiles");
        std::fs::create_dir_all(&prof_dir).unwrap();
        let out_a = prof_dir.join("TC32_CUTRUN_1");
        let out_b = prof_dir.join("TC32_CUTRUN_2");

        let mut cfg_a = ProfileConfig::for_assay(r1_a, Some(r2_a), out_a.clone(), AssayPreset::CutRun);
        cfg_a.ann_db = Some(lann_path.clone());
        cfg_a.min_spikein_reads = 20;
        cfg_a.emit_bedgraph = true;
        cfg_a.emit_bigwig = true;
        let res_a = run_profile(&didx, &cfg_a).unwrap();

        assert_eq!(res_a.qc.spikein_species, "ecoli");
        assert_eq!(res_a.qc.spikein_unique_reads, 25);
        assert_eq!(res_a.qc.track_norm_mode, "spikein");
        assert!((res_a.qc.track_scale_factor - 400.0).abs() < 1e-6);

        let fp = res_a.fingerprint.as_ref().expect("fingerprint report");
        assert_eq!(fp.status, FingerprintStatus::ConfirmedMatch);
        assert_eq!(fp.top_matches[0].name, "TC32");
        assert!(fp.top_matches[0].lod_score > 10.0);
        assert_eq!(fp.top_matches[0].opp_hom_count, 0);

        let mic = res_a.microbial.as_ref().expect("microbial report");
        assert!(mic.vector_hits_summary.contains("PuroR_pac"));

        // Run second replicate and verify cross-sample cohort-qc
        let mut cfg_b = ProfileConfig::for_assay(r1_b, Some(r2_b), out_b.clone(), AssayPreset::CutRun);
        cfg_b.ann_db = Some(lann_path);
        cfg_b.min_spikein_reads = 20;
        let _ = run_profile(&didx, &cfg_b).unwrap();

        let cohort_out = dir.path().join("cohort");
        let ccfg = CohortQcConfig {
            min_dp: 5,
            ..CohortQcConfig::default()
        };
        let cstats = run_cohort_qc(&[prof_dir], &cohort_out, &ccfg).unwrap();
        assert_eq!(cstats.num_samples, 2);
        assert_eq!(cstats.num_same_donor_pairs, 1);
    }

    #[test]
    fn test_end_to_end_phase3_variants_asca_and_compare() {
        use crate::ann::{build_gann_from_files, drongo_build_gann_config, BuildGannConfig};
        use crate::compare::{run_compare, CompareConfig};

        let dir = tempfile::tempdir().unwrap();
        let target_fa = dir.path().join("target.fa");
        let ecoli_fa = dir.path().join("ecoli.fa");
        let didx_path = dir.path().join("p3.didx");
        let fp_snps_tsv = dir.path().join("fp_snps.tsv");
        let gt_tsv = dir.path().join("depmap_gt.tsv");
        let meta_csv = dir.path().join("Model.csv");
        let lann_path = dir.path().join("p3.lann");
        let peaks_bed = dir.path().join("peaks.bed");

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
        let mut chr1 = make_seq(0x3141_5926_5358_9793, 80_000);
        let ecoli = make_seq(0x2718_2818_2845_9045, 30_000);
        // Acquired somatic SNV site inside peak 1 (19_800..21_200) at pos0 = 20_731 (A -> G in case only!)
        chr1[20_731] = b'A';
        {
            let mut f = File::create(&target_fa).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&chr1).unwrap();
            writeln!(f).unwrap();
        }
        {
            let mut f = File::create(&ecoli_fa).unwrap();
            writeln!(f, ">NC_000913.3").unwrap();
            f.write_all(&ecoli).unwrap();
            writeln!(f).unwrap();
        }
        let icfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            spikein_fastas: vec![("ecoli".to_owned(), ecoli_fa)],
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&target_fa, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        // External peaks BED: Peak 1 (19_800..21_200, holds acquired SNV + differential ASCA SNP at 20_200)
        //                     Peak 2 (49_800..51_200, 4x gained chromatin signal in case!)
        {
            let mut pf = File::create(&peaks_bed).unwrap();
            writeln!(pf, "chr1\t19800\t21200\tPeak1").unwrap();
            writeln!(pf, "chr1\t49800\t51200\tPeak2").unwrap();
        }

        // 20 FP SNPs along chr1; SNP #0 at pos0 = 20_200 (inside Peak 1, heterozygous!)
        let alt_of = |b: u8| match b {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        };
        let mut snp_pos: Vec<(usize, u8, u8, u8)> = Vec::new();
        {
            let mut fs = File::create(&fp_snps_tsv).unwrap();
            let mut fg = File::create(&gt_tsv).unwrap();
            writeln!(fs, "Chrom\tPos\tRef\tAlt\tMAF").unwrap();
            writeln!(fg, "Chrom\tPos\tRef\tAlt\tACH-DONOR\tACH-OTHER").unwrap();
            for i in 0..20usize {
                let pos0 = if i == 0 { 20_200 } else { 3_000 + i * 3_500 };
                let rb = chr1[pos0];
                let ab = alt_of(rb);
                let g_donor = if i == 0 { 1 } else { (i % 3) as u8 };
                let g_other = (g_donor + 2) % 3;
                snp_pos.push((pos0, rb, ab, g_donor));
                writeln!(fs, "chr1\t{}\t{}\t{}\t0.40", pos0 + 1, rb as char, ab as char).unwrap();
                writeln!(
                    fg,
                    "chr1\t{}\t{}\t{}\t{g_donor}\t{g_other}",
                    pos0 + 1,
                    rb as char,
                    ab as char
                )
                .unwrap();
            }
        }
        {
            let mut fm = File::create(&meta_csv).unwrap();
            writeln!(fm, "ModelID,CellLineName,PatientID,OncotreeLineage").unwrap();
            writeln!(fm, "ACH-DONOR,DONOR_LINE,PT-1,Bone").unwrap();
            writeln!(fm, "ACH-OTHER,OTHER_LINE,PT-2,Lung").unwrap();
        }
        let bcfg = BuildGannConfig {
            fp_snps_path: Some(fp_snps_tsv),
            cell_lines_gt_path: Some(gt_tsv),
            cell_lines_meta_path: Some(meta_csv),
            ..drongo_build_gann_config()
        };
        build_gann_from_files(&lann_path, &bcfg).unwrap();

        let write_pair_fq = |r1_p: &PathBuf, r2_p: &PathBuf, is_case: bool| {
            let mut f1 = File::create(r1_p).unwrap();
            let mut f2 = File::create(r2_p).unwrap();
            let mut rid = 0usize;
            let q75 = "I".repeat(75);
            let mut emit = |frag_fwd: &[u8], flip_ori: bool| {
                rid += 1;
                let s1 = &frag_fwd[..75];
                let s2 = revcomp(&frag_fwd[frag_fwd.len() - 75..]);
                if !flip_ori {
                    writeln!(f1, "@r{rid}/1\n{}\n+\n{q75}", std::str::from_utf8(s1).unwrap()).unwrap();
                    writeln!(f2, "@r{rid}/2\n{}\n+\n{q75}", std::str::from_utf8(&s2).unwrap()).unwrap();
                } else {
                    writeln!(f1, "@r{rid}/1\n{}\n+\n{q75}", std::str::from_utf8(&s2).unwrap()).unwrap();
                    writeln!(f2, "@r{rid}/2\n{}\n+\n{q75}", std::str::from_utf8(s1).unwrap()).unwrap();
                }
            };

            // 1. Fingerprint SNPs: SNP #0 at 20_200 gets 40 unique frags
            //    Case: strong ASCA shift (36 ALT / 4 REF); Control: balanced (20 ALT / 20 REF)
            for (idx, &(pos0, rb, ab, gt)) in snp_pos.iter().enumerate() {
                let n_reps = if idx == 0 { 40usize } else { 10usize };
                for rep in 0..n_reps {
                    let start = pos0 - 30 - (rep % 15) * 2;
                    let len = 125 + (rep / 15) * 5;
                    let mut frag = chr1[start..start + len].to_vec();
                    let base = if idx == 0 {
                        if is_case {
                            if rep < 36 { ab } else { rb }
                        } else if rep % 2 == 0 {
                            ab
                        } else {
                            rb
                        }
                    } else {
                        match gt {
                            0 => rb,
                            2 => ab,
                            _ => if rep % 2 == 0 { rb } else { ab },
                        }
                    };
                    frag[pos0 - start] = base;
                    emit(&frag, rep % 2 == 1);
                }
            }

            // 2. Peak 1 acquired SNV at 20_731 (A->G): 30 frags; Case has 16 ALT / 14 REF, Control has 0 ALT / 30 REF
            for rep in 0..30usize {
                let start = 20_690 + (rep % 15);
                let len = 120 + (rep / 15) * 8;
                let mut frag = chr1[start..start + len].to_vec();
                if is_case && rep < 16 {
                    frag[20_731 - start] = b'G';
                }
                emit(&frag, rep % 2 == 1);
            }

            // 3. Peak 2 (49_800..51_200) chromatin signal: Case = 80 frags (4x gain!), Control = 20 frags
            let n_p2 = if is_case { 80usize } else { 20usize };
            for rep in 0..n_p2 {
                let start = 50_000 + rep * 8;
                let frag = &chr1[start..start + 130];
                emit(frag, rep % 2 == 1);
            }

            // 4. Equal ecoli spike-in fragments (25 unique each -> identical spike-in scale factor!)
            for i in 0..25usize {
                let s = 1_000 + i * 900;
                emit(&ecoli[s..s + 135], false);
            }
        };

        let case_r1 = dir.path().join("case_R1.fq");
        let case_r2 = dir.path().join("case_R2.fq");
        let ctrl_r1 = dir.path().join("ctrl_R1.fq");
        let ctrl_r2 = dir.path().join("ctrl_R2.fq");
        write_pair_fq(&case_r1, &case_r2, true);
        write_pair_fq(&ctrl_r1, &ctrl_r2, false);

        let case_prefix = dir.path().join("case");
        let ctrl_prefix = dir.path().join("ctrl");

        for (r1, r2, pref) in [
            (case_r1, case_r2, case_prefix.clone()),
            (ctrl_r1, ctrl_r2, ctrl_prefix.clone()),
        ] {
            let mut cfg = ProfileConfig::for_assay(r1, Some(r2), pref, AssayPreset::CutRun);
            cfg.ann_db = Some(lann_path.clone());
            cfg.peaks_bed = Some(peaks_bed.clone());
            cfg.min_spikein_reads = 20;
            let out = run_profile(&didx, &cfg).unwrap();
            assert!(out.asca_report.is_some());
            assert!(out.cnv_report.is_some());
        }

        // Verify Phase 3 files exist for case
        assert!(PathBuf::from(format!("{}.variants.tsv.gz", case_prefix.display())).exists());
        assert!(PathBuf::from(format!("{}.variants.vcf.gz", case_prefix.display())).exists());
        assert!(PathBuf::from(format!("{}.asca.snps.tsv.gz", case_prefix.display())).exists());
        assert!(PathBuf::from(format!("{}.cnv.arms.tsv", case_prefix.display())).exists());

        // Run paired `drongo compare`
        let cmp_prefix = dir.path().join("case_vs_ctrl");
        let cmp_cfg = CompareConfig {
            case_prefix,
            control_prefix: ctrl_prefix,
            out_prefix: cmp_prefix.clone(),
            peaks_bed: Some(peaks_bed),
            kinship_min_dp: 5,
            min_control_dp: 10,
            min_delta_vaf: 0.15,
            fdr_cut: 0.05,
        };
        let summary = run_compare(&cmp_cfg).unwrap();
        assert_eq!(summary.kinship_relationship, "Same_Donor");
        assert!(
            summary.acquired_variants >= 1,
            "expected >=1 acquired SNV at chr1:20501, got {summary:?}"
        );
        assert!(
            summary.sig_delta_asca >= 1,
            "expected >=1 differential ASCA SNP at chr1:20201, got {summary:?}"
        );
        assert!(
            summary.signal_norm_mode.starts_with("SpikeIn:"),
            "expected SpikeIn norm mode, got {}",
            summary.signal_norm_mode
        );
        assert!(
            summary.signal_regions_gained >= 1,
            "expected Peak2 to be Gained after spike-in normalization, got {summary:?}"
        );

        for ext in [
            ".compare_summary.tsv",
            ".compare_variants.tsv",
            ".compare_cnv.tsv",
            ".compare_asca.tsv",
            ".compare_signal.tsv.gz",
        ] {
            assert!(
                PathBuf::from(format!("{}{}", cmp_prefix.display(), ext)).exists(),
                "missing compare output {ext}"
            );
        }
    }

    #[test]
    fn test_builtin_default_qc_and_no_qc_opt_out() {
        use crate::fingerprint::parse_qc_tsv;
        use crate::microbial::BUILTIN_VECTOR_CASSETTES;

        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("syn.fa");
        let didx_path = dir.path().join("syn.didx");
        let r1_path = dir.path().join("r1.fq");
        let r2_path = dir.path().join("r2.fq");

        // Synthetic 80 kb contig + mapped fragments + unmapped PuroR_pac vector cassette reads
        let bases = *b"ACGT";
        let mut st = 0x55AA_33CC_7711_9922u64;
        let chr1: Vec<u8> = (0..80_000)
            .map(|_| {
                st = drongo_index::seq::mix64(st);
                bases[(st & 3) as usize]
            })
            .collect();
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            for chunk in chr1.chunks(80) {
                f.write_all(chunk).unwrap();
                writeln!(f).unwrap();
            }
        }
        let icfg = IndexBuildConfig {
            minimizer_k: 15,
            minimizer_w: 8,
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();

        {
            let mut f1 = File::create(&r1_path).unwrap();
            let mut f2 = File::create(&r2_path).unwrap();
            let q75 = "I".repeat(75);
            let mut rid = 0usize;
            let mut emit = |frag: &[u8]| {
                rid += 1;
                let s1 = &frag[..75];
                let s2 = revcomp(&frag[frag.len() - 75..]);
                writeln!(f1, "@r{rid}/1\n{}\n+\n{q75}", std::str::from_utf8(s1).unwrap()).unwrap();
                writeln!(f2, "@r{rid}/2\n{}\n+\n{q75}", std::str::from_utf8(&s2).unwrap()).unwrap();
            };
            for i in 0..40usize {
                let s = 5_000 + i * 500;
                emit(&chr1[s..s + 140]);
            }
            let puro = BUILTIN_VECTOR_CASSETTES[0].2;
            for i in 0..12usize {
                let s = i * 15;
                emit(&puro[s..s + 120]);
            }
        }

        // 1. Default run (no `-d`, `enable_builtin_qc = true`): runs built-in DepMap + microbial/vector QC
        let out_a = dir.path().join("builtin_a");
        let out_b = dir.path().join("builtin_b");
        let mut cfg_a =
            ProfileConfig::for_assay(r1_path.clone(), Some(r2_path.clone()), out_a.clone(), AssayPreset::Atac);
        cfg_a.sample_name = "SYN".to_owned();
        let res_a = run_profile(&didx, &cfg_a).unwrap();

        assert!(res_a.fingerprint.is_some());
        let mic_a = res_a.microbial.as_ref().expect("built-in microbial screen runs by default");
        assert_eq!(mic_a.mycoplasma_status, "Clean");
        assert!(
            mic_a.vector_hits_summary.contains("PuroR_pac"),
            "expected built-in PuroR_pac hit, got {}",
            mic_a.vector_hits_summary
        );
        for ext in [".fingerprint.tsv", ".fp_sites.tsv.gz", ".microbial.tsv", ".qc.tsv"] {
            assert!(
                PathBuf::from(format!("{}{}", out_a.display(), ext)).exists(),
                "expected built-in QC output {ext}"
            );
        }
        let qc_map = parse_qc_tsv(&PathBuf::from(format!("{}.qc.tsv", out_a.display()))).unwrap();
        assert_eq!(qc_map.get("Mycoplasma_Status").map(String::as_str), Some("Clean"));
        assert!(qc_map
            .get("Vector_Hits")
            .is_some_and(|v| v.contains("PuroR_pac")));
        assert_ne!(qc_map.get("FP_Status").map(String::as_str), Some("Skipped"));

        // Re-run in a 1-thread Rayon pool and verify exact byte-for-byte determinism
        let mut cfg_b = cfg_a.clone();
        cfg_b.out_prefix = out_b.clone();
        let pool1 = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        pool1.install(|| run_profile(&didx, &cfg_b).unwrap());
        for ext in [
            ".qc.tsv",
            ".microbial.tsv",
            ".fingerprint.tsv",
            ".fp_sites.tsv.gz",
            ".fragments.bed.gz",
        ] {
            let ba = std::fs::read(format!("{}{}", out_a.display(), ext)).unwrap();
            let bb = std::fs::read(format!("{}{}", out_b.display(), ext)).unwrap();
            assert_eq!(ba, bb, "determinism mismatch on {ext}");
        }

        // 2. `--no-qc` (`enable_builtin_qc = false`, no `-d`): skips DepMap + microbial/vector cleanly
        let out_noqc = dir.path().join("noqc");
        let mut cfg_noqc =
            ProfileConfig::for_assay(r1_path, Some(r2_path), out_noqc.clone(), AssayPreset::Atac);
        cfg_noqc.sample_name = "SYN".to_owned();
        cfg_noqc.enable_builtin_qc = false;
        let res_noqc = run_profile(&didx, &cfg_noqc).unwrap();

        assert!(res_noqc.fingerprint.is_none());
        assert!(res_noqc.microbial.is_none());
        for ext in [".fingerprint.tsv", ".fp_sites.tsv.gz", ".microbial.tsv"] {
            assert!(
                !PathBuf::from(format!("{}{}", out_noqc.display(), ext)).exists(),
                "--no-qc should not emit {ext}"
            );
        }
        let noqc_map =
            parse_qc_tsv(&PathBuf::from(format!("{}.qc.tsv", out_noqc.display()))).unwrap();
        assert_eq!(noqc_map.get("FP_Status").map(String::as_str), Some("Skipped"));
        assert_eq!(
            noqc_map.get("Contam_Status").map(String::as_str),
            Some("Skipped")
        );
        assert_eq!(
            noqc_map.get("Mycoplasma_Status").map(String::as_str),
            Some("Skipped")
        );
    }

    #[test]
    fn test_1d_pipeline_str_gated_by_pcr_dedup() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("str_dedup.fa");
        let didx_path = dir.path().join("str_dedup.didx");
        let r1_path = dir.path().join("r1.fq");
        let r2_path = dir.path().join("r2.fq");
        let out_prefix = dir.path().join("out_atac");

        let bases = *b"ACGT";
        let mut chr11 = Vec::with_capacity(2_200_000);
        let mut st = 0x7777_8888_9999_AAAAu64;
        for _ in 0..2_200_000 {
            st = mix64(st);
            chr11.push(bases[(st & 3) as usize]);
        }
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr11").unwrap();
            f.write_all(&chr11).unwrap();
            writeln!(f).unwrap();
        }
        build_didx_from_files(
            &fa_path,
            None,
            None,
            &didx_path,
            &IndexBuildConfig {
                embed_grch38_metadata: true,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();
        let loc = didx
            .str_loci()
            .first()
            .expect("expected TH01 embedded on 2.2 Mb chr11");
        let rs = loc.repeat_start as usize;
        let re = loc.repeat_end as usize;
        let frag_s = rs - 30;
        let frag_e = re + 30;
        let s1 = &chr11[frag_s..frag_s + 75];
        let s2 = revcomp(&chr11[frag_e - 75..frag_e]);
        let qual = "I".repeat(75);
        {
            let mut f1 = File::create(&r1_path).unwrap();
            let mut f2 = File::create(&r2_path).unwrap();
            for i in 0..20 {
                writeln!(f1, "@DUP{i}/1").unwrap();
                f1.write_all(s1).unwrap();
                writeln!(f1, "\n+\n{qual}").unwrap();
                writeln!(f2, "@DUP{i}/2").unwrap();
                f2.write_all(&s2).unwrap();
                writeln!(f2, "\n+\n{qual}").unwrap();
            }
        }
        let mut cfg =
            ProfileConfig::for_assay(r1_path, Some(r2_path), out_prefix, AssayPreset::Atac);
        cfg.enable_builtin_qc = false;
        cfg.emit_cnv = false;
        cfg.emit_variants = false;
        let res = run_profile(&didx, &cfg).unwrap();
        assert_eq!(res.qc.complexity.distinct_fragments, 1);
        let str_rep = res.str_report.as_ref().expect("STR report expected");
        assert_eq!(
            str_rep.calls[0].spanning_reads, 1,
            "20 identical PCR duplicates must contribute 1 deduplicated STR read, got {}",
            str_rep.calls[0].spanning_reads
        );
        assert_eq!(str_rep.calls[0].status, "Insufficient_Depth");

        // Also verify autosomal STR floor (`MAPQ >= 10`) is preserved even when `pair_mapq < cfg.min_mapq`,
        // without admitting sub-`min_mapq` fragments to `nuclear_frags` AND while still deduplicating!
        let mut cfg_hi_mq = cfg.clone();
        cfg_hi_mq.out_prefix = dir.path().join("out_atac_himq");
        cfg_hi_mq.min_mapq = 61; // strictly above max MAPQ 60, so all pairs fall into `10 <= MAPQ < min_mapq`
        let res_hi = run_profile(&didx, &cfg_hi_mq).unwrap();
        assert_eq!(
            res_hi.qc.complexity.distinct_fragments, 0,
            "sub-min_mapq fragments must not enter nuclear_frags"
        );
        let str_hi = res_hi.str_report.as_ref().expect("STR report expected");
        assert_eq!(
            str_hi.calls[0].spanning_reads, 1,
            "autosomal STR at 10 <= MAPQ < min_mapq must be counted and deduplicated to 1"
        );
    }
}
