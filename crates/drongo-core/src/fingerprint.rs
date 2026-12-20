//! Zero-BAM chromatin cell-line authentication (DepMap/CCLE), 2-line BIC-penalized
//! cross-contamination mixture deconvolution, native pure-Rust truncation-conditioned
//! reference-free `Contam_Alpha` MLE (analogous to the sequence-only likelihood model of
//! VerifyBamID, with no BAM or external dependency),
//! Xi/XTR-immune DNA sex dosage (`chrY` MSY X-degenerate + non-PAR `chrX` + `chrX` het-SNP rescue),
//! standardized BGZF `.fp_sites.tsv.gz`, and 3-way cross-assay `cohort-qc` — powered by
//! [`genomics_qc::fingerprint`], [`genomics_qc::cohort`], and [`genomics_qc::sex`].

pub use genomics_core::stats::log_beta_binomial_pmf as ln_betabinom_pmf;
pub use genomics_qc::cohort::{
    discover_cohort_samples, parse_qc_tsv, run_cohort_qc, CohortKinshipRow, CohortQcConfig,
    CohortQcStats, CohortSampleInput, CANONICAL_QC_COLUMNS,
};
pub use genomics_qc::fastq_qc::{
    scan_fastq_qc, write_fastq_qc_outputs, FastqQcConfig, FastqQcExternalPanels, FastqQcInput,
    FastqQcOutputPaths, FastqQcReport, FastqQcSexReport, InferredAssay, QcAssayMode,
};
pub use genomics_qc::fingerprint::{
    builtin_depmap_panel, classify_cohort_relationship, classify_compare_identity,
    compute_cohort_pairwise_kinship, estimate_ref_free_contam, read_fp_sites_tsv_gz,
    write_fingerprint_tsv, write_kinship_tsv, AssayProfile, CellLineInfo, CellLineMatch,
    FingerprintConfig, FingerprintPanel, FingerprintStatus, InMemoryFingerprintPanel, MixtureCall,
    MmapFpdb, OwnedFpPanel, PairwiseKinshipRow, RefFreeContamReport, SampleFingerprintReport,
    SampleGenotypeVector, SiteCounts,
};
pub use genomics_qc::sex::{classify_dna_sex, DnaSexInput, DnaSexQcReport};

use crate::ann::{AnnBinding, CellLineGenotype, MmapAnn};
use crate::Result;
use drongo_align::{CigarOp, ReadAlignment};
use drongo_index::format::{BIN_FLAG_BLACKLIST, BIN_FLAG_MSY_XDEG, BIN_FLAG_NON_PAR_X};
use drongo_index::seq::base_to_2bit;
use drongo_index::MmapDidx;
use rustc_hash::FxHashMap;
use std::path::Path;

/// Zero-copy [`FingerprintPanel`] adapter wrapping a [`MmapAnn`] (`.gann v1`, `.lann v1`, or `.sann v1`).
#[derive(Copy, Clone)]
pub struct AnnFingerprintPanel<'a>(pub &'a MmapAnn);

impl FingerprintPanel for AnnFingerprintPanel<'_> {
    #[inline]
    fn num_snps(&self) -> usize {
        self.0.fp_snps().len()
    }

    #[inline]
    fn snp_maf(&self, snp_idx: usize) -> f32 {
        self.0.fp_snps()[snp_idx].maf
    }

    #[inline]
    fn snp_is_chrx(&self, snp_idx: usize) -> bool {
        self.0.fp_snps()[snp_idx].is_chrx()
    }

    #[inline]
    fn snp_chrom_pos(&self, snp_idx: usize) -> (&str, u32) {
        let fp = &self.0.fp_snps()[snp_idx];
        let chrom = self
            .0
            .chrom_names()
            .get(fp.chrom_id as usize)
            .map(String::as_str)
            .unwrap_or("chr1");
        (chrom, fp.pos)
    }

    #[inline]
    fn snp_ref_alt_bases(&self, snp_idx: usize) -> Option<(u8, u8)> {
        let fp = &self.0.fp_snps()[snp_idx];
        Some((fp.ref_base(), fp.alt_base()))
    }

    #[inline]
    fn num_cell_lines(&self) -> usize {
        self.0.cell_lines().len()
    }

    #[inline]
    fn cell_line_info(&self, cl_idx: usize) -> CellLineInfo<'_> {
        let cl = &self.0.cell_lines()[cl_idx];
        CellLineInfo {
            model_id: self.0.get_str(cl.model_id),
            name: self.0.get_str(cl.name),
            patient_id: self.0.get_str(cl.patient_id),
            lineage: self.0.get_str(cl.lineage),
            synonyms: self.0.get_str(cl.synonyms),
        }
    }

    #[inline]
    fn cell_line_genotype(&self, cl_idx: usize, snp_idx: usize) -> CellLineGenotype {
        self.0.cell_line_genotype(cl_idx, snp_idx)
    }
}

/// Run alignment-free, zero-index forensic QC on raw FASTQ/FASTA streams, optionally backed by
/// an external `.gann`/`.lann`/`.sann` companion database, and emit `.qc.tsv`, `.fp_sites.tsv.gz`,
/// `.fingerprint.tsv`, and `.microbial.tsv`.
pub fn run_fastq_qc(
    input: &FastqQcInput,
    out_prefix: &Path,
    db_path: Option<&Path>,
    cfg: &FastqQcConfig,
) -> Result<(FastqQcReport, FastqQcOutputPaths)> {
    use genomics_core::types::MicrobialCategory;
    use genomics_qc::microbial::{MicrobialPanelView, MicrobialScreenIndex, MicrobialTaxonInfo};

    let ann = match db_path {
        Some(path) => Some(MmapAnn::open(path)?),
        None => None,
    };

    let fp_adapter = ann
        .as_ref()
        .filter(|a| a.has_cell_lines() && !a.fp_snps().is_empty())
        .map(AnnFingerprintPanel);

    let ext_micro = ann
        .as_ref()
        .filter(|a| a.has_microbial() && !a.microbial_kmers().is_empty())
        .map(|a| {
            let taxa: Vec<MicrobialTaxonInfo> = a
                .microbial_taxa()
                .iter()
                .map(|t| MicrobialTaxonInfo {
                    name: a.get_str(t.name).to_owned(),
                    accession: a.get_str(t.accession).to_owned(),
                    category: MicrobialCategory::from_u32(t.category),
                    indexed_kmers: t.indexed_kmers,
                })
                .collect();
            let view = MicrobialPanelView {
                k: a.microbial_k(),
                stride_shift: a.microbial_stride_shift(),
                taxa,
                kmers: a.microbial_kmers(),
            };
            MicrobialScreenIndex::new(Some(view), |_, _| None)
        });

    let fp_panel_ref: Option<&dyn FingerprintPanel> =
        fp_adapter.as_ref().map(|a| a as &dyn FingerprintPanel);

    let panels = FastqQcExternalPanels {
        fp_panel: fp_panel_ref,
        microbial_index: ext_micro.as_ref(),
    };

    let report = scan_fastq_qc(input, cfg, panels)?;
    let paths = write_fastq_qc_outputs(out_prefix, &report, fp_panel_ref)?;
    Ok((report, paths))
}

/// Per-site strand-resolved base pileup counts (BQ >= 20, MAPQ >= 20, PE-overlap deduplicated)
/// plus native WASP-verified allele counts for ASCA / ASB testing.
#[derive(Copy, Clone, Debug, Default)]
pub struct TrackedSiteCounts {
    pub ref_fwd: u32,
    pub ref_rev: u32,
    pub alt_fwd: u32,
    pub alt_rev: u32,
    pub wasp_ref: u32,
    pub wasp_alt: u32,
    pub wasp_dropped: u32,
}

impl TrackedSiteCounts {
    #[inline]
    pub const fn ref_total(self) -> u32 {
        self.ref_fwd.saturating_add(self.ref_rev)
    }

    #[inline]
    pub const fn alt_total(self) -> u32 {
        self.alt_fwd.saturating_add(self.alt_rev)
    }

    #[inline]
    pub const fn depth(self) -> u32 {
        self.ref_total().saturating_add(self.alt_total())
    }

    #[inline]
    pub const fn wasp_depth(self) -> u32 {
        self.wasp_ref.saturating_add(self.wasp_alt)
    }

    #[inline]
    pub const fn as_site_counts(self) -> SiteCounts {
        SiteCounts {
            ref_fwd: self.ref_fwd,
            ref_rev: self.ref_rev,
            alt_fwd: self.alt_fwd,
            alt_rev: self.alt_rev,
        }
    }

    #[inline]
    pub fn merge_from(&mut self, other: Self) {
        self.ref_fwd = self.ref_fwd.saturating_add(other.ref_fwd);
        self.ref_rev = self.ref_rev.saturating_add(other.ref_rev);
        self.alt_fwd = self.alt_fwd.saturating_add(other.alt_fwd);
        self.alt_rev = self.alt_rev.saturating_add(other.alt_rev);
        self.wasp_ref = self.wasp_ref.saturating_add(other.wasp_ref);
        self.wasp_alt = self.wasp_alt.saturating_add(other.wasp_alt);
        self.wasp_dropped = self.wasp_dropped.saturating_add(other.wasp_dropped);
    }
}

/// One deduplicatable tracked-site observation collected during Pass 1.
#[derive(Copy, Clone, Debug)]
pub struct SiteObsEvent {
    pub frag_local_idx: u32,
    pub site_idx: u32,
    pub is_alt: bool,
    pub is_rc: bool,
    pub wasp_pass: bool,
}

/// One tracked genomic SNP site mapped to `.didx` coordinates.
#[derive(Copy, Clone, Debug)]
pub struct TrackedSiteMeta {
    /// 0-based contig-local genomic coordinate (`pos_1based - 1`).
    pub pos_0based: u32,
    /// Global site index in `TrackedSiteIndex::sites`.
    pub site_idx: u32,
    /// Index in `ann.fp_snps()`, or `u32::MAX` if gnomAD-only.
    pub fp_idx: u32,
    pub ref_2b: u8,
    pub alt_2b: u8,
    pub maf: f32,
    pub is_chrx_non_par: bool,
}

const SITE_BLOCK_SHIFT: u32 = 16; // 64 kb L1-cache occupancy bitset!

/// Ultra-fast read-only tracked-site index (`.lann`/`.sann` `FpSnps` + common-BAF `GnomadSnps`)
/// with a 6 KB L1-resident 64 kb occupancy bitset so >99% of aligned reads skip in ~0.5 ns!
pub struct TrackedSiteIndex {
    per_chrom: Vec<Vec<TrackedSiteMeta>>,
    /// O(1) lookup table indexed directly by `site_idx`.
    sites_by_idx: Vec<TrackedSiteMeta>,
    /// Global 64 kb occupancy bitset indexed by `(chrom_global_offset + pos_0based) >> 16`.
    block_mask: Vec<u64>,
    pub num_sites: usize,
    pub num_fp_sites: usize,
    pub fp_idx_to_site: Vec<Option<u32>>,
}

impl TrackedSiteIndex {
    pub fn build(didx: &MmapDidx, ann: &MmapAnn, binding: &AnnBinding) -> Self {
        let n_chroms = didx.chroms().len();
        let mut per_chrom: Vec<Vec<TrackedSiteMeta>> = vec![Vec::new(); n_chroms];
        let mut seen: FxHashMap<(u32, u32), usize> = FxHashMap::default();
        let mut all_sites: Vec<(u32, TrackedSiteMeta)> = Vec::new();

        // 1. Add all Fingerprint SNPs first
        let fp_snps = ann.fp_snps();
        let mut fp_idx_to_site = vec![None; fp_snps.len()];
        for (fi, fp) in fp_snps.iter().enumerate() {
            let Some(cid) = binding
                .ann_to_didx_chrom
                .get(fp.chrom_id as usize)
                .copied()
                .flatten()
            else {
                continue;
            };
            if fp.pos == 0 || fp.pos > didx.chroms()[cid as usize].length {
                continue;
            }
            let pos0 = fp.pos - 1;
            let r2 = base_to_2bit(fp.ref_base());
            let a2 = base_to_2bit(fp.alt_base());
            if r2 >= 4 || a2 >= 4 || r2 == a2 {
                continue;
            }
            let is_x_np = didx.chroms()[cid as usize].is_chrx()
                && drongo_index::metadata::is_grch38_chrx_non_par(pos0, pos0 + 1);
            let sidx = all_sites.len() as u32;
            let meta = TrackedSiteMeta {
                pos_0based: pos0,
                site_idx: sidx,
                fp_idx: fi as u32,
                ref_2b: r2,
                alt_2b: a2,
                maf: fp.maf.clamp(0.01, 0.50),
                is_chrx_non_par: is_x_np,
            };
            seen.insert((cid, pos0), all_sites.len());
            fp_idx_to_site[fi] = Some(sidx);
            all_sites.push((cid, meta));
        }

        // 2. Add common-BAF gnomAD SNPs (for chrX het-SNP rescue and Phase 3 CNV/WASP)
        for g in ann.gnomad_snps() {
            if !g.is_common_baf() {
                continue;
            }
            let Some(cid) = binding
                .ann_to_didx_chrom
                .get(g.chrom_id as usize)
                .copied()
                .flatten()
            else {
                continue;
            };
            if g.pos == 0 || g.pos > didx.chroms()[cid as usize].length {
                continue;
            }
            let pos0 = g.pos - 1;
            if seen.contains_key(&(cid, pos0)) {
                continue;
            }
            let r2 = base_to_2bit(g.ref_base());
            let a2 = base_to_2bit(g.alt_base());
            if r2 >= 4 || a2 >= 4 || r2 == a2 {
                continue;
            }
            let is_x_np = didx.chroms()[cid as usize].is_chrx()
                && drongo_index::metadata::is_grch38_chrx_non_par(pos0, pos0 + 1);
            let sidx = all_sites.len() as u32;
            let maf = g.af_popmax.min(1.0 - g.af_popmax).clamp(0.01, 0.50);
            let meta = TrackedSiteMeta {
                pos_0based: pos0,
                site_idx: sidx,
                fp_idx: u32::MAX,
                ref_2b: r2,
                alt_2b: a2,
                maf,
                is_chrx_non_par: is_x_np,
            };
            seen.insert((cid, pos0), all_sites.len());
            all_sites.push((cid, meta));
        }

        let max_gpos: usize = didx
            .chroms()
            .iter()
            .map(|c| (c.global_offset as usize).saturating_add(c.length as usize))
            .max()
            .unwrap_or(0);
        let n_blocks = (max_gpos >> SITE_BLOCK_SHIFT) + 2;
        let mut block_mask = vec![0u64; n_blocks.div_ceil(64)];

        let mut sites_by_idx: Vec<TrackedSiteMeta> = Vec::with_capacity(all_sites.len());
        let chroms = didx.chroms();
        for (cid, meta) in &all_sites {
            per_chrom[*cid as usize].push(*meta);
            sites_by_idx.push(*meta);
            let gp = (chroms[*cid as usize].global_offset as usize) + (meta.pos_0based as usize);
            let blk = gp >> SITE_BLOCK_SHIFT;
            block_mask[blk >> 6] |= 1u64 << (blk & 63);
        }
        for v in &mut per_chrom {
            v.sort_unstable_by_key(|m| m.pos_0based);
        }

        Self {
            per_chrom,
            sites_by_idx,
            block_mask,
            num_sites: all_sites.len(),
            num_fp_sites: fp_snps.len(),
            fp_idx_to_site,
        }
    }

    /// Build a [`TrackedSiteIndex`] directly from an in-memory [`OwnedFpPanel`] (such as
    /// [`builtin_depmap_panel`]'s embedded 4,000 GRCh38 DepMap/CCLE SNPs) mapped onto `.didx`
    /// contigs by bare-canonical chromosome name.
    ///
    /// Cleanly produces `0` tracked sites on non-human or short synthetic contigs whose names or
    /// lengths do not cover the panel's coordinates.
    pub fn build_from_fp_panel(didx: &MmapDidx, panel: &OwnedFpPanel) -> Self {
        let chroms = didx.chroms();
        let n_chroms = chroms.len();
        let mut canon_to_didx: FxHashMap<&str, u32> = FxHashMap::default();
        for (cid, c) in chroms.iter().enumerate() {
            if c.is_spikein() {
                continue;
            }
            canon_to_didx
                .entry(didx.get_str(c.canonical_name))
                .or_insert(cid as u32);
        }

        let mut per_chrom: Vec<Vec<TrackedSiteMeta>> = vec![Vec::new(); n_chroms];
        let mut all_sites: Vec<(u32, TrackedSiteMeta)> = Vec::new();
        let fp_snps = panel.fp_snps();
        let mut fp_idx_to_site = vec![None; fp_snps.len()];

        for (fi, fp) in fp_snps.iter().enumerate() {
            let cn = panel.chrom_canonical_name(fp.chrom_id);
            let Some(&cid) = canon_to_didx.get(cn) else {
                continue;
            };
            if fp.pos == 0 || fp.pos > chroms[cid as usize].length {
                continue;
            }
            let pos0 = fp.pos - 1;
            let (ref_b, alt_b) = panel.snp_ref_alt(fi);
            let r2 = base_to_2bit(ref_b);
            let a2 = base_to_2bit(alt_b);
            if r2 >= 4 || a2 >= 4 || r2 == a2 {
                continue;
            }
            let is_x_np = chroms[cid as usize].is_chrx()
                && drongo_index::metadata::is_grch38_chrx_non_par(pos0, pos0 + 1);
            let sidx = all_sites.len() as u32;
            let meta = TrackedSiteMeta {
                pos_0based: pos0,
                site_idx: sidx,
                fp_idx: fi as u32,
                ref_2b: r2,
                alt_2b: a2,
                maf: fp.maf.clamp(0.01, 0.50),
                is_chrx_non_par: is_x_np,
            };
            fp_idx_to_site[fi] = Some(sidx);
            all_sites.push((cid, meta));
        }

        let max_gpos: usize = chroms
            .iter()
            .map(|c| (c.global_offset as usize).saturating_add(c.length as usize))
            .max()
            .unwrap_or(0);
        let n_blocks = (max_gpos >> SITE_BLOCK_SHIFT) + 2;
        let mut block_mask = vec![0u64; n_blocks.div_ceil(64)];

        let mut sites_by_idx: Vec<TrackedSiteMeta> = Vec::with_capacity(all_sites.len());
        for (cid, meta) in &all_sites {
            per_chrom[*cid as usize].push(*meta);
            sites_by_idx.push(*meta);
            let gp = (chroms[*cid as usize].global_offset as usize) + (meta.pos_0based as usize);
            let blk = gp >> SITE_BLOCK_SHIFT;
            block_mask[blk >> 6] |= 1u64 << (blk & 63);
        }
        for v in &mut per_chrom {
            v.sort_unstable_by_key(|m| m.pos_0based);
        }

        Self {
            per_chrom,
            sites_by_idx,
            block_mask,
            num_sites: all_sites.len(),
            num_fp_sites: fp_snps.len(),
            fp_idx_to_site,
        }
    }

    /// Project tracked counts onto the `ann.fp_snps()` index space expected by `genomics-qc`.
    pub fn project_fp_site_counts(&self, site_counts: &[TrackedSiteCounts]) -> Vec<SiteCounts> {
        self.fp_idx_to_site
            .iter()
            .map(|&opt| {
                opt.and_then(|sidx| site_counts.get(sidx as usize))
                    .map_or_else(SiteCounts::default, |c| c.as_site_counts())
            })
            .collect()
    }

    #[inline]
    pub fn sites_on_chrom(&self, chrom_id: usize) -> &[TrackedSiteMeta] {
        self.per_chrom
            .get(chrom_id)
            .map(|v| v.as_slice())
            .unwrap_or(&[])
    }

    #[inline]
    pub fn has_any_site_in_range(&self, chrom_global_offset: u32, start: u32, end: u32) -> bool {
        if self.block_mask.is_empty() || end <= start {
            return false;
        }
        let b0 = ((chrom_global_offset as usize) + (start as usize)) >> SITE_BLOCK_SHIFT;
        let b1 =
            ((chrom_global_offset as usize) + (end.saturating_sub(1) as usize)) >> SITE_BLOCK_SHIFT;
        for b in b0..=b1 {
            let wi = b >> 6;
            if wi < self.block_mask.len() && ((self.block_mask[wi] >> (b & 63)) & 1) != 0 {
                return true;
            }
        }
        false
    }

    #[inline]
    pub fn sites_in_range(&self, chrom_id: u32, start: u32, end: u32) -> &[TrackedSiteMeta] {
        let Some(v) = self.per_chrom.get(chrom_id as usize) else {
            return &[];
        };
        if v.is_empty() || end <= start {
            return &[];
        }
        let lo = v.partition_point(|m| m.pos_0based < start);
        if lo >= v.len() || v[lo].pos_0based >= end {
            return &[];
        }
        let mut hi = lo + 1;
        while hi < v.len() && v[hi].pos_0based < end {
            hi += 1;
        }
        &v[lo..hi]
    }

    /// Extract `(site_idx, base_2b, phred_bq, is_rc)` observations for one aligned read via its exact CIGAR.
    pub fn collect_read_obs(
        &self,
        didx: &MmapDidx,
        aln: &ReadAlignment,
        raw_seq: &[u8],
        raw_qual: &[u8],
        min_bq: u8,
        out: &mut smallvec::SmallVec<[(u32, u8, u8, bool); 8]>,
    ) {
        let c = &didx.chroms()[aln.chrom_id as usize];
        let r_start = aln.pos_0based;
        let r_end = aln.end_0based();
        if !self.has_any_site_in_range(c.global_offset, r_start, r_end) {
            return;
        }
        let sites = self.sites_in_range(aln.chrom_id, r_start, r_end);
        if sites.is_empty() {
            return;
        }
        let qlen = raw_seq.len();
        let mut rpos = r_start;
        let mut qpos = 0usize;
        let mut si = 0usize;

        for &op in &aln.cigar {
            if si >= sites.len() {
                break;
            }
            match op {
                CigarOp::SoftClip(n) | CigarOp::Ins(n) => {
                    qpos += n as usize;
                }
                CigarOp::Del(n) => {
                    rpos += n as u32;
                    while si < sites.len() && sites[si].pos_0based < rpos {
                        si += 1;
                    }
                }
                CigarOp::Match(n) => {
                    let seg_end = rpos + (n as u32);
                    while si < sites.len() && sites[si].pos_0based < seg_end {
                        let s = &sites[si];
                        if s.pos_0based >= rpos {
                            let off = (s.pos_0based - rpos) as usize;
                            let qi = qpos + off;
                            if qi < qlen {
                                let (b2, bq) = if !aln.is_rc {
                                    let b = base_to_2bit(raw_seq[qi]);
                                    let q = raw_qual
                                        .get(qi)
                                        .copied()
                                        .unwrap_or(b'I')
                                        .saturating_sub(33);
                                    (b, q)
                                } else {
                                    let ri = qlen - 1 - qi;
                                    let b = base_to_2bit(raw_seq[ri]);
                                    let comp = if b < 4 { 3 - b } else { 4 };
                                    let q = raw_qual
                                        .get(ri)
                                        .copied()
                                        .unwrap_or(b'I')
                                        .saturating_sub(33);
                                    (comp, q)
                                };
                                if b2 < 4 && bq >= min_bq {
                                    out.push((s.site_idx, b2, bq, aln.is_rc));
                                }
                            }
                        }
                        si += 1;
                    }
                    rpos = seg_end;
                    qpos += n as usize;
                }
            }
        }
    }

    /// Pile up a concordant read pair onto `counts_map` with exact PE-overlap resolution.
    #[allow(clippy::too_many_arguments)]
    pub fn pileup_paired_read(
        &self,
        didx: &MmapDidx,
        r1: &ReadAlignment,
        r1_seq: &[u8],
        r1_qual: &[u8],
        r2: &ReadAlignment,
        r2_seq: &[u8],
        r2_qual: &[u8],
        min_bq: u8,
        counts_map: &mut FxHashMap<u32, TrackedSiteCounts>,
    ) {
        let mut obs1: smallvec::SmallVec<[(u32, u8, u8, bool); 8]> = smallvec::SmallVec::new();
        let mut obs2: smallvec::SmallVec<[(u32, u8, u8, bool); 8]> = smallvec::SmallVec::new();
        self.collect_read_obs(didx, r1, r1_seq, r1_qual, min_bq, &mut obs1);
        self.collect_read_obs(didx, r2, r2_seq, r2_qual, min_bq, &mut obs2);
        if obs1.is_empty() && obs2.is_empty() {
            return;
        }
        let mut record_one = |sidx: u32, b2: u8, is_rc: bool| {
            if let Some(m) = self.sites_by_idx.get(sidx as usize) {
                let entry = counts_map.entry(sidx).or_default();
                if b2 == m.ref_2b {
                    if !is_rc {
                        entry.ref_fwd = entry.ref_fwd.saturating_add(1);
                    } else {
                        entry.ref_rev = entry.ref_rev.saturating_add(1);
                    }
                } else if b2 == m.alt_2b {
                    if !is_rc {
                        entry.alt_fwd = entry.alt_fwd.saturating_add(1);
                    } else {
                        entry.alt_rev = entry.alt_rev.saturating_add(1);
                    }
                }
            }
        };

        for &(s1, b1, q1, rc1) in &obs1 {
            if let Some(&(_, b2, q2, rc2)) = obs2.iter().find(|&&(s2, _, _, _)| s2 == s1) {
                if b1 == b2 {
                    if q1 >= q2 {
                        record_one(s1, b1, rc1);
                    } else {
                        record_one(s1, b2, rc2);
                    }
                }
            } else {
                record_one(s1, b1, rc1);
            }
        }
        for &(s2, b2, _, rc2) in &obs2 {
            if !obs1.iter().any(|&(s1, _, _, _)| s1 == s2) {
                record_one(s2, b2, rc2);
            }
        }
    }

    pub fn pileup_single_read(
        &self,
        didx: &MmapDidx,
        aln: &ReadAlignment,
        seq: &[u8],
        qual: &[u8],
        min_bq: u8,
        counts_map: &mut FxHashMap<u32, TrackedSiteCounts>,
    ) {
        let mut obs: smallvec::SmallVec<[(u32, u8, u8, bool); 8]> = smallvec::SmallVec::new();
        self.collect_read_obs(didx, aln, seq, qual, min_bq, &mut obs);
        if obs.is_empty() {
            return;
        }
        for &(sidx, b2, _, is_rc) in &obs {
            if let Some(m) = self.sites_by_idx.get(sidx as usize) {
                let entry = counts_map.entry(sidx).or_default();
                if b2 == m.ref_2b {
                    if !is_rc {
                        entry.ref_fwd = entry.ref_fwd.saturating_add(1);
                    } else {
                        entry.ref_rev = entry.ref_rev.saturating_add(1);
                    }
                } else if b2 == m.alt_2b {
                    if !is_rc {
                        entry.alt_fwd = entry.alt_fwd.saturating_add(1);
                    } else {
                        entry.alt_rev = entry.alt_rev.saturating_add(1);
                    }
                }
            }
        }
    }

    /// Collect deduplicatable tracked-site observations with exact PE-overlap resolution
    /// and optional selective whole-genome WASP allele-flip verification.
    #[allow(clippy::too_many_arguments)]
    pub fn collect_paired_site_events(
        &self,
        didx: &MmapDidx,
        frag_local_idx: u32,
        r1: &ReadAlignment,
        r1_seq: &[u8],
        r1_qual: &[u8],
        r2: &ReadAlignment,
        r2_seq: &[u8],
        r2_qual: &[u8],
        pair_score: i32,
        pair_second_best: i32,
        pair_mapq: u8,
        min_bq: u8,
        wasp_cfg: Option<(&drongo_align::AlignConfig, &mut drongo_align::AlignScratch)>,
        out_events: &mut Vec<SiteObsEvent>,
    ) {
        let mut obs1: smallvec::SmallVec<[(u32, u8, u8, bool); 8]> = smallvec::SmallVec::new();
        let mut obs2: smallvec::SmallVec<[(u32, u8, u8, bool); 8]> = smallvec::SmallVec::new();
        self.collect_read_obs(didx, r1, r1_seq, r1_qual, min_bq, &mut obs1);
        self.collect_read_obs(didx, r2, r2_seq, r2_qual, min_bq, &mut obs2);
        if obs1.is_empty() && obs2.is_empty() {
            return;
        }
        let mut resolved: smallvec::SmallVec<[(TrackedSiteMeta, bool, bool); 8]> =
            smallvec::SmallVec::new();
        let mut push_one = |sidx: u32, b2: u8, is_rc: bool| {
            if let Some(&m) = self.sites_by_idx.get(sidx as usize) {
                if b2 == m.ref_2b {
                    resolved.push((m, false, is_rc));
                } else if b2 == m.alt_2b {
                    resolved.push((m, true, is_rc));
                }
            }
        };
        for &(s1, b1, q1, rc1) in &obs1 {
            if let Some(&(_, b2, q2, rc2)) = obs2.iter().find(|&&(s2, _, _, _)| s2 == s1) {
                if b1 == b2 {
                    if q1 >= q2 {
                        push_one(s1, b1, rc1);
                    } else {
                        push_one(s1, b2, rc2);
                    }
                }
            } else {
                push_one(s1, b1, rc1);
            }
        }
        for &(s2, b2, _, rc2) in &obs2 {
            if !obs1.iter().any(|&(s1, _, _, _)| s1 == s2) {
                push_one(s2, b2, rc2);
            }
        }
        if resolved.is_empty() {
            return;
        }
        let wasp_pass = match wasp_cfg {
            Some((align_cfg, scratch)) => crate::asca::wasp_verify_paired(
                didx,
                r1,
                r1_seq,
                r2,
                r2_seq,
                pair_score,
                pair_second_best,
                pair_mapq,
                &resolved,
                align_cfg,
                scratch,
            ),
            None => true,
        };
        for (m, is_alt, is_rc) in resolved {
            out_events.push(SiteObsEvent {
                frag_local_idx,
                site_idx: m.site_idx,
                is_alt,
                is_rc,
                wasp_pass,
            });
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn collect_single_site_events(
        &self,
        didx: &MmapDidx,
        frag_local_idx: u32,
        aln: &ReadAlignment,
        seq: &[u8],
        qual: &[u8],
        min_bq: u8,
        wasp_cfg: Option<(&drongo_align::AlignConfig, &mut drongo_align::AlignScratch)>,
        out_events: &mut Vec<SiteObsEvent>,
    ) {
        let mut obs: smallvec::SmallVec<[(u32, u8, u8, bool); 8]> = smallvec::SmallVec::new();
        self.collect_read_obs(didx, aln, seq, qual, min_bq, &mut obs);
        if obs.is_empty() {
            return;
        }
        let mut resolved: smallvec::SmallVec<[(TrackedSiteMeta, bool, bool); 8]> =
            smallvec::SmallVec::new();
        for &(sidx, b2, _, is_rc) in &obs {
            if let Some(&m) = self.sites_by_idx.get(sidx as usize) {
                if b2 == m.ref_2b {
                    resolved.push((m, false, is_rc));
                } else if b2 == m.alt_2b {
                    resolved.push((m, true, is_rc));
                }
            }
        }
        if resolved.is_empty() {
            return;
        }
        let wasp_pass = match wasp_cfg {
            Some((align_cfg, scratch)) => {
                crate::asca::wasp_verify_single(didx, aln, seq, &resolved, align_cfg, scratch)
            }
            None => true,
        };
        for (m, is_alt, is_rc) in resolved {
            out_events.push(SiteObsEvent {
                frag_local_idx,
                site_idx: m.site_idx,
                is_alt,
                is_rc,
                wasp_pass,
            });
        }
    }

    pub fn iter_all_sites(&self) -> impl Iterator<Item = (u32, &TrackedSiteMeta)> {
        self.per_chrom
            .iter()
            .enumerate()
            .flat_map(|(cid, v)| v.iter().map(move |m| (cid as u32, m)))
    }
}

/// Infer Xi/XTR-immune DNA sex directly from pre-aggregated `.didx` 100 kb bin counts
/// via [`genomics_qc::sex::classify_dna_sex`].
pub fn infer_dna_sex_from_100k_bins(
    didx: &MmapDidx,
    counts_100k_mq20: &[u32],
    counts_100k_mq30: &[u32],
    tracked: Option<&TrackedSiteIndex>,
    site_counts: &[TrackedSiteCounts],
) -> DnaSexQcReport {
    let bins = didx.cnv_bins_100k();
    let chroms = didx.chroms();
    if bins.is_empty() {
        return DnaSexQcReport::default();
    }

    let mut auto_mb = 0.0f64;
    let mut chrx_mb = 0.0f64;
    let mut chry_mb = 0.0f64;
    let mut auto_frags = 0u64;
    let mut chrx_frags = 0u64;
    let mut chry_frags = 0u64;
    for (bi, b) in bins.iter().enumerate() {
        if (b.flags & BIN_FLAG_BLACKLIST) != 0 {
            continue;
        }
        let mfrac = b.mappable_frac();
        if mfrac < 0.25 {
            continue;
        }
        let eff_mb = ((b.end.saturating_sub(b.start)) as f64) * mfrac / 1_000_000.0;
        let c = &chroms[b.chrom_id as usize];
        let c20 = counts_100k_mq20.get(bi).copied().unwrap_or(0) as u64;
        let c30 = counts_100k_mq30.get(bi).copied().unwrap_or(0) as u64;
        if c.is_autosome() && mfrac >= 0.45 {
            auto_mb += eff_mb;
            auto_frags += c20;
        } else if (b.flags & BIN_FLAG_NON_PAR_X) != 0 && mfrac >= 0.45 {
            chrx_mb += eff_mb;
            chrx_frags += c20;
        } else if (b.flags & BIN_FLAG_MSY_XDEG) != 0 {
            chry_mb += eff_mb;
            chry_frags += c30;
        }
    }

    let mut chrx_het = 0usize;
    let mut chrx_cov = 0usize;
    if let Some(tr) = tracked {
        for (_, m) in tr.iter_all_sites() {
            if !m.is_chrx_non_par {
                continue;
            }
            let c = site_counts
                .get(m.site_idx as usize)
                .copied()
                .unwrap_or_default();
            let dp = c.depth();
            if dp >= 6 {
                chrx_cov += 1;
                let alt = c.alt_total();
                let r = c.ref_total();
                let vaf = (alt as f64) / (dp as f64);
                if alt >= 2 && r >= 2 && (0.20..=0.80).contains(&vaf) {
                    chrx_het += 1;
                }
            }
        }
    }

    classify_dna_sex(&DnaSexInput {
        auto_frags,
        chrx_non_par_frags: chrx_frags,
        chry_msy_xdeg_frags: chry_frags,
        auto_eff_mb: if auto_mb > 1.0 { auto_mb } else { 0.0 },
        chrx_eff_mb: if chrx_mb > 0.5 { chrx_mb } else { 0.0 },
        chry_eff_mb: if chry_mb > 0.1 { chry_mb } else { 0.0 },
        chrx_het_snps: chrx_het,
        chrx_covered_snps: chrx_cov,
        xist_tpm: None,
        chry_tpm_sum: None,
    })
}

/// Infer Xi/XTR-immune DNA sex from `.didx` 100 kb mappability-normalized bins plus
/// optional non-PAR `chrX` het-SNP rescue.
pub fn infer_dna_sex(
    didx: &MmapDidx,
    sorted_frags: &[drongo_align::UniqueFragment],
    tracked: Option<&TrackedSiteIndex>,
    site_counts: &[TrackedSiteCounts],
) -> DnaSexQcReport {
    let bins = didx.cnv_bins_100k();
    let chroms = didx.chroms();
    if bins.is_empty() {
        return DnaSexQcReport::default();
    }

    let mut bin_ranges = vec![(0usize, 0usize); chroms.len()];
    {
        let mut i = 0usize;
        while i < bins.len() {
            let cid = bins[i].chrom_id as usize;
            let s = i;
            while i < bins.len() && (bins[i].chrom_id as usize) == cid {
                i += 1;
            }
            if cid < bin_ranges.len() {
                bin_ranges[cid] = (s, i);
            }
        }
    }

    let mut counts_mq20 = vec![0u32; bins.len()];
    let mut counts_mq30 = vec![0u32; bins.len()];
    for fr in sorted_frags {
        let mq = fr.mapq();
        if mq < 20 {
            continue;
        }
        let cid = fr.chrom_id as usize;
        if cid >= bin_ranges.len() {
            continue;
        }
        let (bs, be) = bin_ranges[cid];
        if bs == be {
            continue;
        }
        let mid = fr.start + fr.raw_len() / 2;
        let rel = (mid / 100_000) as usize;
        let bi = bs + rel;
        if bi < be {
            counts_mq20[bi] = counts_mq20[bi].saturating_add(1);
            if mq >= 30 {
                counts_mq30[bi] = counts_mq30[bi].saturating_add(1);
            }
        }
    }

    infer_dna_sex_from_100k_bins(didx, &counts_mq20, &counts_mq30, tracked, site_counts)
}

/// Authenticate a chromatin DNA library against `.lann`/`.sann` DepMap/CCLE cell lines
/// using [`genomics_qc::fingerprint::authenticate_sample`].
pub fn authenticate_sample(
    didx: &MmapDidx,
    ann: &MmapAnn,
    tracked: &TrackedSiteIndex,
    site_counts: &[TrackedSiteCounts],
    sorted_frags: &[drongo_align::UniqueFragment],
    cfg: &FingerprintConfig,
) -> SampleFingerprintReport {
    let sex_qc = infer_dna_sex(didx, sorted_frags, Some(tracked), site_counts);
    authenticate_sample_with_sex(ann, tracked, site_counts, sex_qc, cfg)
}

/// Authenticate a sample against any [`FingerprintPanel`] (`.gann`/`.lann`/`.sann` or
/// [`builtin_depmap_panel`]) using a pre-computed [`DnaSexQcReport`] via
/// [`genomics_qc::fingerprint::authenticate_sample_with_contam_sites`].
pub fn authenticate_panel_with_sex<P: FingerprintPanel>(
    panel: &P,
    tracked: &TrackedSiteIndex,
    site_counts: &[TrackedSiteCounts],
    sex_qc: DnaSexQcReport,
    cfg: &FingerprintConfig,
) -> SampleFingerprintReport {
    let fp_counts = tracked.project_fp_site_counts(site_counts);
    // When using a compact FP panel (e.g., 180-SNP `.gann`/`.lann`) on sparse chromatin peaks,
    // broaden reference-free `Contam_Alpha` MLE across all tracked autosomal common-BAF gnomAD SNPs (`dp >= 10`).
    let contam_min_dp = cfg.min_hom_dp.max(10);
    let mut contam_sites: Vec<(f32, SiteCounts)> = Vec::new();
    if tracked.num_sites > tracked.num_fp_sites {
        for (_, m) in tracked.iter_all_sites() {
            if m.is_chrx_non_par {
                continue;
            }
            if let Some(&sc) = site_counts.get(m.site_idx as usize) {
                if sc.depth() >= contam_min_dp {
                    contam_sites.push((m.maf, sc.as_site_counts()));
                }
            }
        }
    }
    let contam_opt = (!contam_sites.is_empty()).then_some(contam_sites.as_slice());
    genomics_qc::fingerprint::authenticate_sample_with_contam_sites(
        panel,
        &fp_counts,
        contam_opt,
        cfg,
        Some(sex_qc),
    )
}

/// Authenticate a sample against a `.gann`/`.lann`/`.sann` cell-line panel using a pre-computed
/// [`DnaSexQcReport`] via [`genomics_qc::fingerprint::authenticate_sample_with_contam_sites`].
pub fn authenticate_sample_with_sex(
    ann: &MmapAnn,
    tracked: &TrackedSiteIndex,
    site_counts: &[TrackedSiteCounts],
    sex_qc: DnaSexQcReport,
    cfg: &FingerprintConfig,
) -> SampleFingerprintReport {
    let panel = AnnFingerprintPanel(ann);
    authenticate_panel_with_sex(&panel, tracked, site_counts, sex_qc, cfg)
}

/// Emit standardized SAMv1 BGZF `<prefix>.fp_sites.tsv.gz` (`Chrom\tPos\tGT\tVAF\tDP`) for any
/// [`FingerprintPanel`] (`.gann`/`.lann`/`.sann` or [`builtin_depmap_panel`]).
pub fn write_fp_sites_tsv_gz_for_panel<P: FingerprintPanel>(
    path: &Path,
    panel: &P,
    tracked: &TrackedSiteIndex,
    site_counts: &[TrackedSiteCounts],
    min_dp: u32,
) -> Result<usize> {
    let fp_counts = tracked.project_fp_site_counts(site_counts);
    Ok(genomics_qc::fingerprint::write_fp_sites_tsv_gz(
        path, panel, &fp_counts, min_dp,
    )?)
}

/// Emit standardized SAMv1 BGZF `<prefix>.fp_sites.tsv.gz` (`Chrom\tPos\tGT\tVAF\tDP`) via
/// [`genomics_qc::fingerprint::write_fp_sites_tsv_gz`].
pub fn write_fp_sites_tsv_gz(
    path: &Path,
    _didx: &MmapDidx,
    ann: &MmapAnn,
    tracked: &TrackedSiteIndex,
    site_counts: &[TrackedSiteCounts],
    min_dp: u32,
) -> Result<usize> {
    let panel = AnnFingerprintPanel(ann);
    write_fp_sites_tsv_gz_for_panel(path, &panel, tracked, site_counts, min_dp)
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::fs::File;
    use std::io::{BufWriter, Write};

    #[test]
    fn test_cohort_kinship_same_donor_and_swap_detection() {
        let mut intern = FxHashMap::default();
        let dir = tempfile::tempdir().unwrap();
        let p_atac = dir.path().join("S1_ATAC.fp_sites.tsv.gz");
        let p_rna = dir.path().join("S1_RNA.fp_sites.tsv.gz");
        let p_swap = dir.path().join("S2_SWAP.fp_sites.tsv.gz");

        let write_fp = |path: &Path, gts: &[u8]| {
            let f = File::create(path).unwrap();
            let mut w = BufWriter::new(GzEncoder::new(f, Compression::fast()));
            writeln!(w, "Chrom\tPos\tGT\tVAF\tDP").unwrap();
            for (i, &g) in gts.iter().enumerate() {
                let vaf = match g {
                    0 => 0.0,
                    1 => 0.5,
                    _ => 1.0,
                };
                let cname = if path.to_str().unwrap().contains("RNA") {
                    "1"
                } else {
                    "chr1"
                };
                writeln!(w, "{cname}\t{}\t{g}\t{vaf:.4}\t25", 100_000 + i * 1000).unwrap();
            }
            w.flush().unwrap();
        };

        let g1: Vec<u8> = (0..60).map(|i| (i % 3) as u8).collect();
        let mut g_swap = g1.clone();
        for g in &mut g_swap {
            *g = match *g {
                0 => 2,
                2 => 0,
                _ => 1,
            };
        }
        write_fp(&p_atac, &g1);
        write_fp(&p_rna, &g1);
        write_fp(&p_swap, &g_swap);

        let v1 = read_fp_sites_tsv_gz(&p_atac, "S1_ATAC", "ATAC", &mut intern, 5).unwrap();
        let v2 = read_fp_sites_tsv_gz(&p_rna, "S1_RNA", "RNA", &mut intern, 5).unwrap();
        let v3 = read_fp_sites_tsv_gz(&p_swap, "S2_SWAP", "ATAC", &mut intern, 5).unwrap();

        let rows = compute_cohort_pairwise_kinship(&[v1, v2, v3]);
        assert_eq!(rows.len(), 3);
        assert_eq!(rows[0].relationship, "Same_Donor_or_CellLine");
        assert!((rows[0].concordance - 1.0).abs() < 1e-6);
        assert_eq!(rows[1].relationship, "Distinct");
        assert_eq!(rows[2].relationship, "Distinct");
    }

    #[test]
    fn test_sann_and_fpdb_chromatin_authentication_parity() {
        use crate::ann::{write_sann, CellLineRecord, FpSnpRecord, SannBuffers, SannChromRecord};
        use genomics_core::container::StringPoolBuilder;
        use genomics_qc::fingerprint::{write_fpdb, FpSnpMeta, OwnedCellLine};

        let dir = tempfile::tempdir().unwrap();
        let n_snps = 40usize;
        let mut snps_meta = Vec::with_capacity(n_snps);
        let mut sann_snps = Vec::with_capacity(n_snps);
        let mut counts = Vec::with_capacity(n_snps);

        let mut gts_k562 = Vec::with_capacity(n_snps);
        let mut gts_other = Vec::with_capacity(n_snps);
        for i in 0..n_snps {
            let pos = (i as u32 + 1) * 10_000;
            snps_meta.push(FpSnpMeta {
                chrom: "chr1".to_owned(),
                pos,
                ref_base: b'A',
                alt_base: b'G',
                maf: 0.45,
                is_chrx: false,
            });
            sann_snps.push(FpSnpRecord::new(0, pos, 0.45, 0, 2, 0));
            let g1 = match i % 3 {
                0 => CellLineGenotype::HomRef,
                1 => CellLineGenotype::Het,
                _ => CellLineGenotype::HomAlt,
            };
            let g2 = match i % 3 {
                0 => CellLineGenotype::HomAlt,
                1 => CellLineGenotype::HomRef,
                _ => CellLineGenotype::Het,
            };
            gts_k562.push(g1);
            gts_other.push(g2);
            counts.push(match g1 {
                CellLineGenotype::HomRef => SiteCounts::from_ref_alt(12, 0),
                CellLineGenotype::Het => SiteCounts::from_ref_alt(6, 6),
                CellLineGenotype::HomAlt => SiteCounts::from_ref_alt(0, 12),
                CellLineGenotype::Missing => SiteCounts::default(),
            });
        }

        // 1. Standalone .fpdb v1 via MmapFpdb
        let fpdb_path = dir.path().join("panel.fpdb");
        let mut all_gts = Vec::new();
        all_gts.extend_from_slice(&gts_k562);
        all_gts.extend_from_slice(&gts_other);
        let in_mem = InMemoryFingerprintPanel {
            snps: snps_meta,
            cell_lines: vec![
                OwnedCellLine {
                    model_id: "ACH-000551".to_owned(),
                    name: "K562".to_owned(),
                    patient_id: "PT-K562".to_owned(),
                    lineage: "Myeloid".to_owned(),
                    synonyms: String::new(),
                    flags: 0,
                },
                OwnedCellLine {
                    model_id: "ACH-000999".to_owned(),
                    name: "OTHER".to_owned(),
                    patient_id: "PT-OTHER".to_owned(),
                    lineage: "Other".to_owned(),
                    synonyms: String::new(),
                    flags: 0,
                },
            ],
            genotypes: all_gts,
        };
        write_fpdb(&fpdb_path, &in_mem).unwrap();
        let fpdb = MmapFpdb::open(&fpdb_path).unwrap();

        // 2. Spurfowl .sann v1 (header-only CRC32 + tail0=flags) via MmapAnn + AnnFingerprintPanel
        let sann_path = dir.path().join("panel.sann");
        let mut pool = StringPoolBuilder::new();
        let c1 = pool.push("chr1");
        let m1 = pool.push("ACH-000551");
        let n1 = pool.push("K562");
        let p1 = pool.push("PT-K562");
        let l1 = pool.push("Myeloid");
        let m2 = pool.push("ACH-000999");
        let n2 = pool.push("OTHER");
        let p2 = pool.push("PT-OTHER");
        let l2 = pool.push("Other");
        let empty = pool.push("");
        let row_bytes = n_snps.div_ceil(4);
        let mut gt_blob = vec![0xFFu8; 2 * row_bytes];
        for (ci, row) in [&gts_k562, &gts_other].iter().enumerate() {
            for (si, &g) in row.iter().enumerate() {
                let b_idx = ci * row_bytes + (si >> 2);
                let sh = (si & 3) * 2;
                gt_blob[b_idx] &= !(0x03 << sh);
                gt_blob[b_idx] |= (g as u8) << sh;
            }
        }
        write_sann(
            &sann_path,
            &SannBuffers {
                flags: 0,
                string_pool: pool.into_bytes(),
                chroms: vec![SannChromRecord { name: c1 }],
                fp_snps: sann_snps,
                cell_lines: vec![
                    CellLineRecord::new_sann(m1, n1, p1, l1, empty, 0),
                    CellLineRecord::new_sann(m2, n2, p2, l2, empty, 0),
                ],
                cell_line_genotypes: gt_blob,
                ..Default::default()
            },
        )
        .unwrap();
        let ann = MmapAnn::open(&sann_path).unwrap();
        assert_eq!(ann.format(), crate::ann::AnnFormat::SannV1);
        assert_eq!(ann.kind(), crate::ann::AnnDbKind::SannV1);
        let ann_panel = AnnFingerprintPanel(&ann);

        // 3. Legacy Loris .lann v1 + canonical .gann v1 roundtrip parity
        let lann_path = dir.path().join("panel.lann");
        let mut lpool = StringPoolBuilder::new();
        let lc1 = lpool.push("chr1");
        let lc1_bare = lpool.push("1");
        let lm1 = lpool.push("ACH-000551");
        let ln1 = lpool.push("K562");
        let lp1 = lpool.push("PT-K562");
        let ll1 = lpool.push("Myeloid");
        let lm2 = lpool.push("ACH-000999");
        let ln2 = lpool.push("OTHER");
        let lp2 = lpool.push("PT-OTHER");
        let ll2 = lpool.push("Other");
        let lempty = lpool.push("");
        let gt_stride = n_snps.div_ceil(4).div_ceil(4) * 4;
        let mut lgt = vec![0xFFu8; 2 * gt_stride];
        for (ci, row) in [&gts_k562, &gts_other].iter().enumerate() {
            for (si, &g) in row.iter().enumerate() {
                let b_idx = ci * gt_stride + (si >> 2);
                let sh = (si & 3) * 2;
                lgt[b_idx] &= !(0x03 << sh);
                lgt[b_idx] |= (g as u8) << sh;
            }
        }
        let lann_snps: Vec<FpSnpRecord> = (0..n_snps)
            .map(|i| FpSnpRecord::new(0, (i as u32 + 1) * 10_000, 0.45, 0, 2, 0))
            .collect();
        crate::ann::write_lann(
            &lann_path,
            &crate::ann::LannBuffers {
                flags: 0,
                gt_stride_bytes: gt_stride as u32,
                string_pool: lpool.as_bytes().to_vec(),
                chroms: vec![crate::ann::LannChromRecord {
                    name: lc1,
                    canonical_name: lc1_bare,
                    gnomad_offset: 0,
                    gnomad_count: 0,
                    redi_offset: 0,
                    redi_count: 0,
                    hotspot_offset: 0,
                    hotspot_count: 0,
                    fp_offset: 0,
                    fp_count: n_snps as u32,
                    mask_offset: 0,
                    mask_count: 0,
                    flank_offset: 0,
                    flank_count: 0,
                }],
                fp_snps: lann_snps.clone(),
                cell_lines: vec![
                    CellLineRecord::new_lann(lm1, ln1, lp1, ll1, lempty, 0, 0),
                    CellLineRecord::new_lann(lm2, ln2, lp2, ll2, lempty, gt_stride as u32, 0),
                ],
                cell_line_genotypes: lgt.clone(),
                ..Default::default()
            },
        )
        .unwrap();
        let ann_lann = MmapAnn::open(&lann_path).unwrap();
        assert_eq!(ann_lann.format(), crate::ann::AnnFormat::LannV1);
        let lann_panel = AnnFingerprintPanel(&ann_lann);

        let gann_path = dir.path().join("panel.gann");
        crate::ann::write_gann(
            &gann_path,
            &crate::ann::GannBuffers {
                flags: 0,
                gt_stride_bytes: gt_stride as u32,
                string_pool: lpool.into_bytes(),
                chroms: vec![crate::ann::GannChromRecord {
                    name: lc1,
                    canonical_name: lc1_bare,
                    gnomad_offset: 0,
                    gnomad_count: 0,
                    redi_offset: 0,
                    redi_count: 0,
                    hotspot_offset: 0,
                    hotspot_count: 0,
                    pon_offset: 0,
                    pon_count: 0,
                    fp_offset: 0,
                    fp_count: n_snps as u32,
                    mask_offset: 0,
                    mask_count: 0,
                    flank_offset: 0,
                    flank_count: 0,
                }],
                fp_snps: lann_snps,
                cell_lines: vec![
                    CellLineRecord::new_lann(lm1, ln1, lp1, ll1, lempty, 0, 0),
                    CellLineRecord::new_lann(lm2, ln2, lp2, ll2, lempty, gt_stride as u32, 0),
                ],
                cell_line_genotypes: lgt,
                ..Default::default()
            },
        )
        .unwrap();
        let ann_gann = MmapAnn::open(&gann_path).unwrap();
        assert_eq!(ann_gann.format(), crate::ann::AnnFormat::GannV1);
        let gann_panel = AnnFingerprintPanel(&ann_gann);

        let cfg = FingerprintConfig::for_profile(AssayProfile::Chromatin);
        let rep_fpdb = genomics_qc::fingerprint::authenticate_sample(&fpdb, &counts, &cfg, None);
        let rep_sann =
            genomics_qc::fingerprint::authenticate_sample(&ann_panel, &counts, &cfg, None);
        let rep_lann =
            genomics_qc::fingerprint::authenticate_sample(&lann_panel, &counts, &cfg, None);
        let rep_gann =
            genomics_qc::fingerprint::authenticate_sample(&gann_panel, &counts, &cfg, None);

        for rep in [&rep_fpdb, &rep_sann, &rep_lann, &rep_gann] {
            assert_eq!(rep.status, FingerprintStatus::ConfirmedMatch);
            assert_eq!(rep.top_matches[0].name, "K562");
            assert!((rep_fpdb.top_matches[0].lod_score - rep.top_matches[0].lod_score).abs() < 1e-9);
        }
    }

    #[test]
    fn test_cohort_qc_parses_horizontal_and_legacy_qc_tsv() {
        let dir = tempfile::tempdir().unwrap();
        let write_fp = |path: &Path| {
            let f = File::create(path).unwrap();
            let mut w = BufWriter::new(GzEncoder::new(f, Compression::fast()));
            writeln!(w, "Chrom\tPos\tGT\tVAF\tDP").unwrap();
            for i in 0..30usize {
                let g = (i % 3) as u8;
                let vaf = match g {
                    0 => 0.0,
                    1 => 0.5,
                    _ => 1.0,
                };
                writeln!(w, "1\t{}\t{g}\t{vaf:.4}\t20", 10_000 + i * 1000).unwrap();
            }
            w.flush().unwrap();
        };

        // 1. Unified 2-line horizontal .qc.tsv (Drongo/Loris/Spurfowl v0.1.2+)
        write_fp(&dir.path().join("S_HORIZ.fp_sites.tsv.gz"));
        std::fs::write(
            dir.path().join("S_HORIZ.qc.tsv"),
            "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tAssay\n\
             S_HORIZ\t100000\t95.00\t5.00\tXX\t0.0020\tClean\tConfirmed_Match\tK562(ACH-000551)\tClean\tWES\n",
        )
        .unwrap();

        // 2. Legacy 2-column vertical Metric\tValue .qc.tsv
        write_fp(&dir.path().join("S_LEGACY.fp_sites.tsv.gz"));
        std::fs::write(
            dir.path().join("S_LEGACY.qc.tsv"),
            "Metric\tValue\nInferred_Sex\tXX\nFP_Status\tConfirmed_Match\nMycoplasma_Status\tClean\nResolved_Strand\tRF\n",
        )
        .unwrap();

        let out = dir.path().join("cohort");
        let cfg = CohortQcConfig {
            min_dp: 5,
            ..CohortQcConfig::default()
        };
        let stats = run_cohort_qc(&[dir.path().to_path_buf()], &out, &cfg).unwrap();
        assert_eq!(stats.num_samples, 2);
        assert_eq!(stats.num_same_donor_pairs, 1);

        let cohort_qc = std::fs::read_to_string(format!("{}.cohort_qc.tsv", out.display())).unwrap();
        assert!(cohort_qc.starts_with(
            "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status"
        ));
        assert!(cohort_qc.contains("S_HORIZ\t100000\t95.00\t5.00\tXX\t0.0020\tClean\tConfirmed_Match\tK562(ACH-000551)\tClean"));
        assert!(cohort_qc.contains("S_LEGACY\tNA\tNA\tNA\tXX\tNA\tNA\tConfirmed_Match\t.\tClean"));
        assert!(std::path::PathBuf::from(format!("{}.cohort_kinship.tsv", out.display())).exists());
        assert!(std::path::PathBuf::from(format!("{}.cohort_swaps.tsv", out.display())).exists());
    }
}
