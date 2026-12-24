//! `drongo-core`: Core zero-BAM chromatin profiling engine (fragments, bedGraph, BigWig,
//! internal enriched-window FRiP & chromatin QC, spike-in/microbial/vector screen,
//! cell-line authentication, DNA sex dosage, 18-locus STR, DNA CNV/ecDNA, variants,
//! native WASP ASCA/ASB, cohort-qc, and compare).

#![forbid(unsafe_code)]

pub mod ann;
pub mod asca;
pub mod bgzf;
pub mod bigwig;
pub mod chromatin_qc;
pub mod cnv;
pub mod compare;
pub mod fingerprint;
pub mod hic_dedup;
pub mod hic_pipeline;
pub mod hic_qc;
pub mod hic_sv;
pub mod merge_pairs;
pub mod microbial;
pub mod pipeline;
pub mod str_profiler;
pub mod tracks;
pub mod variants;

pub use genomics_qc::vector_cassettes;

pub use ann::{
    bind_ann_to_didx, build_gann_from_files, drongo_build_gann_config, AnnBinding, AnnDbKind,
    AnnFormat, BuildGannConfig, BuildGannStats, CellLineGenotype, MmapAnn,
};
pub use asca::{
    benjamini_hochberg, call_asca, wasp_verify_paired, wasp_verify_single, write_asca_tsv_gz,
    AscaConfig, AscaReport, AscaSnpCall,
};
pub use chromatin_qc::{
    compute_signal_qc, ChromatinQcReport, EnrichedWindow, InsertSizeQc, SignalQcMetrics,
    SignalQcStatus,
};
pub use cnv::{
    builtin_masked_locus_label, call_dna_cnv, call_dna_cnv_from_bins, write_cnv_reports,
    CnvArmCall, CnvConfig, CnvReport, CnvSegmentCall, CnvState, FocalCnvCall,
};
pub use compare::{run_compare, CompareConfig, CompareSummary};
pub use fingerprint::{
    authenticate_panel_with_sex, authenticate_sample, authenticate_sample_with_sex,
    builtin_depmap_panel, discover_cohort_samples, infer_dna_sex, infer_dna_sex_from_100k_bins,
    parse_qc_tsv, run_cohort_qc, run_fastq_qc, scan_fastq_qc, write_fastq_qc_outputs,
    write_fingerprint_tsv, write_fp_sites_tsv_gz, write_fp_sites_tsv_gz_for_panel,
    AnnFingerprintPanel, AssayProfile, CohortKinshipRow, CohortQcConfig, CohortQcStats,
    CohortSampleInput, DnaSexQcReport, FastqQcConfig, FastqQcExternalPanels, FastqQcInput,
    FastqQcOutputPaths, FastqQcReport, FastqQcSexReport, FingerprintConfig, FingerprintStatus,
    InferredAssay, MmapFpdb, OwnedFpPanel, QcAssayMode, SampleFingerprintReport, SiteCounts,
    SiteObsEvent, TrackedSiteCounts, TrackedSiteIndex, CANONICAL_QC_COLUMNS,
};
pub use hic_dedup::{
    contact_shard_id, HicContact, HicContactSorter, HicWobbleDeduper, PairsGzWriter,
    PairsShardWriter, Pass1ExactPairGate, ShardContactStream,
};
pub use hic_pipeline::run_hic_profile;
pub use hic_qc::{
    write_hic_qc_reports, BaitCaptureQc, BaitIntervalIndex, HicQcAccum, HicQcReport,
};
pub use hic_sv::{write_trans_hubs_tsv, TransHubCall, TransSvMatrix};
pub use merge_pairs::{run_merge_pairs, MergePairsConfig, MergePairsReport};
pub use microbial::{
    build_microbial_screen, builtin_microbial_panel, builtin_microbial_screen,
    default_classify_spikein, summarize_microbial, write_microbial_tsv, MicrobialAccum,
    MicrobialQcReport, MicrobialScreenIndex, OwnedMicrobialPanel, SpikeInSpecies,
};
pub use pipeline::{run_profile, ProfileConfig, ProfileOutputs};
pub use str_profiler::{
    call_str_genotypes, match_against_str_db, run_str_merge, write_str_tsv, StrAccum,
    StrProfileReport, StrProfilerIndex,
};
pub use tracks::{SignalMode, TrackNormMode};
pub use variants::{
    betabinom_variant_qual, call_accessible_variants, collect_paired_var_obs,
    collect_single_var_obs, fisher_exact_2x2, write_variant_outputs, VarObsEvent, VarObsKind,
    VariantCall, VariantCallConfig, VariantPileup, VariantTargetIndex,
};

use std::path::PathBuf;
use thiserror::Error;

pub type Result<T> = std::result::Result<T, DrongoError>;

#[derive(Debug, Error)]
pub enum DrongoError {
    #[error("core error: {0}")]
    Core(#[from] genomics_core::CoreError),

    #[error("QC error: {0}")]
    Qc(#[from] genomics_qc::QcError),

    #[error("annotation DB error: {0}")]
    Anno(#[from] genomics_anno::AnnoError),

    #[error("index error: {0}")]
    Index(#[from] drongo_index::IndexError),

    #[error("alignment error: {0}")]
    Align(#[from] drongo_align::AlignError),

    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    #[error("I/O error at {path}: {source}")]
    IoPath {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },

    #[error("invalid annotation database: {0}")]
    InvalidAnn(String),

    #[error("invalid parameter: {0}")]
    InvalidParam(String),

    #[error("parse error: {0}")]
    Parse(String),
}

impl DrongoError {
    pub fn io_path(path: impl Into<PathBuf>, source: std::io::Error) -> Self {
        Self::IoPath {
            path: path.into(),
            source,
        }
    }
}
