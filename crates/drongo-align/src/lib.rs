//! `drongo-align`: Pure-Rust, zero-BAM single-pass paired-end chromatin aligner
//! (Wave-0 adapter/poly-G/dovetail trimming, minimizer seeding + PE clustering,
//! 2-bit XOR + `i16` Kogge-Stone banded Gotoh, MAPQ, 256-way sharded unclipped-5' dedup).

#![forbid(unsafe_code)]

pub mod adapter;
pub mod dedup;
pub mod gotoh;
pub mod hic;
pub mod io;
pub mod mapper;

pub use adapter::{
    chromatin_default_profile, compute_paired_trim, compute_single_trim,
    probe_adapter_profile_paired, probe_adapter_profile_single, AdapterConfig, AdapterProfile,
    PairTrimResult, SingleTrimResult,
};
pub use dedup::{
    extract_umi_hash, paired_fragment_key, single_fragment_key, sum_base_qual, DedupDecision,
    FragmentDeduper, LibraryComplexity, Tn5ShiftMode, UmiMode, UniqueFragment,
};
pub use gotoh::{compute_mapq, AlignConfig, CigarOp, GotohScratch};
pub use hic::{
    align_hic_mate, align_hic_pair, align_hic_single, is_linear_fr_bridge,
    resolve_hic_single_walk, resolve_hic_walk, HicAlignScratch, HicPairOutcome, HicSegment,
    PairType, ResolvedHicContact, SePairPosMode, WalksPolicy, DEFAULT_HIC_MAX_INTER_ALIGN_GAP,
    DEFAULT_HIC_MAX_MOLECULE_SIZE,
};
pub use io::{FastqReader, PairedFastqReader, PairedQualChunk, QualFastqChunk, DEFAULT_CHUNK_SIZE};
pub use mapper::{
    align_paired_reads, align_single_read, AlignScratch, CircularDiscordantPair,
    PairedAlignOutcome, ReadAlignment, SingleAlignOutcome,
};

use std::path::PathBuf;
use thiserror::Error;

pub type Result<T> = std::result::Result<T, AlignError>;

#[derive(Debug, Error)]
pub enum AlignError {
    #[error("core error: {0}")]
    Core(#[from] genomics_core::CoreError),

    #[error("index error: {0}")]
    Index(#[from] drongo_index::IndexError),

    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    #[error("I/O error at {path}: {source}")]
    IoPath {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },

    #[error("invalid parameter: {0}")]
    InvalidParam(String),

    #[error("FASTQ parse error: {0}")]
    Parse(String),
}

impl AlignError {
    pub fn io_path(path: impl Into<PathBuf>, source: std::io::Error) -> Self {
        Self::IoPath {
            path: path.into(),
            source,
        }
    }
}

/// Sequencing chemistry / platform preset orthogonal to `--assay`.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum SequencingPlatform {
    #[default]
    Illumina,
    /// Ultima Genomics UG 100 / Solaris flow-based sequencing (single-end variable-length reads,
    /// low substitution error, homopolymer-length indel error profile).
    Ultima,
}

impl SequencingPlatform {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "illumina" | "novaseq" | "nextseq" | "miseq" | "hiseq" => Some(Self::Illumina),
            "ultima" | "ug100" | "ug" | "solaris" => Some(Self::Ultima),
            _ => None,
        }
    }

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Illumina => "illumina",
            Self::Ultima => "ultima",
        }
    }
}

/// Supported chromatin / DNA assay presets.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum AssayPreset {
    #[default]
    Atac,
    CutRun,
    CutTag,
    Chip,
    Input,
    Igg,
    Wgs,
    Hic,
    MicroC,
    HiChip,
}

impl AssayPreset {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "atac" | "atac-seq" | "atacseq" => Some(Self::Atac),
            "cutrun" | "cut&run" | "cut-run" | "cutandrun" => Some(Self::CutRun),
            "cuttag" | "cut&tag" | "cut-tag" | "cutandtag" => Some(Self::CutTag),
            "chip" | "chip-seq" | "chipseq" => Some(Self::Chip),
            "input" | "chip-input" | "chip_input" => Some(Self::Input),
            "igg" | "cutrun-igg" | "cutrun_igg" | "cuttag-igg" | "cuttag_igg" => Some(Self::Igg),
            "wgs" | "dna" => Some(Self::Wgs),
            "hic" | "hi-c" | "arima" | "omnic" | "omni-c" => Some(Self::Hic),
            "microc" | "micro-c" => Some(Self::MicroC),
            "hichip" | "hi-chip" | "placseq" | "plac-seq" => Some(Self::HiChip),
            _ => None,
        }
    }

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Atac => "ATAC",
            Self::CutRun => "CUT&RUN",
            Self::CutTag => "CUT&Tag",
            Self::Chip => "ChIP",
            Self::Input => "Input",
            Self::Igg => "IgG",
            Self::Wgs => "WGS",
            Self::Hic => "Hi-C",
            Self::MicroC => "Micro-C",
            Self::HiChip => "HiChIP",
        }
    }

    /// True if this preset runs the 3D proximity-ligation chimeric pipeline (`Hi-C`, `Micro-C`, `HiChIP`).
    #[inline]
    pub const fn is_3d_conformation(self) -> bool {
        matches!(self, Self::Hic | Self::MicroC | Self::HiChip)
    }

    /// Whether Tn5 `+4/-5` shift is enabled by default for this assay.
    pub const fn default_tn5_shift(self) -> bool {
        matches!(self, Self::Atac | Self::CutTag)
    }

    /// Default maximum concordant fragment insert size (bp).
    pub const fn default_max_insert(self) -> u32 {
        match self {
            Self::Atac => 2000,
            Self::CutRun => 700,
            Self::CutTag | Self::Chip | Self::Input | Self::Igg | Self::Wgs => 1000,
            Self::Hic | Self::MicroC | Self::HiChip => 750,
        }
    }

    /// Default minimum trimmed read length (bp).
    pub const fn default_min_read_len(self) -> usize {
        match self {
            Self::Atac => 30,
            Self::CutRun
            | Self::CutTag
            | Self::Chip
            | Self::Input
            | Self::Igg
            | Self::Wgs
            | Self::Hic
            | Self::MicroC
            | Self::HiChip => 25,
        }
    }

    /// Default minimum MAPQ for retaining nuclear fragments / contacts.
    pub const fn default_min_mapq(self) -> u8 {
        match self {
            Self::Atac | Self::Chip => 30,
            Self::CutRun | Self::CutTag | Self::Input | Self::Igg | Self::Wgs => 20,
            Self::Hic | Self::MicroC | Self::HiChip => 10,
        }
    }

    /// Whether spike-in track normalization should be auto-enabled when spike-in reads are present.
    pub const fn default_auto_spikein_norm(self) -> bool {
        matches!(self, Self::CutRun | Self::CutTag)
    }
}
