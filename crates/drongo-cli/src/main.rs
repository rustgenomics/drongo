//! `drongo`: Pure-Rust, zero-BAM, single-pass genomic profiler and sample authenticator
//! for ATAC-seq, CUT&RUN, CUT&Tag, ChIP-seq, and low-pass DNA.

#![forbid(unsafe_code)]

use clap::{Parser, Subcommand};
use drongo_align::{AssayPreset, SePairPosMode, SequencingPlatform, Tn5ShiftMode, UmiMode, WalksPolicy};
use drongo_core::{
    bind_ann_to_didx, build_gann_from_files, drongo_build_gann_config, run_cohort_qc, run_compare,
    run_fastq_qc, run_merge_pairs, run_profile, run_str_merge, BuildGannConfig, CohortQcConfig,
    CompareConfig, DrongoError, FastqQcConfig, FastqQcInput, MergePairsConfig, MmapAnn,
    ProfileConfig, QcAssayMode, SignalMode, TrackNormMode,
};
use drongo_index::{build_didx_from_files, IndexBuildConfig, MmapDidx};
use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

#[derive(Parser)]
#[command(
    name = "drongo",
    version,
    about = "Pure-Rust, zero-BAM, single-pass chromatin genomic profiler and sample authenticator"
)]
struct Cli {
    /// Number of worker threads (default: all available logical CPUs).
    #[arg(short = 't', long = "threads", global = true)]
    threads: Option<usize>,

    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
#[allow(clippy::large_enum_variant)]
enum Commands {
    /// Build a memory-mapped whole-genome `.didx v1` minimizer index from FASTA + optional GTF/blacklist.
    Index {
        /// Reference genome FASTA (plain or `.fa.gz`).
        #[arg(long = "fasta")]
        fasta: PathBuf,
        /// Optional GTF2.2 annotation (extracts TSS sites for ENCODE TSS enrichment QC).
        #[arg(long = "gtf")]
        gtf: Option<PathBuf>,
        /// Optional blacklist BED (ENCODE v2 / custom 0-based half-open intervals).
        #[arg(long = "blacklist")]
        blacklist: Option<PathBuf>,
        /// Output `.didx` path.
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Minimizer k-mer size (odd, 5..=21, default 17).
        #[arg(short = 'k', long = "k", default_value_t = 17)]
        k: usize,
        /// Minimizer window size (default 10; 8 enables 8-wide SWAR).
        #[arg(short = 'w', long = "w", default_value_t = 10)]
        w: usize,
        /// Maximum postings retained per minimizer (default 500).
        #[arg(long = "max-occ", default_value_t = 500)]
        max_occ: u16,
        /// Optional spike-in genome(s) as `<label>=<fasta>` (repeatable, e.g. `--spikein ecoli=ecoli.fa --spikein dm6=dm6.fa`).
        #[arg(long = "spikein")]
        spikein: Vec<String>,
        /// Optional contig name prefix(es) in `--fasta` to tag as spike-in (repeatable, e.g. `--spikein-prefix dm6_`).
        #[arg(long = "spikein-prefix")]
        spikein_prefix: Vec<String>,
    },

    /// Inspect a `.didx v1` index and optionally verify full per-section CRC32 integrity.
    InspectIndex {
        /// Path to `.didx` file.
        #[arg(short = 'x', long = "index")]
        index: PathBuf,
        /// Verify full per-section CRC32 checksums.
        #[arg(long = "verify-crc", default_value_t = false)]
        verify_crc: bool,
    },

    /// Single-pass zero-BAM chromatin profiling directly from paired-end or single-end FASTQs.
    ///
    /// Computes peak-caller-free `Signal_QC_Status` automatically (declared `--assay input`/`igg`
    /// controls emit `Control_Exempt`; `--assay wgs`/`hic`/`microc` emit `Not_Applicable`). For
    /// paired Target-vs-IgG/Input background equivalence checks, run `drongo compare --case <target> --control <igg>`.
    Profile {
        /// Path to `.didx v1` whole-genome index.
        #[arg(short = 'x', long = "index")]
        index: PathBuf,
        /// R1 (or SE, or interleaved PE) FASTQ(s): plain, `.gz`, comma-separated lanes, or `-` stdin.
        #[arg(short = '1', long = "r1")]
        r1: PathBuf,
        /// Optional R2 paired-end FASTQ(s).
        #[arg(short = '2', long = "r2")]
        r2: Option<PathBuf>,
        /// Treat `-1` as interleaved paired-end FASTQ (`R1, R2, R1, R2, ...`).
        #[arg(long = "interleaved", conflicts_with = "r2")]
        interleaved: bool,
        /// Output file prefix (writes `.fragments.bed.gz`, `.chromatin_qc.tsv`, `.qc.tsv`, optional `.bedGraph.gz`/`.bw`).
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Optional sample name (defaults to `-o` basename).
        #[arg(long = "sample-name")]
        sample_name: Option<String>,
        /// Assay preset (`atac`, `cutrun`, `cuttag`, `chip`, `input`, `igg`, `wgs`, `hic`, `microc`, `hichip`; default `atac`).
        #[arg(long = "assay", default_value = "atac")]
        assay: String,
        /// Sequencing chemistry preset (`illumina` (default) or `ultima`/`ug100`). `--platform ultima` enables homopolymer-aware Gotoh alignment (`gap_open=-4`, clipped Gotoh bridging), disables Wave-0 adapter/poly-G trimming and 18-locus STRs, and tightens homopolymer indel filtering.
        #[arg(long = "platform", default_value = "illumina")]
        platform: String,
        /// Override Tn5 shift mode (`classical`, `symmetric`, `none`; defaults from `--assay`).
        #[arg(long = "tn5-shift")]
        tn5_shift: Option<String>,
        /// Optional external peaks BED (`LanceOtron`/`MACS3`/`SEACR`) for FRiP & scoped variant/ASCA calling.
        #[arg(long = "peaks")]
        peaks: Option<PathBuf>,
        /// Override minimum MAPQ for nuclear fragment retention (defaults from `--assay`: 30 for ATAC/ChIP, 20 for CUT&RUN/CUT&Tag/Input/IgG/WGS).
        #[arg(long = "min-mapq")]
        min_mapq: Option<u8>,
        /// Override minimum trimmed read length in bp (defaults from `--assay`: 30 for ATAC, 25 otherwise).
        #[arg(long = "min-read-len")]
        min_read_len: Option<usize>,
        /// Override maximum concordant fragment insert size in bp (defaults from `--assay`).
        #[arg(long = "max-insert")]
        max_insert: Option<u32>,
        /// Disable PCR/optical duplicate collapsing.
        #[arg(long = "no-dedup", default_value_t = false)]
        no_dedup: bool,
        /// Disable Wave-0 3'-adapter, NovaSeq poly-G, and PE dovetail trimming.
        #[arg(long = "no-adapter-trim", default_value_t = false)]
        no_adapter_trim: bool,
        /// UMI barcode extraction mode (`none`, `colon`, `underscore`, `tag`, `auto`).
        #[arg(long = "umi-mode", default_value = "none")]
        umi_mode: String,
        /// Retain `chrM` fragments in nuclear outputs (by default `chrM` is aligned competitively, counted in QC, and excluded).
        #[arg(long = "keep-chrm", default_value_t = false)]
        keep_chrm: bool,
        /// Skip writing `.fragments.bed.gz`.
        #[arg(long = "no-fragments", default_value_t = false)]
        no_fragments: bool,
        /// Emit gzipped 4-column `.bedGraph.gz` coverage track (`SEACR`-ready).
        #[arg(long = "emit-bedgraph", default_value_t = false)]
        emit_bedgraph: bool,
        /// Emit UCSC BigWig v4 `.bw` coverage track (`LanceOtron` / `IGV`-ready).
        #[arg(long = "emit-bigwig", default_value_t = false)]
        emit_bigwig: bool,
        /// Coverage track signal mode (`fragment` or `cutsite`; default `fragment`).
        #[arg(long = "signal-mode", default_value = "fragment")]
        signal_mode: String,
        /// Override coverage track normalization (`cpm`, `spikein`, `raw`, `auto`; defaults from `--assay`: `auto` for CUT&RUN/CUT&Tag, `cpm` otherwise).
        #[arg(long = "track-norm")]
        track_norm: Option<String>,
        /// Spike-in species selection (`auto`, `none`, or species label like `ecoli`, `yeast`, `dm6`; default `auto`).
        #[arg(long = "spikein-species", default_value = "auto")]
        spikein_species: String,
        /// Minimum unique spike-in fragments required to apply spike-in track scaling (default `500`).
        #[arg(long = "min-spikein-reads", default_value_t = 500)]
        min_spikein_reads: u64,
        /// Optional `.gann` (or legacy `.lann`/`.sann`) annotation DB overriding the built-in QC panel (adds full gnomAD common-BAF sites, spike-ins, mouse PDX, and full microbial/viral panels).
        #[arg(short = 'd', long = "db")]
        db: Option<PathBuf>,
        /// Disable built-in zero-setup DepMap cell-line auth + Mycoplasma/viral/17-cassette vector QC when `-d`/`--db` is omitted.
        #[arg(long = "no-qc", default_value_t = false)]
        no_qc: bool,
        /// Minimum depth at a fingerprint SNP for DepMap authentication (default `3`; auto-relaxes to `1` on shallow CUT&RUN).
        #[arg(long = "fp-min-dp", default_value_t = 3)]
        fp_min_dp: u32,
        /// Skip writing 18-locus forensic `.str.tsv`.
        #[arg(long = "no-str", default_value_t = false)]
        no_str: bool,
        /// Skip DNA CNV / LOH / HomDel / ecDNA HMM calling (`.cnv.*.tsv`).
        #[arg(long = "no-cnv", default_value_t = false)]
        no_cnv: bool,
        /// Skip accessible-region SNV / indel / regulatory hotspot calling (`.variants.{tsv,vcf}.gz`).
        #[arg(long = "no-variants", default_value_t = false)]
        no_variants: bool,
        /// Disable native WASP allele-flip verification on tracked het SNPs (`.asca.snps.tsv.gz`).
        #[arg(long = "no-wasp", default_value_t = false)]
        no_wasp: bool,
        /// 3D Hi-C / Micro-C / HiChIP walk policy (`5unique`, `5any`, `all`, `mask`; default `5unique`).
        #[arg(long = "walks-policy", default_value = "5unique")]
        walks_policy: String,
        /// Single-end chimeric 3D pair coordinate mode (`junction` (default) or `outer`, matching `pairtools parse2 --single-end --report-position`).
        #[arg(long = "se-pair-pos", default_value = "junction")]
        se_pair_pos: String,
        /// 3D 2D-coordinate PCR/optical dedup wobble tolerance in bp (default `3`).
        #[arg(long = "hic-dedup-wobble", default_value_t = 3)]
        hic_dedup_wobble: u32,
        /// Append WASP-verified `allele1` and `allele2` columns (`R`/`A`/`.`) to 4DN `.pairs.gz` (requires `--db`).
        #[arg(long = "emit-allele-pairs", default_value_t = false)]
        emit_allele_pairs: bool,
        /// Maximum in-memory Hi-C contact sort buffer in MB before spilling sorted runs to disk (default `2048`).
        #[arg(long = "max-hic-mem-mb", default_value_t = 2048)]
        max_hic_mem_mb: usize,
        /// Skip writing 4DN BGZF `.pairs.gz` in 3D conformation modes.
        #[arg(long = "no-pairs", default_value_t = false)]
        no_pairs: bool,
        /// Optional Capture Hi-C / Promoter Capture Hi-C / RCMC bait BED (`plain` or `.gz`). Computes `Capture_Efficiency_Pct`, `Bait_Bait_Pairs`, `Bait_Other_Pairs`, and `Off_Bait_Pairs` in `.hic_qc.tsv`, and auto-skips uniform-background genome-wide CNV and `trans_hubs`.
        #[arg(long = "bait-bed")]
        bait_bed: Option<PathBuf>,
        /// Optional symmetric padding (bp) applied to `--bait-bed` intervals (default `0`).
        #[arg(long = "bait-pad", default_value_t = 0, requires = "bait_bed")]
        bait_pad: u32,
        /// When `--bait-bed` is set, write only contacts with >= 1 anchor overlapping a bait into `.pairs.gz`.
        #[arg(long = "keep-on-bait-only", default_value_t = false, requires = "bait_bed")]
        keep_on_bait_only: bool,
        /// Exit with code 2 after writing all outputs if `Signal_QC_Status` is a `FAIL_*` verdict (e.g. `FAIL_FLAT_BACKGROUND`). Default is warn-only (exit 0); never fails on `PASS`, `WARN_*`, `Control_Exempt`, or `Not_Applicable`.
        #[arg(long = "fail-on-bad-qc", default_value_t = false)]
        fail_on_bad_qc: bool,
    },

    /// Build a canonical `.gann v1` (`GENANN01`) annotation database (gnomAD + DepMap genotypes + microbial/spike-in/vector k-mers) shared across Drongo, Loris, and Spurfowl.
    BuildDb {
        /// Output `.gann` path.
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Optional human reference FASTA for human k-mer subtraction (automatically skips chrEBV).
        #[arg(long = "fasta")]
        fasta: Option<PathBuf>,
        /// Optional human GTF2.2 annotation (plain or `.gtf.gz`) paired with `--fasta` to subtract spliced human exon-exon junction and 1-bp exonic k-mers from the microbial/cross-species panel.
        #[arg(long = "gtf")]
        gtf: Option<PathBuf>,
        /// Optional gnomAD population SNP TSV/VCF (plain or `.gz`).
        #[arg(long = "gnomad")]
        gnomad: Option<PathBuf>,
        /// Optional fingerprint SNP coordinates TSV (`Chrom Pos Ref Alt [MAF]`).
        #[arg(long = "fp-snps")]
        fp_snps: Option<PathBuf>,
        /// Optional DepMap/CCLE cell-line genotype matrix VCF/TSV/CSV (`Chrom Pos Ref Alt Model1 Model2 ...`).
        #[arg(long = "cell-lines-gt")]
        cell_lines_gt: Option<PathBuf>,
        /// Optional DepMap `Model.csv` / TSV metadata (`ModelID`, `CellLineName`, `PatientID`, `OncotreeLineage`).
        #[arg(long = "cell-lines-meta")]
        cell_lines_meta: Option<PathBuf>,
        /// Optional microbial / viral / spike-in / vector TSV manifest (`Name Category Accession FastaPath`).
        #[arg(long = "microbial-manifest")]
        microbial_manifest: Option<PathBuf>,
        /// Microbial k-mer length (`15..=25`, default `25`).
        #[arg(long = "microbial-k", default_value_t = 25)]
        microbial_k: u8,
        /// Microbial k-mer stride shift (`0=100%, 2=25%, 3=12.5%`; default `2`).
        #[arg(long = "microbial-stride-shift", default_value_t = 2)]
        microbial_stride_shift: u8,
    },

    /// Inspect a `.gann v1` (or legacy `.lann`/`.sann`) annotation DB and optionally verify CRC32 integrity or REF-base binding against a `.didx` index.
    InspectDb {
        /// Path to `.gann`, `.lann`, or `.sann` annotation DB.
        #[arg(short = 'd', long = "db")]
        db: PathBuf,
        /// Optional `.didx` index for chromosome binding and REF-base verification.
        #[arg(short = 'x', long = "index")]
        index: Option<PathBuf>,
        /// Verify full per-section CRC32 checksums in parallel.
        #[arg(long = "verify-crc", default_value_t = false)]
        verify_crc: bool,
    },

    /// Pool spanning-read STR histograms across multiple `.str.tsv` libraries (e.g. IgG + HA + ATAC) and re-call diploid/mixture genotypes.
    StrMerge {
        /// Path to `.didx v1` index (provides STR locus metadata).
        #[arg(short = 'x', long = "index")]
        index: PathBuf,
        /// Input `.str.tsv` files to pool.
        #[arg(long = "inputs", num_args = 1.., required = true)]
        inputs: Vec<PathBuf>,
        /// Output pooled `.str.tsv` path.
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Optional sample name (defaults to `-o` stem).
        #[arg(long = "sample-name")]
        sample_name: Option<String>,
        /// Optional Cellosaurus/ATCC STR reference TSV for Tanabe similarity matching.
        #[arg(long = "str-db")]
        str_db: Option<PathBuf>,
    },

    /// Merge Drongo, Loris, Spurfowl, and Langur profiles into a unified cross-assay donor kinship matrix and cohort summary.
    CohortQc {
        /// Input directories, manifests, or `.fp_sites.tsv.gz` / `.qc.tsv` files / prefixes (supports mixing Drongo, Loris, Spurfowl, and Langur!).
        #[arg(short = 'i', long = "inputs", num_args = 1.., required = true)]
        inputs: Vec<PathBuf>,
        /// Output prefix (writes `.cohort_qc.tsv`, `.cohort_kinship.tsv`, and `.cohort_swaps.tsv`).
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Minimum depth at a shared fingerprint SNP for pairwise kinship (default `10`; use `1`–`3` for ultra-shallow CUT&RUN IgG).
        #[arg(long = "kinship-min-dp", default_value_t = 10)]
        kinship_min_dp: u32,
        /// Minimum shared fingerprint SNPs required to classify a sample pair (default `15`).
        #[arg(long = "min-shared-sites", default_value_t = 15)]
        min_shared_sites: usize,
    },

    /// Fast, alignment-free, zero-index forensic QC on raw FASTQ/FASTA streams (cell-line auth, contamination, Mycoplasma/viral/vector screen, sex QC, and cohort-qc .fp_sites.tsv.gz).
    Qc {
        /// Input R1 (or single-end / interleaved) FASTQ/FASTA file (`.gz`/BGZF or `-` for stdin).
        #[arg(short = '1', long = "r1", required = true)]
        r1: PathBuf,
        /// Optional input R2 FASTQ/FASTA file for paired-end libraries.
        #[arg(short = '2', long = "r2", conflicts_with = "interleaved")]
        r2: Option<PathBuf>,
        /// Treat `-1/--r1` as an interleaved paired-end stream.
        #[arg(long = "interleaved", default_value_t = false)]
        interleaved: bool,
        /// Optional `.gann`/`.lann`/`.sann` companion DB (built-in DepMap + Mycoplasma/viral/vector panels used when omitted).
        #[arg(short = 'd', long = "db")]
        db: Option<PathBuf>,
        /// Output file prefix (writes `<out>.qc.tsv`, `<out>.fp_sites.tsv.gz`, `<out>.fingerprint.tsv`, `<out>.microbial.tsv`).
        #[arg(short = 'o', long = "out", required = true)]
        out: PathBuf,
        /// Sample name emitted in output tables (defaults to basename of `-o/--out`).
        #[arg(long = "sample-name")]
        sample_name: Option<String>,
        /// Maximum reads (SE) or read pairs (PE/interleaved) to scan (`0` = unlimited).
        #[arg(long = "max-reads", default_value_t = 5_000_000)]
        max_reads: usize,
        /// Assay classification mode (`auto`, `rna`, or `dna`).
        #[arg(long = "assay", default_value = "auto")]
        assay: String,
        /// Minimum Phred base quality at the SNP base position (ignored for FASTA).
        #[arg(long = "min-bq", default_value_t = 20)]
        min_bq: u8,
    },

    /// Merge two or more sorted 4DN `.pairs` / `.pairs.gz` files into a single BGZF `.pairs.gz`
    /// (biological replicate pooling by default; pass `--dedup` for technical lane deduplication).
    MergePairs {
        /// Sorted 4DN `.pairs` / `.pairs.gz` input files (`>= 2`).
        #[arg(required = true, num_args = 2..)]
        inputs: Vec<PathBuf>,
        /// Output `.pairs.gz` (SAMv1 BGZF) or `.pairs` path.
        #[arg(short = 'o', long = "out", required = true)]
        out: PathBuf,
        /// Collapse cross-input 2D coordinate duplicates via `±wobble` non-transitive greedy dedup (off by default to preserve biological replicates).
        #[arg(long = "dedup", default_value_t = false)]
        dedup: bool,
        /// 2D coordinate wobble tolerance in bp when `--dedup` is enabled (default `3`).
        #[arg(long = "hic-dedup-wobble", default_value_t = 3)]
        hic_dedup_wobble: u32,
    },

    /// Paired Case-vs-Control chromatin comparison (same-donor check, Target-vs-IgG/Input equivalence QC `Top500_Log2FC_vs_IgG`/`Bin1kb_Corr_vs_IgG`/`IgG_Comparison_Status`, differential variants/CNV/ASCA, and spike-in/CPM signal shift).
    Compare {
        /// Case `drongo profile` output prefix (e.g. target IP, treatment, drug-resistant, or tumor).
        #[arg(long = "case")]
        case: PathBuf,
        /// Control `drongo profile` output prefix (e.g. matched IgG/Input control, vehicle, parental, or matched normal).
        #[arg(long = "control")]
        control: PathBuf,
        /// Output prefix (writes `.compare_{summary,variants,cnv,asca}.tsv` and `.compare_signal.tsv.gz`).
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Optional consensus peaks BED (`LanceOtron`/`MACS3`/`SEACR`) for spike-in/CPM signal shift testing.
        #[arg(long = "peaks")]
        peaks: Option<PathBuf>,
        /// Minimum depth at shared fingerprint SNPs for same-donor verification (default `5`).
        #[arg(long = "kinship-min-dp", default_value_t = 5)]
        kinship_min_dp: u32,
        /// Minimum control depth to classify a case-only variant as `Acquired` vs. `Control_Inaccessible` (default `10`).
        #[arg(long = "min-control-dp", default_value_t = 10)]
        min_control_dp: u32,
    },
}

fn run(cli: Cli) -> drongo_core::Result<u8> {
    if let Some(t) = cli.threads {
        if t > 0 {
            let _ = rayon::ThreadPoolBuilder::new().num_threads(t).build_global();
        }
    }

    match cli.command {
        Commands::Index {
            fasta,
            gtf,
            blacklist,
            out,
            k,
            w,
            max_occ,
            spikein,
            spikein_prefix,
        } => {
            let t0 = Instant::now();
            let mut spikein_fastas = Vec::with_capacity(spikein.len());
            for spec in spikein {
                let Some((lbl, path_s)) = spec.split_once('=') else {
                    return Err(DrongoError::InvalidParam(format!(
                        "invalid --spikein '{spec}' (expected <label>=<fasta_path>, e.g. ecoli=ecoli.fa)"
                    )));
                };
                let lbl = lbl.trim();
                let path_s = path_s.trim();
                if lbl.is_empty() || path_s.is_empty() {
                    return Err(DrongoError::InvalidParam(format!(
                        "invalid --spikein '{spec}' (empty label or path)"
                    )));
                }
                spikein_fastas.push((lbl.to_owned(), PathBuf::from(path_s)));
            }
            let spikein_prefixes: Vec<String> = spikein_prefix
                .into_iter()
                .flat_map(|s| {
                    s.split(',')
                        .map(|p| p.trim().to_owned())
                        .filter(|p| !p.is_empty())
                        .collect::<Vec<_>>()
                })
                .collect();
            let cfg = IndexBuildConfig {
                minimizer_k: k,
                minimizer_w: w,
                max_occ,
                spikein_fastas,
                spikein_prefixes,
                ..IndexBuildConfig::default()
            };
            let stats = build_didx_from_files(
                &fasta,
                gtf.as_deref(),
                blacklist.as_deref(),
                &out,
                &cfg,
            )?;
            println!(
                "Built .didx v1 in {:.2}s: {} ({:.2} MB) | k={} w={} B={} ({:?}) | chroms={} bases={} keys={} (singletons={}) postings={} tss={} blacklist={} bins25k={} strs={} hotspots={}",
                t0.elapsed().as_secs_f64(),
                out.display(),
                (stats.file_size_bytes as f64) / (1024.0 * 1024.0),
                k,
                w,
                stats.min_bucket_bits,
                stats.key_lo_width,
                stats.num_chroms,
                stats.total_genome_bases,
                stats.num_min_keys,
                stats.num_singleton_keys,
                stats.num_min_postings,
                stats.num_tss,
                stats.num_blacklist,
                stats.num_cnv_bins_25k,
                stats.num_str_loci,
                stats.num_reg_hotspots,
            );
            Ok(0)
        }

        Commands::InspectIndex { index, verify_crc } => {
            let didx = MmapDidx::open(&index)?;
            if verify_crc {
                didx.verify_section_crcs()?;
            }
            let h = didx.header();
            println!(
                "Drongo .didx v{} ({:.2} MB) | k={} w={} B={} hash_bits={} max_occ={} | chroms={} bases={} keys={} postings={} tss={} blacklist={} bins100k={} bins25k={} strs={} hotspots={}",
                h.format_version,
                (didx.file_size_bytes() as f64) / (1024.0 * 1024.0),
                h.minimizer_k,
                h.minimizer_w,
                h.min_bucket_bits,
                h.hash_bits,
                h.max_occ,
                h.num_chroms,
                h.total_genome_bases,
                h.num_min_keys,
                h.num_min_postings,
                h.num_tss,
                h.num_blacklist,
                h.num_cnv_bins_100k,
                h.num_cnv_bins_25k,
                h.num_str_loci,
                h.num_reg_hotspots,
            );
            Ok(0)
        }

        Commands::Profile {
            index,
            r1,
            r2,
            interleaved,
            out,
            sample_name,
            assay,
            platform,
            tn5_shift,
            peaks,
            min_mapq,
            min_read_len,
            max_insert,
            no_dedup,
            no_adapter_trim,
            umi_mode,
            keep_chrm,
            no_fragments,
            emit_bedgraph,
            emit_bigwig,
            signal_mode,
            track_norm,
            spikein_species,
            min_spikein_reads,
            db,
            no_qc,
            fp_min_dp,
            no_str,
            no_cnv,
            no_variants,
            no_wasp,
            walks_policy,
            se_pair_pos,
            hic_dedup_wobble,
            emit_allele_pairs,
            max_hic_mem_mb,
            no_pairs,
            bait_bed,
            bait_pad,
            keep_on_bait_only,
            fail_on_bad_qc,
        } => {
            let assay_preset = AssayPreset::parse(&assay).ok_or_else(|| {
                DrongoError::InvalidParam(format!(
                    "invalid --assay '{assay}' (expected atac|cutrun|cuttag|chip|input|igg|wgs|hic|microc|hichip)"
                ))
            })?;
            let seq_platform = SequencingPlatform::parse(&platform).ok_or_else(|| {
                DrongoError::InvalidParam(format!(
                    "invalid --platform '{platform}' (expected illumina|ultima)"
                ))
            })?;
            let walks = WalksPolicy::parse(&walks_policy).ok_or_else(|| {
                DrongoError::InvalidParam(format!(
                    "invalid --walks-policy '{walks_policy}' (expected 5unique|5any|all|mask)"
                ))
            })?;
            let se_pos = SePairPosMode::parse(&se_pair_pos).ok_or_else(|| {
                DrongoError::InvalidParam(format!(
                    "invalid --se-pair-pos '{se_pair_pos}' (expected junction|outer)"
                ))
            })?;
            let tn5_mode = match tn5_shift {
                Some(ref s) => Tn5ShiftMode::parse(s).ok_or_else(|| {
                    DrongoError::InvalidParam(format!(
                        "invalid --tn5-shift '{s}' (expected classical|symmetric|none)"
                    ))
                })?,
                None => Tn5ShiftMode::for_assay(assay_preset),
            };
            let umi = UmiMode::parse(&umi_mode).ok_or_else(|| {
                DrongoError::InvalidParam(format!(
                    "invalid --umi-mode '{umi_mode}' (expected none|colon|underscore|tag|auto)"
                ))
            })?;
            let sig_mode = SignalMode::parse(&signal_mode).ok_or_else(|| {
                DrongoError::InvalidParam(format!(
                    "invalid --signal-mode '{signal_mode}' (expected fragment|cutsite)"
                ))
            })?;
            let norm_override = match track_norm {
                Some(ref s) => Some(TrackNormMode::parse(s).ok_or_else(|| {
                    DrongoError::InvalidParam(format!(
                        "invalid --track-norm '{s}' (expected cpm|spikein|raw|auto)"
                    ))
                })?),
                None => None,
            };

            let didx = MmapDidx::open(&index)?;
            let mut cfg = ProfileConfig::for_assay(r1, r2, out, assay_preset);
            cfg.apply_platform(seq_platform);
            if seq_platform == SequencingPlatform::Ultima {
                eprintln!(
                    "[drongo profile] --platform ultima active: homopolymer-aware Gotoh (gap_open=-4, clipped Gotoh ON), Wave-0 adapter/poly-G trim OFF, 18-locus STRs OFF, homopolymer indel guard tightened (SE 3D pos={}).",
                    se_pos.as_str()
                );
            }
            if let Some(sn) = sample_name.filter(|s| !s.trim().is_empty()) {
                cfg.sample_name = sn;
            }
            cfg.interleaved = interleaved;
            cfg.tn5_mode = tn5_mode;
            cfg.umi_mode = umi;
            cfg.enable_dedup = !no_dedup;
            if no_adapter_trim {
                cfg.enable_adapter_trim = false;
            }
            cfg.keep_chrm = keep_chrm;
            if let Some(mq) = min_mapq {
                cfg.min_mapq = mq;
            }
            if let Some(mrl) = min_read_len {
                cfg.align.min_read_len = mrl;
            }
            if let Some(mi) = max_insert {
                cfg.align.max_insert_size = mi;
            }
            if !assay_preset.is_3d_conformation() {
                cfg.emit_fragments = !no_fragments;
            }
            cfg.emit_bedgraph = emit_bedgraph;
            cfg.emit_bigwig = emit_bigwig;
            cfg.signal_mode = sig_mode;
            if let Some(nm) = norm_override {
                cfg.track_norm = nm;
            }
            cfg.spikein_species = spikein_species;
            cfg.min_spikein_reads = min_spikein_reads;
            cfg.ann_db = db;
            cfg.enable_builtin_qc = !no_qc;
            cfg.fp_min_dp = fp_min_dp;
            if no_str {
                cfg.emit_str = false;
            }
            cfg.emit_cnv = !no_cnv;
            cfg.emit_variants = !no_variants;
            cfg.enable_wasp = !no_wasp;
            cfg.peaks_bed = peaks;
            cfg.walks_policy = walks;
            cfg.se_pair_pos = se_pos;
            cfg.hic_dedup_wobble = hic_dedup_wobble;
            cfg.emit_allele_pairs = emit_allele_pairs;
            cfg.max_hic_mem_mb = max_hic_mem_mb.max(64);
            if assay_preset.is_3d_conformation() {
                cfg.emit_pairs = !no_pairs;
            } else if bait_bed.is_some() {
                return Err(DrongoError::InvalidParam(
                    "--bait-bed is only supported for 3D conformation assays (hic|microc|hichip)"
                        .to_owned(),
                ));
            }
            if let Some(ref bb) = bait_bed {
                eprintln!(
                    "[drongo profile] --bait-bed active ({}, pad={} bp, keep_on_bait_only={}): computing capture QC in .hic_qc.tsv; auto-skipping uniform-background genome-wide CNV and trans_hubs.",
                    bb.display(),
                    bait_pad,
                    keep_on_bait_only
                );
            }
            cfg.bait_bed = bait_bed;
            cfg.bait_pad = bait_pad;
            cfg.keep_on_bait_only = keep_on_bait_only;

            let res = run_profile(&didx, &cfg)?;
            let q = &res.qc;
            let fp_str = res
                .fingerprint
                .as_ref()
                .map(|f| {
                    let top = f
                        .top_matches
                        .first()
                        .map(|m| format!("{}(LOD={:.1})", m.name, m.lod_score))
                        .unwrap_or_else(|| "None".to_owned());
                    format!(" | FP={} top={}", f.status.as_str(), top)
                })
                .unwrap_or_default();
            let sp_str = if q.spikein_unique_reads > 0 {
                format!(
                    " | spikein={}({})",
                    q.spikein_species, q.spikein_unique_reads
                )
            } else {
                String::new()
            };
            if let Some(ref hqc) = res.hic_qc {
                let hichip_str = hqc
                    .hichip_frip
                    .map(|f| format!(" | 1D_FRiP={f:.3}"))
                    .unwrap_or_default();
                let bait_str = hqc
                    .bait_capture
                    .as_ref()
                    .map(|b| {
                        format!(
                            " | capture={:.1}% (BB={} BO={} off={})",
                            b.capture_efficiency_pct,
                            b.bait_bait_pairs,
                            b.bait_other_pairs,
                            b.off_bait_pairs
                        )
                    })
                    .unwrap_or_default();
                println!(
                    "Drongo {} ({}) done in {:.2}s | pairs={} valid={} dup={:.1}% chrM={:.2}% | cis={:.1}% (cis>=20kb={:.1}%) trans={:.1}% | trans_hubs={}{}{} | sex={}{}{}",
                    q.sample_name,
                    q.assay.as_str(),
                    hqc.elapsed_secs,
                    hqc.accum.total_pairs,
                    hqc.accum.unique_contacts,
                    hqc.dup_pct,
                    hqc.chrm_pct,
                    hqc.cis_pct,
                    hqc.cis_ge_20k_pct,
                    hqc.trans_pct,
                    res.trans_hubs.len(),
                    hichip_str,
                    bait_str,
                    res.sex_qc.inferred_sex,
                    fp_str,
                    sp_str,
                );
            } else {
                println!(
                    "Drongo {} ({}) done in {:.2}s | pairs={} conc={:.1}% chrM={:.2}% | uniq_frags={} NRF={:.3} PBC1={:.3} | med_ins={}bp NFR={:.2} TSS={:.2} FRiP={:.3} (win={}) | sig_qc={} (SNR={:.2} JSD={:.3}) | sex={}{}{}",
                    q.sample_name,
                    q.assay.as_str(),
                    q.elapsed_secs,
                    q.total_read_pairs,
                    if q.total_read_pairs > 0 {
                        100.0 * (q.concordant_pairs as f64) / (q.total_read_pairs as f64)
                    } else {
                        0.0
                    },
                    q.chrm_pct,
                    q.complexity.distinct_fragments,
                    q.complexity.nrf,
                    q.complexity.pbc1,
                    q.insert_qc.median_bp,
                    q.insert_qc.nfr_frac,
                    q.tss_enrichment,
                    q.internal_window_frip,
                    q.internal_windows_count,
                    q.signal_qc.status.as_str(),
                    q.signal_qc.top500_snr,
                    q.signal_qc.detrended_jsd,
                    res.sex_qc.inferred_sex,
                    fp_str,
                    sp_str,
                );
            }
            if fail_on_bad_qc && q.signal_qc.status.is_fail() {
                eprintln!(
                    "[drongo profile] --fail-on-bad-qc triggered (exit 2): sample={} assay={} Signal_QC_Status={} (Top500_SNR={:.2}, Detrended_JSD={:.3}). All output files have been written.",
                    q.sample_name,
                    q.assay.as_str(),
                    q.signal_qc.status.as_str(),
                    q.signal_qc.top500_snr,
                    q.signal_qc.detrended_jsd,
                );
                return Ok(2);
            }
            Ok(0)
        }

        Commands::BuildDb {
            out,
            fasta,
            gtf,
            gnomad,
            fp_snps,
            cell_lines_gt,
            cell_lines_meta,
            microbial_manifest,
            microbial_k,
            microbial_stride_shift,
        } => {
            let t0 = Instant::now();
            let cfg = BuildGannConfig {
                fasta_path: fasta,
                gtf_path: gtf,
                gnomad_path: gnomad,
                fp_snps_path: fp_snps,
                cell_lines_gt_path: cell_lines_gt,
                cell_lines_meta_path: cell_lines_meta,
                microbial_manifest_path: microbial_manifest,
                microbial_k,
                microbial_stride_shift,
                ..drongo_build_gann_config()
            };
            let stats = build_gann_from_files(&out, &cfg)?;
            println!(
                "Built .gann v1 in {:.2}s: {} ({:.2} MB) | chroms={} gnomad={} gnomad_indels={} fp_snps={} cell_lines={} taxa={} kmers={} (human_sub={})",
                t0.elapsed().as_secs_f64(),
                out.display(),
                (stats.file_size_bytes as f64) / (1024.0 * 1024.0),
                stats.num_chroms,
                stats.num_gnomad_snps,
                stats.num_gnomad_indels,
                stats.num_fp_snps,
                stats.num_cell_lines,
                stats.num_microbial_taxa,
                stats.num_microbial_kmers,
                stats.num_microbial_kmers_subtracted_human,
            );
            Ok(0)
        }

        Commands::InspectDb {
            db,
            index,
            verify_crc,
        } => {
            let ann = MmapAnn::open(&db)?;
            if verify_crc {
                ann.verify_section_crcs()?;
            }
            println!(
                "Annotation DB [{}] ({:.2} MB) | chroms={} gnomad={} gnomad_indels={} fp_snps={} cell_lines={} taxa={} kmers={} (k={}, stride_shift={})",
                ann.format().as_str(),
                (ann.file_size_bytes() as f64) / (1024.0 * 1024.0),
                ann.chrom_names().len(),
                ann.gnomad_snps().len(),
                ann.gnomad_indels().len(),
                ann.fp_snps().len(),
                ann.cell_lines().len(),
                ann.microbial_taxa().len(),
                ann.microbial_kmers().len(),
                ann.microbial_k(),
                ann.microbial_stride_shift(),
            );
            if let Some(idx_path) = index {
                let didx = MmapDidx::open(&idx_path)?;
                let b = bind_ann_to_didx(&ann, &didx)?;
                let mapped_c = b.ann_to_didx_chrom.iter().filter(|x| x.is_some()).count();
                println!(
                    "Bound to .didx: chroms_matched={}/{} | ref_spotcheck={}/{} mismatched",
                    mapped_c,
                    b.ann_to_didx_chrom.len(),
                    b.ref_sites_mismatched,
                    b.ref_sites_checked
                );
            }
            Ok(0)
        }

        Commands::StrMerge {
            index,
            inputs,
            out,
            sample_name,
            str_db,
        } => {
            let didx = MmapDidx::open(&index)?;
            let sname = sample_name.unwrap_or_else(|| {
                out.file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("POOLED")
                    .to_owned()
            });
            let (rep, matches) =
                run_str_merge(&didx, &inputs, &out, &sname, str_db.as_deref())?;
            println!(
                "Pooled {} STR files -> {} | loci_called={}/{} spanning_reads={} AMEL={} multi_allelic={}",
                inputs.len(),
                out.display(),
                rep.loci_called,
                rep.calls.len(),
                rep.total_spanning_reads,
                rep.amel_call,
                rep.multi_allelic_loci
            );
            for (i, m) in matches.iter().take(5).enumerate() {
                println!(
                    "  STR match #{}: {} | Tanabe={:.1}% (loci={})",
                    i + 1,
                    m.cell_line,
                    m.tanabe_score * 100.0,
                    m.loci_compared
                );
            }
            Ok(0)
        }

        Commands::CohortQc {
            inputs,
            out,
            kinship_min_dp,
            min_shared_sites,
        } => {
            let cfg = CohortQcConfig {
                min_dp: kinship_min_dp,
                min_shared_sites,
                ..CohortQcConfig::default()
            };
            let stats = run_cohort_qc(&inputs, &out, &cfg)?;
            println!(
                "Cohort QC: {} samples ({} fp, {} pairs, min_dp={}, min_shared={}) -> {}.cohort_{{qc,kinship,swaps}}.tsv | same_donor={} flagged_swaps={}",
                stats.num_samples,
                stats.num_fp_samples,
                stats.num_pairs_tested,
                kinship_min_dp,
                min_shared_sites,
                out.display(),
                stats.num_same_donor_pairs,
                stats.num_flagged_swaps,
            );
            Ok(0)
        }

        Commands::Qc {
            r1,
            r2,
            interleaved,
            db,
            out,
            sample_name,
            max_reads,
            assay,
            min_bq,
        } => {
            let t0 = Instant::now();
            let assay_mode = QcAssayMode::parse(&assay).ok_or_else(|| {
                DrongoError::InvalidParam(format!(
                    "invalid --assay '{assay}' (expected auto, rna, or dna)"
                ))
            })?;
            let sname = sample_name
                .filter(|s| !s.trim().is_empty())
                .unwrap_or_else(|| {
                    out.file_name()
                        .and_then(|s| s.to_str())
                        .filter(|s| !s.is_empty())
                        .unwrap_or("SAMPLE")
                        .to_owned()
                });
            let input = if interleaved {
                FastqQcInput::Interleaved(r1)
            } else if let Some(r2_path) = r2 {
                FastqQcInput::PairedEnd { r1, r2: r2_path }
            } else {
                FastqQcInput::SingleEnd(r1)
            };
            let threads = cli
                .threads
                .unwrap_or_else(|| {
                    std::thread::available_parallelism()
                        .map(usize::from)
                        .unwrap_or(4)
                })
                .max(1);
            let cfg = FastqQcConfig {
                sample_name: sname,
                max_reads,
                threads,
                min_bq,
                assay: assay_mode,
                ..FastqQcConfig::default()
            };
            let (report, paths) = run_fastq_qc(&input, &out, db.as_deref(), &cfg)?;
            let top_match = report
                .fingerprint
                .top_matches
                .first()
                .map(|m| format!("{} (LOD={:.1})", m.name, m.lod_score))
                .unwrap_or_else(|| "None".to_owned());
            eprintln!(
                "[drongo qc] sample={} assay={} scanned={} fp_snps={} (mean_dp={:.1}) fp={} top={} contam={:.4}({}) sex={} myco={} vec={} micro={} elapsed={:.2}s -> {}",
                report.sample_name,
                report.assay_inferred.as_str(),
                report.reads_scanned,
                report.fp_covered_snps,
                report.fp_mean_dp,
                report.fingerprint.status.as_str(),
                top_match,
                report.fingerprint.ref_free_contam.estimated_alpha,
                report.contam_status,
                report.sex.inferred_sex,
                report.microbial.mycoplasma_status,
                report.vector_top_hit,
                report.microbial_top_hit,
                t0.elapsed().as_secs_f64(),
                paths.qc_tsv.display(),
            );
            Ok(0)
        }

        Commands::MergePairs {
            inputs,
            out,
            dedup,
            hic_dedup_wobble,
        } => {
            let cfg = MergePairsConfig {
                inputs,
                out_path: out.clone(),
                enable_dedup: dedup,
                wobble_bp: hic_dedup_wobble,
            };
            let rep = run_merge_pairs(&cfg)?;
            let rate = if rep.elapsed_secs > 0.0 {
                (rep.total_input_pairs as f64) / rep.elapsed_secs
            } else {
                0.0
            };
            for (p, cnt) in &rep.per_input_pairs {
                eprintln!("[drongo merge-pairs] input={} pairs={}", p.display(), cnt);
            }
            if dedup {
                let dup_pct = if rep.total_input_pairs > 0 {
                    100.0 * (rep.duplicate_pairs as f64) / (rep.total_input_pairs as f64)
                } else {
                    0.0
                };
                println!(
                    "Merged {} files -> {} in {:.2}s ({:.2}M pairs/s) | input={} emitted={} dedup_collapsed={} ({:.2}%, wobble=+-{}bp) | chroms={} cols={}",
                    rep.per_input_pairs.len(),
                    out.display(),
                    rep.elapsed_secs,
                    rate / 1e6,
                    rep.total_input_pairs,
                    rep.emitted_pairs,
                    rep.duplicate_pairs,
                    dup_pct,
                    hic_dedup_wobble,
                    rep.chrom_count,
                    rep.columns.len(),
                );
            } else {
                println!(
                    "Merged {} files -> {} in {:.2}s ({:.2}M pairs/s) | input={} emitted={} (dedup=off) | chroms={} cols={}",
                    rep.per_input_pairs.len(),
                    out.display(),
                    rep.elapsed_secs,
                    rate / 1e6,
                    rep.total_input_pairs,
                    rep.emitted_pairs,
                    rep.chrom_count,
                    rep.columns.len(),
                );
            }
            Ok(0)
        }

        Commands::Compare {
            case,
            control,
            out,
            peaks,
            kinship_min_dp,
            min_control_dp,
        } => {
            let mut cfg = CompareConfig::new(case, control, out.clone());
            cfg.peaks_bed = peaks;
            cfg.kinship_min_dp = kinship_min_dp;
            cfg.min_control_dp = min_control_dp;
            let s = run_compare(&cfg)?;
            println!(
                "Compared {} vs {} -> {}.compare_* | kinship={} (conc={:.3}, opp_hom={:.3}, n={}) | igg_qc={} (log2FC={:+.2}, r={:.3}) | vars(acq={}, exp={}, lost={}, shared={}) | acq_cnv_arms={} | sig_dASCA={} | signal[{}](tested={}, gained={}, lost={})",
                s.case_name,
                s.control_name,
                out.display(),
                s.kinship_relationship,
                s.kinship_concordance,
                s.kinship_opp_hom_rate,
                s.kinship_shared_sites,
                s.igg_qc_status,
                s.top500_log2fc_vs_igg,
                s.bin1kb_corr_vs_igg,
                s.acquired_variants,
                s.expanded_variants,
                s.lost_variants,
                s.shared_variants,
                s.acquired_cnv_arms,
                s.sig_delta_asca,
                s.signal_norm_mode,
                s.signal_regions_tested,
                s.signal_regions_gained,
                s.signal_regions_lost,
            );
            Ok(0)
        }
    }
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match run(cli) {
        Ok(code) => ExitCode::from(code),
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_harmonized_cli_flags_parse() {
        let cli = Cli::try_parse_from([
            "drongo",
            "-t",
            "8",
            "build-db",
            "-o",
            "out.gann",
            "--gtf",
            "gencode.gtf.gz",
            "--cell-lines-gt",
            "gt.tsv",
            "--cell-lines-meta",
            "meta.csv",
            "--microbial-stride-shift",
            "2",
        ])
        .unwrap();
        assert_eq!(cli.threads, Some(8));
        match cli.command {
            Commands::BuildDb {
                gtf,
                cell_lines_gt,
                cell_lines_meta,
                microbial_stride_shift,
                ..
            } => {
                assert_eq!(gtf, Some(PathBuf::from("gencode.gtf.gz")));
                assert_eq!(cell_lines_gt, Some(PathBuf::from("gt.tsv")));
                assert_eq!(cell_lines_meta, Some(PathBuf::from("meta.csv")));
                assert_eq!(microbial_stride_shift, 2);
            }
            _ => panic!("expected BuildDb"),
        }

        let cli2 = Cli::try_parse_from([
            "drongo",
            "cohort-qc",
            "-i",
            "dir_a",
            "dir_b",
            "-o",
            "cohort",
            "--kinship-min-dp",
            "10",
            "--min-shared-sites",
            "15",
        ])
        .unwrap();
        match cli2.command {
            Commands::CohortQc {
                inputs,
                kinship_min_dp,
                min_shared_sites,
                ..
            } => {
                assert_eq!(inputs.len(), 2);
                assert_eq!(kinship_min_dp, 10);
                assert_eq!(min_shared_sites, 15);
            }
            _ => panic!("expected CohortQc"),
        }
    }

    #[test]
    fn test_qc_cli_flags_and_end_to_end_outputs() {
        // 1. CLI flag parsing (including global -t after subcommand and --interleaved conflict)
        let cli_pe = Cli::try_parse_from([
            "drongo",
            "qc",
            "-1",
            "r1.fq.gz",
            "-2",
            "r2.fq.gz",
            "-d",
            "panel.gann",
            "-o",
            "out_prefix",
            "--sample-name",
            "K562_test",
            "--max-reads",
            "100000",
            "--assay",
            "dna",
            "--min-bq",
            "25",
            "-t",
            "4",
        ])
        .unwrap();
        assert_eq!(cli_pe.threads, Some(4));
        match cli_pe.command {
            Commands::Qc {
                r1,
                r2,
                interleaved,
                db,
                out,
                sample_name,
                max_reads,
                assay,
                min_bq,
            } => {
                assert_eq!(r1, PathBuf::from("r1.fq.gz"));
                assert_eq!(r2, Some(PathBuf::from("r2.fq.gz")));
                assert!(!interleaved);
                assert_eq!(db, Some(PathBuf::from("panel.gann")));
                assert_eq!(out, PathBuf::from("out_prefix"));
                assert_eq!(sample_name.as_deref(), Some("K562_test"));
                assert_eq!(max_reads, 100_000);
                assert_eq!(assay, "dna");
                assert_eq!(min_bq, 25);
            }
            _ => panic!("expected Qc"),
        }

        // --interleaved conflicts with -2
        assert!(Cli::try_parse_from([
            "drongo",
            "qc",
            "-1",
            "r1.fq",
            "-2",
            "r2.fq",
            "--interleaved",
            "-o",
            "out"
        ])
        .is_err());

        // 2. End-to-end execution on synthetic FASTQ verifying all 4 outputs & -t determinism
        let dir = tempfile::tempdir().unwrap();
        let fq_path = dir.path().join("reads.fq");
        let seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let qual = "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII";
        let mut fq = String::new();
        for i in 0..32 {
            fq.push_str(&format!("@r{i}\n{seq}\n+\n{qual}\n"));
        }
        std::fs::write(&fq_path, fq).unwrap();

        let out1 = dir.path().join("sample_t1");
        let out2 = dir.path().join("sample_t2");

        for (out_p, t) in [(&out1, "1"), (&out2, "2")] {
            let cli = Cli::try_parse_from([
                "drongo",
                "qc",
                "-1",
                fq_path.to_str().unwrap(),
                "-o",
                out_p.to_str().unwrap(),
                "--sample-name",
                "SYNTH_QC",
                "--max-reads",
                "1000",
                "--assay",
                "auto",
                "--min-bq",
                "20",
                "-t",
                t,
            ])
            .unwrap();
            run(cli).unwrap();
        }

        for suffix in [".qc.tsv", ".fp_sites.tsv.gz", ".fingerprint.tsv", ".microbial.tsv"] {
            let p1 = PathBuf::from(format!("{}{}", out1.display(), suffix));
            let p2 = PathBuf::from(format!("{}{}", out2.display(), suffix));
            assert!(p1.exists(), "missing output {}", p1.display());
            assert!(p2.exists(), "missing output {}", p2.display());
            let b1 = std::fs::read(&p1).unwrap();
            let b2 = std::fs::read(&p2).unwrap();
            assert!(!b1.is_empty(), "empty output {}", p1.display());
            assert_eq!(b1, b2, "non-deterministic output for {suffix}");
        }

        let qc_tsv = std::fs::read_to_string(format!("{}.qc.tsv", out1.display())).unwrap();
        let lines: Vec<&str> = qc_tsv.lines().collect();
        assert_eq!(lines.len(), 2, "expected 2-line horizontal .qc.tsv");
        assert!(lines[0].starts_with("Sample\tTotal_Fragments\t"));
        assert!(lines[1].starts_with("SYNTH_QC\t"));
    }

    fn extract_qc_col(qc_tsv: &str, col_name: &str) -> String {
        let mut lines = qc_tsv.lines();
        let header: Vec<&str> = lines.next().expect("missing header").split('\t').collect();
        let values: Vec<&str> = lines.next().expect("missing row").split('\t').collect();
        let idx = header
            .iter()
            .position(|&h| h == col_name)
            .unwrap_or_else(|| panic!("missing column '{col_name}' in header"));
        values[idx].to_owned()
    }

    fn revcomp_bytes(seq: &[u8]) -> String {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' => 'T',
                b'C' => 'G',
                b'G' => 'C',
                b'T' => 'A',
                _ => 'N',
            })
            .collect()
    }

    #[test]
    fn test_input_igg_control_exempt_and_fail_on_bad_qc_exit_code() {
        // 1. CLI parsing for --assay input, --assay igg, and --fail-on-bad-qc
        for (a, expected) in [("input", AssayPreset::Input), ("igg", AssayPreset::Igg)] {
            let cli = Cli::try_parse_from([
                "drongo",
                "profile",
                "-x",
                "idx.didx",
                "-1",
                "r1.fq",
                "-o",
                "out",
                "--assay",
                a,
                "--fail-on-bad-qc",
            ])
            .unwrap();
            match cli.command {
                Commands::Profile {
                    assay,
                    fail_on_bad_qc,
                    ..
                } => {
                    assert_eq!(AssayPreset::parse(&assay), Some(expected));
                    assert!(fail_on_bad_qc);
                }
                _ => panic!("expected Profile"),
            }
        }

        // 2. Build a small deterministic 200 kb single-chromosome .didx
        let dir = tempfile::tempdir().unwrap();
        let chrom_len = 200_000usize;
        let mut seq = Vec::with_capacity(chrom_len);
        let mut state = 0x1234_5678_9abc_def0u64;
        for _ in 0..chrom_len {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            seq.push(b"ACGT"[((state >> 62) & 3) as usize]);
        }
        let fa_path = dir.path().join("chr1.fa");
        std::fs::write(
            &fa_path,
            format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap()),
        )
        .unwrap();

        let didx_path = dir.path().join("toy.didx");
        let idx_cfg = IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 8,
            max_occ: 200,
            embed_grch38_metadata: false,
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &idx_cfg).unwrap();

        // Helper to emit synthetic PE FASTQ pairs from (start, frag_len) intervals
        let write_pe_fastq = |prefix: &str, coords: &[(usize, usize)]| -> (PathBuf, PathBuf) {
            let r1p = dir.path().join(format!("{prefix}_R1.fq"));
            let r2p = dir.path().join(format!("{prefix}_R2.fq"));
            let mut s1 = String::new();
            let mut s2 = String::new();
            let rlen = 60usize;
            let qual = "I".repeat(rlen);
            for (i, &(st, flen)) in coords.iter().enumerate() {
                let end = (st + flen).min(chrom_len);
                let r1_seq = std::str::from_utf8(&seq[st..st + rlen]).unwrap();
                let r2_seq = revcomp_bytes(&seq[end - rlen..end]);
                s1.push_str(&format!("@r{i}/1\n{r1_seq}\n+\n{qual}\n"));
                s2.push_str(&format!("@r{i}/2\n{r2_seq}\n+\n{qual}\n"));
            }
            std::fs::write(&r1p, s1).unwrap();
            std::fs::write(&r2p, s2).unwrap();
            (r1p, r2p)
        };

        // Flat background library: 350 distinct fragments spaced evenly across chr1
        let flat_coords: Vec<(usize, usize)> = (0..350)
            .map(|i| (1_000 + i * 550, 150 + (i % 40)))
            .collect();
        let (flat_r1, flat_r2) = write_pe_fastq("flat", &flat_coords);

        // Peaked library: 10 sharp multi-start peaks (30 distinct frags each) + 80 background frags
        let mut peak_coords = Vec::new();
        for p in 0..10 {
            let center = 10_000 + p * 18_000;
            for j in 0..30 {
                let st = center + (j * 5);
                let flen = 120 + (j % 35);
                peak_coords.push((st, flen));
            }
        }
        for i in 0..80 {
            peak_coords.push((2_000 + i * 2_400, 140 + (i % 30)));
        }
        let (peak_r1, peak_r2) = write_pe_fastq("peak", &peak_coords);

        let run_case = |name: &str, r1: &PathBuf, r2: &PathBuf, assay: &str, fail_flag: bool| -> (u8, PathBuf) {
            let out = dir.path().join(name);
            let mut args = vec![
                "drongo",
                "-t",
                "2",
                "profile",
                "-x",
                didx_path.to_str().unwrap(),
                "-1",
                r1.to_str().unwrap(),
                "-2",
                r2.to_str().unwrap(),
                "-o",
                out.to_str().unwrap(),
                "--assay",
                assay,
                "--no-qc",
                "--no-str",
                "--no-cnv",
                "--no-variants",
            ];
            if fail_flag {
                args.push("--fail-on-bad-qc");
            }
            let cli = Cli::try_parse_from(args).unwrap();
            let code = run(cli).unwrap();
            (code, out)
        };

        // A. Flat ChIP without --fail-on-bad-qc -> exit 0 (warn-only), status FAIL_FLAT_BACKGROUND
        let (code_warn, out_warn) = run_case("flat_chip_warn", &flat_r1, &flat_r2, "chip", false);
        assert_eq!(code_warn, 0, "default profile must be warn-only (exit 0)");
        let qc_warn = std::fs::read_to_string(format!("{}.qc.tsv", out_warn.display())).unwrap();
        assert_eq!(extract_qc_col(&qc_warn, "Signal_QC_Status"), "FAIL_FLAT_BACKGROUND");

        // B. Flat ChIP with --fail-on-bad-qc -> exit 2 AFTER writing all output files
        let (code_fail, out_fail) = run_case("flat_chip_fail", &flat_r1, &flat_r2, "chip", true);
        assert_eq!(code_fail, 2, "--fail-on-bad-qc must exit 2 on FAIL_FLAT_BACKGROUND");
        for suffix in [".qc.tsv", ".chromatin_qc.tsv", ".fragments.bed.gz"] {
            let p = PathBuf::from(format!("{}{}", out_fail.display(), suffix));
            assert!(p.exists(), "output {} must still be written before exit 2", p.display());
            assert!(
                std::fs::metadata(&p).unwrap().len() > 0,
                "output {} must be non-empty before exit 2",
                p.display()
            );
        }
        let qc_fail = std::fs::read_to_string(format!("{}.qc.tsv", out_fail.display())).unwrap();
        assert_eq!(extract_qc_col(&qc_fail, "Signal_QC_Status"), "FAIL_FLAT_BACKGROUND");

        // C. Declared --assay input and --assay igg with --fail-on-bad-qc -> Control_Exempt & exit 0
        for (name, assay_str) in [("flat_input", "input"), ("flat_igg", "igg")] {
            let (code_ctrl, out_ctrl) = run_case(name, &flat_r1, &flat_r2, assay_str, true);
            assert_eq!(
                code_ctrl, 0,
                "--assay {assay_str} must never trigger --fail-on-bad-qc exit 2"
            );
            let qc_ctrl = std::fs::read_to_string(format!("{}.qc.tsv", out_ctrl.display())).unwrap();
            assert_eq!(
                extract_qc_col(&qc_ctrl, "Signal_QC_Status"),
                "Control_Exempt",
                "--assay {assay_str} must emit Control_Exempt"
            );
        }

        // D. Peaked CUT&RUN with --fail-on-bad-qc -> PASS & exit 0
        let (code_pass, out_pass) = run_case("peak_cutrun", &peak_r1, &peak_r2, "cutrun", true);
        assert_eq!(code_pass, 0, "PASS library must exit 0 even with --fail-on-bad-qc");
        let qc_pass = std::fs::read_to_string(format!("{}.qc.tsv", out_pass.display())).unwrap();
        assert_eq!(extract_qc_col(&qc_pass, "Signal_QC_Status"), "PASS");
    }

    #[test]
    fn test_merge_pairs_cli_flags_end_to_end_and_gzip_integrity() {
        // 1. CLI flag parsing (positional >= 2 inputs, -o, -t, --dedup, --hic-dedup-wobble)
        let cli = Cli::try_parse_from([
            "drongo",
            "merge-pairs",
            "a.pairs.gz",
            "b.pairs.gz",
            "c.pairs.gz",
            "-o",
            "pool.pairs.gz",
            "-t",
            "4",
            "--dedup",
            "--hic-dedup-wobble",
            "5",
        ])
        .unwrap();
        assert_eq!(cli.threads, Some(4));
        match cli.command {
            Commands::MergePairs {
                inputs,
                out,
                dedup,
                hic_dedup_wobble,
            } => {
                assert_eq!(inputs.len(), 3);
                assert_eq!(out, PathBuf::from("pool.pairs.gz"));
                assert!(dedup);
                assert_eq!(hic_dedup_wobble, 5);
            }
            _ => panic!("expected MergePairs"),
        }

        // Single input must be rejected by clap
        assert!(Cli::try_parse_from([
            "drongo",
            "merge-pairs",
            "only_one.pairs.gz",
            "-o",
            "pool.pairs.gz",
        ])
        .is_err());

        // 2. End-to-end CLI execution + `gzip -t` BGZF integrity check
        let dir = tempfile::tempdir().unwrap();
        let hdr = "\
## pairs format v1.0.0\n\
#sorted: chr1-chr2-pos1-pos2\n\
#shape: upper triangle\n\
#chromsize: chr1 248956422\n\
#chromsize: chr2 242193529\n\
#chromsize: chr10 133797422\n\
#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 pair_type mapq1 mapq2\n";
        let a = dir.path().join("rep1.pairs");
        let b = dir.path().join("rep2.pairs");
        for (p, lines) in [
            (
                &a,
                vec![
                    ".\tchr1\t500\tchr1\t9000\t+\t-\tUU\t60\t60",
                    ".\tchr2\t100\tchr2\t2000\t+\t+\tUU\t60\t60",
                ],
            ),
            (
                &b,
                vec![
                    ".\tchr1\t501\tchr1\t9001\t+\t-\tUU\t60\t60",
                    ".\tchr10\t200\tchr10\t4000\t-\t+\tUU\t60\t60",
                ],
            ),
        ] {
            let mut body = String::from(hdr);
            for l in lines {
                body.push_str(l);
                body.push('\n');
            }
            std::fs::write(p, body).unwrap();
        }

        let out_pool = dir.path().join("pool.pairs.gz");
        let cli_run = Cli::try_parse_from([
            "drongo",
            "merge-pairs",
            a.to_str().unwrap(),
            b.to_str().unwrap(),
            "-o",
            out_pool.to_str().unwrap(),
        ])
        .unwrap();
        assert_eq!(run(cli_run).unwrap(), 0);

        let status = std::process::Command::new("gzip")
            .args(["-t", out_pool.to_str().unwrap()])
            .status()
            .expect("gzip -t executable");
        assert!(status.success(), "gzip -t failed on merged BGZF .pairs.gz");
    }
}
