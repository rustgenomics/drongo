---
name: drongo
description: >-
  Use this skill when building whole-genome .didx v1 indexes, compiling shared .gann v1
  annotation databases, or running single-pass, zero-BAM chromatin and 3D-genome profiling
  and sample authentication directly from bulk short-read ATAC-seq, CUT&RUN, CUT&Tag,
  ChIP-seq, Hi-C, or low-pass DNA/Input/IgG FASTQs with Drongo (`drongo index`,
  `drongo inspect-index`, `drongo build-db`, `drongo inspect-db`, `drongo profile`,
  `drongo merge-pairs`, `drongo qc`, `drongo str-merge`, `drongo cohort-qc`, `drongo compare`): emitting coordinate-sorted
  BGZF .fragments.bed.gz, 4DN .pairs.gz (with ±wobble 2D dedup, P(s) decay, and
  translocation / ecDNA trans-hub calling), and CPM or spike-in-normalized .bedGraph.gz /
  BigWig v4 .bw tracks (feeding lanceotron-rs, MACS3, SEACR, cooler, or lynxpoint),
  running zero-setup built-in DepMap cell-line authentication and Mycoplasma/viral/17-cassette
  vector QC (including alignment-free, zero-index `drongo qc` on raw FASTQ/FASTA/stdin streams,
  or full -d .gann override), inferring DNA sex dosage, running 4-way cross-assay
  cohort-qc across Drongo/Loris/Langur/Spurfowl, calling 18-locus forensic STRs, off-peak
  CNVs/HomDels/ecDNA, accessible-region variants, WASP ASCA/ASB, or Case-vs-Control compare.
---

# Drongo Zero-BAM Chromatin & 3D-Genome Workflow

**Drongo** (`v0.5.2`) is a pure-Rust (`#![forbid(unsafe_code)]`, zero external runtime binaries, zero direct `memmap2`), single-pass, zero-BAM profiler and sample authenticator for short-read chromatin and 3D-genome sequencing, with strict bitwise determinism across thread counts (`-t 1 == -t 8 == -t 16`).

## Scope & Tool Selection

- **Use Drongo for:** Bulk short-read **ATAC-seq, CUT&RUN, CUT&Tag, ChIP-seq, Hi-C** (validated against `chromap` across 145.4M public K562 read pairs), and **low-pass DNA/Input/IgG** (CLI also exposes `--assay microc` and `--assay hichip` presets).
- **Peak calling & 3D loop/matrix boundary:** Drongo does not replace dedicated peak callers or 3D loop/TAD callers. Pipe Drongo's `.fragments.bed.gz` or `.bw` directly into **`lanceotron-rs`** (or `MACS3` / `SEACR`), optionally passing the resulting `--peaks <bed>` back into `drongo profile` or `drongo compare`. Feed Drongo's 4DN BGZF `.pairs.gz` directly into **`lynxpoint`** (`lynxpoint run` / `bin` / `balance` / `call` / `refine`, or `cooler cload pairs` / `Juicer`).
- **Sibling suite selection:**
  - **Drongo:** ATAC-seq, CUT&RUN, CUT&Tag, ChIP-seq, Hi-C, low-pass DNA/Input/IgG.
  - **Loris:** bulk RNA-seq genomic profiling (variants, fusions, ASE/ASTS, CNVs, auth, microbial).
  - **Spurfowl:** deep WES and targeted DNA panels (local haplotype assembly, Pair-HMM, HGVS, TMB/MSI).
  - **Langur:** bulk RNA-seq splicing (`PSI`), 3'-UTR APA, circRNA, TPMs, and differential `BB-QLF`/`NB-QLF`.
  - All four share canonical **`.gann v1`**, SAMv1 BGZF **`.fp_sites.tsv.gz`**, unified 2-line **`.qc.tsv`**, and **`cohort-qc`**.

---

## 0. Fast Zero-Index Forensic QC (`drongo qc`)

Screen raw FASTQ/FASTA or stdin streams without a `.didx` index (`~1.0 s`, `~28 MB` RSS on 2M PE ATAC-seq) for DepMap/CCLE cell-line authentication, contamination, *Mycoplasma*/viral/17-vector screening, sex QC, and cohort-ready `.fp_sites.tsv.gz`:

```bash
# Paired-end FASTQ (built-in DepMap + Mycoplasma/viral/vector panels used automatically)
drongo qc -t 4 -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o results/SAMPLE_QC

# Stdin from sracha with optional .gann DB override (always pass --split interleaved -Z to sracha even for SE; omit --interleaved on drongo for SE)
sracha fastq RUN.sra --split interleaved --qual-defline '+' -t 4 -Z --no-progress \
  | drongo qc -t 4 -1 - --interleaved -d grch38.gann --sample-name RUN --max-reads 5000000 --assay auto --min-bq 20 -o results/RUN_QC
```

- Flags: `-1/--r1` (required; `.gz`/BGZF or `-` stdin), `-2/--r2` (conflicts with `--interleaved`), `--interleaved`, `-d/--db <.gann/.lann/.sann>`, `-o/--out`, `--sample-name`, `--max-reads` (`5000000`; `0` = unlimited), `--assay auto|rna|dna`, `--min-bq` (`20`), `-t/--threads`.
- Emits `<out>.qc.tsv`, `<out>.fp_sites.tsv.gz`, `<out>.fingerprint.tsv`, and `<out>.microbial.tsv` (directly compatible with `drongo cohort-qc`).

## 1. Build & Verify a `.didx v1` Index (`index`, `inspect-index`)

Supports optional GTF TSS extraction, ENCODE blacklist intervals, and co-indexed spike-in genomes (`--spikein <label>=<fasta>` repeatable, or `--spikein-prefix <prefix>`).

```bash
drongo index -t 16 \
  --fasta GRCh38.fa.gz \
  --gtf gencode.v49.basic.annotation.gtf.gz \
  --blacklist hg38-blacklist.v2.bed.gz \
  --spikein ecoli=ecoli_K12.fa.gz \
  --spikein dm6=dm6.fa.gz \
  -o grch38.didx

# Verify header and Rayon-parallel per-section CRC32 integrity (~0.16 s warm on 4.55 GB GRCh38)
drongo inspect-index -x grch38.didx --verify-crc
```

- Index tuning flags: `-k` (odd `5..=21`, default `17`), `-w` (default `10`; `8` enables 8-wide SWAR), `--max-occ` (default `500`).

## 2. Optional: Build & Inspect a Shared `.gann v1` DB (`build-db`, `inspect-db`)

`drongo profile` runs **zero-setup built-in QC by default** (8,000 GRCh38 SNPs × 1,069 cell lines (1,042 DepMap + 27 workhorse/sarcoma lines), 35-taxon microbial/viral/cross-species panel, and 17 PerturbAtlas vector cassettes). Build a canonical `.gann v1` (`GENANN01`) DB when you also want full gnomAD common-BAF sites (broadened single-pass reference-free `Contam_Alpha` & WASP ASCA/ASB), k-mer spike-ins, or *Mus musculus* PDX screening. Legacy `.lann` and `.sann` DBs remain readable transparently.

```bash
drongo build-db \
  --fasta GRCh38.fa.gz \
  --gtf gencode.v49.basic.annotation.gtf.gz \
  --gnomad gnomad_snps.tsv.gz \
  --fp-snps fp_snps.tsv \
  --cell-lines-gt depmap_gt.tsv.gz \
  --cell-lines-meta Model.csv \
  --microbial-manifest microbial_manifest.tsv \
  --microbial-k 25 \
  --microbial-stride-shift 2 \
  -o grch38.gann

# Inspect format, counts, parallel CRC32 checksums, and REF-base binding against .didx
drongo inspect-db -d grch38.gann -x grch38.didx --verify-crc
```

## 3. Single-Sample Profiling (`drongo profile`)

### Assay Presets (`--assay`)

| Preset | Tn5 Shift | Default `min_mapq` | Primary Output | CNV Background | `Signal_QC_Status` |
|---|---|---|---|---|---|
| `atac` | `+4/−5` (`classical`) | `30` | `.fragments.bed.gz` | Off-peak background | Evaluated (`PASS` / `WARN_*` / `FAIL_FLAT_BACKGROUND`) |
| `cutrun` | `none` | `20` | `.fragments.bed.gz` (auto spike-in tracks) | Off-peak background | Evaluated (`PASS` / `WARN_*` / `FAIL_FLAT_BACKGROUND`) |
| `cuttag` | `+4/−5` (`classical`) | `20` | `.fragments.bed.gz` (auto spike-in tracks) | Off-peak background | Evaluated (`PASS` / `WARN_*` / `FAIL_FLAT_BACKGROUND`) |
| `chip` | `none` | `30` | `.fragments.bed.gz` | Off-peak background | Evaluated (+ ChIP-only `ChIP_NSC` / `ChIP_RSC`) |
| `input` / `igg` | `none` | `20` | `.fragments.bed.gz` | All fragments | `Control_Exempt` (never `FAIL_FLAT_BACKGROUND`) |
| `wgs` (`dna`) | `none` | `20` | `.fragments.bed.gz` | All fragments | `Not_Applicable` |
| `hic` *(validated)* / `microc` | `none` | `10` | 4DN `.pairs.gz` + `.hic_qc.tsv` + `.ps_curve.tsv` + `.trans_hubs.tsv` | Streaming anchors | `Not_Applicable` |
| `hichip` | `none` | `10` | 4DN `.pairs.gz` + 1D `.fragments.bed.gz` / tracks | Off-peak 1D anchors | Evaluated on 1D anchors |

### Common Commands

```bash
# 1. Zero-setup ATAC-seq (built-in DepMap + Mycoplasma/viral/17-vector QC active by default)
drongo profile -t 16 \
  -x grch38.didx \
  --assay atac \
  --emit-bigwig \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  -o results/SAMPLE

# 2. CUT&RUN with full .gann DB, automatic spike-in scaling, and SEACR/BigWig tracks
drongo profile -t 16 \
  -x grch38.didx \
  -d grch38.gann \
  --assay cutrun \
  --emit-bedgraph --emit-bigwig \
  -1 cutrun_R1.fastq.gz -2 cutrun_R2.fastq.gz \
  -o results/CUTRUN_H3K4me3

# 3. Validated 3D Hi-C: 4DN .pairs.gz, ±3 bp wobble dedup, P(s), trans-hubs, CNV, & auth
drongo profile -t 16 \
  -x grch38.didx \
  -d grch38.gann \
  --assay hic \
  --walks-policy 5unique \
  --hic-dedup-wobble 3 \
  -1 hic_R1.fastq.gz -2 hic_R2.fastq.gz \
  -o results/HIC_SAMPLE

# 3b. Single-end Ultima Genomics intact Hi-C / Micro-C (homopolymer-aware Gotoh + junction-anchored SE dedup)
drongo profile -t 16 \
  -x grch38.didx \
  --assay microc \
  --platform ultima \
  --se-pair-pos junction \
  -1 ENCFF236LBE.fastq.gz,ENCFF308IOH.fastq.gz,ENCFF106PVL.fastq.gz \
  -o results/A673_ULTIMA_MICROC

# 3c. Capture Hi-C / Promoter Capture Hi-C / RCMC (bait-capture QC + optional on-bait .pairs.gz filter)
drongo profile -t 16 \
  -x grch38.didx \
  --assay hic \
  --bait-bed promoter_baits.bed.gz \
  --bait-pad 500 \
  --keep-on-bait-only \
  -1 pchic_R1.fastq.gz -2 pchic_R2.fastq.gz \
  -o results/PCHIC_SAMPLE

# 4. Disable built-in forensic QC when only alignments/tracks are needed
drongo profile -t 16 -x grch38.didx --no-qc -1 r1.fq.gz -2 r2.fq.gz -o results/FAST_ONLY

# 5. Zero-temp-disk interleaved PE streaming from sracha
sracha fastq RUN.sra --split interleaved --qual-defline '+' -t 4 -Z --no-progress \
  | drongo -t 12 profile -x grch38.didx -d grch38.gann \
      --assay atac --interleaved -1 - --sample-name RUN --emit-bigwig -o results/RUN
```

### Key `profile` Flags
- **QC & DB selection:** omit `-d` for built-in QC; pass `-d`/`--db <.gann>` for full override; pass `--no-qc` (without `-d`) to disable built-in QC (`FP_Status=Skipped`, `Contam_Status=Skipped`, `Mycoplasma_Status=Skipped`).
- **Peak-caller-free `Signal_QC_Status` & CI gating:** computed automatically in `< 50 ms` (`Top500_SNR`, 125 kb sliding-median CNV-/amplicon-detrended `Detrended_JSD`, ChIP-only `ChIP_NSC`/`ChIP_RSC`, `Top500_Promoter_Frac` open-chromatin leakage check). Use `--assay input` or `--assay igg` for declared controls (`Control_Exempt`). Default is warn-only (`exit 0`); pass `--fail-on-bad-qc` to write all outputs first and then exit with code `2` if `Signal_QC_Status` is a `FAIL_*` verdict (never exits `2` on `PASS`, `WARN_*`, `Control_Exempt`, or `Not_Applicable`). Reproducible ENCODE calibration harness: `scripts/calibrate_signal_qc_encode.sh` (`MAX_READS=3000000` fast `< 2 GB` mode by default; `MAX_READS=0` for full depth).
- **UMI & trimming:** `--umi-mode none|colon|underscore|tag|auto` (default `none`), `--no-dedup`, `--no-adapter-trim`, `--keep-chrm`.
- **Tracks & spike-ins:** `--emit-bedgraph`, `--emit-bigwig`, `--signal-mode fragment|cutsite`, `--track-norm cpm|spikein|raw|auto`, `--spikein-species auto|none|ecoli|yeast|dm6`, `--min-spikein-reads 500`.
- **Peaks & module toggles:** `--peaks <bed[.gz]>`, `--fp-min-dp 3`, `--no-fragments`, `--no-str`, `--no-cnv`, `--no-variants`, `--no-wasp`.
- **Sequencing platform preset:** `--platform illumina|ultima` (default `illumina`; aliases `ug100`/`ug`/`solaris`). `--platform ultima` sets `gap_open=-4`, enables clipped Gotoh homopolymer bridging, disables Wave-0 adapter/poly-G trimming and 18-locus STRs by default, and tightens homopolymer indel filtering while preserving SNV, WASP, CNV, sex, and DepMap auth sensitivity.
- **3D Hi-C options:** supports paired-end (`-1`/`-2`/`--interleaved`), single-end chimeric (`-1` only), and Capture Hi-C / PCHi-C / RCMC inputs; `--walks-policy 5unique|5any|all|mask`, `--se-pair-pos junction|outer` (default `junction` for SE variable-length dedup), `--hic-dedup-wobble 3`, `--emit-allele-pairs` (requires `-d`), `--max-hic-mem-mb 2048`, `--no-pairs`, plus `--bait-bed <bed[.gz]>`, `--bait-pad 500`, and `--keep-on-bait-only` (emits 10 bait-capture QC rows in `.hic_qc.tsv`, rejects empty/unmatched BEDs, and automatically skips un-normalized CNV/`trans_hubs`).

### High-Depth 3D (`hic` / `microc`) Scaling on AWS Graviton Spot

For billion-read Micro-C / Hi-C cohorts on `us-east-1` Graviton4 Spot (`c8gd.16xlarge`, 64 vCPU, 128 GiB RAM, local NVMe):

- **Raise `--max-hic-mem-mb` (`32768`–`49152` single-job; `24576` per job at 2× concurrency):** eliminates ~20 unnecessary NVMe spill/merge passes on `1.0–1.5B`-pair libraries (vs. the `2048` MiB default).
- **Zero-quality `--fasta` pipe for non-human / pure-3D runs (`~30–40%` faster):** `PairedFastqReader` auto-sniffs interleaved FASTA, and 3D alignment ignores base qualities. Stream `sracha fastq RUN.sra --fasta --split interleaved -t 4 -Z --no-progress | drongo profile --assay microc --no-qc --no-variants --no-str --no-wasp --interleaved -1 - ...` for mouse (`mm10`) or pure-3D runs (skips SRA `QUALITY` decoding, halves pipe bandwidth, and bypasses Pass-1 dedup gating). **Keep FASTQ qualities** for human runs needing DepMap auth, WASP allele pairs, or variant calling.
- **2× concurrent jobs (`-t 32` each) + overlapped I/O:** run two `sracha -t 4 | drongo -t 32` pipelines per 64-vCPU node to saturate both stdin pipes and all cores, while overlapping the next run's `aws s3 cp` and the previous run's `bgzip -@ 8 -t` (never single-threaded `gzip -t`) + S3 checkpoint upload in the background.
- **Horizontal Spot scaling:** schedule `>1B`-read stragglers on dedicated Spot nodes at `t = 0` (~same dollar cost, ~2.5× shorter wall clock); always merge multi-lane technical replicates of the same library inside one `drongo profile` stream so cross-lane PCR duplicates are deduplicated properly.

## 4. Replicate `.pairs.gz` Pooling, Cohort QC, STR Pooling & Paired Compare

```bash
# Pool sorted 4DN .pairs/.pairs.gz biological replicates (~22–33M pairs/s, ~50 MiB flat RAM, -t 1 == -t 8 bit-exact)
drongo merge-pairs -t 8 rep1.pairs.gz rep2.pairs.gz rep3.pairs.gz -o results/POOLED.pairs.gz

# Merge & deduplicate technical sequencing lanes with ±3 bp non-transitive 2D wobble dedup
drongo merge-pairs -t 8 --dedup --hic-dedup-wobble 3 lane1.pairs.gz lane2.pairs.gz -o results/MERGED_TECH.pairs.gz

# 4-way cross-assay donor kinship & QC across Drongo, Loris, Langur, and Spurfowl
drongo cohort-qc \
  -i results/atac/ results/hic/ results/loris/ results/langur/ results/spurfowl/ \
  --kinship-min-dp 10 \
  --min-shared-sites 15 \
  -o results/cohort

# Pool spanning-read STR histograms across shallow libraries (e.g. IgG + HA + ATAC)
drongo str-merge \
  -x grch38.didx \
  --inputs results/IgG.str.tsv results/HA.str.tsv results/ATAC.str.tsv \
  --str-db cellosaurus_str.tsv \
  -o results/pooled.str.tsv

# Paired Case-vs-Control comparison (same-donor check, split-half Target-vs-IgG/Input equivalence QC, differential variants/CNV/ASCA/signal)
drongo compare \
  --case results/RESISTANT \
  --control results/PARENTAL \
  --peaks consensus_peaks.bed \
  --kinship-min-dp 5 \
  --min-control-dp 10 \
  -o results/RES_vs_PAR

# Paired Target-vs-IgG/Input equivalence check (emits Top500_Log2FC_vs_IgG, Bin1kb_Corr_vs_IgG, IgG_Comparison_Status in .compare_summary.tsv)
drongo compare --case results/CUTRUN_TARGET --control results/CUTRUN_IgG -o results/TARGET_vs_IgG
```

- Lower `--kinship-min-dp` to `1`–`3` when linking ultra-shallow CUT&RUN `IgG` / `HA` or ChIP libraries in `cohort-qc`.
- Paired Target-vs-IgG/Input background equivalence is performed via `drongo compare` (using odd/even split-half cross-validated top-500 enrichment and genome-wide 1 kb bin correlation); `drongo profile` remains strictly single-sample.

---

## 5. Output Schemas & Verification Checklist

| Output File | Schema & Key Fields |
|---|---|
| `<prefix>.qc.tsv` | **Unified 40-column 2-line deterministic horizontal TSV** (no `Elapsed_Secs`). Leading 10 suite columns: `Sample`, `Total_Fragments`, `Mapped_Pct`, `Duplicate_Pct`, `Inferred_Sex`, `Contam_Alpha`, `Contam_Status`, `FP_Status`, `FP_TopMatch`, `Mycoplasma_Status`, followed by 27 chromatin/Hi-C metrics (`Assay`, `Unique_Fragments`, `TSS_Enrichment`, `FRiP`, `NRF`, `PBC1`, `PBC2`, `Insert_Mean`, `Insert_Median`, `ChrM_Pct`, `FP_Sites_Covered`, `FP_Top_LOD`, `FP_Mixture`, `Mycoplasma_RPM`, `Viral_Hits`, `Cross_Species_Hits`, `Vector_Hits`, `SpikeIn_Species`, `SpikeIn_Unique_Reads`, `Emitted_Variants`, `PASS_SNVs`, `PASS_Indels`, `ASCA_Tested`, `ASCA_Sig`, `CNV_Baseline_Mode`, `CNV_Altered_Arms`, `CNV_Focal_Amplicons`), and 3 trailing signal-QC columns (`Top500_SNR`, `Detrended_JSD`, `Signal_QC_Status`). |
| `<prefix>.chromatin_qc.tsv` | Vertical `Metric\tValue` table: fragment counts, `NRF`/`PBC1`/`PBC2`, NFR/mono-/di-/tri-nucleosome fractions, `TSS_Enrichment`, internal/external `FRiP`, spike-in scale factor, plus 6 signal-QC rows (`Top500_SNR`, `Detrended_JSD`, `ChIP_NSC`, `ChIP_RSC`, `Top500_Promoter_Frac`, `Signal_QC_Status`). |
| `<prefix>.hic_qc.tsv` & `.ps_curve.tsv` | 4DN pair breakdown (`UU`/`UR`/`RU`/`WW`/`MU`/`UM`/`MM`/`NU`/`UN`/`NN`), `Cis_Pct`, `Cis_GE_20kb_Pct`, `Trans_Pct`, `Duplicate_Pct`, and `log10` `P(s)` contact decay + local slope. |
| `<prefix>.fragments.bed.gz` | Coordinate-sorted SAMv1 BGZF (`tabix`-indexable) nuclear fragments (`+4/−5` shifted on ATAC/CUT&Tag). |
| `<prefix>.pairs.gz` | Coordinate-sorted, `±wobble`-deduped 4DN v1.0.0 BGZF contact pairs (optional `allele1`/`allele2` columns). |
| `<prefix>.trans_hubs.tsv` | `2×2 Mb` inter-chromosomal translocation candidates (`Translocation_Candidate`) and `ecDNA_TransHub` calls. |
| `<prefix>.bw` / `.bedGraph.gz` | UCSC BigWig v4 / BGZF coverage tracks (raw, CPM, or `10_000 / Unique_SpikeIn_Reads` spike-in scaled). |
| `<prefix>.fp_sites.tsv.gz` & `.fingerprint.tsv` | Standardized SAMv1 BGZF `Chrom\tPos\tGT\tVAF\tDP` (bare-chrom normalized for cross-tool kinship) and ranked DepMap/CCLE matches, 2-line mixture, reference-free contamination `Contam_Alpha`, and DNA sex dosage. |
| `<prefix>.microbial.tsv` | Spike-ins, *Mycoplasma* (genome-breadth rRNA guard), oncogenic/lab viruses, cross-species, and 17 PerturbAtlas cassettes (`>= 1.0 RPM` index-hopping guard). |
| `<prefix>.str.tsv` | 18-locus forensic STRs (`AMEL` + 17 ATCC/CODIS loci) with repeat-count histograms and microvariants. |
| `<prefix>.cnv.{arms,segments,amplicons}.tsv` | 39 autosomal arms, 9-state allele-specific Beta-Binomial Viterbi HMM segments/WGD/cnLOH (per-grid-point state re-optimization, `mean(CN)==ploidy`, empirical `baf_rho`, Diploid-Null LRT, sparse-BAF ATAC/ChIP fallback), and 25 kb `Focal_HomDel` / `Putative_ecDNA` calls. |
| `<prefix>.variants.{tsv,vcf}.gz` | Accessible-region & regulatory-hotspot (`TERT`, `PLEKHS1`, `WDR74`, `SDHD`, `DPH3`, `LMO1`, `TAL1`) SNVs and left-normalized indels (BGZF VCFv4.2). |
| `<prefix>.asca.snps.tsv.gz` | Selective whole-genome WASP allele-flip counts, calibrated `(p0_hat, rho_hat)` Beta-Binomial LRT, and BH FDR. |
| `<out>.cohort_{qc,kinship,swaps}.tsv` | Merged cohort QC table, pairwise IBS / KING-robust `Kinship_Phi` matrix, and swap/contamination alerts. |
| `<out>.compare_{summary,variants,cnv,asca}.tsv` & `.compare_signal.tsv.gz` | Paired Case-vs-Control outputs including split-half Target-vs-IgG/Input equivalence (`Top500_Log2FC_vs_IgG`, `Bin1kb_Corr_vs_IgG`, `IgG_Comparison_Status`). |

### Verification Reminders
1. Inspect `.qc.tsv` and `.chromatin_qc.tsv` (or `.hic_qc.tsv`) first (`Signal_QC_Status`, `Top500_SNR`, `Detrended_JSD`, `TSS_Enrichment > 6–10` on strong ATAC, `Mycoplasma_Status`, `FP_Status`, `Contam_Alpha`, `Vector_Hits`).
2. Confirm BGZF outputs (`.fragments.bed.gz`, `.pairs.gz`, `.fp_sites.tsv.gz`, `.variants.vcf.gz`) are non-empty and intact with `gzip -t`.
3. Never commit or leave temporary `.sra`, `.fastq.gz`, or `.gtf.gz` files in workspaces after profiling.
