# Drongo

[![CI](https://github.com/rustgenomics/drongo/actions/workflows/ci.yml/badge.svg)](https://github.com/rustgenomics/drongo/actions/workflows/ci.yml)
[![Crates.io](https://img.shields.io/crates/v/drongo.svg)](https://crates.io/crates/drongo)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

<img src="docs/figures/drongo_logo.png" align="right" width="165" alt="Drongo logo" />

**Single-pass, zero-BAM genomic profiler and sample authenticator for short-read chromatin and 3D-genome sequencing.**

Drongo processes ATAC-seq, CUT&RUN, CUT&Tag, ChIP-seq, Hi-C, Micro-C, HiChIP, and low-pass DNA/Input/IgG FASTQs directly in pure Rust (`#![forbid(unsafe_code)]`, zero external runtime binaries, zero direct `memmap2`). It is the chromatin counterpart to [**`loris`**](https://github.com/rustgenomics/loris) (RNA-seq), [**`langur`**](https://github.com/rustgenomics/langur) (splicing/APA), [**`spurfowl`**](https://github.com/rustgenomics/spurfowl) (WES/DNA panels), and [**`lanceotron-rs`**](https://github.com/rustgenomics/lanceotron-rs) (peak calling), with strict bitwise determinism across thread counts (`-t 1 == -t 8 == -t 16`).

<br clear="right" />

---

## Overview

Conventional chromatin and Hi-C workflows chain 8–10 separate tools and write tens of gigabytes of temporary BAM files. **Drongo v0.4.1** aligns, deduplicates, runs QC, and extracts genomic signals in a single pass from FASTQ while using **11–25× less dirty RAM** than `chromap`:

- **Analysis-ready outputs:** coordinate-sorted BGZF `.fragments.bed.gz`, 4DN `.pairs.gz`, and optional CPM- or spike-in-normalized `.bedGraph.gz` / BigWig v4 `.bw` tracks.
- **Peak-caller-free `Signal_QC_Status`:** automatic assay-aware enrichment and background QC (`Top500_SNR`, CNV-/amplicon-detrended `Detrended_JSD`, ChIP-only `ChIP_NSC`/`ChIP_RSC`, and `Top500_Promoter_Frac` open-chromatin leakage check) with declared `--assay input`/`igg` controls marked `Control_Exempt`, optional `--fail-on-bad-qc` CI gating (exit code `2` after writing all outputs), and paired Target-vs-IgG/Input equivalence in `drongo compare`.
- **Zero-setup forensic QC (on by default + standalone `drongo qc`):** built-in DepMap/CCLE cell-line authentication (8,000 GRCh38 SNPs × 1,069 cell lines (1,042 DepMap + 27 workhorse/sarcoma lines)), 35-taxon microbial/viral/cross-species panel, and 17 PerturbAtlas vector cassettes—no external database required (`--no-qc` to disable; `-d <.gann>` for the full gnomAD/spike-in panel). Run **`drongo qc`** for alignment-free, zero-index forensic QC directly on raw FASTQ/FASTA/stdin streams (`~1.0 s`, `~28 MB` RSS on 2M PE ATAC-seq).
- **Genomic & 3D profiling:** ENCODE/4DN chromatin and Hi-C QC, `P(s)` contact decay, translocations and `ecDNA` trans-hubs, DNA sex dosage, 18 forensic STRs, 9-state allele-specific off-peak CNVs/HomDels/ecDNA, accessible-region variants, and whole-genome WASP ASCA/ASB.

### Scope Boundary
Drongo does not replace dedicated peak callers (`lanceotron-rs`, `MACS3`, `SEACR`, `GoPeaks`) or 3D loop/TAD callers (`cooler`, `Juicer`, `mustache`). Instead, it emits ready-to-use `.fragments.bed.gz`, `.bw`, and `.pairs.gz` files, runs a lightweight (`< 0.3 s`) internal enriched-window pass for FRiP and off-peak masking, and accepts `--peaks <bed>` to scope FRiP, variants, and ASCA to your external peak set.

---

## Benchmarks vs. `chromap` (Apple M4 Max, GRCh38, `-t 16`, Warm Cache)

### 1. Full-Depth 4-Assay Public K562 Validation (145.4M Read Pairs)

Drongo runs the full zero-BAM profiling stack (`-d` companion DB: fragments/pairs, dedup, ENCODE/4DN QC, DepMap auth, sex, spike-in/microbial/vector screen, CNV/ecDNA, variants, WASP, STRs) against `chromap` (`-t 16`, BED/pairs only; `--trim-adapters -q 20` on CUT&RUN, `--trim-adapters` on ChIP-seq):

| Assay & Public SRR | Depth | Drongo Wall | `chromap` Wall | Speedup | Drongo Dirty RAM | `chromap` Dirty RAM | `chr1` Exact / Hi-C `r` | `lanceotron-rs` Peaks (`≥ 0.5`) | Peak Overlap (bp Jaccard) | Auth (`K-562`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **CUT&RUN H3K4me3** (`SRR38445670`) | 13.27M × 50 bp | **6.36 s** | 17.58 s | **2.76×** | **1.13 GiB** | 18.5 GiB | **98.3% / 98.8%** | 11,925 / 12,079 | **93.7% / 95.4%** (`0.900`) | `LOD=14.4` |
| **CUT&RUN CTCF** (`SRR38445663`) | 6.43M × 51 bp | **4.10 s** | 12.21 s | **2.98×** | **0.74 GiB** | 18.3 GiB | **97.9% / 97.6%** | 17,789 / 17,780 | **94.2% / 94.2%** (`0.881`) | `LOD=16.1` |
| **ChIP-seq CTCF** (`SRR36947330`) | 18.21M × 100 bp | **28.32 s** | 60.51 s | **2.14×** | **1.23 GiB** | 19.4 GiB | **97.6%** (±10 bp **99.1%**) | 23,103 / 23,142 | **96.2% / 96.3%** (`0.856`) | `LOD=26.0` |
| **Full ATAC-seq** (`SRR41301417`) | 66.78M × 151 bp | **101.33 s** | 131.83 s | **1.30×** | **1.84 GiB** | 21.4 GiB | **99.4%** (±10 bp **99.6%**) | 38,161 / 37,984 | **95.7% / 94.9%** (`0.881`) | `LOD=24.2` |
| **In Situ Hi-C** (`SRR1658695`, Rao MboI) | 40.70M × 101 bp | **118.38 s** | 153.83 s¹ | **1.30×** | **1.72 GiB** | 19.6 GiB | **`r = 0.99941`** (100 kb cis) | `34.54M` deduped vs `32.22M` raw | `BCR-ABL1`: `12,009` vs `12,065` | `LOD=29.9` |

*¹ `chromap --preset hic` writes uncompressed `.pairs` without PCR deduplication; Drongo writes sorted BGZF `.pairs.gz` with 2-pass `±3 bp` wobble dedup matching `pairtools dedup --max-mismatch 3`.*

### 2. Validation Highlights
- **K562 3D & CNV Hallmarks (`SRR1658695`):** #1 translocation = **`chr9:130–132 Mb (ABL1)` ↔ `chr22:22–24 Mb (BCR)`** (`52.5×` fold, `28.5×` local fold), plus `t(9;13;22)` (`34.7×` / `24.3×`), **`ABL1` `ecDNA_TransHub`** (`Est_CN = 17.65×`, `monoallelic_BAF = 0.885`, `trans_Z = 17.90`), and 9p21 **`CDKN2A` `Focal_HomDel`** (`4.4 Mb`, `Est_CN = 0.01`, `Log2R = −8.49`).
- **Spike-In & Vector Detection:** recovered the real *Drosophila melanogaster* spike-in in `SRR41301417` (`69,225` unique reads) and CRISPR/lentiviral cassettes in `SRR36947330` (`SpCas9_core`, `PuroR_pac`, `G418R_neo`, `EGFP`, `mCherry`, `WPRE`, `84–99%` breadth), with 0 false hits on unmodified Rao 2014 Hi-C.
- **Micro-Benchmarks & Index Integrity:** `EV_N_2_2M` ATAC (`-t 16`) runs in **`2.39 s`** default (`837k` PE pairs/sec, `4.8×` faster than `chromap`'s `11.47 s`, `336 MB` dirty RAM, `−51.5%` retired instructions vs v0.1.0). `inspect-index --verify-crc` validates all 15 sections of the 4.55 GB GRCh38 `.didx` in **`0.16 s`** warm via parallel CRC32.
- **Bitwise Determinism (`-t 1 == -t 8 == -t 16`):** 100% SHA-256 identical across all linear (13/13) and Hi-C (15/15) outputs, including the unified `.qc.tsv`.

---

## Modules

1. **Whole-Genome Index & Chromatin Mapper (`index`, `inspect-index`, `profile`)**
   - Memory-mapped `.didx v1` index (`~4.5 GB` for GRCh38) storing minimizers, 2-bit genome, GTF TSSs, blacklist, 25 kb / 100 kb CNV+mappability bins, 18 STR anchors, regulatory hotspots, and optional co-indexed spike-in genomes.
   - Assay presets (`atac`, `cutrun`, `cuttag`, `chip`, `input`, `igg`, `wgs`, `hic`, `microc`, `hichip`) with automatic Wave-0 adapter/poly-G/dovetail trimming, anchored mate alignment, banded Gotoh DP, and `+4/−5` Tn5 shift applied only on export.
   - Peak-caller-free `Signal_QC_Status` (`PASS`, `WARN_LOW_ENRICHMENT`, `WARN_SUSPECT_ATAC_LEAKAGE`, `FAIL_FLAT_BACKGROUND`, `Control_Exempt`, `Not_Applicable`) computed in `< 50 ms` with four calibration guardrails: blacklist/alpha-satellite/multi-start filtering (`Top500_SNR`), 125 kb sliding-median CNV-/amplicon-detrended `Detrended_JSD`, ChIP-only `ChIP_NSC`/`ChIP_RSC`, and `Top500_Promoter_Frac` open-chromatin leakage checks. Reproducible ENCODE calibration panel in [`scripts/calibrate_signal_qc_encode.sh`](scripts/calibrate_signal_qc_encode.sh) (`MAX_READS=3000000` fast mode by default; `MAX_READS=0` for full depth).
   - Default warn-only exit (`0`); opt in to `--fail-on-bad-qc` to exit with code `2` on `FAIL_*` verdicts after writing all output files (never exits `2` on `PASS`, `WARN_*`, `Control_Exempt`, or `Not_Applicable`).

2. **3D Chromatin Conformation (`--assay hic | microc | hichip`)**
   - Chimeric ligation-junction aligner with walk policies (`5unique`, `5any`, `all`, `mask`), bounded-RAM external merge sort (`--max-hic-mem-mb 2048`), and `±wobble` 2D deduplication (`--hic-dedup-wobble 3`).
   - Emits 4DN BGZF `.pairs.gz` (optional WASP `allele1`/`allele2` tags via `--emit-allele-pairs`), `.hic_qc.tsv`, `.ps_curve.tsv`, and `.trans_hubs.tsv` alongside sex, CNV, variant, STR, and DepMap QC.

3. **Built-In Forensic QC, Zero-Index `qc` & Companion `.gann v1` Databases (`qc`, `build-db`, `inspect-db`, `cohort-qc`)**
   - **Alignment-free, zero-index `drongo qc`:** screens raw FASTQ/FASTA or stdin streams (`-1`/`-2`/`--interleaved`) in `~1.0 s` and `~28 MB` RSS on 2M PE ATAC-seq without building a `.didx`, emitting `.qc.tsv`, `.fp_sites.tsv.gz`, `.fingerprint.tsv`, and `.microbial.tsv`.
   - **Zero-setup default QC:** automatically tracks 8,000 GRCh38 SNPs (1,069 cell lines: 1,042 DepMap + 27 workhorse/sarcoma lines), 35-taxon microbial/viral/cross-species panel, and 17 PerturbAtlas vector cassettes (`--no-qc` to skip).
   - **Full companion DB (`-d <.gann>`):** adds gnomAD common-BAF sites (broadening single-pass reference-free `Contam_Alpha` contamination estimation and WASP ASCA/ASB), spike-in k-mers (*E. coli*, *S. cerevisiae*, *D. melanogaster*), and mouse PDX screening. Legacy `.lann` and `.sann` databases remain readable transparently.
   - **Cross-assay kinship (`cohort-qc`):** combines `.fp_sites.tsv.gz` and unified 2-line `.qc.tsv` outputs across Drongo, Loris, Spurfowl, and Langur into `.cohort_{qc,kinship,swaps}.tsv`.

4. **Sex Dosage, 18-Locus STRs & DNA CNVs (`str-merge`)**
   - Autosomal-normalized `chrX`/`chrY` MSY DNA sex dosage accurate even at `< 200k` reads.
   - Direct spanning-read and PE-stitched genotyping across `AMEL` + 17 ATCC/CODIS STRs with microvariant support (`TH01 9.3`) and multi-library pooling (`drongo str-merge`).
   - 9-state allele-specific Beta-Binomial Viterbi HMM for off-peak arm/segment CNVs, WGD, and cnLOH with per-grid-point `(purity, ploidy)` state re-optimization, `mean(CN) == ploidy` consistency, empirical `baf_rho` estimation, Diploid-Null LRT gating, sparse-BAF ATAC/ChIP fallback (0 false WGD/cnLOH), and 25 kb focal `Putative_ecDNA` / `Focal_HomDel` calling.

5. **Accessible-Region Variants, WASP ASCA/ASB & Paired Comparison (`compare`)**
   - Pass-1 SNV and left-normalized indel calling scoped to peaks or enriched windows plus curated regulatory hotspots (`TERT`, `PLEKHS1`, `WDR74`, `SDHD`, `DPH3`, `LMO1`, `TAL1`), with Beta-Binomial Phred `QUAL` and DNA artifact filters.
   - Selective whole-genome WASP allele-flip verification and calibrated Beta-Binomial ASCA/ASB testing.
   - `drongo compare` runs paired Case-vs-Control checks: donor kinship, split-half Target-vs-IgG/Input background equivalence (`Top500_Log2FC_vs_IgG`, `Bin1kb_Corr_vs_IgG`, `IgG_Comparison_Status`), differential variants (`Acquired` / `Clonal_Expansion` / `Lost_or_Depleted`), arm CNV/LOH shifts, differential ASCA, and spike-in or CPM signal shifts.

---

## Installation

### From crates.io
Requires Rust `>= 1.87`, `cmake`, and a C compiler (for `zlib-ng`):
```bash
cargo install drongo
```

### Prebuilt Binaries & Source
Prebuilt Linux (`x86_64`, `aarch64`) and macOS (`arm64`, `x86_64`) archives with `SHA256SUMS.txt` are published on [GitHub Releases](https://github.com/rustgenomics/drongo/releases), or build from source:
```bash
git clone https://github.com/rustgenomics/drongo.git
cd drongo
cargo build --release
./target/release/drongo --help
```

---

## Quick Start

```bash
# 0. Instant zero-index forensic QC directly on raw FASTQ/FASTA/stdin (~1.0 s, ~28 MB RSS on 2M PE ATAC)
drongo qc -t 4 -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o results/SAMPLE_QC

# 1. Build a whole-genome .didx index (and optionally verify CRC32 integrity)
drongo index -t 16 \
  --fasta GRCh38.fa.gz \
  --gtf gencode.v49.basic.annotation.gtf.gz \
  --blacklist hg38-blacklist.v2.bed.gz \
  --spikein ecoli=ecoli_K12.fa.gz \
  -o grch38.didx
drongo inspect-index -x grch38.didx --verify-crc

# 2. Zero-setup ATAC-seq profiling (built-in DepMap + Mycoplasma/viral/vector QC on by default)
drongo profile -t 16 \
  -x grch38.didx \
  --assay atac \
  --emit-bigwig \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  -o results/SAMPLE

# 3. Optional: build & verify a shared .gann v1 DB for full gnomAD / spike-in / mouse QC
drongo build-db \
  --fasta GRCh38.fa.gz \
  --gtf gencode.v49.basic.annotation.gtf.gz \
  --gnomad gnomad_snps.tsv.gz \
  --fp-snps fp_snps.tsv \
  --cell-lines-gt depmap_gt.tsv.gz \
  --cell-lines-meta Model.csv \
  --microbial-manifest microbial_manifest.tsv \
  --microbial-stride-shift 2 \
  -o grch38.gann
drongo inspect-db -d grch38.gann -x grch38.didx --verify-crc

# 4. CUT&RUN with full .gann DB, automatic spike-in normalization, and SEACR/BigWig tracks
drongo profile -t 16 \
  -x grch38.didx \
  -d grch38.gann \
  --assay cutrun \
  --emit-bedgraph --emit-bigwig \
  -1 cutrun_R1.fastq.gz -2 cutrun_R2.fastq.gz \
  -o results/CUTRUN_H3K4me3

# 5. Hi-C / Micro-C / HiChIP: 4DN .pairs.gz, ±3 bp wobble dedup, P(s), trans-hubs, and CNV/auth
drongo profile -t 16 \
  -x grch38.didx \
  -d grch38.gann \
  --assay hic \
  --walks-policy 5unique \
  --hic-dedup-wobble 3 \
  -1 hic_R1.fastq.gz -2 hic_R2.fastq.gz \
  -o results/HIC_SAMPLE

# 6. Disable built-in forensic QC when you only want alignments/tracks
drongo profile -t 16 -x grch38.didx --no-qc -1 r1.fq.gz -2 r2.fq.gz -o results/FAST_ONLY

# 7. Cross-assay cohort QC & donor kinship (Drongo + Loris + Spurfowl + Langur)
drongo cohort-qc \
  -i results/atac_profiles/ results/hic_profiles/ results/loris_profiles/ results/spurfowl_profiles/ \
  --kinship-min-dp 3 \
  --min-shared-sites 15 \
  -o results/cohort

# 8. Profile declared Input/IgG controls (`Signal_QC_Status = Control_Exempt`) and run paired Target-vs-IgG equivalence
drongo profile -t 16 -x grch38.didx --assay igg -1 igg_R1.fastq.gz -2 igg_R2.fastq.gz -o results/CUTRUN_IgG
drongo compare --case results/CUTRUN_H3K4me3 --control results/CUTRUN_IgG -o results/H3K4me3_vs_IgG

# 9. Optional CI gate: write all outputs first, then exit 2 if Signal_QC_Status is FAIL_*
drongo profile -t 16 -x grch38.didx --assay chip --fail-on-bad-qc -1 chip_R1.fastq.gz -2 chip_R2.fastq.gz -o results/CHIP_TARGET

# 10. Pool STRs across shallow libraries or compare Case vs. Control with peaks
drongo str-merge -x grch38.didx --inputs results/IgG.str.tsv results/ATAC.str.tsv -o results/pooled.str.tsv
drongo compare --case results/RESISTANT --control results/PARENTAL --peaks consensus_peaks.bed -o results/RES_vs_PAR
```

### Zero-Temp-Disk Streaming from `sracha`
```bash
sracha fastq RUN.sra --split interleaved --qual-defline '+' -t 4 -Z --no-progress \
  | drongo -t 12 profile -x grch38.didx -d grch38.gann \
      --assay atac --interleaved -1 - --sample-name RUN --emit-bigwig -o results/RUN
```

---

## Output Files

| Output File | Description |
|---|---|
| `<prefix>.fragments.bed.gz` | Coordinate-sorted BGZF nuclear fragments (`+4/−5` shifted for ATAC/CUT&Tag) |
| `<prefix>.pairs.gz` | Coordinate-sorted, `±wobble`-deduped 4DN BGZF contact pairs (`--assay hic\|microc\|hichip`) |
| `<prefix>.bedGraph.gz` / `.bw` | Raw, CPM-, or spike-in-normalized coverage tracks (SEACR / LanceOtron / IGV ready) |
| `<prefix>.qc.tsv` | Deterministic 40-column 2-line horizontal QC summary (10 shared suite columns + 27 chromatin/Hi-C metrics + `Top500_SNR`, `Detrended_JSD`, `Signal_QC_Status`) |
| `<prefix>.chromatin_qc.tsv` | Insert-size periodicity, TSS enrichment, `chrM %`, NRF/PBC1/PBC2, FRiP, spike-in scale, and peak-caller-free `Signal_QC_Status` (`Top500_SNR`, `Detrended_JSD`, `ChIP_NSC`, `ChIP_RSC`, `Top500_Promoter_Frac`) |
| `<prefix>.hic_qc.tsv` & `.ps_curve.tsv` | 4DN pair types, `cis`/`trans`/`cis ≥ 20 kb`, and `P(s)` contact decay |
| `<prefix>.trans_hubs.tsv` | `2×2 Mb` inter-chromosomal translocation candidates and `ecDNA_TransHub` calls |
| `<prefix>.microbial.tsv` | Spike-ins, *Mycoplasma*, oncogenic/lab viruses, cross-species, and 17 PerturbAtlas cassettes |
| `<prefix>.fingerprint.tsv` & `.fp_sites.tsv.gz` | DepMap/CCLE ID, 2-line mixture, `Contam_Alpha`, and SAMv1 BGZF kinship sites |
| `<prefix>.str.tsv` | 18-locus forensic STR calls (`AMEL` + 17 CODIS/ATCC STRs) with repeat histograms |
| `<prefix>.cnv.{arms,segments,amplicons}.tsv` | 9-state allele-specific HMM off-peak CNVs, WGD/cnLOH (empirical `baf_rho` + Diploid-Null LRT), focal `25 kb` HomDels, and `Putative_ecDNA` |
| `<prefix>.variants.{tsv,vcf}.gz` | Accessible-region & hotspot SNVs/left-normalized indels (BGZF VCFv4.2) |
| `<prefix>.asca.snps.tsv.gz` | Native whole-genome WASP-verified Beta-Binomial ASCA/ASB calls |
| `<out>.cohort_{qc,kinship,swaps}.tsv` | Cross-assay cohort QC table, pairwise donor kinship matrix, and swap alerts |
| `<out>.compare_{summary,variants,cnv,asca}.tsv` & `.compare_signal.tsv.gz` | Paired Case-vs-Control comparison outputs (incl. `Top500_Log2FC_vs_IgG`, `Bin1kb_Corr_vs_IgG`, `IgG_Comparison_Status`) |

---

## AI Agent Skill

Drongo ships a portable Agent Skill at [`.agents/skills/drongo/`](.agents/skills/drongo/SKILL.md) (CLI workflows, `.gann`/`.didx` setup, output schemas, and QC defaults) for Claude Code, Codex, Gemini CLI / Antigravity, and Cursor:

```bash
mkdir -p ~/.agents/skills ~/.claude/skills ~/.gemini/config/skills
ln -s "$(pwd)/.agents/skills/drongo" ~/.agents/skills/drongo
ln -s "$(pwd)/.agents/skills/drongo" ~/.claude/skills/drongo
ln -s "$(pwd)/.agents/skills/drongo" ~/.gemini/config/skills/drongo
```

---

## License

MIT — see [LICENSE](LICENSE).
