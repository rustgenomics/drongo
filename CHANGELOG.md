# Changelog

All notable changes to Drongo are documented in this file.

## v0.5.2

- **Native parallel 4DN `.pairs.gz` merger (`drongo merge-pairs`, `drongo-core::merge_pairs`):**
  - Added `drongo merge-pairs <INPUTS...> -o <OUT.pairs.gz> [-t N] [--dedup] [--hic-dedup-wobble 3]` in pure Rust (`#![forbid(unsafe_code)]`) for pooling biological replicates (`--dedup` OFF by default) or deduplicating technical sequencing lanes (`--dedup`, reusing `HicWobbleDeduper` with `±wobble` non-transitive greedy 2D dedup and `UU > UR/RU > WW` + `MAPQ` priority).
  - Strictly validates `#chromsize:` (chromosome set & lengths), `#columns:` schema parity (supporting `chr1`/`chr2` and `chrom1`/`chrom2` aliases plus optional `allele1`/`allele2` or extra columns preserved verbatim), `#sorted: chr1-chr2-pos1-pos2`, and per-input ascending ASCII-lex sort order (`"chr1" < "chr10" < "chr2"`), cleaning up partial outputs on error.
  - Streams inputs via auto-detected `ParallelBgzfReader` / `MultiGzDecoder` / plain `File` into zero-allocation `256 KiB` slab batches (`PairsBatch::default()` recycling) and writes valid SAMv1 BGZF `.pairs.gz` with EOF marker via 4 MiB parallel `BgzfWriter::write_all_parallel`, delivering **`22–33M pairs/s`** at **`~50 MiB` flat RAM** on real GRCh38 Micro-C `.pairs.gz` inputs with **100% SHA-256 bit-identity across `-t 1` and `-t 8`**.
- **Tests & Docs:** Added 5 unit/CLI integration tests (ASCII-lex order, `chrom1`/`chrom2` alias, bio-rep no-dedup, `--dedup` priority & `allele1`/`allele2`, mismatched header/unsorted rejection, `gzip -t`, and `-t 1 == -t 8` bit-identity) and updated `README.md` and `.agents/skills/drongo/SKILL.md`.

## v0.5.1

- **Synced to `genomics-rs 0.4.6` (`genomics-core`, `genomics-qc`, `genomics-anno`):** inherits native auto-detected `ParallelBgzfReader` (shared `OnceLock` pool + `ISIZE <= 65,536` OOM guard) and deterministic parallel multi-lane `PairedFastqReader` (`2..=8` matched R1/R2 lane pairs).
- **Capture Hi-C / Promoter Capture Hi-C / RCMC (`--bait-bed`, `--bait-pad`, `--keep-on-bait-only`):**
  - Added `BaitIntervalIndex` (`Arc`-shared merged per-chromosome intervals, `O(log N)` streaming anchor overlap, and `InvalidParam` guard on empty or unmatched-contig bait BEDs), appending 10 capture QC rows (`Bait_Regions`, `Bait_Total_bp`, `Bait_Pad_bp`, `Bait_Regions_Covered`, `On_Bait_Pairs`, `Bait_Bait_Pairs`, `Bait_Other_Pairs`, `Off_Bait_Pairs`, `Capture_Efficiency_Pct`, `Pairs_Filtered_To_Baits`) to `.hic_qc.tsv`.
  - Automatically skips un-normalized genome-wide CNV and inter-chromosomal `trans_hubs` calling when `--bait-bed` is supplied while keeping DepMap auth, DNA sex, microbial/vector QC, and optional `--keep-on-bait-only` `.pairs.gz` filtering active.
- **64-core 3D Hi-C / Micro-C scaling (`drongo-core`):**
  - Scaled `wave_chunks` dynamically `(n_threads / 4).clamp(4, 16)`, added deterministic parallel multi-lane SE gzip decompression (`2..=8` lanes), zero-alloc `PairsGzWriter::format_contact_into`, and parallel `3 * lex_rank[chrom1] + {0, 1, 2}`-sharded Phase 2 merge/dedup/BGZF assembly (`HicContactSorter::finish_sharded_parallel`, `PairsShardWriter`, `PairsGzWriter::assemble_from_bgzf_shards`) with `Mutex`-merged commutative accumulators eliminating `O(num_shards)` peak RAM while preserving 100% bit-exact raw `.pairs.gz` determinism across `-t 1 == -t 4` and in-memory == forced spill.
- **Micro-C / MNase 9-state CNV hardening (`drongo-core::cnv`):**
  - Upgraded `estimate_log2r_sigma` to multi-scale lags (`1`, `10`, `25` bins, gated on `chrom_len >= 4 * lag`) so 1–5 Mb MNase A/B compartment autocorrelation no longer collapses `sigma` to `0.120` and shatters neutral arms (`1,027 -> 402` segments on live A-673 Micro-C).
  - Replaced symmetric wide `eff_sigma` on `HomDel`/`AmpHigh` with continuous asymmetric split-normal tails (widening only the outward extreme tail), merged `hom_alt_snps` on pure-LOH segments, decoupled `err_lr` (`0.06`) and `err_baf` (`0.35`) caps in `estimate_purity_ploidy`, gated `wgd_odd_w` on `baf_imb`, strengthened `homdel_pen`, and enforced arm-level majority/CN consistency for extreme arm labels (`HomDel`/`Amp_High`).
- **Full-depth `3.266B`-read ENCODE Ultima A-673 Micro-C validation (`ENCSR455KLX`):**
  - Validated zero-BAM on 3.266B SE Ultima reads (`1.539B` unique valid contacts, `Cis` within `0.19%` [`1.186B` vs `1.184B`] and `Cis >= 20 kb` within `0.48%` [`649.0M` vs `645.9M`] of official ENCODE `ENCFF012EDN` without ENCODE's `821.3 GB` BAM; `EWSR1::FLI1` `30.9×`, focal `CDKN2A` HomDel `Est_CN = 0.00`, `A-673` `LOD = 3,412.85` / `99.13%` concordance / `0/4,688` opp-hom).

## v0.5.0

- **Native single-end chimeric 3D Hi-C / Micro-C / HiChIP (`drongo-align`, `drongo-core`, `drongo-cli`):**
  - Added single-end chimeric ligation-junction alignment (`align_hic_single`, `resolve_hic_single_walk`) matching `pairtools parse2 --single-end --report-orientation pair` strand symmetry, collinear internal-indel collapse (`is_collinear_indel_break`), and `--se-pair-pos junction|outer` (default `junction` for variable-length SE dedup).
  - Wired single-end `FastqReader` wave execution in `run_hic_profile` with unligated SE read harvesting feeding 100 kb/25 kb CNV bins, DNA sex, and DepMap SNPs without biasing variant DP.
  - Added `Pass1ExactPairGate::check_and_insert_key` (with `with_max_exact`) and switched `se_linear_gate` from an unbounded `FxHashSet<u64>` to `Pass1ExactPairGate::new()`, keeping dirty RAM flat via 256-way sharded `16M`-exact → fixed 64 MiB Bloom spill on full-depth `500M–1B`-read Ultima intact Hi-C / Micro-C runs.
- **Orthogonal sequencing chemistry preset (`--platform illumina|ultima`):**
  - Added `SequencingPlatform` (`Illumina` default; `Ultima` / `ug100` / `ug` / `solaris`), enabling homopolymer-aware Gotoh (`gap_open = -4`, `require_gotoh_on_clips = true`), turning Wave-0 adapter/poly-G trimming and homopolymer-sensitive 18-locus STRs OFF by default, and tightening homopolymer indel guards while preserving full SNV, WASP, CNV, sex, and DepMap auth sensitivity.
  - Validated live on ENCODE `ENCSR455KLX` (`ENCFF308IOH.fastq.gz`, A673 Ultima single-end intact Hi-C): `5.59 s` on 500k reads (`208k` reads/s at `-t 8`), `A-673` `LOD = 38.5` (`98.8%`) & `XX` sex, `76.5%` cis (`41.8% >= 20 kb`), and bit-exact `-t 1 == -t 8` `.pairs.gz` SHA-256 determinism.
- **Refreshed full-depth 145.4M-pair K562 benchmarks & docs:**
  - Updated `README.md` and `.agents/skills/drongo/SKILL.md` to `v0.5.0` with full-depth K562 timings (`78.21 s` Hi-C at `1.47 GiB` dirty RAM, `81.63 s` ATAC with `--emit-bigwig`, `LOD 81.8–1,070.0`, `Signal_QC_Status = PASS` across all 4 1D assays).

## v0.4.1

- **Dedicated `--assay input` and `--assay igg` control presets (`Control_Exempt`):**
  - Added distinct `AssayPreset::Input` and `AssayPreset::Igg` presets (`min_mapq=20`, `max_insert=1000`, `min_read_len=25`, no Tn5 shift, full-fragment background CNV like `wgs`) that emit `Signal_QC_Status = Control_Exempt` so declared Input/IgG controls are never falsely flagged `FAIL_FLAT_BACKGROUND`.
- **Opt-in `--fail-on-bad-qc` CI gate on `drongo profile`:**
  - Keeps default execution strictly warn-only (`exit 0`). When `--fail-on-bad-qc` is passed, `drongo profile` still completes and writes all output files first, then emits a diagnostic to `stderr` and exits with code **`2`** if `Signal_QC_Status` is a `FAIL_*` verdict (never exits `2` on `PASS`, `WARN_*`, `Control_Exempt`, or `Not_Applicable`).
- **Calibration harness & documentation sync:**
  - Updated `scripts/calibrate_signal_qc_encode.sh` to default `DRONGO_BIN` to `drongo`, added optional `MAX_READS` subsampled mode (default `3000000`, `< 2 GB` disk; `MAX_READS=0` for full depth), added a non-empty FASTQ guard in `fetch_fastq`, and included a declared `--assay input` control + paired `drongo compare` check.
  - Synced `README.md`, CLI help, and `.agents/skills/drongo/SKILL.md` to `v0.4.1` (9-state CNV solver, peak-caller-free `Signal_QC_Status`, 40-column `.qc.tsv`, `--assay input`/`igg`, `--fail-on-bad-qc`, and `drongo compare` paired IgG-equivalence QC).

## v0.4.0

- **Synced to `genomics-rs 0.4.5` (`genomics-core`, `genomics-qc`, `genomics-anno`).**
- **Upgraded 9-state allele-specific DNA CNV solver (`drongo-core::cnv`):**
  - Expanded HMM states (`Gain_3_1`, `Gain_3_0`) with block-median winsorized linear-scale centering (`>= 4` autosomes), multi-seed Pass-1 (`0.65` + `0.22`) refinement, and per-grid-point optimal state re-optimization over 13 allele-specific states (`ploidy 1.2–4.4` with dense BAF).
  - Added `mean(CN) == ploidy` consistency, empirical method-of-moments `baf_rho` estimation (with dimensionless folded-variance triploid immunity and `NaN` sanitization), `n / (n + 10)` SNP-count shrinkage on BAF residuals, C¹ smoothstep WGD transition across `ploidy in [3.0, 3.4]`, autosomal Diploid-Null LRT gate, purity/ploidy-aware `.cnv.arms.tsv` altered-arm gating, and sparse-BAF ATAC/ChIP fallback (0/80 false WGD / false cnLOH on overdispersed diploid ATAC normals).
- **ENCODE-calibrated peak-caller-free chromatin `Signal_QC_Status` (`drongo-core::chromatin_qc`, `compare`):**
  - Added `< 30 ms`, bit-deterministic `Top500_SNR`, `Detrended_JSD`, `ChIP_NSC`, `ChIP_RSC`, `Top500_Promoter_Frac`, and assay-aware `Signal_QC_Status` (`PASS`, `WARN_LOW_SIGNAL`, `WARN_LOW_COMPLEXITY`, `WARN_OPEN_CHROMATIN_LEAKAGE`, `FAIL_FLAT_BACKGROUND`, `Not_Applicable`), incorporating all 4 guardrails: post-dedup/`MAPQ >= 20`/blacklist/distinct-start jackpot filter + genome-size Poisson extreme-value calibration, N-gap/desert-masked 125 kb step-preserving sliding-median detrending with global `mean(x) == 1.0` normalization and Poisson-null subtraction (immune to 20× focal amplicons and aneuploid MCF-7/K562 Inputs), ChIP-only R1 strand cross-correlation (supporting `2×150 bp` PE ChIP and `read_len > 340 bp`), and CUT&RUN/CUT&Tag open-chromatin leakage checks.
  - Extended `.chromatin_qc.tsv` with 6 metric rows and appended 3 trailing columns (`Top500_SNR`, `Detrended_JSD`, `Signal_QC_Status`) to `.qc.tsv` strictly after all 37 existing columns (`40` columns total).
  - Added canonicalized split-half cross-validated `Top500_Log2FC_vs_IgG`, collider-bias-free `Bin1kb_Corr_vs_IgG`, and `IgG_Comparison_Status` (`PASS` / `FAIL_IGG_EQUIVALENT`) to `drongo compare`, plus `scripts/calibrate_signal_qc_encode.sh` (validated 10/10 on live GRCh38 ENCODE PASS vs Input/NOT_COMPLIANT libraries).

## v0.3.12

- **Synced to `genomics-rs 0.4.4` (`genomics-core`, `genomics-qc`, `genomics-anno`):** inherits BGZF stored-block fallback, extreme-tail `beta_inverse_cdf` & Temme `regularized_gamma_p/q`, short-read vector QC fix, passthrough validation, and container/stats hardening.
- **Hi-C Stage-1 paralog & short-read MAPQ calibration (`drongo-align`):** replaced overlapping singleton span checks with pairwise-disjoint singleton counting (`disjoint >= 3 + hit.mismatches`) and `compute_mapq(...)` in `align_hic_mate`, eliminating `MAPQ = 60` leaks on 2-copy paralog ties and short-read `len_cap` bypasses (`~20%` faster Hi-C and `−24%` false trans contacts).
- **Truncated-repeat MAPQ guard & CODIS STR flank recovery (`drongo-align`):** switched `SeedSummary::non_trunc_seeds` and Hi-C Stage-2 segment guards to window-disjoint (`k + w - 1`) non-truncated minimizers, applied `is_trunc_dominated()` unconditionally (eliminating weak-decoy bypasses), gated mate-rescue capping strictly on the anchor mate, and preserved high MAPQ on concordant PE pairs with distinct outer 5' unique flanks (`16/17` GRCh38 CODIS STRs at `75–100 bp` PE).
- **18-locus forensic STR hardening (`drongo-core`):** gated 1D PE/SE STR observations on a unified PCR-dedup key across all MAPQ bands while restoring the `MAPQ >= 10` autosomal STR floor without admitting sub-`min_mapq` fragments to `nuclear_frags`; promoted imbalanced 2-allele het STRs into diploid `A,B` calls (restricting `MultiAllelic_Mixture` to `>= 3` distinct non-stutter alleles); preserved per-locus maximum `Max_Spanable_Allele` in `str-merge`.
- **WASP, CNV, Hi-C SV & BigWig correctness (`drongo-core`):** computed selective WASP `dist_end` from the aligned span, triggered WASP on soft-clipped reads, and required matching `ref_len` plus flipped-SNP coverage in both SE and PE (`asca.rs`); fixed mixture-ploidy `est_cn` inversion (`purity * ploidy + 2*(1 - purity)`) across arms and focal events (`cnv.rs`); enumerated all 4 `2×2 Mb` candidate origins from `cnt >= 3` cells (`hic_sv.rs`); rejected non-finite BigWig values up front and clamped zoom `sum_data`/`sum_squares` to `f32::MAX` (`bigwig.rs`).

## v0.3.11

- **Synced to `genomics-rs 0.4.0` (`genomics-core`, `genomics-qc`, `genomics-anno`):**
  - **Expanded 8,000-SNP × 1,069-cell-line built-in panel:** adds +2,900 ENCODE cCRE/DHS open-chromatin SNPs (boosting ATAC/ChIP/CUT&Tag covered SNPs `2.0×–2.6×`), +1,100 GENCODE v50 exon/3'-UTR SNPs, and `WTC11` + `GM23338`/`PGP1` reference iPSC lines.
  - **>350× faster 2-line mixture solver**, lossless grey-zone `.fp_sites.tsv.gz` emission, 50:50 `Contam_Alpha` fixes, unified `Contam_Status` (`Insufficient` at `< 15`), and 4-bitvector `cohort-qc` with donor clustering.

## v0.3.10

- **Synced to `genomics-rs 0.3.3` (`genomics-core`, `genomics-qc`, `genomics-anno`):**
  - Two-stage aneuploidy-safe `Contam_Alpha` Beta-Binomial MLE eliminating `>25%` saturation/dip.
  - Near-50/50 2-line mixture rescue with `top_matches` deduplication.
  - Trace-regime (`<3%`) minor-line Bonferroni specificity gate.

## v0.3.9

- **Synced to `genomics-rs 0.3.1` (`genomics-core`, `genomics-qc`, `genomics-anno`):**
  - **Anti-diagonal `i16` NEON Gotoh DP (`2.06×–3.18×` kernel speedup):** delivers **`1.24×–1.26×`** faster end-to-end ATAC-seq (`3.58 s → 2.84 s` on `EV_N_2_2M` at `-t 8`, `−19.5%` retired instructions) and In Situ Hi-C (`15.98 s → 12.91 s` on 5M PE `SRR1658695` at `-t 12`, `−18.1%` retired instructions) with **100% SHA-256 bit-identity** across all outputs (`13/13` ATAC, `14/14` ATAC + BigWig, `15/15` Hi-C).
  - **Expanded zero-external-file built-in QC:** upgraded to **4,000 GRCh38 SNPs × 1,067 cell lines** (1,042 DepMap + 15 workhorse + 10 Ewing sarcoma lines) and a **35-taxon microbial/viral/cross-species panel** with `SV40`/`Ad5` `Immortalization_Vector` separation and shallow-chromatin `cohort-qc` hardening.

## v0.3.8

- Upgraded `genomics-{core,qc,anno}` to `0.2.1`.

## v0.3.7

- Upgraded `genomics-{core,qc,anno}` to `0.2.0` (`estimate_ref_free_contam`, expanded built-in panel).

## v0.3.6

- Upgraded `genomics-{core,qc,anno}` to `0.1.7` (`GnomadIndels` on-demand AF lookup for accessible-region indels).
- Fixed male `chrX` haploid `1N` CNV baseline, high-purity `cnLOH` detection, purity/ploidy-scaled focal `est_cn`, Hi-C short-FR mate overlap dedup & `wasp_pass` merge, PE-overlap discordant indel rejection, anchor-local homopolymer filtering, and 100% deterministic `.chromatin_qc.tsv`/`.hic_qc.tsv` outputs.
