# Changelog

All notable changes to Drongo are documented in this file.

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
