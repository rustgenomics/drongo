# Changelog

All notable changes to Drongo are documented in this file.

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
