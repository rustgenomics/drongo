#!/usr/bin/env bash
# Reference calibration script for Drongo peak-caller-free `Signal_QC_Status`.
#
# Benchmarks `drongo profile` on curated public ENCODE FASTQs from `s3://encode-public`
# spanning gold-standard PASS libraries vs. audited low-signal / low-NSC-RSC / bottlenecked
# ChIP-seq, ATAC-seq, and flat Input controls, plus matched Target-vs-Input `drongo compare`.
#
# Disk footprint:
#   - Default subsampled mode (`MAX_READS=3000000`): `< 2 GB` temporary disk (fast ~3-5 min).
#   - Full-depth mode (`MAX_READS=0`): `~20-40 GB` peak temporary disk (downloads full FASTQs
#     from `s3://encode-public`, deleting each sample's FASTQs right after profiling).
#
# Prerequisites:
#   - `drongo` release binary on PATH (or set DRONGO_BIN=/path/to/drongo)
#   - GRCh38 `.didx` index (set DIDX=/path/to/drongo_grch38_v49.didx)
#   - `aws` CLI (unsigned `--no-sign-request` reads from `s3://encode-public`) or `curl` + `gzcat`/`zcat`
#
# Usage:
#   DIDX=refs/drongo_grch38_v49.didx ./scripts/calibrate_signal_qc_encode.sh /tmp/drongo_encode_cal
#   MAX_READS=0 DIDX=refs/drongo_grch38_v49.didx ./scripts/calibrate_signal_qc_encode.sh /tmp/drongo_encode_full

set -euo pipefail

DRONGO_BIN="${DRONGO_BIN:-drongo}"
DIDX="${DIDX:-refs/drongo_grch38_v49.didx}"
OUT_DIR="${1:-/tmp/drongo_encode_cal}"
THREADS="${THREADS:-8}"
MAX_READS="${MAX_READS:-3000000}"

if ! command -v "$DRONGO_BIN" >/dev/null 2>&1 && [[ ! -x "$DRONGO_BIN" ]]; then
  echo "ERROR: drongo binary not found on PATH or not executable at $DRONGO_BIN" >&2
  exit 1
fi
if [[ ! -f "$DIDX" ]]; then
  echo "ERROR: .didx index not found at $DIDX (pass DIDX=/path/to/index.didx)" >&2
  exit 1
fi

GZCAT_CMD="zcat"
if command -v gzcat >/dev/null 2>&1; then
  GZCAT_CMD="gzcat"
fi

fetch_fastq() {
  local s3_uri="$1"
  local dest="$2"
  if [[ "$MAX_READS" -gt 0 ]]; then
    local nlines=$((MAX_READS * 4))
    local https_url="${s3_uri/s3:\/\/encode-public\//https://encode-public.s3.amazonaws.com/}"
    (curl -sL --fail "$https_url" | "$GZCAT_CMD" 2>/dev/null || true) | head -n "$nlines" | gzip -1 > "$dest"
  else
    aws s3 cp --no-sign-request "$s3_uri" "$dest"
  fi
  if [[ "$("$GZCAT_CMD" "$dest" 2>/dev/null | head -n 4 | wc -l)" -lt 4 ]]; then
    rm -f "$dest"
    echo "ERROR: fetched FASTQ is empty or truncated (< 4 lines): ${dest}" >&2
    exit 1
  fi
}

mkdir -p "$OUT_DIR/fastq" "$OUT_DIR/out"

# Curated ENCODE accessions (`label|assay|expected_status|s3_r1|s3_r2_or_empty`):
# - PASS ATAC-seq: GM12878 ENCSR095QNB (ENCFF411MVZ / ENCFF736ZWY, PE)
# - PASS narrow TF ChIP-seq: K562 CTCF ENCSR000EGM (ENCFF000YLW, SE)
# - PASS broad histone ChIP-seq: K562 H3K27me3 ENCSR000AKQ (ENCFF000BXN, SE)
# - PASS promoter histone ChIP-seq: K562 H3K4me3 ENCSR000AKU (ENCFF000BYI, SE)
# - FAIL flat Input control (scored as chip to verify FAIL_FLAT_BACKGROUND): K562 Input ENCSR000AKY (ENCFF000BWK, SE)
# - Control_Exempt declared Input control: K562 Input ENCSR000AKY with `--assay input`
# - FAIL aneuploid cancer Input control: MCF-7 Input ENCSR712GVO (ENCFF932QQJ / ENCFF846JYH, PE)
# - FAIL low-TSS/FRiP ATAC-seq: T-cell ENCSR032MEH (ENCFF258NUF / ENCFF335UQW, PE)
# - FAIL low-NSC/concordance ChIP-seq: K562 NR4A1 ENCSR000DJW (ENCFF000ZVE, SE)
# - FAIL bottlenecked ChIP-seq: WTC11 GRHL2 ENCSR744RAS (ENCFF626ZFO / ENCFF042XLI, PE)
SAMPLES=(
  "GM12878_ATAC_PASS|atac|PASS|s3://encode-public/2020/05/18/5de75828-95ec-4745-896c-66141d762dda/ENCFF411MVZ.fastq.gz|s3://encode-public/2020/05/18/9db907b8-6060-4817-a50f-389a6e7573d1/ENCFF736ZWY.fastq.gz"
  "K562_CTCF_ChIP_PASS|chip|PASS|s3://encode-public/2012/07/01/4aeb3201-cf88-416b-b09a-4a4273117869/ENCFF000YLW.fastq.gz|"
  "K562_H3K27me3_Broad_PASS|chip|PASS|s3://encode-public/2010/11/16/bab9b8ab-c01d-4a2d-a2c4-d6dba68a4ff5/ENCFF000BXN.fastq.gz|"
  "K562_H3K4me3_Prom_PASS|chip|PASS|s3://encode-public/2010/11/16/0bbf5b84-6775-4f17-aa13-f3e201b3fc70/ENCFF000BYI.fastq.gz|"
  "K562_Input_Flat_FAIL|chip|FAIL_FLAT_BACKGROUND|s3://encode-public/2010/11/16/804c0801-07f2-4ae9-92e0-5f3c93e693bb/ENCFF000BWK.fastq.gz|"
  "K562_Input_Declared|input|Control_Exempt|s3://encode-public/2010/11/16/804c0801-07f2-4ae9-92e0-5f3c93e693bb/ENCFF000BWK.fastq.gz|"
  "MCF7_Input_Aneuploid_FAIL|chip|FAIL_FLAT_BACKGROUND|s3://encode-public/2020/09/04/e1da254b-437e-460a-9151-ee01e5ec6461/ENCFF932QQJ.fastq.gz|s3://encode-public/2020/09/04/2831db22-a90f-4edd-8320-57a51a04fba1/ENCFF846JYH.fastq.gz"
  "Tcell_ATAC_LowTSS_FAIL|atac|FAIL_FLAT_BACKGROUND|s3://encode-public/2021/07/14/a8200e4b-c151-4699-9447-e8100088de4a/ENCFF258NUF.fastq.gz|s3://encode-public/2021/07/14/3b064b2b-39f2-4f4b-9413-bb3310ebc451/ENCFF335UQW.fastq.gz"
  "K562_NR4A1_ChIP_LowConc|chip|FAIL_FLAT_BACKGROUND|s3://encode-public/2011/01/27/fda60e80-6676-4156-9a8a-2d22f27a0612/ENCFF000ZVE.fastq.gz|"
  "WTC11_GRHL2_ChIP_Btl|chip|FAIL_FLAT_BACKGROUND|s3://encode-public/2021/12/18/7d072ae0-a5f4-4cb8-b201-ae6823b5ba00/ENCFF626ZFO.fastq.gz|s3://encode-public/2021/12/18/903e8997-aad2-4691-9259-1c53fdb8a987/ENCFF042XLI.fastq.gz"
)

SUMMARY="$OUT_DIR/calibration_summary.tsv"
printf "Label\tAssay\tExpected\tObserved\tTop500_SNR\tDetrended_JSD\tChIP_NSC\tChIP_RSC\tTop500_Promoter_Frac\tTSS_Enrichment\n" > "$SUMMARY"

for entry in "${SAMPLES[@]}"; do
  IFS='|' read -r label assay expected s3_r1 s3_r2 <<< "$entry"
  r1_local="$OUT_DIR/fastq/${label}_R1.fastq.gz"
  echo "==> Fetching $label ($assay, MAX_READS=$MAX_READS)..."
  fetch_fastq "$s3_r1" "$r1_local"

  args=(-x "$DIDX" -1 "$r1_local" -o "$OUT_DIR/out/$label" --assay "$assay" -t "$THREADS" --no-qc)
  if [[ -n "$s3_r2" ]]; then
    r2_local="$OUT_DIR/fastq/${label}_R2.fastq.gz"
    fetch_fastq "$s3_r2" "$r2_local"
    args+=(-2 "$r2_local")
  fi

  echo "==> Profiling $label..."
  "$DRONGO_BIN" profile "${args[@]}"

  cqc="$OUT_DIR/out/${label}.chromatin_qc.tsv"
  get_metric() { awk -F'\t' -v k="$1" '$1==k {print $2; exit}' "$cqc"; }
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "$label" "$assay" "$expected" \
    "$(get_metric Signal_QC_Status)" \
    "$(get_metric Top500_SNR)" \
    "$(get_metric Detrended_JSD)" \
    "$(get_metric ChIP_NSC)" \
    "$(get_metric ChIP_RSC)" \
    "$(get_metric Top500_Promoter_Frac)" \
    "$(get_metric TSS_Enrichment)" >> "$SUMMARY"

  rm -f "$r1_local" "${OUT_DIR}/fastq/${label}_R2.fastq.gz"
done

# Demonstrate paired Target-vs-Input `drongo compare` IgG/Input equivalence check
if [[ -f "$OUT_DIR/out/K562_CTCF_ChIP_PASS.chromatin_qc.tsv" && -f "$OUT_DIR/out/K562_Input_Declared.chromatin_qc.tsv" ]]; then
  echo "==> Running drongo compare (K562 CTCF vs K562 Input)..."
  "$DRONGO_BIN" compare \
    --case "$OUT_DIR/out/K562_CTCF_ChIP_PASS" \
    --control "$OUT_DIR/out/K562_Input_Declared" \
    -o "$OUT_DIR/out/K562_CTCF_vs_Input"
fi

echo "==> Calibration summary written to $SUMMARY:"
cat "$SUMMARY"
