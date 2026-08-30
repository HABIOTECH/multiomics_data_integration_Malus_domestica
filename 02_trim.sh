#!/usr/bin/env bash
#SBATCH --job-name=hsc_fastp
#SBATCH --output=logs/02_trim_%j.out
#SBATCH --error=logs/02_trim_%j.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
# ---------------------------------------------------------------------------
# Step 02 — Adapter and quality trimming with fastp
# Every sample receives the same configured parameters. Sample-specific changes
# should be documented rather than silently hard-coded.
# Usage: bash scripts/01_upstream/02_trim.sh
# ---------------------------------------------------------------------------
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${REPO_ROOT}/scripts/utils/common.sh"
load_config
check_sample_sheet
require_cmd fastp

TRIM_DIR="${OUT_DIR}/02_trimmed"
REPORT_DIR="${TRIM_DIR}/reports"
mkdir -p "$TRIM_DIR" "$REPORT_DIR" "${REPO_ROOT}/logs"

log "Trimming with fastp -> ${TRIM_DIR}"

while IFS=$'\t' read -r sample tissue genotype condition replicate fq1 fq2 _rest; do
    in1="${RAW_DIR}/${fq1}"
    in2="${RAW_DIR}/${fq2}"
    out1="${TRIM_DIR}/${sample}_1.trimmed.fq.gz"
    out2="${TRIM_DIR}/${sample}_2.trimmed.fq.gz"

    [[ -s "$in1" ]] || die "missing R1 for ${sample}: ${in1}"
    [[ -s "$in2" ]] || die "missing R2 for ${sample}: ${in2}"

    if [[ -s "$out1" && -s "$out2" ]]; then
        log "  ${sample}: already trimmed, skipping"
        continue
    fi

    log "  ${sample}"
    fastp \
        -i "$in1"  -I "$in2" \
        -o "$out1" -O "$out2" \
        --adapter_sequence    "$ADAPTER_R1" \
        --adapter_sequence_r2 "$ADAPTER_R2" \
        --trim_poly_g \
        --cut_front --cut_tail \
        --trim_front1 "$TRIM_FRONT" --trim_front2 "$TRIM_FRONT" \
        --trim_tail1  "$TRIM_TAIL"  --trim_tail2  "$TRIM_TAIL" \
        --cut_window_size  "$CUT_WINDOW_SIZE" \
        --cut_mean_quality "$CUT_MEAN_QUALITY" \
        --length_required  "$MIN_READ_LENGTH" \
        --thread "$THREADS" \
        --html "${REPORT_DIR}/${sample}_fastp.html" \
        --json "${REPORT_DIR}/${sample}_fastp.json"
done < <(read_samples)

if command -v multiqc >/dev/null 2>&1; then
    multiqc --force --outdir "$REPORT_DIR" "$REPORT_DIR"
fi

log "Step 02 complete."
