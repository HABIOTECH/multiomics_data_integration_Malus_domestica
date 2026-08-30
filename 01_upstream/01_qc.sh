#!/usr/bin/env bash
#SBATCH --job-name=hsc_fastqc
#SBATCH --output=logs/01_qc_%j.out
#SBATCH --error=logs/01_qc_%j.err
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
# ---------------------------------------------------------------------------
# Step 01 — Raw read quality control
# Runs FastQC on every FASTQ in the sample sheet and aggregates with MultiQC.
# Usage: bash scripts/01_upstream/01_qc.sh
#        sbatch scripts/01_upstream/01_qc.sh
# ---------------------------------------------------------------------------
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${REPO_ROOT}/scripts/utils/common.sh"
load_config
check_sample_sheet
require_cmd fastqc

QC_DIR="${OUT_DIR}/01_qc/raw"
mkdir -p "$QC_DIR" "${REPO_ROOT}/logs"

log "FastQC on raw reads -> ${QC_DIR}"

while IFS=$'\t' read -r sample tissue genotype condition replicate fq1 fq2 _rest; do
    for fq in "$fq1" "$fq2"; do
        path="${RAW_DIR}/${fq}"
        [[ -s "$path" ]] || die "missing FASTQ for ${sample}: ${path}"
        log "  ${sample}: ${fq}"
        fastqc --threads "$THREADS" --outdir "$QC_DIR" "$path"
    done
done < <(read_samples)

if command -v multiqc >/dev/null 2>&1; then
    log "Aggregating with MultiQC"
    multiqc --force --outdir "$QC_DIR" "$QC_DIR"
else
    warn "multiqc not found — FastQC reports were generated but aggregation was skipped"
fi

log "Step 01 complete."
