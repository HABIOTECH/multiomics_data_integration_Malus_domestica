#!/usr/bin/env bash
#SBATCH --job-name=hsc_hisat2
#SBATCH --output=logs/03_align_%j.out
#SBATCH --error=logs/03_align_%j.err
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=100G
# ---------------------------------------------------------------------------
# Step 03 — Splice-aware alignment to the reference genome
# Builds/reuses the HISAT2 index, aligns all samples, streams SAM to sorted BAM,
# indexes BAMs, and writes HISAT2 + flagstat reports.
# Usage: bash scripts/01_upstream/03_align.sh
# ---------------------------------------------------------------------------
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${REPO_ROOT}/scripts/utils/common.sh"
load_config
check_sample_sheet
require_cmd hisat2
require_cmd hisat2-build
require_cmd samtools

[[ -s "$GENOME_FASTA" ]] || die "reference FASTA not found or empty: ${GENOME_FASTA}"

TRIM_DIR="${OUT_DIR}/02_trimmed"
BAM_DIR="${OUT_DIR}/03_aligned"
STAT_DIR="${BAM_DIR}/mapping_reports"
mkdir -p "$BAM_DIR" "$STAT_DIR" "${REPO_ROOT}/logs"

if [[ ! -f "${HISAT2_INDEX}.1.ht2" && ! -f "${HISAT2_INDEX}.1.ht2l" ]]; then
    log "Building HISAT2 index -> ${HISAT2_INDEX}"
    hisat2-build -p "$THREADS" "$GENOME_FASTA" "$HISAT2_INDEX"
else
    log "HISAT2 index found, reusing"
fi

while IFS=$'\t' read -r sample tissue genotype condition replicate fq1 fq2 _rest; do
    in1="${TRIM_DIR}/${sample}_1.trimmed.fq.gz"
    in2="${TRIM_DIR}/${sample}_2.trimmed.fq.gz"
    bam="${BAM_DIR}/${sample}.sorted.bam"

    [[ -s "$in1" ]] || die "trimmed R1 missing for ${sample}: ${in1}"
    [[ -s "$in2" ]] || die "trimmed R2 missing for ${sample}: ${in2}"

    if [[ -s "$bam" && -s "${bam}.bai" ]]; then
        log "  ${sample}: BAM + index exist, skipping"
        continue
    fi

    log "  ${sample}: aligning"
    hisat2 -p "$THREADS" \
           -x "$HISAT2_INDEX" \
           -1 "$in1" -2 "$in2" \
           --summary-file "${STAT_DIR}/${sample}_hisat2_summary.txt" \
        | samtools sort -@ "$THREADS" -o "$bam" -

    samtools index "$bam"
    samtools flagstat "$bam" > "${STAT_DIR}/${sample}.flagstat.txt"
done < <(read_samples)

log "Mapping reports written to ${STAT_DIR}"
log "Step 03 complete."
