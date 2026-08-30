#!/usr/bin/env bash
#SBATCH --job-name=hsc_featurecounts
#SBATCH --output=logs/04_count_%j.out
#SBATCH --error=logs/04_count_%j.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
# ---------------------------------------------------------------------------
# Step 04 — Gene-level quantification with featureCounts
#
# The source annotation is GFF3. Exon Parent= fields in GFF3 commonly point to
# transcripts rather than genes, so counting exons directly with -g Parent can
# accidentally produce transcript-level counts. To remove that ambiguity, this
# script converts the GFF3 hierarchy to GTF with gffread and then counts exon
# features using the explicit GTF gene_id attribute.
#
# featureCounts is run once over all BAMs together to preserve sample order and
# produce one consistently defined genes x samples matrix for DESeq2.
#
# Usage:  bash scripts/01_upstream/04_count.sh
# ---------------------------------------------------------------------------
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${REPO_ROOT}/scripts/utils/common.sh"
load_config
check_sample_sheet

BAM_DIR="${OUT_DIR}/03_aligned"
COUNT_DIR="${OUT_DIR}/04_counts"
ANNOT_DIR="${OUT_DIR}/00_annotation"
COUNT_GTF="${ANNOT_DIR}/gene_models.gtf"
mkdir -p "$COUNT_DIR" "$ANNOT_DIR" "${REPO_ROOT}/logs"

[[ -s "$GENOME_GFF3" ]] || die "GFF3 annotation not found or empty: ${GENOME_GFF3}"
command -v gffread >/dev/null 2>&1 || \
    die "gffread is required to convert GFF3 to gene-aware GTF. Install the repository Conda environment."
command -v featureCounts >/dev/null 2>&1 || \
    die "featureCounts not found. Install the repository Conda environment."

# --- Build a gene-aware GTF -------------------------------------------------
# Rebuild whenever the source GFF3 is newer than the cached GTF.
if [[ ! -s "$COUNT_GTF" || "$GENOME_GFF3" -nt "$COUNT_GTF" ]]; then
    log "Converting GFF3 -> GTF for unambiguous gene-level counting"
    gffread "$GENOME_GFF3" -T -o "$COUNT_GTF"
fi

# Fail loudly unless exon records carry an explicit gene_id after conversion.
if ! awk -F'\t' '
    $3 == "exon" && $9 ~ /gene_id "[^"]+"/ { found=1; exit }
    END { exit(found ? 0 : 1) }
' "$COUNT_GTF"; then
    die "Converted GTF has no exon records with gene_id; refusing to risk transcript-level counting."
fi

n_gene_ids=$(grep -o 'gene_id "[^"]*"' "$COUNT_GTF" | sort -u | wc -l | tr -d ' ')
log "Validated counting annotation: ${n_gene_ids} unique gene_id values"

# --- Collect BAMs in sample-sheet order ------------------------------------
bams=()
samples=()
while IFS=$'\t' read -r sample _ _ _ _ _ _ _rest; do
    bam="${BAM_DIR}/${sample}.sorted.bam"
    if [[ ! -s "$bam" ]]; then
        die "BAM missing for ${sample}: ${bam}. Run 03_align.sh before quantification."
    fi
    bams+=("$bam")
    samples+=("$sample")
done < <(read_samples)

[[ ${#bams[@]} -gt 0 ]] || die "no BAM files found in ${BAM_DIR}"

expected_samples=$(read_samples | wc -l | tr -d ' ')
[[ ${#bams[@]} -eq "$expected_samples" ]] || \
    die "sample-count mismatch: metadata has ${expected_samples}, but ${#bams[@]} BAMs were collected"

log "Quantifying ${#bams[@]} samples with featureCounts at gene level"

raw_out="${COUNT_DIR}/featurecounts_raw.txt"

# shellcheck disable=SC2086
featureCounts \
    -T "$THREADS" \
    -t "${COUNT_FEATURE:-exon}" \
    -g "${COUNT_ATTRIBUTE:-gene_id}" \
    $COUNT_PAIRED_OPTS \
    -a "$COUNT_GTF" \
    -o "$raw_out" \
    "${bams[@]}"

# --- Build the clean matrix -------------------------------------------------
matrix="${COUNT_DIR}/counts_matrix.tsv"
{
    printf 'gene_id'
    printf '\t%s' "${samples[@]}"
    printf '\n'
    # Skip the featureCounts command line (line 1) and header (line 2);
    # keep column 1 (Geneid) and columns 7+ (per-BAM counts).
    awk 'NR > 2 { printf "%s", $1; for (i = 7; i <= NF; i++) printf "\t%s", $i; printf "\n" }' "$raw_out"
} > "$matrix"

log "Counts matrix: ${matrix}"
log "Assignment summary: ${raw_out}.summary"
log "Step 04 complete. Proceed to scripts/02_transcriptomics/."
