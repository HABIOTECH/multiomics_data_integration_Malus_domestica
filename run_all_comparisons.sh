#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Run metabolomics analysis across every tissue x genotype group represented in
# config/samples.tsv. Missing peak tables are fatal here; use run_comparison.R
# directly for intentional single-contrast work.
# ---------------------------------------------------------------------------
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${REPO_ROOT}/scripts/utils/common.sh"
load_config
check_sample_sheet
require_cmd Rscript

META_DIR="${META_DIR:-${REPO_ROOT}/data/metabolomics}"
RESULT_DIR="${OUT_DIR}/07_metabolomics"
mkdir -p "$RESULT_DIR"

mapfile -t groups < <(read_samples | awk -F'\t' '{print $2"_"$3}' | sort -u)
[[ ${#groups[@]} -gt 0 ]] || die "no tissue x genotype groups found in sample sheet"

log "Metabolomics contrasts to run:"
printf '  %s\n' "${groups[@]}"

for group in "${groups[@]}"; do
    contrast="${group}_AF_vs_BF"
    peak_table="${META_DIR}/${group}_peak_table.csv"
    [[ -s "$peak_table" ]] || die "peak table missing for ${group}: ${peak_table}"

    log "Running ${contrast}"
    Rscript "${REPO_ROOT}/scripts/03_metabolomics/run_comparison.R" \
        --data "$peak_table" \
        --contrast "$contrast" \
        --outdir "${RESULT_DIR}/${group}"
done

log "Per-contrast analyses complete. Running cross-contrast overview."
overview_args=(
    --results "$RESULT_DIR"
    --outdir "${RESULT_DIR}/_global"
)

# Optional all-sample intensity matrix for the global PCA.
if [[ -n "${GLOBAL_META_MATRIX:-}" ]]; then
    [[ -s "$GLOBAL_META_MATRIX" ]] || die "GLOBAL_META_MATRIX not found: ${GLOBAL_META_MATRIX}"
    overview_args+=(--matrix "$GLOBAL_META_MATRIX" --metadata "$SAMPLE_SHEET")
fi

Rscript "${REPO_ROOT}/scripts/03_metabolomics/global_overview.R" "${overview_args[@]}"
log "Metabolomics module complete."
