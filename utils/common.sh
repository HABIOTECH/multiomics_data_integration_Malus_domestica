#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Shared helpers for the pipeline shell scripts.
# Sourced by other scripts; not intended to be executed directly.
# ---------------------------------------------------------------------------

log()  { printf '[%s] %s\n'          "$(date +'%Y-%m-%d %H:%M:%S')" "$*"; }
warn() { printf '[%s] WARNING: %s\n' "$(date +'%Y-%m-%d %H:%M:%S')" "$*" >&2; }
die()  { printf '[%s] ERROR: %s\n'   "$(date +'%Y-%m-%d %H:%M:%S')" "$*" >&2; exit 1; }

require_cmd() {
    command -v "$1" >/dev/null 2>&1 || die "required command not found: $1"
}

load_config() {
    local cfg="${REPO_ROOT}/config/config.sh"
    [[ -f "$cfg" ]] || die "config/config.sh not found. Copy config/config.example.sh to config/config.sh and edit it."

    # shellcheck disable=SC1090
    source "$cfg"

    : "${RAW_DIR:?RAW_DIR is not set in config.sh}"
    : "${GENOME_DIR:?GENOME_DIR is not set in config.sh}"
    : "${OUT_DIR:?OUT_DIR is not set in config.sh}"
    : "${SAMPLE_SHEET:?SAMPLE_SHEET is not set in config.sh}"

    # Honour scheduler allocations when present. Otherwise use config.sh.
    THREADS="${SLURM_CPUS_PER_TASK:-${THREADS:-4}}"

    [[ -d "$RAW_DIR" ]]    || warn "RAW_DIR does not exist yet: ${RAW_DIR}"
    [[ -d "$GENOME_DIR" ]] || warn "GENOME_DIR does not exist yet: ${GENOME_DIR}"
    mkdir -p "$OUT_DIR"
}

# Emit metadata data rows only. Extra columns are allowed; downstream scripts
# explicitly read the first seven required columns and ignore the remainder.
read_samples() {
    awk -F'\t' '$0 !~ /^#/ && $1 != "sample_id" && NF >= 7' "$SAMPLE_SHEET"
}

check_sample_sheet() {
    [[ -f "$SAMPLE_SHEET" ]] || die "sample sheet not found: ${SAMPLE_SHEET}"

    if grep -q 'FILL_ME' "$SAMPLE_SHEET"; then
        die "sample sheet still contains FILL_ME placeholders. Complete local metadata before running."
    fi

    local n dupes malformed
    n=$(read_samples | wc -l | tr -d ' ')
    [[ "$n" -gt 0 ]] || die "sample sheet has no data rows: ${SAMPLE_SHEET}"

    dupes=$(read_samples | cut -f1 | sort | uniq -d)
    [[ -z "$dupes" ]] || die "duplicate sample_id values in sample sheet: ${dupes}"

    malformed=$(read_samples | awk -F'\t' 'NF < 7 || $1=="" || $2=="" || $3=="" || $4=="" || $5=="" || $6=="" || $7=="" {print NR}')
    [[ -z "$malformed" ]] || die "sample sheet contains incomplete required fields"

    log "Sample sheet OK — ${n} samples"
}
