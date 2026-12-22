#!/usr/bin/env bash
set -Eeuo pipefail
export LC_ALL=C

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PYTHON="${PYTHON:-python3}"

GENE_ID_MAP=""
SAMPLES_FILE=""
GFF_DIR=""
OUTPUT_DIR=""
PARALLEL_JOBS=1
FORCE=0

usage() {
    cat <<'EOF'
Usage: run_coding_gene_gff_module.sh \
  --gene-id-map FILE --samples-file FILE --gff-dir DIR --output-dir DIR \
  [--parallel-jobs N] [--force]

Export complete all-gene and PASS-only GFF3 models. Noncoding gene IDs use ng;
PASS IDs and source row order are preserved. Full mapping coverage is required.
EOF
}

need_value() {
    (( $# >= 2 )) || { echo "ERROR: missing value for $1" >&2; exit 1; }
}

while (( $# > 0 )); do
    case "$1" in
        --gene-id-map) need_value "$@"; GENE_ID_MAP="$2"; shift 2 ;;
        --samples-file) need_value "$@"; SAMPLES_FILE="$2"; shift 2 ;;
        --gff-dir) need_value "$@"; GFF_DIR="$2"; shift 2 ;;
        --output-dir) need_value "$@"; OUTPUT_DIR="$2"; shift 2 ;;
        --parallel-jobs) need_value "$@"; PARALLEL_JOBS="$2"; shift 2 ;;
        --force) FORCE=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *) echo "ERROR: unknown option: $1" >&2; exit 1 ;;
    esac
done

for value in GENE_ID_MAP SAMPLES_FILE GFF_DIR OUTPUT_DIR; do
    [[ -n "${!value}" ]] || { echo "ERROR: missing $value" >&2; exit 1; }
done
[[ -s "$GENE_ID_MAP" ]] || { echo "ERROR: empty gene ID map" >&2; exit 1; }
[[ -s "$SAMPLES_FILE" ]] || { echo "ERROR: empty sample list" >&2; exit 1; }
[[ -d "$GFF_DIR" ]] || { echo "ERROR: GFF directory not found" >&2; exit 1; }
[[ "$PARALLEL_JOBS" =~ ^[1-9][0-9]*$ ]] || {
    echo "ERROR: --parallel-jobs must be a positive integer" >&2
    exit 1
}

args=(
    --gene-id-map "$GENE_ID_MAP"
    --samples-file "$SAMPLES_FILE"
    --gff-dir "$GFF_DIR"
    --output-dir "$OUTPUT_DIR"
    --parallel-jobs "$PARALLEL_JOBS"
)
if (( FORCE == 1 )); then
    args+=(--force)
fi

exec "$PYTHON" "$SCRIPT_DIR/extract_coding_gene_gff.py" "${args[@]}"
