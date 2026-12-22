#!/usr/bin/env bash
set -Eeuo pipefail
export LC_ALL=C

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD_TABLE="$SCRIPT_DIR/build_allele_cnv_pav_table.py"
BUILD_W_GFA="$SCRIPT_DIR/build_gene_views.py"
PYTHON="${PYTHON:-python3}"

COMPONENT_TABLE=""
SAMPLES_FILE=""
GFF_DIR=""
GENE_ID_MAP=""
OUTDIR=""
SEED=1
FORCE=0

usage() {
    cat <<'EOF'
Usage:
  pggt-module5 \
    --component-table FILE \
    --samples-file species_list.txt \
    --gff-dir DIR \
    --output-dir DIR [options]

Required:
      --component-table FILE   Module-4 singleton orthogroup table
      --samples-file FILE      One-column sample list; first sample is reference
      --gff-dir DIR            Per-sample GFF/GFF3 directory
  -o, --output-dir DIR         Module-5 output directory

Options:
      --representative-seed N  Reproducible random seed (default: 1)
      --gene-id-map FILE       Required module-3 original/output ID mapping with decisions
      --force                  Replace individual output files
  -h, --help                   Show help
EOF
}

die() {
    echo "ERROR: $*" >&2
    exit 1
}

need_value() {
    (( $# >= 2 )) || die "missing value for option: $1"
}

while (( $# > 0 )); do
    case "$1" in
        --component-table)
            need_value "$@"; COMPONENT_TABLE="$2"; shift 2 ;;
        --samples-file)
            need_value "$@"; SAMPLES_FILE="$2"; shift 2 ;;
        --gff-dir)
            need_value "$@"; GFF_DIR="$2"; shift 2 ;;
        --gene-id-map)
            need_value "$@"; GENE_ID_MAP="$2"; shift 2 ;;
        -o|--output-dir)
            need_value "$@"; OUTDIR="$2"; shift 2 ;;
        --representative-seed)
            need_value "$@"; SEED="$2"; shift 2 ;;
        --force)
            FORCE=1; shift ;;
        -h|--help)
            usage; exit 0 ;;
        *)
            die "unknown option: $1" ;;
    esac
done

for name in COMPONENT_TABLE SAMPLES_FILE GFF_DIR GENE_ID_MAP OUTDIR; do
    [[ -n "${!name}" ]] || die "missing required option: $name"
done
[[ -s "$COMPONENT_TABLE" ]] || die "component table is missing or empty"
[[ -s "$SAMPLES_FILE" ]] || die "sample list is missing or empty"
[[ -d "$GFF_DIR" ]] || die "GFF directory does not exist"
[[ -z "$GENE_ID_MAP" || -s "$GENE_ID_MAP" ]] ||
    die "gene ID mapping is missing or empty"
[[ "$SEED" =~ ^-?[0-9]+$ ]] ||
    die "--representative-seed must be an integer"
command -v "$PYTHON" >/dev/null 2>&1 || die "Python not found: $PYTHON"
for script in "$BUILD_TABLE" "$BUILD_W_GFA"; do
    [[ -s "$script" ]] || die "module script is missing: $script"
done

TABLE="$OUTDIR/allele_CNV_PAV_component_table.txt"
SELECTION="$OUTDIR/representative_gene_selection.tsv"
W_DIR="$OUTDIR/W_gfa"
COMBINED_GFA="$W_DIR/allele_CNV_PAV.W.gfa"
mkdir -p "$OUTDIR" "$W_DIR"

FORCE_ARG=""
if (( FORCE == 1 )); then
    FORCE_ARG="--force"
fi
GENE_MAP_ARGS=()
if [[ -n "$GENE_ID_MAP" ]]; then
    GENE_MAP_ARGS=(--gene-id-map "$GENE_ID_MAP")
fi

"$PYTHON" "$BUILD_TABLE" \
    --component-table "$COMPONENT_TABLE" \
    --samples-file "$SAMPLES_FILE" \
    --output "$TABLE" \
    --selection-log "$SELECTION" \
    --seed "$SEED" \
    ${FORCE_ARG:+"$FORCE_ARG"}

"$PYTHON" "$BUILD_W_GFA" \
    --component-table "$TABLE" \
    --samples-file "$SAMPLES_FILE" \
    --gff-dir "$GFF_DIR" \
    --outdir "$OUTDIR" \
    --seed "$SEED" \
    ${GENE_MAP_ARGS[@]+"${GENE_MAP_ARGS[@]}"} \
    ${FORCE_ARG:+"$FORCE_ARG"}

[[ -s "$TABLE" ]] || die "compact component table was not created"
[[ -f "$COMBINED_GFA" ]] || die "combined W-only GFA was not created"
awk -F '\t' '
    NF < 7 || $1 != "W" {bad++}
    END {exit bad ? 1 : 0}
' "$COMBINED_GFA" || die "combined GFA contains invalid or non-W records"

{
    printf 'key\tvalue\n'
    printf 'workflow\tallele_CNV_PAV_module\n'
    printf 'workflow_version\t3\n'
    printf 'reference_sample\t%s\n' "$(awk 'NF{print $1; exit}' "$SAMPLES_FILE")"
    printf 'representative_seed\t%s\n' "$SEED"
    printf 'gene_id_map\t%s\n' "${GENE_ID_MAP:-NA}"
    printf 'component_table\t%s\n' "$COMPONENT_TABLE"
    # These artifacts may be moved atomically by the top-level workflow, so
    # record stable paths relative to the module output directory.
    printf 'compact_table\t%s\n' 'allele_CNV_PAV_component_table.txt'
    printf 'copy_number_table\tPAV_CNV.copy_number.tsv\n'
    printf 'all_genes_W_gfa\tW_gfa/all_genes/all_genes.W.gfa\n'
    printf 'protein_coding_W_gfa\tW_gfa/protein_coding/protein_coding.W.gfa\n'
    printf 'combined_W_gfa\t%s\n' 'W_gfa/allele_CNV_PAV.W.gfa'
} > "$OUTDIR/module5_metadata.tsv"

mapfile -t EXPORT_SAMPLES < <(awk 'NF {print $1}' "$SAMPLES_FILE")
"$PYTHON" "$SCRIPT_DIR/../../validate_gene_exports.py" \
    --module 5 --directory "$OUTDIR" --samples "${EXPORT_SAMPLES[@]}" --write-manifest

echo "Module 5 completed: $OUTDIR"
echo "Compact table: $TABLE"
echo "Combined W-only GFA: $COMBINED_GFA"
