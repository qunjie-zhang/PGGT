#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PGGT_ROOT=$(cd "$SCRIPT_DIR/../.." && pwd)
ARTIFACT_LIB="$PGGT_ROOT/lib/artifacts.sh"
MINIPROT_CACHE_LIB="$PGGT_ROOT/lib/miniprot_cache.sh"
for library in "$ARTIFACT_LIB" "$MINIPROT_CACHE_LIB"; do
    [[ -s "$library" ]] || {
        echo "ERROR: PGGT library is missing: $library" >&2
        exit 1
    }
done
source "$ARTIFACT_LIB"
source "$MINIPROT_CACHE_LIB"
PGGT_CACHE_DIR="${PGGT_CACHE_DIR:-$HOME/.cache/pggt}"

PREPARE="$SCRIPT_DIR/prepare_singleton_cnv_input.py"
SPLIT_QUERIES="$SCRIPT_DIR/prepare_singleton_miniprot_queries_v4.py"
JOINT_BUILDER="$SCRIPT_DIR/build_singleton_joint_evidence_v4.py"
GROUP_BUILDER="$SCRIPT_DIR/build_singleton_orthogroup_table_v3.py"
ANNOTATOR="$SCRIPT_DIR/annotate_singleton_orthogroup_v4.py"

INPUT_TABLE=""
PROTEIN_FASTA=""
STRUCTURE=""
PFAM_SCORES=""
GENE_ID_MAP=""
GENOME_DIR=""
SAMPLES_TEXT=""
OUTDIR=""
SAMPLES=()
declare -A GENOME=()
declare -A MINIPROT_INDEX=()
PYTHON="${PYTHON:-python3}"
MINIPROT="${MINIPROT:-miniprot}"

THREADS=""
PARALLEL_JOBS=1
MIN_PIDENT=85
MIN_MIN_COV=0.70
MIN_LENGTH_RATIO=0.50
BEST_SCORE_RATIO=0.90
MIN_GENE_OVERLAP=0.50
MAX_FRAMESHIFTS=0
MAX_STOP_CODONS=0
MINIPROT_SECONDARY=50
FORCE=0

usage() {
    cat >&2 <<'EOF'
Usage:
  run_singleton_orthogroup_miniprot_pfam_v5.sh \
      --component-table FILE \
      --protein-fasta FILE \
      --structure FILE \
      --pfam-scores FILE \
      --gene-id-map FILE \
      --genome-dir DIR \
      --samples "S1 S2 ..." \
      --output-dir DIR \
      --threads N [options]

Required:
      --component-table FILE       Singleton-filtered component table
      --protein-fasta FILE         All-sample longest-protein FASTA
      --structure FILE             All-sample gene structure table
      --pfam-scores FILE           Singleton Pfam score table
      --gene-id-map FILE           Module-3 original/output gene ID mapping
      --genome-dir DIR             Genome directory; canonical SAMPLE.fa
                                    names are preferred
      --samples LIST               Quoted, space/comma-separated samples
  -o, --output-dir DIR             Output directory
  -t, --threads N                 Total CPU cores

Options:
  -j, --parallel-jobs N           Concurrent miniprot target-genome mappings
                                  (default: 1; maximum: sample count)
      --min-pident F              Minimum identity percent (default: 85)
      --min-min-cov F             Minimum protein coverage (default: 0.70)
      --min-length-ratio F        Minimum protein length ratio (default: 0.50)
      --best-score-ratio F        Reciprocal near-best ratio (default: 0.90)
      --min-gene-overlap F        Legacy exact-pair Miniprot/gene overlap
                                  (default: 0.50). Miniprot-copy-set gene
                                  projection always requires only >=1 bp.
      --max-frameshifts N         Allowed miniprot frameshifts (default: 0)
      --max-stop-codons N         Allowed in-frame stops (default: 0)
      --miniprot-secondary N      Secondary alignments considered (default: 50)
      --force                     Allow replacement of individual final files
  -h, --help                      Show help

Every singleton retained in --component-table is evaluated by cross-sample
miniprot. Singleton re-clustering uses only Miniprot evidence.
EOF
}

die() { echo "ERROR: $*" >&2; exit 1; }
log() { echo "[$(date '+%F %T')] $*"; }

while [[ $# -gt 0 ]]; do
    case "$1" in
        --component-table) INPUT_TABLE="${2:-}"; shift 2 ;;
        --protein-fasta) PROTEIN_FASTA="${2:-}"; shift 2 ;;
        --structure) STRUCTURE="${2:-}"; shift 2 ;;
        --pfam-scores) PFAM_SCORES="${2:-}"; shift 2 ;;
        --gene-id-map) GENE_ID_MAP="${2:-}"; shift 2 ;;
        --genome-dir) GENOME_DIR="${2:-}"; shift 2 ;;
        --samples) SAMPLES_TEXT="${2:-}"; shift 2 ;;
        -o|--output-dir) OUTDIR="${2:-}"; shift 2 ;;
        -t|--threads) THREADS="${2:-}"; shift 2 ;;
        -j|--parallel-jobs) PARALLEL_JOBS="${2:-}"; shift 2 ;;
        --min-pident) MIN_PIDENT="${2:-}"; shift 2 ;;
        --min-min-cov) MIN_MIN_COV="${2:-}"; shift 2 ;;
        --min-length-ratio) MIN_LENGTH_RATIO="${2:-}"; shift 2 ;;
        --best-score-ratio) BEST_SCORE_RATIO="${2:-}"; shift 2 ;;
        --min-gene-overlap) MIN_GENE_OVERLAP="${2:-}"; shift 2 ;;
        --max-frameshifts) MAX_FRAMESHIFTS="${2:-}"; shift 2 ;;
        --max-stop-codons) MAX_STOP_CODONS="${2:-}"; shift 2 ;;
        --miniprot-secondary) MINIPROT_SECONDARY="${2:-}"; shift 2 ;;
        --force) FORCE=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *) die "unknown option: $1" ;;
    esac
done

for name in INPUT_TABLE PROTEIN_FASTA STRUCTURE PFAM_SCORES GENE_ID_MAP \
    GENOME_DIR SAMPLES_TEXT OUTDIR THREADS
do
    [[ -n "${!name}" ]] || die "missing required option: $name"
done
SAMPLES_TEXT="${SAMPLES_TEXT//,/ }"
read -r -a SAMPLES <<< "$SAMPLES_TEXT"
(( ${#SAMPLES[@]} >= 2 )) || die "--samples must contain at least two samples"
declare -A SEEN_SAMPLE=()
for sample in "${SAMPLES[@]}"; do
    [[ "$sample" =~ ^[A-Za-z0-9_.-]+$ ]] ||
        die "invalid sample name (allowed: A-Z a-z 0-9 _ . -): $sample"
    [[ -z "${SEEN_SAMPLE[$sample]+x}" ]] || die "duplicate sample: $sample"
    SEEN_SAMPLE[$sample]=1
done

[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "--threads must be a positive integer"
for value in "$PARALLEL_JOBS" "$MAX_FRAMESHIFTS" "$MAX_STOP_CODONS" \
    "$MINIPROT_SECONDARY"
do
    [[ "$value" =~ ^[0-9]+$ ]] || die "integer option has invalid value: $value"
done
(( PARALLEL_JOBS >= 1 )) ||
    die "--parallel-jobs must be a positive integer"
(( PARALLEL_JOBS <= THREADS )) ||
    die "--parallel-jobs cannot exceed total threads"
(( PARALLEL_JOBS <= ${#SAMPLES[@]} )) ||
    die "--parallel-jobs cannot exceed the number of target genomes"
THREADS_PER_MINIPROT=$((THREADS / PARALLEL_JOBS))
for value in "$MIN_PIDENT" "$MIN_MIN_COV" "$MIN_LENGTH_RATIO" \
    "$BEST_SCORE_RATIO" "$MIN_GENE_OVERLAP"
do
    awk -v value="$value" 'BEGIN {
        exit !(value ~ /^([0-9]+([.][0-9]*)?|[.][0-9]+)$/)
    }' || die "numeric option has invalid value: $value"
done

for path in "$INPUT_TABLE" "$PROTEIN_FASTA" "$STRUCTURE" \
    "$PFAM_SCORES" "$GENE_ID_MAP" "$PREPARE" "$SPLIT_QUERIES" \
    "$JOINT_BUILDER" "$GROUP_BUILDER" "$ANNOTATOR"
do
    [[ -f "$path" ]] || die "required input/script missing: $path"
done
[[ -d "$GENOME_DIR" ]] || die "genome directory missing: $GENOME_DIR"
find_genome() {
    local sample="$1"
    local candidate
    for candidate in \
        "$GENOME_DIR/$sample.fa" \
        "$GENOME_DIR/$sample.fasta" \
        "$GENOME_DIR/$sample.fna" \
        "$GENOME_DIR/$sample.fas"
    do
        if [[ -s "$candidate" ]]; then
            printf '%s\n' "$candidate"
            return 0
        fi
    done
    return 1
}
for sample in "${SAMPLES[@]}"; do
    GENOME[$sample]="$(find_genome "$sample")" ||
        die "genome missing for $sample in $GENOME_DIR"
done
command -v "$PYTHON" >/dev/null 2>&1 || die "Python not found: $PYTHON"
[[ -x "$MINIPROT" ]] || command -v "$MINIPROT" >/dev/null 2>&1 ||
    die "miniprot not found: $MINIPROT"

FINAL_TABLE="$OUTDIR/04.orthogroup/singleton_orthogroup_component_table.txt"
FINAL_GROUPS="$OUTDIR/04.orthogroup/singleton_orthogroups.tsv"
FINAL_EXTENDED="$OUTDIR/04.orthogroup/singleton_orthogroups_with_miniprot.tsv"
FINAL_METADATA="$OUTDIR/run_metadata.tsv"
if [[ "$FORCE" != "1" ]]; then
    for path in "$FINAL_TABLE" "$FINAL_GROUPS" "$FINAL_EXTENDED" "$FINAL_METADATA"; do
        [[ ! -e "$path" ]] || die "V5 output exists; add --force: $path"
    done
fi

RUN_TAG="${SLURM_JOB_ID:-local}.$$"
WORK="$OUTDIR/.work.$RUN_TAG"
INPUT_WORK="$WORK/00.input"
MINIPROT_WORK="$WORK/02.miniprot"
EVIDENCE_WORK="$WORK/03.joint_evidence"
GROUP_WORK="$WORK/04.orthogroup"
LOCUS_WORK="$WORK/05.projected_loci"
mkdir -p "$INPUT_WORK" "$MINIPROT_WORK/queries" \
    "$MINIPROT_WORK/paf" "$EVIDENCE_WORK" \
    "$GROUP_WORK" "$LOCUS_WORK"

FAILED=1
on_exit() {
    status=$?
    if [[ "$FAILED" == "1" ]]; then
        echo "ERROR: V5 stopped with status $status; work files preserved: $WORK" >&2
    fi
}
trap on_exit EXIT

START_TIME="$(date '+%F %T %z')"
log "Preparing all original singleton proteins"
"$PYTHON" "$PREPARE" \
    --component-table "$INPUT_TABLE" \
    --protein-fasta "$PROTEIN_FASTA" \
    --gene-id-map "$GENE_ID_MAP" \
    --out-genes "$INPUT_WORK/singleton_gene_list.tsv" \
    --out-protein "$INPUT_WORK/singleton.longest_protein.fa" \
    --out-missing-protein "$INPUT_WORK/singleton_missing_protein.tsv"

log "Preparing cross-sample miniprot queries for all singleton proteins"
"$PYTHON" "$SPLIT_QUERIES" \
    --protein-fasta "$INPUT_WORK/singleton.longest_protein.fa" \
    --samples "${SAMPLES[@]}" \
    --out-dir "$MINIPROT_WORK/queries"

for sample in "${SAMPLES[@]}"; do
    log "Resolving shared Miniprot index for $sample"
    MINIPROT_INDEX[$sample]=$(ensure_miniprot_index \
        "$MINIPROT" "${GENOME[$sample]}" "$THREADS" "$PGGT_CACHE_DIR")
done

run_miniprot_mapping() {
    local sample="$1"
    log "Mapping all non-$sample singleton proteins to $sample " \
        "with $THREADS_PER_MINIPROT threads"
    "$MINIPROT" -t "$THREADS_PER_MINIPROT" -I \
        -N "$MINIPROT_SECONDARY" \
        --outs="$BEST_SCORE_RATIO" \
        --outc="$MIN_MIN_COV" \
        "${MINIPROT_INDEX[$sample]}" \
        "$MINIPROT_WORK/queries/query_excluding_$sample.fa" \
        > "$MINIPROT_WORK/paf/$sample.cross_sample.paf"
    [[ -s "$MINIPROT_WORK/paf/$sample.cross_sample.paf" ]] ||
        return 1
}

ACTIVE_PIDS=()
declare -A ACTIVE_SAMPLES=()

terminate_active_mappings() {
    local index pid
    for index in "${!ACTIVE_PIDS[@]}"; do
        pid="${ACTIVE_PIDS[$index]}"
        if kill -0 "$pid" 2>/dev/null; then
            kill "$pid" 2>/dev/null || true
        fi
    done
    for index in "${!ACTIVE_PIDS[@]}"; do
        wait "${ACTIVE_PIDS[$index]}" 2>/dev/null || true
    done
    ACTIVE_PIDS=()
    ACTIVE_SAMPLES=()
}

wait_for_one_mapping() {
    local index pid sample status
    while true; do
        for index in "${!ACTIVE_PIDS[@]}"; do
            pid="${ACTIVE_PIDS[$index]}"
            if kill -0 "$pid" 2>/dev/null; then
                continue
            fi
            sample="${ACTIVE_SAMPLES[$pid]}"
            status=0
            wait "$pid" || status=$?
            unset 'ACTIVE_PIDS[index]'
            unset 'ACTIVE_SAMPLES[$pid]'
            if (( status != 0 )); then
                echo "ERROR: miniprot mapping failed for $sample" >&2
                return "$status"
            fi
            log "Completed miniprot mapping for $sample"
            return 0
        done
        sleep 0.2
    done
}

log "Running up to $PARALLEL_JOBS miniprot mappings concurrently"
for sample in "${SAMPLES[@]}"; do
    while (( ${#ACTIVE_PIDS[@]} >= PARALLEL_JOBS )); do
        if ! wait_for_one_mapping; then
            terminate_active_mappings
            die "one or more miniprot mappings failed"
        fi
    done
    run_miniprot_mapping "$sample" &
    pid=$!
    ACTIVE_PIDS+=("$pid")
    ACTIVE_SAMPLES[$pid]="$sample"
done
while (( ${#ACTIVE_PIDS[@]} > 0 )); do
    if ! wait_for_one_mapping; then
        terminate_active_mappings
        die "one or more miniprot mappings failed"
    fi
done

PAF_ARGS=()
for sample in "${SAMPLES[@]}"; do
    PAF_ARGS+=(--miniprot-paf "$sample=$MINIPROT_WORK/paf/$sample.cross_sample.paf")
done

log "Building exact-pair and set-level reciprocal miniprot evidence"
"$PYTHON" "$JOINT_BUILDER" \
    --component-table "$INPUT_TABLE" \
    --structure "$STRUCTURE" \
    --gene-id-map "$GENE_ID_MAP" \
    --singleton-genes "$INPUT_WORK/singleton_gene_list.tsv" \
    "${PAF_ARGS[@]}" \
    --out-unified-pairs "$EVIDENCE_WORK/unified_reciprocal_pairs.tsv" \
    --out-edge-provenance "$EVIDENCE_WORK/joint_edge_provenance.tsv" \
    --out-miniprot-copy-set-edges "$EVIDENCE_WORK/miniprot_copy_set_edges.tsv" \
    --out-annotated-projections "$EVIDENCE_WORK/miniprot_singleton_projections.tsv" \
    --out-non-singleton-projections "$EVIDENCE_WORK/miniprot_non_singleton_projections.tsv" \
    --out-unannotated-loci "$LOCUS_WORK/unannotated_syntenic_loci.tsv" \
    --out-unannotated-links "$LOCUS_WORK/unannotated_syntenic_locus_links.tsv" \
    --out-summary "$EVIDENCE_WORK/joint_evidence_summary.tsv" \
    --min-pident "$MIN_PIDENT" \
    --min-min-cov "$MIN_MIN_COV" \
    --min-length-ratio "$MIN_LENGTH_RATIO" \
    --best-score-ratio "$BEST_SCORE_RATIO" \
    --min-gene-overlap "$MIN_GENE_OVERLAP" \
    --max-frameshifts "$MAX_FRAMESHIFTS" \
    --max-stop-codons "$MAX_STOP_CODONS" \
    --workers "$PARALLEL_JOBS"

log "Rebuilding V5 Miniprot-only families from the original singleton set"
"$PYTHON" "$GROUP_BUILDER" \
    --component-table "$INPUT_TABLE" \
    --structure "$STRUCTURE" \
    --gene-id-map "$GENE_ID_MAP" \
    --singleton-genes "$INPUT_WORK/singleton_gene_list.tsv" \
    --reciprocal-pairs "$EVIDENCE_WORK/unified_reciprocal_pairs.tsv" \
    --miniprot-copy-set-edges "$EVIDENCE_WORK/miniprot_copy_set_edges.tsv" \
    --pfam-scores "$PFAM_SCORES" \
    --out-table "$GROUP_WORK/singleton_orthogroup_component_table.txt" \
    --out-groups "$GROUP_WORK/singleton_orthogroups.tsv" \
    --out-gene-mapping "$GROUP_WORK/singleton_orthogroup_gene_mapping.tsv" \
    --out-edges "$EVIDENCE_WORK/accepted_joint_edges.tsv" \
    --out-rejected "$EVIDENCE_WORK/rejected_joint_edges.tsv" \
    --out-unassigned "$GROUP_WORK/singleton_orthogroup_unassigned.tsv" \
    --min-pident "$MIN_PIDENT" \
    --min-min-cov "$MIN_MIN_COV" \
    --min-length-ratio "$MIN_LENGTH_RATIO" \
    --best-score-ratio 1 \
    --family-id-prefix singleton_orthogroup_v5

log "Annotating V5 families with Miniprot evidence and projected loci"
"$PYTHON" "$ANNOTATOR" \
    --groups "$GROUP_WORK/singleton_orthogroups.tsv" \
    --gene-mapping "$GROUP_WORK/singleton_orthogroup_gene_mapping.tsv" \
    --accepted-edges "$EVIDENCE_WORK/accepted_joint_edges.tsv" \
    --edge-provenance "$EVIDENCE_WORK/joint_edge_provenance.tsv" \
    --unannotated-loci "$LOCUS_WORK/unannotated_syntenic_loci.tsv" \
    --unannotated-links "$LOCUS_WORK/unannotated_syntenic_locus_links.tsv" \
    --out-accepted-edge-provenance "$EVIDENCE_WORK/accepted_edge_provenance.tsv" \
    --out-family-summary "$GROUP_WORK/singleton_orthogroups_with_miniprot.tsv" \
    --out-locus-assignments "$LOCUS_WORK/projected_locus_family_assignments.tsv"

END_TIME="$(date '+%F %T %z')"
{
    printf 'key\tvalue\n'
    printf 'workflow\tsingleton_orthogroup_miniprot_pfam\n'
    printf 'workflow_version\t5\n'
    printf 'status\tcompleted\n'
    printf 'start_time\t%s\n' "$START_TIME"
    printf 'end_time\t%s\n' "$END_TIME"
    printf 'slurm_job_id\t%s\n' "${SLURM_JOB_ID:-NA}"
    printf 'threads\t%s\n' "$THREADS"
    printf 'parallel_jobs\t%s\n' "$PARALLEL_JOBS"
    printf 'threads_per_miniprot_process\t%s\n' "$THREADS_PER_MINIPROT"
    printf 'miniprot\t%s\n' "$MINIPROT"
    printf 'shared_cache_dir\t%s\n' "$PGGT_CACHE_DIR"
    printf 'min_pident\t%s\n' "$MIN_PIDENT"
    printf 'min_min_cov\t%s\n' "$MIN_MIN_COV"
    printf 'best_score_ratio\t%s\n' "$BEST_SCORE_RATIO"
    printf 'component_table\t%s\n' "$INPUT_TABLE"
    printf 'protein_fasta\t%s\n' "$PROTEIN_FASTA"
    printf 'structure\t%s\n' "$STRUCTURE"
    printf 'pfam_scores\t%s\n' "$PFAM_SCORES"
    printf 'gene_id_map\t%s\n' "$GENE_ID_MAP"
    printf 'samples\t%s\n' "${SAMPLES[*]}"
    for sample in "${SAMPLES[@]}"; do
        printf 'genome_%s\t%s\n' "$sample" "${GENOME[$sample]}"
        printf 'miniprot_index_%s\t%s\n' "$sample" \
            "${MINIPROT_INDEX[$sample]}"
    done
} > "$WORK/run_metadata.tsv"

log "Publishing complete V5 output set"
for directory in 03.joint_evidence 04.orthogroup 05.projected_loci
do
    mkdir -p "$OUTDIR/$directory"
    for path in "$WORK/$directory"/*; do
        [[ -e "$path" ]] || continue
        mv -- "$path" "$OUTDIR/$directory/"
    done
done
mkdir -p "$OUTDIR/00.input"
for artifact in singleton_gene_list.tsv singleton_missing_protein.tsv; do
    publish_required_artifact "$INPUT_WORK" "$OUTDIR/00.input" "$artifact"
done
mv -- "$WORK/run_metadata.tsv" "$OUTDIR/run_metadata.tsv"
cleanup_scratch_dir "$OUTDIR" "$WORK"
write_artifact_manifest "$OUTDIR"

FAILED=0
trap - EXIT
log "V5 completed: $OUTDIR"
echo "Main component table: $FINAL_TABLE"
echo "Extended family report: $FINAL_EXTENDED"
