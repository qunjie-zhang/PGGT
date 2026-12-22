#!/usr/bin/env bash
set -Eeuo pipefail
export LC_ALL=C

VERSION="2.6.5"
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ORIGINAL_ARGS=("$@")
ARTIFACT_LIB="$SCRIPT_DIR/lib/artifacts.sh"
[[ -s "$ARTIFACT_LIB" ]] || {
    echo "ERROR: artifact library is missing: $ARTIFACT_LIB" >&2
    exit 1
}
source "$ARTIFACT_LIB"
PGGT_CACHE_DIR="${PGGT_CACHE_DIR:-$HOME/.cache/pggt}"
export PGGT_CACHE_DIR

GRAPH_MODULE="$SCRIPT_DIR/modules/graph/run_graph_mapping_allgenome_noref.sh"
FILTER_MODULE="$SCRIPT_DIR/modules/component_filter/run_diamond_structure_filter.sh"
SCORE_MODULE="$SCRIPT_DIR/modules/singleton_score/run_singleton_score_v2.sh"
CNV_MODULE="$SCRIPT_DIR/modules/singleton_cnv/run_singleton_orthogroup_miniprot_pfam_v5.sh"
ALLELE_MODULE="$SCRIPT_DIR/modules/allele_cnv_pav/run_allele_cnv_pav_module.sh"
CODING_GFF_MODULE="$SCRIPT_DIR/modules/coding_gene_gff/run_coding_gene_gff_module.sh"
VALIDATOR="$SCRIPT_DIR/validate_pipeline_tables.py"

GFA_INPUT=""
GFA_NAME=""
GENOME_DIR=""
GFF_DIR=""
SAMPLES_FILE=""
EXPRESSION_DIR=""
EXPRESSION_ENABLED=false
EXPRESSION_FINGERPRINT=NA
PFAM_HMM=""
PREVIOUS_PFAM_RESULTS=""
SCORING_MODE=1
ML_THRESHOLD=0.18
ML_ESTIMATORS=10
ML_RANDOM_SEED=20261113
ML_MIN_CDS_LENGTH=90
ML_MIN_HEXAMERS=10
ML_COMPONENT_COSINE=0.95
SWISSPROT_RESCUE=auto
SWISSPROT_DB=""
SWISSPROT_FINGERPRINT=NA
SWISSPROT_STRICT_SHORT_AA=100
SWISSPROT_TIER_BOUNDARY_AA=200
SWISSPROT_SHORT_PIDENT=40
SWISSPROT_SHORT_QCOV=0.70
SWISSPROT_SHORT_EVALUE=1e-5
SWISSPROT_LONG_PIDENT=30
SWISSPROT_LONG_QCOV=0.50
SWISSPROT_LONG_EVALUE=1e-10
SWISSPROT_TE_KEYWORDS=transposon,retrotransposon,transposase,retroviral,gag-pol,retroelement
OUTPUT_DIR=""
THREADS=""
JOBS=""

FROM_STEP=1
TO_STEP=6
ONLY_STEP=""
RESUME=0
DRY_RUN=0
TEST_GENES=0

GRAPH_MAX_INFLIGHT=16
GRAPH_CHUNK_LINES=5
GRAPH_PREFIX="all"
MAX_PROJECTION_LENGTH=100000
MAX_NEAREST_SEGMENT_DISTANCE=1000

FILTER_MAX_TARGET_SEQS=200
STRONG_PIDENT=85
STRONG_MIN_COV=0.80
STRONG_LENGTH_RATIO=0.70
MODERATE_PIDENT=80
MODERATE_MIN_COV=0.70
MODERATE_LENGTH_RATIO=0.50
FILTER_BEST_SCORE_RATIO=0.90

CNV_MIN_PIDENT=85
CNV_MIN_COV=0.70
CNV_MIN_LENGTH_RATIO=0.50
CNV_BEST_SCORE_RATIO=0.90
MIN_GENE_OVERLAP=0.50
MAX_FRAMESHIFTS=0
MAX_STOP_CODONS=0
MINIPROT_SECONDARY=50
REPRESENTATIVE_SEED=1

PYTHON="${PYTHON:-python3}"

usage() {
    cat <<'EOF'
PGGT 2.6.5: graph-to-allele/CNV/PAV workflow with PU and Swiss-Prot rescue

Usage:
  pggt \
      -i GFA_FILE_OR_DIR \
      -g GENOME_DIR \
      -f GFF_DIR \
      -s species_list.txt \
      [-e EXPRESSION_DIR] \
      -p Pfam-A.hmm \
      -o OUTPUT_DIR \
      -t THREADS \
      -j PARALLEL_JOBS [options]

Required:
  -i, --gfa-input PATH            GFA file, or a directory with one .gfa
  -g, --genome-dir DIR            Uncompressed genome FASTA directory
  -f, --gff-dir DIR               GFF/GFF3 directory
  -s, --samples FILE              One-column sample list; at least two names
  -p, --pfam-hmm FILE             Pfam-A.hmm
  -o, --output-dir DIR            Root output directory
  -t, --threads N                 Total CPU cores available
  -j, --parallel-jobs N           Maximum concurrent jobs

Optional evidence:
  -e, --expression-dir DIR        Per-sample FPKM directory; omit to skip expression scoring

Protein-coding scoring:
  -m, --scoring-mode {1,2}        1: original rule scoring (default)
                                  2: k-mer Bagging-PU machine learning
      --ml-threshold F            Mode 2 coding-like score cutoff (default: 0.18)
      --ml-estimators N           Mode 2 ensemble size (default: 10)
      --ml-random-seed N          Mode 2 random seed (default: 20261113)
      --ml-min-cds-length N       Positive-seed minimum CDS nt (default: 90)
      --ml-min-hexamers N         Minimum frame-aware hexamers (default: 10)
      --ml-component-cosine F     Same-component transfer cutoff (default: 0.95)
      --swissprot-rescue MODE     Mode-2 rescue: auto|required|off (default: auto)
      --swissprot-db FILE         Swiss-Prot DIAMOND database (.dmnd)
      --swissprot-strict-short-aa N
                                  Strict hit thresholds below N aa (default: 100)
      --swissprot-tier-boundary-aa N
                                  SHORT/LONG label boundary (default: 200)
      --swissprot-short-pident F  Short minimum identity percent (default: 40)
      --swissprot-short-qcov F    Short minimum query coverage (default: 0.70)
      --swissprot-short-evalue F  Short maximum E-value (default: 1e-5)
      --swissprot-long-pident F   Long minimum identity percent (default: 30)
      --swissprot-long-qcov F     Long minimum query coverage (default: 0.50)
      --swissprot-long-evalue F   Long maximum E-value (default: 1e-10)
      --swissprot-te-keywords S   Comma-separated title keywords to reject

Run control:
      --gfa-name FILE             Select a GFA when -i is a directory
      --from-step N               First module, 1-6 (default: 1)
      --to-step N                 Last module, 1-6 (default: 6)
      --only-step N               Run only one module
      --resume                    Skip modules with valid .done markers
      --dry-run                   Validate inputs and print the run plan
      --test-genes N              Graph test mode: first N genes/sample
      --previous-pfam-results PATH
                                  Reuse matching protein hashes from an older
                                  07.pfam_scores.tsv or PGGT result directory
Graph module:
      --graph-max-inflight N      Default: 16
      --graph-chunk-lines N       Default: 5
      --max-projection-length N   Default: 100000
      --max-nearest-segment-distance N
                                  Default: 1000

Component-filter module:
      --filter-max-target-seqs N  Default: 200
      --strong-pident F           Default: 85
      --strong-min-cov F          Default: 0.80
      --strong-length-ratio F     Default: 0.70
      --moderate-pident F         Default: 80
      --moderate-min-cov F        Default: 0.70
      --moderate-length-ratio F   Default: 0.50
      --filter-best-score-ratio F Default: 0.90

Singleton-CNV module:
      --cnv-min-pident F          Default: 85
      --cnv-min-cov F             Default: 0.70
      --cnv-min-length-ratio F    Default: 0.50
      --cnv-best-score-ratio F    Default: 0.90
      --min-gene-overlap F        Default: 0.50
      --max-frameshifts N         Default: 0
      --max-stop-codons N         Default: 0
      --miniprot-secondary N      Default: 50

Allele/CNV/PAV module:
      --representative-seed N     Reproducible random representative-gene
                                  seed (default: 1)

Gene exports:
  Module 5 writes integer PAV/CNV counts and all-gene/PASS-only W-only views.
  Module 6 writes <sample>.all_genes.gff3 and <sample>.protein_coding.gff3.
  Noncoding IDs use lowercase ng; PASS IDs and source row order are preserved.

  -h, --help                      Show help

The script never activates Conda. All programs are resolved from the current
environment's PATH. Existing completed module directories are not overwritten.
The number of samples is inferred from the one-column list. Complete
single-copy components are labelled one_to_one_allele and used as anchors.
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
        -i|--gfa-input) need_value "$@"; GFA_INPUT="$2"; shift 2 ;;
        -g|--genome-dir) need_value "$@"; GENOME_DIR="$2"; shift 2 ;;
        -f|--gff-dir) need_value "$@"; GFF_DIR="$2"; shift 2 ;;
        -s|--samples) need_value "$@"; SAMPLES_FILE="$2"; shift 2 ;;
        -e|--expression-dir) need_value "$@"; EXPRESSION_DIR="$2"; shift 2 ;;
        -p|--pfam-hmm) need_value "$@"; PFAM_HMM="$2"; shift 2 ;;
        -m|--scoring-mode) need_value "$@"; SCORING_MODE="$2"; shift 2 ;;
        --ml-threshold) need_value "$@"; ML_THRESHOLD="$2"; shift 2 ;;
        --ml-estimators) need_value "$@"; ML_ESTIMATORS="$2"; shift 2 ;;
        --ml-random-seed) need_value "$@"; ML_RANDOM_SEED="$2"; shift 2 ;;
        --ml-min-cds-length) need_value "$@"; ML_MIN_CDS_LENGTH="$2"; shift 2 ;;
        --ml-min-hexamers) need_value "$@"; ML_MIN_HEXAMERS="$2"; shift 2 ;;
        --ml-component-cosine)
            need_value "$@"; ML_COMPONENT_COSINE="$2"; shift 2 ;;
        --swissprot-rescue)
            need_value "$@"; SWISSPROT_RESCUE="$2"; shift 2 ;;
        --swissprot-db)
            need_value "$@"; SWISSPROT_DB="$2"; shift 2 ;;
        --swissprot-strict-short-aa)
            need_value "$@"; SWISSPROT_STRICT_SHORT_AA="$2"; shift 2 ;;
        --swissprot-tier-boundary-aa)
            need_value "$@"; SWISSPROT_TIER_BOUNDARY_AA="$2"; shift 2 ;;
        --swissprot-short-pident)
            need_value "$@"; SWISSPROT_SHORT_PIDENT="$2"; shift 2 ;;
        --swissprot-short-qcov)
            need_value "$@"; SWISSPROT_SHORT_QCOV="$2"; shift 2 ;;
        --swissprot-short-evalue)
            need_value "$@"; SWISSPROT_SHORT_EVALUE="$2"; shift 2 ;;
        --swissprot-long-pident)
            need_value "$@"; SWISSPROT_LONG_PIDENT="$2"; shift 2 ;;
        --swissprot-long-qcov)
            need_value "$@"; SWISSPROT_LONG_QCOV="$2"; shift 2 ;;
        --swissprot-long-evalue)
            need_value "$@"; SWISSPROT_LONG_EVALUE="$2"; shift 2 ;;
        --swissprot-te-keywords)
            need_value "$@"; SWISSPROT_TE_KEYWORDS="$2"; shift 2 ;;
        --previous-pfam-results)
            need_value "$@"; PREVIOUS_PFAM_RESULTS="$2"; shift 2 ;;
        -o|--output-dir) need_value "$@"; OUTPUT_DIR="$2"; shift 2 ;;
        -t|--threads) need_value "$@"; THREADS="$2"; shift 2 ;;
        -j|--parallel-jobs) need_value "$@"; JOBS="$2"; shift 2 ;;
        --gfa-name) need_value "$@"; GFA_NAME="$2"; shift 2 ;;
        --from-step) need_value "$@"; FROM_STEP="$2"; shift 2 ;;
        --to-step) need_value "$@"; TO_STEP="$2"; shift 2 ;;
        --only-step) need_value "$@"; ONLY_STEP="$2"; shift 2 ;;
        --resume) RESUME=1; shift ;;
        --dry-run) DRY_RUN=1; shift ;;
        --test-genes) need_value "$@"; TEST_GENES="$2"; shift 2 ;;
        --graph-max-inflight) need_value "$@"; GRAPH_MAX_INFLIGHT="$2"; shift 2 ;;
        --graph-chunk-lines) need_value "$@"; GRAPH_CHUNK_LINES="$2"; shift 2 ;;
        --max-projection-length) need_value "$@"; MAX_PROJECTION_LENGTH="$2"; shift 2 ;;
        --max-nearest-segment-distance)
            need_value "$@"; MAX_NEAREST_SEGMENT_DISTANCE="$2"; shift 2 ;;
        --filter-max-target-seqs)
            need_value "$@"; FILTER_MAX_TARGET_SEQS="$2"; shift 2 ;;
        --strong-pident) need_value "$@"; STRONG_PIDENT="$2"; shift 2 ;;
        --strong-min-cov) need_value "$@"; STRONG_MIN_COV="$2"; shift 2 ;;
        --strong-length-ratio)
            need_value "$@"; STRONG_LENGTH_RATIO="$2"; shift 2 ;;
        --moderate-pident) need_value "$@"; MODERATE_PIDENT="$2"; shift 2 ;;
        --moderate-min-cov) need_value "$@"; MODERATE_MIN_COV="$2"; shift 2 ;;
        --moderate-length-ratio)
            need_value "$@"; MODERATE_LENGTH_RATIO="$2"; shift 2 ;;
        --filter-best-score-ratio)
            need_value "$@"; FILTER_BEST_SCORE_RATIO="$2"; shift 2 ;;
        --cnv-min-pident) need_value "$@"; CNV_MIN_PIDENT="$2"; shift 2 ;;
        --cnv-min-cov) need_value "$@"; CNV_MIN_COV="$2"; shift 2 ;;
        --cnv-min-length-ratio)
            need_value "$@"; CNV_MIN_LENGTH_RATIO="$2"; shift 2 ;;
        --cnv-best-score-ratio)
            need_value "$@"; CNV_BEST_SCORE_RATIO="$2"; shift 2 ;;
        --min-gene-overlap) need_value "$@"; MIN_GENE_OVERLAP="$2"; shift 2 ;;
        --max-frameshifts) need_value "$@"; MAX_FRAMESHIFTS="$2"; shift 2 ;;
        --max-stop-codons) need_value "$@"; MAX_STOP_CODONS="$2"; shift 2 ;;
        --miniprot-secondary)
            need_value "$@"; MINIPROT_SECONDARY="$2"; shift 2 ;;
        --representative-seed)
            need_value "$@"; REPRESENTATIVE_SEED="$2"; shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *) die "unknown option: $1" ;;
    esac
done

for name in GFA_INPUT GENOME_DIR GFF_DIR SAMPLES_FILE \
    PFAM_HMM OUTPUT_DIR THREADS JOBS
do
    [[ -n "${!name}" ]] || die "missing required parameter: $name"
done

SAMPLES_FILE=$(readlink -f "$SAMPLES_FILE")
[[ -s "$SAMPLES_FILE" ]] || die "sample list is empty: $SAMPLES_FILE"
SAMPLES=()
line_no=0
while IFS= read -r line || [[ -n "$line" ]]; do
    line_no=$((line_no + 1))
    line="${line%$'\r'}"
    [[ -z "${line//[[:space:]]/}" ]] && continue
    read -r -a fields <<< "$line"
    (( ${#fields[@]} == 1 )) ||
        die "sample list must have exactly one column at line $line_no: $SAMPLES_FILE"
    SAMPLES+=("${fields[0]}")
done < "$SAMPLES_FILE"
(( ${#SAMPLES[@]} >= 2 )) ||
    die "PGGT 2.6.5 requires at least two samples; received ${#SAMPLES[@]}"
declare -A SEEN_SAMPLE=()
for sample in "${SAMPLES[@]}"; do
    [[ "$sample" =~ ^[A-Za-z0-9_.-]+$ ]] ||
        die "invalid sample name: $sample"
    [[ -z "${SEEN_SAMPLE[$sample]+x}" ]] || die "duplicate sample: $sample"
    SEEN_SAMPLE[$sample]=1
done

is_positive_integer() {
    [[ "$1" =~ ^[1-9][0-9]*$ ]]
}

is_nonnegative_integer() {
    [[ "$1" =~ ^[0-9]+$ ]]
}

for value in "$THREADS" "$JOBS" "$GRAPH_MAX_INFLIGHT" \
    "$GRAPH_CHUNK_LINES" "$MAX_PROJECTION_LENGTH" \
    "$MAX_NEAREST_SEGMENT_DISTANCE" "$FILTER_MAX_TARGET_SEQS" \
    "$MINIPROT_SECONDARY"
do
    is_positive_integer "$value" || die "expected positive integer: $value"
done
for value in "$TEST_GENES" "$MAX_FRAMESHIFTS" "$MAX_STOP_CODONS" \
    "$REPRESENTATIVE_SEED" "$ML_RANDOM_SEED"
do
    is_nonnegative_integer "$value" || die "expected non-negative integer: $value"
done
(( JOBS <= THREADS )) || die "-j/--parallel-jobs cannot exceed -t/--threads"
[[ "$SCORING_MODE" == "1" || "$SCORING_MODE" == "2" ]] ||
    die "-m/--scoring-mode must be 1 or 2"
for value in "$ML_ESTIMATORS" "$ML_MIN_CDS_LENGTH" "$ML_MIN_HEXAMERS"; do
    is_positive_integer "$value" || die "expected positive integer: $value"
done
for value in "$SWISSPROT_STRICT_SHORT_AA" "$SWISSPROT_TIER_BOUNDARY_AA"; do
    is_positive_integer "$value" || die "expected positive integer: $value"
done
[[ "$SWISSPROT_RESCUE" == "auto" || "$SWISSPROT_RESCUE" == "required" || "$SWISSPROT_RESCUE" == "off" ]] ||
    die "--swissprot-rescue must be auto, required, or off"
[[ "$SWISSPROT_RESCUE" != "required" || -n "$SWISSPROT_DB" ]] ||
    die "--swissprot-rescue required needs --swissprot-db"
[[ "$SCORING_MODE" == "2" || "$SWISSPROT_RESCUE" != "required" ]] ||
    die "Swiss-Prot rescue is available only with -m 2"
"$PYTHON" - "$ML_THRESHOLD" "$ML_COMPONENT_COSINE" <<'PY' ||
import sys
for value in sys.argv[1:]:
    number = float(value)
    if not 0.0 <= number <= 1.0:
        raise SystemExit(1)
PY
    die "ML thresholds must be numeric values between 0 and 1"
"$PYTHON" - \
    "$SWISSPROT_SHORT_PIDENT" "$SWISSPROT_LONG_PIDENT" \
    "$SWISSPROT_SHORT_QCOV" "$SWISSPROT_LONG_QCOV" \
    "$SWISSPROT_SHORT_EVALUE" "$SWISSPROT_LONG_EVALUE" <<'PY' ||
import sys
short_identity, long_identity, short_qcov, long_qcov, short_evalue, long_evalue = map(float, sys.argv[1:])
if not all(0.0 <= value <= 100.0 for value in (short_identity, long_identity)):
    raise SystemExit(1)
if not all(0.0 <= value <= 1.0 for value in (short_qcov, long_qcov)):
    raise SystemExit(1)
if short_evalue <= 0.0 or long_evalue <= 0.0:
    raise SystemExit(1)
PY
    die "invalid Swiss-Prot identity, coverage, or E-value threshold"

for step in "$FROM_STEP" "$TO_STEP"; do
    [[ "$step" =~ ^[1-6]$ ]] || die "step must be one of 1,2,3,4,5,6: $step"
done
(( FROM_STEP <= TO_STEP )) || die "--from-step cannot exceed --to-step"
if [[ -n "$ONLY_STEP" ]]; then
    [[ "$ONLY_STEP" =~ ^[1-6]$ ]] ||
        die "--only-step must be one of 1,2,3,4,5,6"
    FROM_STEP="$ONLY_STEP"
    TO_STEP="$ONLY_STEP"
fi

for path in "$GFA_INPUT" "$GENOME_DIR" "$GFF_DIR" "$PFAM_HMM"; do
    [[ -e "$path" ]] || die "input path does not exist: $path"
done
if [[ -n "$SWISSPROT_DB" ]]; then
    [[ -f "$SWISSPROT_DB" ]] || die "Swiss-Prot database does not exist: $SWISSPROT_DB"
    SWISSPROT_FINGERPRINT=$(sha256sum "$SWISSPROT_DB" | cut -d " " -f 1)
fi
[[ -d "$GENOME_DIR" ]] || die "not a genome directory: $GENOME_DIR"
[[ -d "$GFF_DIR" ]] || die "not a GFF directory: $GFF_DIR"
if [[ -n "$EXPRESSION_DIR" ]]; then
    [[ -d "$EXPRESSION_DIR" ]] || die "not an expression directory: $EXPRESSION_DIR"
    EXPRESSION_ENABLED=true
fi
[[ -s "$PFAM_HMM" ]] || die "Pfam HMM is empty: $PFAM_HMM"

GFA_INPUT=$(readlink -f "$GFA_INPUT")
GENOME_DIR=$(readlink -f "$GENOME_DIR")
GFF_DIR=$(readlink -f "$GFF_DIR")
if [[ "$EXPRESSION_ENABLED" == true ]]; then
    EXPRESSION_DIR=$(readlink -f "$EXPRESSION_DIR")
fi
PFAM_HMM=$(readlink -f "$PFAM_HMM")
if [[ -n "$PREVIOUS_PFAM_RESULTS" ]]; then
    [[ -e "$PREVIOUS_PFAM_RESULTS" ]] ||
        die "previous Pfam result does not exist: $PREVIOUS_PFAM_RESULTS"
    PREVIOUS_PFAM_RESULTS=$(readlink -f "$PREVIOUS_PFAM_RESULTS")
else
    PREVIOUS_PFAM_RESULTS="NA"
fi
OUTPUT_DIR=$(readlink -m "$OUTPUT_DIR")

resolve_gfa() {
    local -a matches=()
    if [[ -f "$GFA_INPUT" ]]; then
        [[ -s "$GFA_INPUT" ]] || die "GFA file is empty: $GFA_INPUT"
        GFA_FILE="$GFA_INPUT"
        return
    fi
    [[ -d "$GFA_INPUT" ]] || die "-i is neither a file nor a directory: $GFA_INPUT"
    if [[ -n "$GFA_NAME" ]]; then
        GFA_FILE="$GFA_INPUT/$GFA_NAME"
        [[ -s "$GFA_FILE" ]] || die "selected GFA does not exist: $GFA_FILE"
        GFA_FILE=$(readlink -f "$GFA_FILE")
        return
    fi
    mapfile -t matches < <(
        find "$GFA_INPUT" -maxdepth 1 -type f -name '*.gfa' -print | sort
    )
    (( ${#matches[@]} == 1 )) ||
        die "GFA directory must contain exactly one .gfa; found ${#matches[@]}; use --gfa-name"
    GFA_FILE=$(readlink -f "${matches[0]}")
}

resolve_one_file() {
    local kind="$1"
    local directory="$2"
    local sample="$3"
    local -a exact=()
    local -a matches=()
    local candidate
    case "$kind" in
        genome)
            exact=(
                "$directory/$sample.fa"
                "$directory/$sample.fasta"
                "$directory/$sample.fna"
                "$directory/$sample.fas"
            )
            ;;
        gff)
            exact=(
                "$directory/$sample.renamed.sorted.chr.gff3"
                "$directory/$sample.gff3"
                "$directory/$sample.gff"
            )
            ;;
        expression)
            exact=(
                "$directory/$sample.FPKM.tsv"
                "$directory/$sample.expression.tsv"
            )
            ;;
        *) die "internal error: unknown input kind $kind" ;;
    esac
    for candidate in "${exact[@]}"; do
        if [[ -s "$candidate" ]]; then
            printf '%s\n' "$(readlink -f "$candidate")"
            return
        fi
    done
    case "$kind" in
        genome)
            mapfile -t matches < <(
                find "$directory" -maxdepth 1 -type f \
                    \( -iname "*${sample}*.fa" -o -iname "*${sample}*.fasta" \
                    -o -iname "*${sample}*.fna" -o -iname "*${sample}*.fas" \) \
                    -print | sort
            )
            ;;
        gff)
            mapfile -t matches < <(
                find "$directory" -maxdepth 1 -type f \
                    \( -iname "*${sample}*.gff3" -o -iname "*${sample}*.gff" \) \
                    -print | sort
            )
            ;;
        expression)
            mapfile -t matches < <(
                find "$directory" -maxdepth 1 -type f \
                    -iname "*${sample}*.tsv" -print | sort
            )
            ;;
    esac
    (( ${#matches[@]} == 1 )) ||
        die "cannot uniquely resolve $kind for $sample in $directory; matches=${#matches[@]}"
    readlink -f "${matches[0]}"
}

resolve_gfa
declare -A GENOME_SOURCE=()
declare -A GFF_SOURCE=()
declare -A EXPRESSION_SOURCE=()
for sample in "${SAMPLES[@]}"; do
    GENOME_SOURCE[$sample]="$(resolve_one_file genome "$GENOME_DIR" "$sample")"
    GFF_SOURCE[$sample]="$(resolve_one_file gff "$GFF_DIR" "$sample")"
    EXPRESSION_SOURCE[$sample]=NA
    if [[ "$EXPRESSION_ENABLED" == true ]]; then
        EXPRESSION_SOURCE[$sample]="$(resolve_one_file expression "$EXPRESSION_DIR" "$sample")"
    fi
done

check_expression_header() {
    local path="$1"
    awk -F '\t' '
        NR == 1 {
            gene = 0
            fpkm = 0
            for (i = 1; i <= NF; i++) {
                gsub(/\r$/, "", $i)
                if ($i == "Gene_ID") gene = 1
                if ($i ~ /_FPKM$/) fpkm = 1
            }
            exit !(gene && fpkm)
        }
    ' "$path" || die "expression table requires Gene_ID and *_FPKM columns: $path"
}

for sample in "${SAMPLES[@]}"; do
    if [[ "$EXPRESSION_ENABLED" == true ]]; then
        check_expression_header "${EXPRESSION_SOURCE[$sample]}"
    fi
done

if [[ "$EXPRESSION_ENABLED" == true ]]; then
    EXPRESSION_FINGERPRINT=$(for sample in "${SAMPLES[@]}"; do
        sha256sum "${EXPRESSION_SOURCE[$sample]}"
    done | sha256sum | cut -d " " -f 1)
fi

SAMPLE_CSV=$(IFS=,; echo "${SAMPLES[*]}")
awk -F '\t' -v wanted="$SAMPLE_CSV" '
    BEGIN {
        count = split(wanted, values, ",")
        for (i = 1; i <= count; i++) required[values[i]] = 1
    }
    $1 == "W" { seen[$2] = 1 }
    END {
        bad = 0
        for (sample in required) {
            if (!(sample in seen)) {
                print "missing_GFA_W_sample\t" sample > "/dev/stderr"
                bad = 1
            }
        }
        exit bad
    }
' "$GFA_FILE" || die "one or more samples are absent from GFA W records"

for executable in "$PYTHON" bedtools diamond samtools hmmscan hmmpress miniprot; do
    command -v "$executable" >/dev/null 2>&1 ||
        die "required program not found in current PATH: $executable"
done
for script in "$GRAPH_MODULE" "$FILTER_MODULE" "$SCORE_MODULE" "$CNV_MODULE" \
    "$ALLELE_MODULE" "$CODING_GFF_MODULE" "$VALIDATOR"
do
    [[ -s "$script" ]] || die "packaged script is missing: $script"
done

if [[ -n "${SLURM_CPUS_PER_TASK:-}" ]] &&
    is_positive_integer "$SLURM_CPUS_PER_TASK" &&
    (( THREADS > SLURM_CPUS_PER_TASK ))
then
    die "-t $THREADS exceeds SLURM_CPUS_PER_TASK=$SLURM_CPUS_PER_TASK; allocate with --cpus-per-task"
fi

CNV_JOBS="$JOBS"
if (( CNV_JOBS > ${#SAMPLES[@]} )); then
    CNV_JOBS="${#SAMPLES[@]}"
fi

print_plan() {
    echo "PGGT version: $VERSION"
    echo "GFA: $GFA_FILE"
    echo "Sample list: $SAMPLES_FILE"
    echo "Samples: ${SAMPLES[*]}"
    for sample in "${SAMPLES[@]}"; do
        echo "$sample genome: ${GENOME_SOURCE[$sample]}"
        echo "$sample GFF: ${GFF_SOURCE[$sample]}"
        echo "$sample expression: ${EXPRESSION_SOURCE[$sample]}"
    done
    echo "Expression enabled: $EXPRESSION_ENABLED"
    echo "Pfam: $PFAM_HMM"
    echo "Scoring mode: $SCORING_MODE"
    if [[ "$SCORING_MODE" == "2" ]]; then
        echo "ML threshold: $ML_THRESHOLD"
        echo "ML estimators: $ML_ESTIMATORS"
        echo "ML random seed: $ML_RANDOM_SEED"
        echo "ML minimum CDS length: $ML_MIN_CDS_LENGTH"
        echo "ML minimum hexamers: $ML_MIN_HEXAMERS"
        echo "ML component cosine: $ML_COMPONENT_COSINE"
        echo "Swiss-Prot rescue: $SWISSPROT_RESCUE"
        echo "Swiss-Prot database: ${SWISSPROT_DB:-NA}"
        echo "Swiss-Prot strict-short boundary: $SWISSPROT_STRICT_SHORT_AA aa"
        echo "Swiss-Prot rescue-tier boundary: $SWISSPROT_TIER_BOUNDARY_AA aa"
    fi
    echo "Output: $OUTPUT_DIR"
    echo "Shared cache: $PGGT_CACHE_DIR"
    echo "Modules: $FROM_STEP..$TO_STEP"
    echo "Threads: $THREADS"
    echo "Parallel jobs: $JOBS"
    echo "Miniprot parallel jobs: $CNV_JOBS"
    echo "Reference sample: ${SAMPLES[0]}"
    echo "Representative-gene seed: $REPRESENTATIVE_SEED"
}

if (( DRY_RUN == 1 )); then
    print_plan
    echo "Dry run completed; no output files were created."
    exit 0
fi

RUN_INFO="$OUTPUT_DIR/00.run_info"
INPUT_VIEW="$OUTPUT_DIR/00.input_view"
STATUS_DIR="$OUTPUT_DIR/status"
WORK_ROOT="$OUTPUT_DIR/.work"
MAIN_LOG="$RUN_INFO/pipeline.log"

if [[ -e "$RUN_INFO/parameters.tsv" && "$RESUME" != "1" ]]; then
    die "output already contains a PGGT run; use --resume or a new -o: $OUTPUT_DIR"
fi
mkdir -p "$RUN_INFO/logs" "$INPUT_VIEW/genome" "$INPUT_VIEW/gff" \
    "$STATUS_DIR" "$WORK_ROOT"
if [[ "$EXPRESSION_ENABLED" == true ]]; then
    mkdir -p "$INPUT_VIEW/expression"
fi

log() {
    local message="[$(date '+%F %T')] $*"
    echo "$message"
    echo "$message" >> "$MAIN_LOG"
}

safe_link() {
    local source="$1"
    local destination="$2"
    if [[ -L "$destination" ]]; then
        [[ "$(readlink -f "$destination")" == "$source" ]] ||
            die "existing link points to another input: $destination"
        return
    fi
    [[ ! -e "$destination" ]] ||
        die "cannot create input link because path exists: $destination"
    ln -s "$source" "$destination"
}

saved_parameter() {
    local key="$1"
    awk -F '\t' -v key="$key" '$1 == key {print $2; exit}' \
        "$RUN_INFO/parameters.tsv"
}

assert_saved_parameter() {
    local key="$1"
    local expected="$2"
    local observed
    observed=$(saved_parameter "$key")
    [[ "$observed" == "$expected" ]] ||
        die "--resume parameter mismatch for $key: saved=$observed current=$expected"
}

if [[ -s "$RUN_INFO/parameters.tsv" ]]; then
    for pair in \
        "pggt_version=$VERSION" \
        "gfa=$GFA_FILE" \
        "genome_dir=$GENOME_DIR" \
        "gff_dir=$GFF_DIR" \
        "expression_dir=${EXPRESSION_DIR:-NA}" \
        "expression_enabled=$EXPRESSION_ENABLED" \
        "expression_fingerprint=$EXPRESSION_FINGERPRINT" \
        "pfam_hmm=$PFAM_HMM" \
        "previous_pfam_results=$PREVIOUS_PFAM_RESULTS" \
        "scoring_mode=$SCORING_MODE" \
        "ml_threshold=$ML_THRESHOLD" \
        "ml_estimators=$ML_ESTIMATORS" \
        "ml_random_seed=$ML_RANDOM_SEED" \
        "ml_min_cds_length=$ML_MIN_CDS_LENGTH" \
        "ml_min_hexamers=$ML_MIN_HEXAMERS" \
        "ml_component_cosine=$ML_COMPONENT_COSINE" \
        "swissprot_rescue=$SWISSPROT_RESCUE" \
        "swissprot_db=${SWISSPROT_DB:-NA}" \
        "swissprot_fingerprint=$SWISSPROT_FINGERPRINT" \
        "swissprot_strict_short_aa=$SWISSPROT_STRICT_SHORT_AA" \
        "swissprot_tier_boundary_aa=$SWISSPROT_TIER_BOUNDARY_AA" \
        "swissprot_short_pident=$SWISSPROT_SHORT_PIDENT" \
        "swissprot_short_qcov=$SWISSPROT_SHORT_QCOV" \
        "swissprot_short_evalue=$SWISSPROT_SHORT_EVALUE" \
        "swissprot_long_pident=$SWISSPROT_LONG_PIDENT" \
        "swissprot_long_qcov=$SWISSPROT_LONG_QCOV" \
        "swissprot_long_evalue=$SWISSPROT_LONG_EVALUE" \
        "swissprot_te_keywords=$SWISSPROT_TE_KEYWORDS" \
        "output_dir=$OUTPUT_DIR" \
        "cache_dir=$PGGT_CACHE_DIR" \
        "samples_file=$SAMPLES_FILE" \
        "samples=${SAMPLES[*]}" \
        "test_genes=$TEST_GENES" \
        "graph_max_inflight=$GRAPH_MAX_INFLIGHT" \
        "graph_chunk_lines=$GRAPH_CHUNK_LINES" \
        "max_projection_length=$MAX_PROJECTION_LENGTH" \
        "max_nearest_segment_distance=$MAX_NEAREST_SEGMENT_DISTANCE" \
        "filter_max_target_seqs=$FILTER_MAX_TARGET_SEQS" \
        "strong_pident=$STRONG_PIDENT" \
        "strong_min_cov=$STRONG_MIN_COV" \
        "strong_length_ratio=$STRONG_LENGTH_RATIO" \
        "moderate_pident=$MODERATE_PIDENT" \
        "moderate_min_cov=$MODERATE_MIN_COV" \
        "moderate_length_ratio=$MODERATE_LENGTH_RATIO" \
        "filter_best_score_ratio=$FILTER_BEST_SCORE_RATIO" \
        "cnv_min_pident=$CNV_MIN_PIDENT" \
        "cnv_min_cov=$CNV_MIN_COV" \
        "cnv_min_length_ratio=$CNV_MIN_LENGTH_RATIO" \
        "cnv_best_score_ratio=$CNV_BEST_SCORE_RATIO" \
        "min_gene_overlap=$MIN_GENE_OVERLAP" \
        "max_frameshifts=$MAX_FRAMESHIFTS" \
        "max_stop_codons=$MAX_STOP_CODONS" \
        "miniprot_secondary=$MINIPROT_SECONDARY" \
        "representative_seed=$REPRESENTATIVE_SEED"
    do
        assert_saved_parameter "${pair%%=*}" "${pair#*=}"
    done
else
    {
        printf 'pggt_version\t%s\n' "$VERSION"
        printf 'gfa\t%s\n' "$GFA_FILE"
        printf 'genome_dir\t%s\n' "$GENOME_DIR"
        printf 'gff_dir\t%s\n' "$GFF_DIR"
        printf 'expression_dir\t%s\n' "${EXPRESSION_DIR:-NA}"
        printf 'expression_enabled\t%s\n' "$EXPRESSION_ENABLED"
        printf 'expression_fingerprint\t%s\n' "$EXPRESSION_FINGERPRINT"
        printf 'pfam_hmm\t%s\n' "$PFAM_HMM"
        printf 'previous_pfam_results\t%s\n' "$PREVIOUS_PFAM_RESULTS"
        printf 'scoring_mode\t%s\n' "$SCORING_MODE"
        printf 'ml_threshold\t%s\n' "$ML_THRESHOLD"
        printf 'ml_estimators\t%s\n' "$ML_ESTIMATORS"
        printf 'ml_random_seed\t%s\n' "$ML_RANDOM_SEED"
        printf 'ml_min_cds_length\t%s\n' "$ML_MIN_CDS_LENGTH"
        printf 'ml_min_hexamers\t%s\n' "$ML_MIN_HEXAMERS"
        printf 'ml_component_cosine\t%s\n' "$ML_COMPONENT_COSINE"
        printf 'swissprot_rescue\t%s\n' "$SWISSPROT_RESCUE"
        printf 'swissprot_db\t%s\n' "${SWISSPROT_DB:-NA}"
        printf 'swissprot_fingerprint\t%s\n' "$SWISSPROT_FINGERPRINT"
        printf 'swissprot_strict_short_aa\t%s\n' "$SWISSPROT_STRICT_SHORT_AA"
        printf 'swissprot_tier_boundary_aa\t%s\n' "$SWISSPROT_TIER_BOUNDARY_AA"
        printf 'swissprot_short_pident\t%s\n' "$SWISSPROT_SHORT_PIDENT"
        printf 'swissprot_short_qcov\t%s\n' "$SWISSPROT_SHORT_QCOV"
        printf 'swissprot_short_evalue\t%s\n' "$SWISSPROT_SHORT_EVALUE"
        printf 'swissprot_long_pident\t%s\n' "$SWISSPROT_LONG_PIDENT"
        printf 'swissprot_long_qcov\t%s\n' "$SWISSPROT_LONG_QCOV"
        printf 'swissprot_long_evalue\t%s\n' "$SWISSPROT_LONG_EVALUE"
        printf 'swissprot_te_keywords\t%s\n' "$SWISSPROT_TE_KEYWORDS"
        printf 'output_dir\t%s\n' "$OUTPUT_DIR"
        printf 'cache_dir\t%s\n' "$PGGT_CACHE_DIR"
        printf 'samples_file\t%s\n' "$SAMPLES_FILE"
        printf 'samples\t%s\n' "${SAMPLES[*]}"
        printf 'threads\t%s\n' "$THREADS"
        printf 'parallel_jobs\t%s\n' "$JOBS"
        printf 'from_step\t%s\n' "$FROM_STEP"
        printf 'to_step\t%s\n' "$TO_STEP"
        printf 'test_genes\t%s\n' "$TEST_GENES"
        printf 'graph_max_inflight\t%s\n' "$GRAPH_MAX_INFLIGHT"
        printf 'graph_chunk_lines\t%s\n' "$GRAPH_CHUNK_LINES"
        printf 'max_projection_length\t%s\n' "$MAX_PROJECTION_LENGTH"
        printf 'max_nearest_segment_distance\t%s\n' "$MAX_NEAREST_SEGMENT_DISTANCE"
        printf 'filter_max_target_seqs\t%s\n' "$FILTER_MAX_TARGET_SEQS"
        printf 'strong_pident\t%s\n' "$STRONG_PIDENT"
        printf 'strong_min_cov\t%s\n' "$STRONG_MIN_COV"
        printf 'strong_length_ratio\t%s\n' "$STRONG_LENGTH_RATIO"
        printf 'moderate_pident\t%s\n' "$MODERATE_PIDENT"
        printf 'moderate_min_cov\t%s\n' "$MODERATE_MIN_COV"
        printf 'moderate_length_ratio\t%s\n' "$MODERATE_LENGTH_RATIO"
        printf 'filter_best_score_ratio\t%s\n' "$FILTER_BEST_SCORE_RATIO"
        printf 'cnv_min_pident\t%s\n' "$CNV_MIN_PIDENT"
        printf 'cnv_min_cov\t%s\n' "$CNV_MIN_COV"
        printf 'cnv_min_length_ratio\t%s\n' "$CNV_MIN_LENGTH_RATIO"
        printf 'cnv_best_score_ratio\t%s\n' "$CNV_BEST_SCORE_RATIO"
        printf 'min_gene_overlap\t%s\n' "$MIN_GENE_OVERLAP"
        printf 'max_frameshifts\t%s\n' "$MAX_FRAMESHIFTS"
        printf 'max_stop_codons\t%s\n' "$MAX_STOP_CODONS"
        printf 'miniprot_secondary\t%s\n' "$MINIPROT_SECONDARY"
        printf 'representative_seed\t%s\n' "$REPRESENTATIVE_SEED"
    } > "$RUN_INFO/parameters.tsv"
fi

safe_link "$GFA_FILE" "$INPUT_VIEW/input.gfa"
for sample in "${SAMPLES[@]}"; do
    safe_link "${GENOME_SOURCE[$sample]}" "$INPUT_VIEW/genome/$sample.fa"
    safe_link "${GFF_SOURCE[$sample]}" \
        "$INPUT_VIEW/gff/$sample.renamed.sorted.chr.gff3"
    if [[ "$EXPRESSION_ENABLED" == true ]]; then
        safe_link "${EXPRESSION_SOURCE[$sample]}" \
            "$INPUT_VIEW/expression/$sample.FPKM.tsv"
    fi
    if [[ ! -s "$INPUT_VIEW/genome/$sample.fa.fai" ]]; then
        if [[ -s "${GENOME_SOURCE[$sample]}.fai" ]]; then
            safe_link "$(readlink -f "${GENOME_SOURCE[$sample]}.fai")" \
                "$INPUT_VIEW/genome/$sample.fa.fai"
        else
            log "Building FASTA index in input view: $sample"
            samtools faidx "$INPUT_VIEW/genome/$sample.fa"
        fi
    fi
done

if [[ ! -s "$RUN_INFO/resolved_inputs.tsv" ]]; then
    {
        printf 'sample\tgenome\tgff\texpression\n'
        for sample in "${SAMPLES[@]}"; do
            printf '%s\t%s\t%s\t%s\n' "$sample" \
                "${GENOME_SOURCE[$sample]}" "${GFF_SOURCE[$sample]}" \
                "${EXPRESSION_SOURCE[$sample]}"
        done
    } > "$RUN_INFO/resolved_inputs.tsv"
fi

RECORD_TAG=""
if (( RESUME == 1 )); then
    RECORD_TAG=".resume.${SLURM_JOB_ID:-local}.$$"
fi
{
    printf '%q ' "$0" "${ORIGINAL_ARGS[@]}"
    printf '\n'
} > "$RUN_INFO/command${RECORD_TAG}.txt"

{
    printf 'program\tpath\tversion\n'
    for executable in "$PYTHON" bedtools diamond samtools hmmscan hmmpress miniprot; do
        program_path=$(command -v "$executable")
        version=$("$executable" --version 2>&1 | head -n 1 || true)
        printf '%s\t%s\t%s\n' "$executable" "$program_path" "$version"
    done
} > "$RUN_INFO/software_versions${RECORD_TAG}.tsv"

{
    printf 'key\tvalue\n'
    printf 'job_id\t%s\n' "${SLURM_JOB_ID:-NA}"
    printf 'job_name\t%s\n' "${SLURM_JOB_NAME:-NA}"
    printf 'node_list\t%s\n' "${SLURM_NODELIST:-NA}"
    printf 'partition\t%s\n' "${SLURM_JOB_PARTITION:-NA}"
    printf 'cpus_per_task\t%s\n' "${SLURM_CPUS_PER_TASK:-NA}"
    printf 'start_time\t%s\n' "$(date '+%F %T %z')"
} > "$RUN_INFO/slurm_metadata${RECORD_TAG}.tsv"

CURRENT_MODULE="initialization"
on_exit() {
    local status=$?
    if (( status != 0 )); then
        {
            printf 'status\tfailed\n'
            printf 'module\t%s\n' "$CURRENT_MODULE"
            printf 'exit_code\t%s\n' "$status"
            printf 'time\t%s\n' "$(date '+%F %T %z')"
        } > "$RUN_INFO/run_failed.tsv"
        echo "ERROR: PGGT failed in $CURRENT_MODULE; see $MAIN_LOG" >&2
    fi
}
trap on_exit EXIT

run_logged() {
    local module_log="$1"
    local timing_file="$RUN_INFO/module_timings.tsv"
    local started_at started_epoch ended_at ended_epoch elapsed
    shift
    started_at=$(date '+%F %T %z')
    started_epoch=$(date '+%s')
    set +e
    "$@" 2>&1 | tee -a "$MAIN_LOG" "$module_log"
    local status=${PIPESTATUS[0]}
    set -e
    ended_at=$(date '+%F %T %z')
    ended_epoch=$(date '+%s')
    elapsed=$((ended_epoch - started_epoch))
    if [[ ! -e "$timing_file" ]]; then
        printf 'module_log\tstart_time\tend_time\telapsed_seconds\texit_status\n' \
            > "$timing_file"
    fi
    printf '%s\t%s\t%s\t%s\t%s\n' \
        "$(basename "$module_log")" "$started_at" "$ended_at" \
        "$elapsed" "$status" >> "$timing_file"
    return "$status"
}

write_done_marker() {
    local step="$1"
    local name="$2"
    local output="$3"
    {
        printf 'status\tcompleted\n'
        printf 'step\t%s\n' "$step"
        printf 'module\t%s\n' "$name"
        printf 'output\t%s\n' "$output"
        printf 'time\t%s\n' "$(date '+%F %T %z')"
        printf 'slurm_job_id\t%s\n' "${SLURM_JOB_ID:-NA}"
    } > "$STATUS_DIR/module_0${step}.done"
}

prepare_module() {
    local step="$1"
    local final_dir="$2"
    local expected="$3"
    local marker="$STATUS_DIR/module_0${step}.done"
    SKIP_CURRENT=0
    if [[ -f "$marker" ]]; then
        if (( RESUME == 1 )) && [[ -s "$expected" ]]; then
            SKIP_CURRENT=1
            log "Resume: module $step already completed; skipping"
            return
        fi
        die "module $step has a completion marker; use --resume or a new output directory"
    fi
    [[ ! -e "$final_dir" ]] ||
        die "module $step output exists without a valid completion marker: $final_dir"
}

new_work_dir() {
    local step="$1"
    local tag="${SLURM_JOB_ID:-local}.$$"
    local path="$WORK_ROOT/module_0${step}.$tag"
    [[ ! -e "$path" ]] || die "work directory collision: $path"
    mkdir -p "$path"
    printf '%s\n' "$path"
}

validate_table() {
    local table="$1"
    local label="$2"
    shift 2
    "$PYTHON" "$VALIDATOR" --table "$table" \
        --samples "${SAMPLES[@]}" --label "$label" "$@"
}

module_01_graph_mapping() {
    local final_dir="$OUTPUT_DIR/01.graph_mapping"
    local expected="$final_dir/noref_gene_map.all_gene_component_table.txt"
    prepare_module 1 "$final_dir" "$expected"
    if (( SKIP_CURRENT == 1 )); then
        validate_table "$expected" "module_01_resume" \
            >> "$RUN_INFO/logs/module_01.validation.tsv"
        [[ -s "$final_dir/artifact_manifest.tsv" ]] ||
            die "module 1 artifact manifest is missing"
        return
    fi
    local work
    work=$(new_work_dir 1)
    local retained="$work/.retained"
    CURRENT_MODULE="01.graph_mapping"
    log "Starting module 1: graph-based no-reference gene mapping"
    run_logged "$RUN_INFO/logs/module_01.graph_mapping.log" \
        bash "$GRAPH_MODULE" \
        -g "$INPUT_VIEW/input.gfa" \
        -d "$INPUT_VIEW/gff" \
        -s "${SAMPLES[*]}" \
        -p "$SCRIPT_DIR/modules/graph" \
        -o "$work" \
        -t "$THREADS" \
        -m "$GRAPH_MAX_INFLIGHT" \
        -j "$JOBS" \
        -q "$GRAPH_CHUNK_LINES" \
        -n "$TEST_GENES" \
        -P "$GRAPH_PREFIX" \
        -L "$MAX_PROJECTION_LENGTH" \
        -D "$MAX_NEAREST_SEGMENT_DISTANCE"
    validate_table "$work/noref_gene_map.all_gene_component_table.txt" \
        "module_01" >> "$RUN_INFO/logs/module_01.validation.tsv"
    mkdir -p "$retained"
    for artifact in \
        noref_gene_map.all_gene_component_table.txt \
        noref_gene_map.pair_edges.tsv \
        noref_gene_map.pair_file_stats.tsv \
        noref_gene_map.summary.tsv
    do
        publish_required_artifact "$work" "$retained" "$artifact"
    done
    publish_matching_artifacts "$work" "$retained/evidence" \
        '*.log' '*.skipped.tsv' '*.gene_skipped_chroms.tsv' \
        '*.coverage_check.txt' '*.source_summary.txt' \
        '*.missing_segment_ids.txt'
    write_artifact_manifest "$retained"
    mv "$retained" "$final_dir"
    cleanup_scratch_dir "$WORK_ROOT" "$work"
    write_done_marker 1 "graph_mapping" "$final_dir"
    log "Completed module 1: $expected"
}

module_02_component_filter() {
    local input="$OUTPUT_DIR/01.graph_mapping/noref_gene_map.all_gene_component_table.txt"
    local final_dir="$OUTPUT_DIR/02.component_filter"
    local expected="$final_dir/10.filtered_component_table.txt"
    [[ -s "$input" ]] || die "module 2 input missing: $input"
    prepare_module 2 "$final_dir" "$expected"
    if (( SKIP_CURRENT == 1 )); then
        validate_table "$expected" "module_02_resume" --compare "$input" \
            >> "$RUN_INFO/logs/module_02.validation.tsv"
        [[ -s "$final_dir/all_samples.longest_protein.fa" ]] ||
            die "module 2 protein FASTA is missing"
        [[ -s "$final_dir/05.gene_structure_stats.tsv" ]] ||
            die "module 2 structure table is missing"
        [[ -s "$final_dir/artifact_manifest.tsv" ]] ||
            die "module 2 artifact manifest is missing"
        return
    fi
    local work
    work=$(new_work_dir 2)
    local retained="$work/.retained"
    CURRENT_MODULE="02.component_filter"
    log "Starting module 2: DIAMOND and gene-structure filtering"
    run_logged "$RUN_INFO/logs/module_02.component_filter.log" \
        env PYTHON="$PYTHON" PYTHON_WORKERS="$JOBS" FORCE=0 \
        DIAMOND_MODE=--more-sensitive \
        MAX_TARGET_SEQS="$FILTER_MAX_TARGET_SEQS" \
        STRONG_PIDENT="$STRONG_PIDENT" \
        STRONG_MIN_COV="$STRONG_MIN_COV" \
        STRONG_LENGTH_RATIO="$STRONG_LENGTH_RATIO" \
        MODERATE_PIDENT="$MODERATE_PIDENT" \
        MODERATE_MIN_COV="$MODERATE_MIN_COV" \
        MODERATE_LENGTH_RATIO="$MODERATE_LENGTH_RATIO" \
        BEST_SCORE_RATIO="$FILTER_BEST_SCORE_RATIO" \
        bash "$FILTER_MODULE" \
        -i "$input" \
        -d "$INPUT_VIEW/gff" \
        -g "$INPUT_VIEW/genome" \
        -o "$work" \
        -t "$THREADS"
    validate_table "$work/10.filtered_component_table.txt" "module_02" \
        --compare "$input" >> "$RUN_INFO/logs/module_02.validation.tsv"
    [[ -s "$work/all_samples.longest_protein.fa" ]] ||
        die "module 2 protein FASTA is missing"
    [[ -s "$work/05.gene_structure_stats.tsv" ]] ||
        die "module 2 structure table is missing"
    mkdir -p "$retained"
    for artifact in \
        10.filtered_component_table.txt \
        all_samples.longest_protein.fa \
        05.gene_structure_stats.tsv \
        06.edge_scores.tsv
    do
        publish_required_artifact "$work" "$retained" "$artifact"
    done
    for artifact in \
        05.missing_protein_or_structure.tsv \
        11.filtered_component_summary.tsv \
        12.original_to_filtered_component_trace.tsv \
        samples.txt
    do
        publish_optional_artifact "$work" "$retained" "$artifact"
    done
    if [[ -d "$work/logs" ]]; then
        mv "$work/logs" "$retained/logs"
    fi
    write_artifact_manifest "$retained"
    mv "$retained" "$final_dir"
    cleanup_scratch_dir "$WORK_ROOT" "$work"
    write_done_marker 2 "component_filter" "$final_dir"
    log "Completed module 2: $expected"
}

module_03_gene_score() {
    local input="$OUTPUT_DIR/02.component_filter/10.filtered_component_table.txt"
    local final_dir="$OUTPUT_DIR/03.gene_score"
    local expected="$final_dir/11.scored_gene_component_table.txt"
    [[ -s "$input" ]] || die "module 3 input missing: $input"
    prepare_module 3 "$final_dir" "$expected"
    if (( SKIP_CURRENT == 1 )); then
        validate_table "$expected" "module_03_resume" --compare "$input" \
            --gene-id-map "$final_dir/13.gene_id_mapping.tsv" \
            >> "$RUN_INFO/logs/module_03.validation.tsv"
        for path in \
            "$final_dir/score_tmp_file/05.expression_scores.tsv" \
            "$final_dir/score_tmp_file/08.singleton_score.tsv" \
            "$final_dir/score_tmp_file/07.pfam_scores.tsv" \
            "$final_dir/score_tmp_file/09.summary.txt" \
            "$final_dir/12.nocoding_gene_scores.tsv" \
            "$final_dir/13.gene_id_mapping.tsv" \
            "$final_dir/artifact_manifest.tsv"
        do
            [[ -s "$path" ]] || die "module 3 resume output is missing: $path"
        done
        if [[ "$SCORING_MODE" == "2" ]]; then
            for path in \
                "$final_dir/score_tmp_file/10.ml_model.json" \
                "$final_dir/score_tmp_file/11.ml_feature_scores.tsv" \
                "$final_dir/score_tmp_file/14.swissprot_rescue.tsv" \
                "$final_dir/score_tmp_file/15.swissprot_report.json"
            do
                [[ -s "$path" ]] ||
                    die "module 3 resume ML output is missing: $path"
            done
        fi
        return
    fi
    local work
    work=$(new_work_dir 3)
    local retained="$work/.retained"
    CURRENT_MODULE="03.gene_score"
    log "Starting module 3: all-gene scoring and noncoding ID marking"
    local -a expression_args=()
    if [[ "$EXPRESSION_ENABLED" == true ]]; then
        expression_args=(-e "$INPUT_VIEW/expression")
    fi
    local -a pfam_reuse_args=()
    if [[ "$PREVIOUS_PFAM_RESULTS" != "NA" ]]; then
        pfam_reuse_args=(--previous-pfam-results "$PREVIOUS_PFAM_RESULTS")
    fi
    local -a scoring_args=(
        -m "$SCORING_MODE"
        --ml-threshold "$ML_THRESHOLD"
        --ml-estimators "$ML_ESTIMATORS"
        --ml-random-seed "$ML_RANDOM_SEED"
        --ml-min-cds-length "$ML_MIN_CDS_LENGTH"
        --ml-min-hexamers "$ML_MIN_HEXAMERS"
        --ml-component-cosine "$ML_COMPONENT_COSINE"
        --swissprot-rescue "$SWISSPROT_RESCUE"
        --swissprot-strict-short-aa "$SWISSPROT_STRICT_SHORT_AA"
        --swissprot-tier-boundary-aa "$SWISSPROT_TIER_BOUNDARY_AA"
        --swissprot-short-pident "$SWISSPROT_SHORT_PIDENT"
        --swissprot-short-qcov "$SWISSPROT_SHORT_QCOV"
        --swissprot-short-evalue "$SWISSPROT_SHORT_EVALUE"
        --swissprot-long-pident "$SWISSPROT_LONG_PIDENT"
        --swissprot-long-qcov "$SWISSPROT_LONG_QCOV"
        --swissprot-long-evalue "$SWISSPROT_LONG_EVALUE"
        --swissprot-te-keywords "$SWISSPROT_TE_KEYWORDS"
    )
    if [[ -n "$SWISSPROT_DB" ]]; then
        scoring_args+=(--swissprot-db "$SWISSPROT_DB")
    fi
    run_logged "$RUN_INFO/logs/module_03.gene_score.log" \
        env PYTHON="$PYTHON" PGGT_CACHE_DIR="$PGGT_CACHE_DIR" \
        bash "$SCORE_MODULE" \
        -i "$input" \
        ${expression_args[@]+"${expression_args[@]}"} \
        -f "$INPUT_VIEW/genome" \
        -g "$INPUT_VIEW/gff" \
        -p "$PFAM_HMM" \
        -o "$work" \
        -t "$THREADS" \
        -j "$JOBS" \
        "${scoring_args[@]}" \
        ${pfam_reuse_args[@]+"${pfam_reuse_args[@]}"}
    validate_table "$work/11.scored_gene_component_table.txt" \
        "module_03" --compare "$input" \
        --gene-id-map "$work/13.gene_id_mapping.tsv" \
        >> "$RUN_INFO/logs/module_03.validation.tsv"
    [[ -s "$work/score_tmp_file/07.pfam_scores.tsv" ]] ||
        die "module 3 Pfam score table is missing"
    [[ -s "$work/score_tmp_file/09.summary.txt" ]] ||
        die "module 3 summary is missing"
    [[ -s "$work/12.nocoding_gene_scores.tsv" ]] ||
        die "module 3 nocoding marker table is missing"
    mkdir -p "$retained"
    for artifact in \
        11.scored_gene_component_table.txt \
        12.nocoding_gene_scores.tsv \
        13.gene_id_mapping.tsv \
        score_tmp_file/05.expression_scores.tsv \
        score_tmp_file/07.pfam_scores.tsv \
        score_tmp_file/08.singleton_score.tsv \
        score_tmp_file/09.summary.txt
    do
        publish_required_artifact "$work" "$retained" "$artifact"
    done
    publish_optional_artifact "$work" "$retained" \
        score_tmp_file/06.pfam.hmmscan.log
    if [[ "$SCORING_MODE" == "2" ]]; then
        publish_required_artifact "$work" "$retained" \
            score_tmp_file/10.ml_model.json
        publish_required_artifact "$work" "$retained" \
            score_tmp_file/11.ml_feature_scores.tsv
        publish_required_artifact "$work" "$retained" \
            score_tmp_file/14.swissprot_rescue.tsv
        publish_required_artifact "$work" "$retained" \
            score_tmp_file/15.swissprot_report.json
        publish_optional_artifact "$work" "$retained" \
            score_tmp_file/12.swissprot_queries.faa
        publish_optional_artifact "$work" "$retained" \
            score_tmp_file/13.swissprot_hits.tsv
    fi
    write_artifact_manifest "$retained"
    mv "$retained" "$final_dir"
    cleanup_scratch_dir "$WORK_ROOT" "$work"
    write_done_marker 3 "gene_score" "$final_dir"
    log "Completed module 3: $expected"
}

module_04_component_cnv() {
    local input="$OUTPUT_DIR/03.gene_score/11.scored_gene_component_table.txt"
    local protein="$OUTPUT_DIR/02.component_filter/all_samples.longest_protein.fa"
    local structure="$OUTPUT_DIR/02.component_filter/05.gene_structure_stats.tsv"
    local pfam_scores="$OUTPUT_DIR/03.gene_score/score_tmp_file/07.pfam_scores.tsv"
    local gene_id_map="$OUTPUT_DIR/03.gene_score/13.gene_id_mapping.tsv"
    local final_dir="$OUTPUT_DIR/04.component_cnv"
    local expected="$final_dir/04.orthogroup/singleton_orthogroup_component_table.txt"
    for path in "$input" "$protein" "$structure" "$pfam_scores" "$gene_id_map"; do
        [[ -s "$path" ]] || die "module 4 input missing: $path"
    done
    prepare_module 4 "$final_dir" "$expected"
    if (( SKIP_CURRENT == 1 )); then
        validate_table "$expected" "module_04_resume" --compare "$input" \
            >> "$RUN_INFO/logs/module_04.validation.tsv"
        [[ -s "$final_dir/artifact_manifest.tsv" ]] ||
            die "module 4 artifact manifest is missing"
        return
    fi
    local work
    work=$(new_work_dir 4)
    CURRENT_MODULE="04.component_cnv"
    log "Starting module 4: Miniprot/Pfam singleton re-clustering"
    run_logged "$RUN_INFO/logs/module_04.component_cnv.log" \
        env PYTHON="$PYTHON" MINIPROT=miniprot \
        PGGT_CACHE_DIR="$PGGT_CACHE_DIR" \
        bash "$CNV_MODULE" \
        --component-table "$input" \
        --protein-fasta "$protein" \
        --structure "$structure" \
        --pfam-scores "$pfam_scores" \
        --gene-id-map "$gene_id_map" \
        --genome-dir "$INPUT_VIEW/genome" \
        --samples "${SAMPLES[*]}" \
        --output-dir "$work" \
        --threads "$THREADS" \
        --parallel-jobs "$CNV_JOBS" \
        --min-pident "$CNV_MIN_PIDENT" \
        --min-min-cov "$CNV_MIN_COV" \
        --min-length-ratio "$CNV_MIN_LENGTH_RATIO" \
        --best-score-ratio "$CNV_BEST_SCORE_RATIO" \
        --min-gene-overlap "$MIN_GENE_OVERLAP" \
        --max-frameshifts "$MAX_FRAMESHIFTS" \
        --max-stop-codons "$MAX_STOP_CODONS" \
        --miniprot-secondary "$MINIPROT_SECONDARY"
    validate_table \
        "$work/04.orthogroup/singleton_orthogroup_component_table.txt" \
        "module_04" --compare "$input" \
        >> "$RUN_INFO/logs/module_04.validation.tsv"
    mv "$work" "$final_dir"
    write_done_marker 4 "component_cnv" "$final_dir"
    log "Completed module 4: $expected"
}

validate_gene_exports() {
    "$PYTHON" "$SCRIPT_DIR/validate_gene_exports.py" --module "$1" --directory "$2" --samples "${SAMPLES[@]}"
}

module_05_allele_cnv_pav() {
    local input="$OUTPUT_DIR/04.component_cnv/04.orthogroup/singleton_orthogroup_component_table.txt"
    local final_dir="$OUTPUT_DIR/05.allele_CNV_PAV"
    local expected="$final_dir/allele_CNV_PAV_component_table.txt"
    local expected_gfa="$final_dir/W_gfa/allele_CNV_PAV.W.gfa"
    local gene_id_map="$OUTPUT_DIR/03.gene_score/13.gene_id_mapping.tsv"
    [[ -s "$input" ]] || die "module 5 input missing: $input"
    prepare_module 5 "$final_dir" "$expected"
    if (( SKIP_CURRENT == 1 )); then
        [[ -f "$expected_gfa" ]] ||
            die "module 5 resume GFA is missing: $expected_gfa"
        validate_gene_exports 5 "$final_dir"
        [[ -s "$final_dir/artifact_manifest.tsv" ]] ||
            die "module 5 artifact manifest is missing"
        for sample in "${SAMPLES[@]}"; do
            [[ -f "$final_dir/W_gfa/$sample.W.gfa" ]] ||
                die "module 5 resume GFA is missing for $sample"
        done
        return
    fi
    local work
    work=$(new_work_dir 5)
    CURRENT_MODULE="05.allele_CNV_PAV"
    log "Starting module 5: compact table and W-only GFA generation"
    run_logged "$RUN_INFO/logs/module_05.allele_CNV_PAV.log" \
        env PYTHON="$PYTHON" bash "$ALLELE_MODULE" \
        --component-table "$input" \
        --samples-file "$SAMPLES_FILE" \
        --gff-dir "$INPUT_VIEW/gff" \
        --gene-id-map "$gene_id_map" \
        --output-dir "$work" \
        --representative-seed "$REPRESENTATIVE_SEED"
    validate_gene_exports 5 "$work"
    [[ -s "$work/allele_CNV_PAV_component_table.txt" ]] ||
        die "module 5 compact table is missing"
    [[ -f "$work/W_gfa/allele_CNV_PAV.W.gfa" ]] ||
        die "module 5 combined W-only GFA is missing"
    for sample in "${SAMPLES[@]}"; do
        [[ -f "$work/W_gfa/$sample.W.gfa" ]] ||
            die "module 5 W-only GFA is missing for $sample"
    done
    write_artifact_manifest "$work"
    mv "$work" "$final_dir"
    write_done_marker 5 "allele_CNV_PAV" "$final_dir"
    log "Completed module 5: $expected"
}

module_06_coding_gene_gff() {
    local gene_id_map="$OUTPUT_DIR/03.gene_score/13.gene_id_mapping.tsv"
    local final_dir="$OUTPUT_DIR/06.coding_gene_gff"
    local expected="$final_dir/coding_gene_gff_summary.tsv"
    [[ -s "$gene_id_map" ]] || die "module 6 input missing: $gene_id_map"
    prepare_module 6 "$final_dir" "$expected"
    if (( SKIP_CURRENT == 1 )); then
        validate_gene_exports 6 "$final_dir"
        for sample in "${SAMPLES[@]}"; do
            [[ -f "$final_dir/$sample.protein_coding.gff3" ]] ||
                die "module 6 resume GFF is missing for $sample"
        done
        [[ -s "$final_dir/artifact_manifest.tsv" ]] ||
            die "module 6 artifact manifest is missing"
        return
    fi
    local work
    work=$(new_work_dir 6)
    CURRENT_MODULE="06.coding_gene_gff"
    log "Starting module 6: all-gene and PASS-gene GFF generation"
    run_logged "$RUN_INFO/logs/module_06.coding_gene_gff.log" \
        env PYTHON="$PYTHON" bash "$CODING_GFF_MODULE" \
        --gene-id-map "$gene_id_map" \
        --samples-file "$SAMPLES_FILE" \
        --gff-dir "$INPUT_VIEW/gff" \
        --output-dir "$work" \
        --parallel-jobs "$JOBS"
    validate_gene_exports 6 "$work"
    [[ -s "$work/coding_gene_gff_summary.tsv" ]] ||
        die "module 6 summary is missing"
    for sample in "${SAMPLES[@]}"; do
        [[ -f "$work/$sample.protein_coding.gff3" ]] ||
            die "module 6 coding GFF is missing for $sample"
    done
    write_artifact_manifest "$work"
    mv "$work" "$final_dir"
    write_done_marker 6 "coding_gene_gff" "$final_dir"
    log "Completed module 6: $expected"
}

print_plan >> "$MAIN_LOG"
log "PGGT $VERSION started"
for step in 1 2 3 4 5 6; do
    if (( step < FROM_STEP || step > TO_STEP )); then
        continue
    fi
    case "$step" in
        1) module_01_graph_mapping ;;
        2) module_02_component_filter ;;
        3) module_03_gene_score ;;
        4) module_04_component_cnv ;;
        5) module_05_allele_cnv_pav ;;
        6) module_06_coding_gene_gff ;;
    esac
done

CURRENT_MODULE="finalization"
{
    printf 'status\tcompleted\n'
    printf 'pggt_version\t%s\n' "$VERSION"
    printf 'completed_modules\t%s-%s\n' "$FROM_STEP" "$TO_STEP"
    printf 'end_time\t%s\n' "$(date '+%F %T %z')"
    if [[ -s "$OUTPUT_DIR/05.allele_CNV_PAV/allele_CNV_PAV_component_table.txt" ]]; then
        printf 'final_component_table\t%s\n' \
            "$OUTPUT_DIR/05.allele_CNV_PAV/allele_CNV_PAV_component_table.txt"
        printf 'copy_number_table\t%s\n' "$OUTPUT_DIR/05.allele_CNV_PAV/PAV_CNV.copy_number.tsv"
        printf 'all_genes_W_gfa\t%s\n' "$OUTPUT_DIR/05.allele_CNV_PAV/W_gfa/all_genes/all_genes.W.gfa"
        printf 'protein_coding_W_gfa\t%s\n' "$OUTPUT_DIR/05.allele_CNV_PAV/W_gfa/protein_coding/protein_coding.W.gfa"
        printf 'final_W_gfa\t%s\n' \
            "$OUTPUT_DIR/05.allele_CNV_PAV/W_gfa/allele_CNV_PAV.W.gfa"
    else
        printf 'final_component_table\t%s\n' \
            "$OUTPUT_DIR/04.component_cnv/04.orthogroup/singleton_orthogroup_component_table.txt"
    fi
    if [[ -s "$OUTPUT_DIR/03.gene_score/12.nocoding_gene_scores.tsv" ]]; then
        printf 'nocoding_gene_scores\t%s\n' \
            "$OUTPUT_DIR/03.gene_score/12.nocoding_gene_scores.tsv"
    fi
    if [[ -s "$OUTPUT_DIR/06.coding_gene_gff/coding_gene_gff_summary.tsv" ]]; then
        printf 'coding_gene_gff_dir\t%s\n' \
            "$OUTPUT_DIR/06.coding_gene_gff"
    fi
} > "$RUN_INFO/run_completed.tsv"

trap - EXIT
log "PGGT completed successfully"
if [[ -s "$OUTPUT_DIR/05.allele_CNV_PAV/allele_CNV_PAV_component_table.txt" ]]; then
    echo "Final table:"
    echo "$OUTPUT_DIR/05.allele_CNV_PAV/allele_CNV_PAV_component_table.txt"
    echo "Integer PAV/CNV matrix:"
    echo "$OUTPUT_DIR/05.allele_CNV_PAV/PAV_CNV.copy_number.tsv"
    echo "Protein-coding W-only GFA:"
    echo "$OUTPUT_DIR/05.allele_CNV_PAV/W_gfa/protein_coding/protein_coding.W.gfa"
    echo "All-gene W-only GFA (compatibility path):"
    echo "$OUTPUT_DIR/05.allele_CNV_PAV/W_gfa/allele_CNV_PAV.W.gfa"
elif [[ -s "$OUTPUT_DIR/04.component_cnv/04.orthogroup/singleton_orthogroup_component_table.txt" ]]; then
    echo "Final table:"
    echo "$OUTPUT_DIR/04.component_cnv/04.orthogroup/singleton_orthogroup_component_table.txt"
fi
if [[ -s "$OUTPUT_DIR/03.gene_score/12.nocoding_gene_scores.tsv" ]]; then
    echo "Nocoding gene scores:"
    echo "$OUTPUT_DIR/03.gene_score/12.nocoding_gene_scores.tsv"
fi
if [[ -s "$OUTPUT_DIR/06.coding_gene_gff/coding_gene_gff_summary.tsv" ]]; then
    echo "All-gene and protein-coding GFF directory:"
    echo "$OUTPUT_DIR/06.coding_gene_gff"
fi
