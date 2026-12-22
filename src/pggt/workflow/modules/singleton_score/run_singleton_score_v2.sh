#!/usr/bin/env bash
set -euo pipefail
PYTHON="${PYTHON:-python3}"

usage() {
  cat <<'USAGE'
Usage:
  bash run_singleton_score_v2.sh \
    -i <10.filtered_component_table.txt> \
    [-e <expression_dir>] \
    -f <fasta_dir> \
    -g <gff_dir> \
    -p <Pfam-A.hmm> \
    -o <output_dir> \
    [-m <1|2>] \
    [-t <total_threads>] [-j <parallel_jobs>] \
    [--previous-pfam-results <FILE_OR_DIR>] [--force]

Options:
  -i, --input       input component table
  -e, --expression  optional expression matrix directory; omit to skip expression scoring
  -f, --fasta      genome FASTA directory
  -g, --gff        GFF/GFF3 directory
  -p, --pfam       Pfam-A.hmm path
  -o, --output     output directory
  -m, --scoring-mode
                   1: original rule scoring (default); 2: k-mer Bagging-PU
      --ml-threshold FLOAT
                   mode-2 coding-like score threshold; default: 0.18
      --ml-estimators N
                   mode-2 Bagging-PU ensemble size; default: 10
      --ml-random-seed N
                   mode-2 reproducible random seed; default: 20261113
      --ml-min-cds-length N
                   minimum positive-seed CDS length; default: 90 nt
      --ml-min-hexamers N
                   minimum frame-aware hexamer count; default: 10
      --ml-component-cosine FLOAT
                   same-component k-mer transfer threshold; default: 0.95
      --swissprot-rescue MODE
                   mode-2 rescue: auto|required|off; default: auto
      --swissprot-db FILE
                   Swiss-Prot DIAMOND database (.dmnd)
      --swissprot-strict-short-aa N
                   use strict hit thresholds below N aa; default: 100
      --swissprot-tier-boundary-aa N
                   SHORT/LONG rescue label boundary; default: 200
      --swissprot-short-pident FLOAT
                   strict-short minimum identity percent; default: 40
      --swissprot-short-qcov FLOAT
                   strict-short minimum query coverage; default: 0.70
      --swissprot-short-evalue FLOAT
                   strict-short maximum E-value; default: 1e-5
      --swissprot-long-pident FLOAT
                   regular minimum identity percent; default: 30
      --swissprot-long-qcov FLOAT
                   regular minimum query coverage; default: 0.50
      --swissprot-long-evalue FLOAT
                   regular maximum E-value; default: 1e-10
      --swissprot-te-keywords LIST
                   comma-separated hit-title keywords to reject
  -t, --threads    total CPU cores for Pfam scanning; default: 20
  -j, --parallel-jobs
                   concurrent hmmscan processes; default: 1
      --previous-pfam-results
                   previous 07.pfam_scores.tsv or PGGT result directory;
                   matching protein hashes are reused and missing hashes run
      --force      overwrite existing scored and nocoding output tables
  -h, --help       show this help
USAGE
}

INPUT_TABLE=""
EXPRESSION_DIR=""
FASTA_DIR=""
GFF_DIR=""
PFAM_HMM=""
OUTPUT_DIR=""
THREADS=20
PARALLEL_JOBS=1
SCORING_MODE=1
ML_THRESHOLD=0.18
ML_ESTIMATORS=10
ML_RANDOM_SEED=20261113
ML_MIN_CDS_LENGTH=90
ML_MIN_HEXAMERS=10
ML_COMPONENT_COSINE=0.95
SWISSPROT_RESCUE=auto
SWISSPROT_DB=""
SWISSPROT_STRICT_SHORT_AA=100
SWISSPROT_TIER_BOUNDARY_AA=200
SWISSPROT_SHORT_PIDENT=40
SWISSPROT_SHORT_QCOV=0.70
SWISSPROT_SHORT_EVALUE=1e-5
SWISSPROT_LONG_PIDENT=30
SWISSPROT_LONG_QCOV=0.50
SWISSPROT_LONG_EVALUE=1e-10
SWISSPROT_TE_KEYWORDS=transposon,retrotransposon,transposase,retroviral,gag-pol,retroelement
PREVIOUS_PFAM_RESULTS=""
FORCE_ARG=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    -i|--input)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      INPUT_TABLE=$2
      shift 2
      ;;
    -e|--expression)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      EXPRESSION_DIR=$2
      shift 2
      ;;
    -f|--fasta)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      FASTA_DIR=$2
      shift 2
      ;;
    -g|--gff)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      GFF_DIR=$2
      shift 2
      ;;
    -p|--pfam)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      PFAM_HMM=$2
      shift 2
      ;;
    -o|--output)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      OUTPUT_DIR=$2
      shift 2
      ;;
    -m|--scoring-mode)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      SCORING_MODE=$2
      shift 2
      ;;
    --ml-threshold)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      ML_THRESHOLD=$2
      shift 2
      ;;
    --ml-estimators)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      ML_ESTIMATORS=$2
      shift 2
      ;;
    --ml-random-seed)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      ML_RANDOM_SEED=$2
      shift 2
      ;;
    --ml-min-cds-length)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      ML_MIN_CDS_LENGTH=$2
      shift 2
      ;;
    --ml-min-hexamers)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      ML_MIN_HEXAMERS=$2
      shift 2
      ;;
    --ml-component-cosine)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      ML_COMPONENT_COSINE=$2
      shift 2
      ;;
    --swissprot-rescue)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      SWISSPROT_RESCUE=$2
      shift 2
      ;;
    --swissprot-db)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      SWISSPROT_DB=$2
      shift 2
      ;;
    --swissprot-strict-short-aa)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      SWISSPROT_STRICT_SHORT_AA=$2
      shift 2
      ;;
    --swissprot-tier-boundary-aa)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      SWISSPROT_TIER_BOUNDARY_AA=$2
      shift 2
      ;;
    --swissprot-short-pident)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      SWISSPROT_SHORT_PIDENT=$2
      shift 2
      ;;
    --swissprot-short-qcov)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      SWISSPROT_SHORT_QCOV=$2
      shift 2
      ;;
    --swissprot-short-evalue)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      SWISSPROT_SHORT_EVALUE=$2
      shift 2
      ;;
    --swissprot-long-pident)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      SWISSPROT_LONG_PIDENT=$2
      shift 2
      ;;
    --swissprot-long-qcov)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      SWISSPROT_LONG_QCOV=$2
      shift 2
      ;;
    --swissprot-long-evalue)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      SWISSPROT_LONG_EVALUE=$2
      shift 2
      ;;
    --swissprot-te-keywords)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      SWISSPROT_TE_KEYWORDS=$2
      shift 2
      ;;
    -t|--threads)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      THREADS=$2
      shift 2
      ;;
    -j|--parallel-jobs)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      PARALLEL_JOBS=$2
      shift 2
      ;;
    --previous-pfam-results)
      [[ $# -ge 2 ]] || { echo "ERROR: missing value for $1" >&2; exit 1; }
      PREVIOUS_PFAM_RESULTS=$2
      shift 2
      ;;
    --force)
      FORCE_ARG="--force"
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "ERROR: unknown option: $1" >&2
      usage >&2
      exit 1
      ;;
  esac
done

for required in INPUT_TABLE FASTA_DIR GFF_DIR PFAM_HMM OUTPUT_DIR; do
  if [[ -z "${!required}" ]]; then
    echo "ERROR: missing required option for ${required}" >&2
    usage >&2
    exit 1
  fi
done

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
if ! command -v "$PYTHON" >/dev/null 2>&1; then
  echo "ERROR: Python is not available in current environment: $PYTHON" >&2
  exit 1
fi
if ! [[ "$THREADS" =~ ^[1-9][0-9]*$ ]]; then
  echo "ERROR: threads must be a positive integer: $THREADS" >&2
  exit 1
fi
if ! [[ "$PARALLEL_JOBS" =~ ^[1-9][0-9]*$ ]]; then
  echo "ERROR: parallel jobs must be a positive integer: $PARALLEL_JOBS" >&2
  exit 1
fi
if (( PARALLEL_JOBS > THREADS )); then
  echo "ERROR: parallel jobs cannot exceed total threads: $PARALLEL_JOBS > $THREADS" >&2
  exit 1
fi
if [[ "$SCORING_MODE" != "1" && "$SCORING_MODE" != "2" ]]; then
  echo "ERROR: scoring mode must be 1 or 2: $SCORING_MODE" >&2
  exit 1
fi
if [[ "$SWISSPROT_RESCUE" != "auto" && "$SWISSPROT_RESCUE" != "required" && "$SWISSPROT_RESCUE" != "off" ]]; then
  echo "ERROR: Swiss-Prot rescue must be auto, required, or off: $SWISSPROT_RESCUE" >&2
  exit 1
fi
if [[ "$SWISSPROT_RESCUE" == "required" && -z "$SWISSPROT_DB" ]]; then
  echo "ERROR: --swissprot-rescue required needs --swissprot-db" >&2
  exit 1
fi
PREVIOUS_ARGS=()
if [[ -n "$PREVIOUS_PFAM_RESULTS" ]]; then
  PREVIOUS_ARGS=(--previous-pfam-results "$PREVIOUS_PFAM_RESULTS")
fi

EXPRESSION_ARGS=()
if [[ -n "$EXPRESSION_DIR" ]]; then
  EXPRESSION_ARGS=(--expression-dir "$EXPRESSION_DIR")
fi

SWISSPROT_DB_ARGS=()
if [[ -n "$SWISSPROT_DB" ]]; then
  SWISSPROT_DB_ARGS=(--swissprot-db "$SWISSPROT_DB")
fi

exec "$PYTHON" "$SCRIPT_DIR/singleton_score_pipeline.py" \
  --component-table "$INPUT_TABLE" \
  ${EXPRESSION_ARGS[@]+"${EXPRESSION_ARGS[@]}"} \
  --fasta-dir "$FASTA_DIR" \
  --gff-dir "$GFF_DIR" \
  --pfam-hmm "$PFAM_HMM" \
  --output-dir "$OUTPUT_DIR" \
  --scoring-mode "$SCORING_MODE" \
  --ml-threshold "$ML_THRESHOLD" \
  --ml-estimators "$ML_ESTIMATORS" \
  --ml-random-seed "$ML_RANDOM_SEED" \
  --ml-min-cds-length "$ML_MIN_CDS_LENGTH" \
  --ml-min-hexamers "$ML_MIN_HEXAMERS" \
  --ml-component-cosine "$ML_COMPONENT_COSINE" \
  --swissprot-rescue "$SWISSPROT_RESCUE" \
  ${SWISSPROT_DB_ARGS[@]+"${SWISSPROT_DB_ARGS[@]}"} \
  --swissprot-strict-short-aa "$SWISSPROT_STRICT_SHORT_AA" \
  --swissprot-tier-boundary-aa "$SWISSPROT_TIER_BOUNDARY_AA" \
  --swissprot-short-pident "$SWISSPROT_SHORT_PIDENT" \
  --swissprot-short-qcov "$SWISSPROT_SHORT_QCOV" \
  --swissprot-short-evalue "$SWISSPROT_SHORT_EVALUE" \
  --swissprot-long-pident "$SWISSPROT_LONG_PIDENT" \
  --swissprot-long-qcov "$SWISSPROT_LONG_QCOV" \
  --swissprot-long-evalue "$SWISSPROT_LONG_EVALUE" \
  --swissprot-te-keywords "$SWISSPROT_TE_KEYWORDS" \
  --threads "$THREADS" \
  --parallel-jobs "$PARALLEL_JOBS" \
  ${PREVIOUS_ARGS[@]+"${PREVIOUS_ARGS[@]}"} \
  $FORCE_ARG
