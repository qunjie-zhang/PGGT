#!/bin/bash
set -euo pipefail
PYTHON="${PYTHON:-python3}"

usage() {
cat <<USAGE
Usage:

bash run_diamond_structure_filter.sh \\
  -i /path/to/noref_gene_map.all_gene_component_table.txt \\
  -d /path/to/gff_dir \\
  -g /path/to/genome_fasta_dir \\
  -o /path/to/output_dir \\
  -t 16

Required options:
  -i  Component mapping table.
  -d  GFF directory. Expected files: SAMPLE.renamed.sorted.chr.gff3.
  -g  Genome FASTA directory. The script searches SAMPLE.fa/fasta/fna or files containing SAMPLE.
  -o  Output directory.
  -t  DIAMOND threads. Default: THREADS env var or 16.
  -h  Show this help.

Optional environment variables:
  THREADS=16
  FORCE=0
  DIAMOND_MODE=--more-sensitive
  MAX_TARGET_SEQS=200
  STRONG_PIDENT=85
  STRONG_MIN_COV=0.80
  STRONG_LENGTH_RATIO=0.70
  MODERATE_PIDENT=80
  MODERATE_MIN_COV=0.70
  MODERATE_LENGTH_RATIO=0.50
  BEST_SCORE_RATIO=0.90
USAGE
}

COMPONENT_TABLE=""
GFF_DIR=""
GENOME_DIR=""
OUTDIR=""
THREADS=${THREADS:-16}
PYTHON_WORKERS=${PYTHON_WORKERS:-1}

while getopts ":i:d:g:o:t:h" opt
do
    case "${opt}" in
        i) COMPONENT_TABLE=${OPTARG} ;;
        d) GFF_DIR=${OPTARG} ;;
        g) GENOME_DIR=${OPTARG} ;;
        o) OUTDIR=${OPTARG} ;;
        t) THREADS=${OPTARG} ;;
        h) usage; exit 0 ;;
        :) echo "ERROR: option -${OPTARG} requires a value"; usage; exit 1 ;;
        \?) echo "ERROR: invalid option -${OPTARG}"; usage; exit 1 ;;
    esac
done

if [[ -z "${COMPONENT_TABLE}" || -z "${GFF_DIR}" || -z "${GENOME_DIR}" || -z "${OUTDIR}" ]]
then
    echo "ERROR: -i, -d, -g and -o are required"
    usage
    exit 1
fi

COMPONENT_TABLE=$(readlink -f "${COMPONENT_TABLE}")
GFF_DIR=$(readlink -f "${GFF_DIR}")
GENOME_DIR=$(readlink -f "${GENOME_DIR}")
OUTDIR=$(readlink -m "${OUTDIR}")
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

FORCE=${FORCE:-0}
DIAMOND_MODE=${DIAMOND_MODE:---more-sensitive}
MAX_TARGET_SEQS=${MAX_TARGET_SEQS:-200}
STRONG_PIDENT=${STRONG_PIDENT:-85}
STRONG_MIN_COV=${STRONG_MIN_COV:-0.80}
STRONG_LENGTH_RATIO=${STRONG_LENGTH_RATIO:-0.70}
MODERATE_PIDENT=${MODERATE_PIDENT:-80}
MODERATE_MIN_COV=${MODERATE_MIN_COV:-0.70}
MODERATE_LENGTH_RATIO=${MODERATE_LENGTH_RATIO:-0.50}
BEST_SCORE_RATIO=${BEST_SCORE_RATIO:-0.90}

if ! [[ "${THREADS}" =~ ^[0-9]+$ && "${THREADS}" -gt 0 ]]
then
    echo "ERROR: -t/THREADS must be a positive integer"
    exit 1
fi
if ! [[ "${PYTHON_WORKERS}" =~ ^[0-9]+$ && "${PYTHON_WORKERS}" -gt 0 ]]
then
    echo "ERROR: PYTHON_WORKERS must be a positive integer"
    exit 1
fi

for path in "${COMPONENT_TABLE}" "${GFF_DIR}" "${GENOME_DIR}"
do
    if [[ ! -e "${path}" ]]
    then
        echo "ERROR: missing input path: ${path}"
        exit 1
    fi
done

if ! command -v diamond >/dev/null 2>&1
then
    echo "ERROR: diamond is not available in current environment"
    exit 1
fi
if ! command -v "${PYTHON}" >/dev/null 2>&1
then
    echo "ERROR: Python is not available in current environment: ${PYTHON}"
    exit 1
fi

mkdir -p "${OUTDIR}"
LOG_DIR="${OUTDIR}/logs"
mkdir -p "${LOG_DIR}"

FINAL_TABLE="${OUTDIR}/10.filtered_component_table.txt"
if [[ -e "${FINAL_TABLE}" && "${FORCE}" != "1" ]]
then
    echo "ERROR: final output already exists: ${FINAL_TABLE}"
    echo "Set FORCE=1 to overwrite outputs in this directory."
    exit 1
fi

echo "=========================================="
echo "DIAMOND + gene-structure component filtering"
echo "Component table: ${COMPONENT_TABLE}"
echo "GFF dir: ${GFF_DIR}"
echo "Genome dir: ${GENOME_DIR}"
echo "Output dir: ${OUTDIR}"
echo "Threads: ${THREADS}"
echo "DIAMOND mode: ${DIAMOND_MODE}"
echo "Max target seqs: ${MAX_TARGET_SEQS}"
echo "=========================================="

"${PYTHON}" "${SCRIPT_DIR}/01_parse_component_table.py" \
    --component-table "${COMPONENT_TABLE}" \
    --out-members "${OUTDIR}/01.component_gene_members.tsv" \
    --out-pairs "${OUTDIR}/02.candidate_gene_pairs.tsv" \
    --out-samples "${OUTDIR}/samples.txt" \
    > "${LOG_DIR}/01_parse_component_table.log" 2>&1

"${PYTHON}" "${SCRIPT_DIR}/02_extract_longest_proteins_and_structure.py" \
    --members "${OUTDIR}/01.component_gene_members.tsv" \
    --samples "${OUTDIR}/samples.txt" \
    --gff-dir "${GFF_DIR}" \
    --genome-dir "${GENOME_DIR}" \
    --out-protein "${OUTDIR}/all_samples.longest_protein.fa" \
    --out-structure "${OUTDIR}/05.gene_structure_stats.tsv" \
    --out-missing "${OUTDIR}/05.missing_protein_or_structure.tsv" \
    --workers "${PYTHON_WORKERS}" \
    > "${LOG_DIR}/02_extract_longest_proteins_and_structure.log" 2>&1

if [[ ! -s "${OUTDIR}/all_samples.longest_protein.fa" ]]
then
    echo "ERROR: no protein sequence was extracted"
    exit 1
fi

diamond makedb \
    --in "${OUTDIR}/all_samples.longest_protein.fa" \
    -d "${OUTDIR}/all_samples.longest_protein" \
    > "${LOG_DIR}/03_diamond_makedb.log" 2>&1

diamond blastp \
    -d "${OUTDIR}/all_samples.longest_protein.dmnd" \
    -q "${OUTDIR}/all_samples.longest_protein.fa" \
    --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore \
    --evalue 1e-5 \
    --id 50 \
    --query-cover 30 \
    --subject-cover 30 \
    --threads "${THREADS}" \
    --max-target-seqs "${MAX_TARGET_SEQS}" \
    ${DIAMOND_MODE} \
    2> "${LOG_DIR}/03_diamond_blastp.log" \
    | "${PYTHON}" "${SCRIPT_DIR}/03_filter_diamond_hits_to_component_pairs.py" \
        --candidate-pairs "${OUTDIR}/02.candidate_gene_pairs.tsv" \
        --diamond-raw - \
        --out "${OUTDIR}/04.diamond_hits.component_candidates.tsv" \
        > "${LOG_DIR}/04_filter_diamond_hits_to_component_pairs.log" 2>&1

"${PYTHON}" "${SCRIPT_DIR}/04_score_and_filter_edges.py" \
    --candidate-pairs "${OUTDIR}/02.candidate_gene_pairs.tsv" \
    --diamond-candidates "${OUTDIR}/04.diamond_hits.component_candidates.tsv" \
    --structure "${OUTDIR}/05.gene_structure_stats.tsv" \
    --out-scores "${OUTDIR}/06.edge_scores.tsv" \
    --out-keep "${OUTDIR}/08.filtered_edges.high_confidence.tsv" \
    --out-reject "${OUTDIR}/09.filtered_edges.rejected.tsv" \
    --strong-pident "${STRONG_PIDENT}" \
    --strong-min-cov "${STRONG_MIN_COV}" \
    --strong-length-ratio "${STRONG_LENGTH_RATIO}" \
    --moderate-pident "${MODERATE_PIDENT}" \
    --moderate-min-cov "${MODERATE_MIN_COV}" \
    --moderate-length-ratio "${MODERATE_LENGTH_RATIO}" \
    --best-score-ratio "${BEST_SCORE_RATIO}" \
    > "${LOG_DIR}/05_score_and_filter_edges.log" 2>&1

"${PYTHON}" "${SCRIPT_DIR}/05_build_filtered_component_table.py" \
    --members "${OUTDIR}/01.component_gene_members.tsv" \
    --samples "${OUTDIR}/samples.txt" \
    --keep-edges "${OUTDIR}/08.filtered_edges.high_confidence.tsv" \
    --out-table "${OUTDIR}/10.filtered_component_table.txt" \
    --out-trace "${OUTDIR}/12.original_to_filtered_component_trace.tsv" \
    > "${LOG_DIR}/06_build_filtered_component_table.log" 2>&1

"${PYTHON}" "${SCRIPT_DIR}/06_summarize_filter_result.py" \
    --members "${OUTDIR}/01.component_gene_members.tsv" \
    --scores "${OUTDIR}/06.edge_scores.tsv" \
    --filtered-table "${OUTDIR}/10.filtered_component_table.txt" \
    --out "${OUTDIR}/11.filtered_component_summary.tsv" \
    > "${LOG_DIR}/07_summarize_filter_result.log" 2>&1

echo "=========================================="
echo "All done"
echo "Filtered component table: ${OUTDIR}/10.filtered_component_table.txt"
echo "Summary: ${OUTDIR}/11.filtered_component_summary.tsv"
echo "Kept edges: ${OUTDIR}/08.filtered_edges.high_confidence.tsv"
echo "Rejected edges: ${OUTDIR}/09.filtered_edges.rejected.tsv"
echo "Logs: ${LOG_DIR}"
echo "=========================================="
