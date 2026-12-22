#!/bin/bash
set -euo pipefail
PYTHON="${PYTHON:-python3}"

usage() {
cat <<USAGE
Usage:

bash run_graph_mapping_allgenome_noref.sh \\
  -g /path/to/Representive-Group.gfa \\
  -d /path/to/01.rename_sort_chr_gff \\
  -s "B73 EIL02 EIL31 EIL08 EIL37" \\
  -p /path/to/script-noref \\
  -o graph_mapping_allgenome_noref \\
  -t 8 \\
  -m 16 \\
  -j 2 \\
  -q 5 \\
  -L 100000 \\
  -D 1000

Options:
  -g   Whole-genome GFA file.
  -d   GFF3 directory. Expected names: SAMPLE.renamed.sorted.chr.gff3.
  -s   Sample list, quoted.
  -p   Directory containing helper Python scripts. Default: current directory.
  -o   Output directory. Default: graph_gene_mapping_allgenome_noref_out.
  -t   Threads for W-path extraction and segment-position calculation. Default: 4.
  -m   Max in-flight tasks for 2.segment-pos-threaded-lowmem.py. Default: 8.
  -j   Number of samples/pairs to process in parallel. Default: 2.
  -q   W records per chunk for fast_extract_w_segments_and_s_parallel.py. Default: 5.
  -n   Test mode: keep first n genes per sample after chromosome-name normalization. Default: 0.
  -P   Output prefix for shared files. Default: all.
  -L   Max projected interval length in target-sample coordinates. Default: 100000.
  -D   Max numeric segment-ID distance allowed when nearest_seg_id() fills a missing endpoint. Default: 1000.
  -h   Show this help.

Notes:
  This no-reference version does not choose one sample as a permanent reference.
  It computes pairwise directed projections for all ordered sample pairs:

      QUERY gene interval -> TARGET segment coordinates -> TARGET genes

  Each pairwise hit is converted to an undirected gene-gene edge, and all genes
  from all samples are grouped by connected components. The main output is:

      noref_gene_map.all_gene_component_table.txt

  This table contains all genes from all samples, including singleton genes with
  no cross-sample hit.
USAGE
}

GFA=""
GFF_DIR=""
SAMPLES=""
SCRIPT_DIR="."
OUTDIR="graph_gene_mapping_allgenome_noref_out"
THREADS=4
MAX_INFLIGHT=8
JOBS=2
CHUNK_LINES=5
TEST_N=0
PREFIX="all"
MAX_PROJECTION_LENGTH=100000
MAX_NEAREST_ID_DISTANCE=1000

while getopts ":g:d:s:p:o:t:m:j:q:n:P:L:D:h" opt
do
    case ${opt} in
        g) GFA=${OPTARG} ;;
        d) GFF_DIR=${OPTARG} ;;
        s) SAMPLES=${OPTARG} ;;
        p) SCRIPT_DIR=${OPTARG} ;;
        o) OUTDIR=${OPTARG} ;;
        t) THREADS=${OPTARG} ;;
        m) MAX_INFLIGHT=${OPTARG} ;;
        j) JOBS=${OPTARG} ;;
        q) CHUNK_LINES=${OPTARG} ;;
        n) TEST_N=${OPTARG} ;;
        P) PREFIX=${OPTARG} ;;
        L) MAX_PROJECTION_LENGTH=${OPTARG} ;;
        D) MAX_NEAREST_ID_DISTANCE=${OPTARG} ;;
        h) usage; exit 0 ;;
        :) echo "ERROR: option -${OPTARG} requires a value"; usage; exit 1 ;;
        \?) echo "ERROR: invalid option -${OPTARG}"; usage; exit 1 ;;
    esac
done

if [[ -z "${GFA}" || -z "${GFF_DIR}" || -z "${SAMPLES}" ]]
then
    echo "ERROR: -g, -d and -s are required"
    usage
    exit 1
fi

for v in THREADS MAX_INFLIGHT JOBS CHUNK_LINES MAX_PROJECTION_LENGTH MAX_NEAREST_ID_DISTANCE
do
    if ! [[ "${!v}" =~ ^[0-9]+$ && "${!v}" -gt 0 ]]
    then
        echo "ERROR: ${v} must be a positive integer"
        exit 1
    fi
done

if ! [[ "${TEST_N}" =~ ^[0-9]+$ ]]
then
    echo "ERROR: -n must be a non-negative integer"
    exit 1
fi

GFA=$(readlink -f "${GFA}")
GFF_DIR=$(readlink -f "${GFF_DIR}")
SCRIPT_DIR=$(readlink -f "${SCRIPT_DIR}")
OUTDIR=$(readlink -m "${OUTDIR}")

mkdir -p "${OUTDIR}"

wait_batch() {
    local fail=0
    local idx

    for idx in "${!pids[@]}"
    do
        if wait "${pids[$idx]}"
        then
            echo "Task finished: ${names[$idx]}"
        else
            echo "ERROR: task failed: ${names[$idx]}; see ${names[$idx]}.log"
            fail=1
        fi
    done

    pids=()
    names=()

    if [[ "${fail}" -ne 0 ]]
    then
        exit 1
    fi
}

run_one_sample_gene_segments() {
    local sample="$1"

    echo "------------------------------------------"
    echo "Sample gene-to-segment: ${sample}"

    for f in "${sample}_gene.txt" "${sample}.s"
    do
        if [[ ! -s "${f}" ]]
        then
            echo "ERROR: missing or empty file: ${f}"
            exit 1
        fi
    done

    echo "intersect ${sample} genes with ${sample} segments"
    bedtools intersect \
        -a "${sample}_gene.txt" \
        -b "${sample}.s" \
        -wa -wb \
        > "${sample}.txt.1"

    echo "${sample}.txt.1 rows: $(wc -l < "${sample}.txt.1")"
    if [[ ! -s "${sample}.txt.1" ]]
    then
        echo "ERROR: ${sample}.txt.1 is empty"
        exit 1
    fi

    "${PYTHON}" "${SCRIPT_DIR}/3.gene-segment-pos-by-coordinate.py" \
        "${sample}.txt.1" \
        "${sample}.txt.2"

    echo "${sample}.txt.2 rows: $(wc -l < "${sample}.txt.2")"
    if [[ ! -s "${sample}.txt.2" ]]
    then
        echo "ERROR: ${sample}.txt.2 is empty"
        exit 1
    fi
}

run_one_pair_mapping() {
    local query="$1"
    local target="$2"
    local prefix="${query}__to__${target}"

    echo "------------------------------------------"
    echo "Pair mapping: ${query} -> ${target}"

    for f in "${query}.txt.2" "${target}.s" "${target}_gene.txt"
    do
        if [[ ! -s "${f}" ]]
        then
            echo "ERROR: missing or empty file: ${f}"
            exit 1
        fi
    done

    "${PYTHON}" "${SCRIPT_DIR}/4.query-segment-find-ref-segment.strict.py" \
        "${query}.txt.2" \
        "${target}.s" \
        "${prefix}.txt.3" \
        --skipped "${prefix}.txt.3.skipped.tsv" \
        --max-nearest-id-distance "${MAX_NEAREST_ID_DISTANCE}" \
        --max-projection-length "${MAX_PROJECTION_LENGTH}" \
        > "${prefix}.txt.3.project.log" 2>&1

    cat "${prefix}.txt.3.project.log"
    echo "${prefix}.txt.3 skipped rows: $(awk 'NR>1{c++} END{print c+0}' "${prefix}.txt.3.skipped.tsv")"
    echo "${prefix}.txt.3 rows: $(wc -l < "${prefix}.txt.3")"

    if [[ ! -s "${prefix}.txt.3" ]]
    then
        echo "WARNING: ${prefix}.txt.3 is empty after strict projection"
        : > "${prefix}.txt.4"
        return 0
    fi

    if awk 'BEGIN{FS=OFS="\t"; bad=0} $2<0 || $3<=$2{bad++; if(bad<=10) print "bad_BED_interval",NR,$0 > "/dev/stderr"} END{exit bad ? 1 : 0}' "${prefix}.txt.3"
    then
        echo "${prefix}.txt.3 interval check passed"
    else
        echo "ERROR: ${prefix}.txt.3 has invalid BED intervals; require 0 <= start < end"
        exit 1
    fi

    bedtools intersect \
        -a "${target}_gene.txt" \
        -b "${prefix}.txt.3" \
        -wa -wb \
        > "${prefix}.txt.4"

    echo "${prefix}.txt.4 rows: $(wc -l < "${prefix}.txt.4")"
}

run_one_sample_segment_sort() {
    local sample="$1"
    local shard="${SEGMENT_SHARD_DIR}/${sample}.segments.unsorted.tsv"

    [[ -s "${shard}" ]] || {
        echo "ERROR: sample segment shard is empty: ${shard}" >&2
        return 1
    }
    sort -k1,1 -k2,2n -k3,3n "${shard}" > "${sample}.s"
    [[ -s "${sample}.s" ]] || {
        echo "ERROR: sorted sample segment file is empty: ${sample}.s" >&2
        return 1
    }
    awk 'BEGIN{FS="\t"; bad=0}
        $2<0 || $3<=$2 {
            bad++
            if(bad<=10) print "bad_segment_BED",NR,$0 > "/dev/stderr"
        }
        END{exit bad ? 1 : 0}
    ' "${sample}.s" || {
        echo "ERROR: ${sample}.s contains invalid BED intervals" >&2
        return 1
    }
    awk 'BEGIN{FS=OFS="\t"} {seen[$1]=1}
        END{for(c in seen) print c}
    ' "${sample}.s" | sort > "${sample}.chroms.txt"
    echo "${sample}.s rows: $(wc -l < "${sample}.s"); chromosomes: $(wc -l < "${sample}.chroms.txt")"
}

echo "=========================================="
echo "Graph-based all-genome no-reference gene mapping"
echo "GFA: ${GFA}"
echo "GFF_DIR: ${GFF_DIR}"
echo "Samples: ${SAMPLES}"
echo "SCRIPT_DIR: ${SCRIPT_DIR}"
echo "OUTDIR: ${OUTDIR}"
echo "Threads: ${THREADS}"
echo "Max in-flight: ${MAX_INFLIGHT}"
echo "Parallel jobs: ${JOBS}"
echo "Chunk lines: ${CHUNK_LINES}"
echo "Test genes: ${TEST_N}"
echo "Prefix: ${PREFIX}"
echo "Max projection length: ${MAX_PROJECTION_LENGTH}"
echo "Max nearest ID distance: ${MAX_NEAREST_ID_DISTANCE}"
echo "=========================================="

for py in \
    2.segment-pos-threaded-lowmem.py \
    3.gene-segment-pos-by-coordinate.py \
    4.query-segment-find-ref-segment.strict.py \
    build_noref_gene_components.py \
    fast_extract_w_segments_and_s_parallel.py
do
    if [[ ! -s "${SCRIPT_DIR}/${py}" ]]
    then
        echo "ERROR: cannot find helper script: ${SCRIPT_DIR}/${py}"
        exit 1
    fi
done

if [[ ! -s "${GFA}" ]]
then
    echo "ERROR: cannot find GFA file: ${GFA}"
    exit 1
fi

if [[ ! -d "${GFF_DIR}" ]]
then
    echo "ERROR: cannot find GFF directory: ${GFF_DIR}"
    exit 1
fi

if ! command -v bedtools >/dev/null 2>&1
then
    echo "ERROR: bedtools is not available in current environment"
    exit 1
fi
if ! command -v "${PYTHON}" >/dev/null 2>&1
then
    echo "ERROR: Python is not available in current environment: ${PYTHON}"
    exit 1
fi

cd "${OUTDIR}"

echo
echo "Step 1: extract all W records"
awk 'BEGIN{FS=OFS="\t"} $1=="W"{print $2,$4,$5,$6,$7}' "${GFA}" > "${PREFIX}.w"

echo "${PREFIX}.w rows: $(wc -l < "${PREFIX}.w")"
if [[ ! -s "${PREFIX}.w" ]]
then
    echo "ERROR: ${PREFIX}.w is empty"
    exit 1
fi

echo
echo "Step 2-5: extract W-used segment IDs and S records"
"${PYTHON}" "${SCRIPT_DIR}/fast_extract_w_segments_and_s_parallel.py" \
    --w "${PREFIX}.w" \
    --gfa "${GFA}" \
    --s "${PREFIX}.s" \
    --ids "${PREFIX}.walk_segment_ids.txt" \
    --source-summary "${PREFIX}.s.source_summary.txt" \
    --segment-source "${PREFIX}.s.segment_source.tsv" \
    --coverage "${PREFIX}.s.coverage_check.txt" \
    --missing "${PREFIX}.missing_segment_ids.txt" \
    --threads "${THREADS}" \
    --chunk-lines "${CHUNK_LINES}" \
    > "${PREFIX}.fast_extract.log" 2>&1

for f in "${PREFIX}.walk_segment_ids.txt" "${PREFIX}.s" "${PREFIX}.s.coverage_check.txt"
do
    if [[ ! -s "${f}" ]]
    then
        echo "ERROR: missing or empty file after extraction: ${f}"
        exit 1
    fi
done

cat "${PREFIX}.s.coverage_check.txt"
if awk 'BEGIN{bad=0} $1=="missing_segment_in_S" && $2+0>0{bad=1} END{exit bad}' "${PREFIX}.s.coverage_check.txt"
then
    echo "S coverage check passed"
else
    echo "ERROR: some W-used segments were not found in S records"
    echo "See: ${PREFIX}.missing_segment_ids.txt"
    exit 1
fi

echo
echo "Step 6: calculate per-sample segment coordinates from all W records"
SEGMENT_SHARD_DIR="${OUTDIR}/segment_shards"
mkdir -p "${SEGMENT_SHARD_DIR}"
"${PYTHON}" "${SCRIPT_DIR}/2.segment-pos-threaded-lowmem.py" \
    "${PREFIX}.w" \
    "${PREFIX}.s" \
    "${THREADS}" \
    "${MAX_INFLIGHT}" \
    "${SEGMENT_SHARD_DIR}"

if awk 'BEGIN{FS=OFS="\t"; bad=0} NR>1 && $7!="OK"{bad++; if(bad<=20) print > "/dev/stderr"} END{exit bad ? 1 : 0}' walk_length_check.log
then
    echo "walk length check passed"
else
    echo "ERROR: walk_length_check.log contains non-OK records"
    exit 1
fi

if awk 'BEGIN{FS=OFS="\t"; bad=0} NR>1{bad++} END{exit bad ? 1 : 0}' missing_segment_length.log
then
    echo "segment length check passed"
else
    echo "ERROR: missing_segment_length.log contains missing segment lengths"
    exit 1
fi

echo
echo "Step 7: sort per-sample segment shards in parallel"
pids=()
names=()
for sample in ${SAMPLES}
do
    run_one_sample_segment_sort "${sample}" \
        > "${sample}.segment_sort.log" 2>&1 &
    pids+=("$!")
    names+=("${sample}.segment_sort")
    if [[ "${#pids[@]}" -ge "${JOBS}" ]]
    then
        wait_batch
    fi
done
if [[ "${#pids[@]}" -gt 0 ]]
then
    wait_batch
fi
for sample in ${SAMPLES}
do
    cat "${sample}.segment_sort.log"
done

echo
echo "Step 8: extract and chromosome-normalize all GFF genes"
for sample in ${SAMPLES}
do
    gff="${GFF_DIR}/${sample}.renamed.sorted.chr.gff3"
    chroms="${sample}.chroms.txt"

    if [[ ! -s "${gff}" ]]
    then
        echo "ERROR: cannot find GFF file: ${gff}"
        exit 1
    fi

    awk -v chroms="${chroms}" -v sample="${sample}" -v test_n="${TEST_N}" '
    BEGIN{
        FS=OFS="\t"
        while((getline c < chroms) > 0){
            have[c]=1
        }
        close(chroms)
        count=0
    }
    $0 !~ /^#/ && $3=="gene"{
        raw_chr=$1
        out_chr=raw_chr

        if(!(out_chr in have)){
            if(raw_chr ~ /^chr[0-9]$/){
                n=substr(raw_chr,4)
                alt=sprintf("chr%02d", n)
                if(alt in have){
                    out_chr=alt
                }
            } else if(raw_chr ~ /^chr0[1-9]$/){
                n=raw_chr
                sub(/^chr0/, "chr", n)
                if(n in have){
                    out_chr=n
                }
            }
        }

        if(!(out_chr in have)){
            skipped_chr[raw_chr]++
            next
        }

        gene_id="NA"
        nattr=split($9,a,";")
        for(k=1;k<=nattr;k++){
            split(a[k],b,"=")
            if(b[1]=="ID"){
                gene_id=b[2]
                break
            }
        }

        # GFF3 is 1-based inclusive; bedtools requires 0-based half-open BED.
        print out_chr,$4-1,$5,$7,gene_id,sample
        count++
        if(test_n > 0 && count >= test_n){
            exit
        }
    }
    END{
        for(c in skipped_chr){
            print c,skipped_chr[c] > sample ".gene_skipped_chroms.tsv"
        }
    }' "${gff}" > "${sample}_gene.txt"

    echo "${sample}_gene.txt rows: $(wc -l < "${sample}_gene.txt")"
    if [[ ! -s "${sample}_gene.txt" ]]
    then
        echo "ERROR: gene file is empty: ${sample}_gene.txt"
        exit 1
    fi
    if ! awk 'BEGIN{FS="\t"; bad=0} $2<0 || $3<=$2{bad++; if(bad<=10) print "bad_gene_BED",NR,$0 > "/dev/stderr"} END{exit bad ? 1 : 0}' "${sample}_gene.txt"
    then
        echo "ERROR: ${sample}_gene.txt contains invalid BED intervals; require 0 <= start < end"
        exit 1
    fi
done

echo
echo "Step 9: per-sample gene-to-segment intervals"
pids=()
names=()
for sample in ${SAMPLES}
do
    run_one_sample_gene_segments "${sample}" > "${sample}.gene_segments.log" 2>&1 &
    pids+=("$!")
    names+=("${sample}.gene_segments")
    echo "Submitted sample gene-to-segment task: ${sample}; log: ${sample}.gene_segments.log"
    if [[ "${#pids[@]}" -ge "${JOBS}" ]]
    then
        wait_batch
    fi
done
if [[ "${#pids[@]}" -gt 0 ]]
then
    wait_batch
fi

echo
echo "Step 10: all ordered pairwise sample mappings"
pids=()
names=()
for query in ${SAMPLES}
do
    for target in ${SAMPLES}
    do
        if [[ "${query}" == "${target}" ]]
        then
            continue
        fi
        run_one_pair_mapping "${query}" "${target}" > "${query}__to__${target}.log" 2>&1 &
        pids+=("$!")
        names+=("${query}__to__${target}")
        echo "Submitted pair mapping: ${query} -> ${target}; log: ${query}__to__${target}.log"
        if [[ "${#pids[@]}" -ge "${JOBS}" ]]
        then
            wait_batch
        fi
    done
done
if [[ "${#pids[@]}" -gt 0 ]]
then
    wait_batch
fi

echo
echo "Step 11: build no-reference all-gene component table"
"${PYTHON}" "${SCRIPT_DIR}/build_noref_gene_components.py" \
    -i "${OUTDIR}" \
    -s "${SAMPLES}" \
    -o "${OUTDIR}/noref_gene_map"

echo
echo "=========================================="
echo "All done"
echo "Main no-reference output files:"
echo "noref_gene_map.all_gene_component_table.txt"
echo "noref_gene_map.pair_edges.tsv"
echo "noref_gene_map.pair_file_stats.tsv"
echo "noref_gene_map.summary.tsv"
echo "Pairwise mapping files:"
echo "QUERY__to__TARGET.txt.4 for all ordered sample pairs"
echo "=========================================="
