#!/usr/bin/env bash

miniprot_cache_fingerprint() {
    local miniprot_bin="$1"
    local genome="$2"
    local executable genome_abs version executable_stat genome_stat
    executable=$(command -v "$miniprot_bin") || return 1
    executable=$(readlink -f "$executable")
    genome_abs=$(readlink -f "$genome")
    version=$("$executable" --version 2>&1 | head -n 1 || true)
    executable_stat=$(stat -c '%s\t%y\t%z' "$executable")
    genome_stat=$(stat -c '%s\t%y\t%z' "$genome_abs")
    printf '%s\t%s\t%s\t%s\t%s\n' \
        "$executable" "$version" "$executable_stat" \
        "$genome_abs" "$genome_stat" \
        | sha256sum | awk '{print $1}'
}

ensure_miniprot_index() {
    local miniprot_bin="$1"
    local genome="$2"
    local threads="$3"
    local cache_root="$4"
    local fingerprint cache_dir index metadata lock_fd temporary
    fingerprint=$(miniprot_cache_fingerprint "$miniprot_bin" "$genome") || {
        echo "ERROR: cannot fingerprint Miniprot index input: $genome" >&2
        return 1
    }
    cache_dir="$cache_root/miniprot/$fingerprint"
    index="$cache_dir/genome.mpi"
    metadata="$cache_dir/metadata.tsv"
    mkdir -p "$cache_dir"

    exec {lock_fd}> "$cache_dir/.build.lock"
    if command -v flock >/dev/null 2>&1; then
        flock "$lock_fd"
    fi
    if [[ ! -s "$index" ]]; then
        temporary="$cache_dir/.genome.mpi.tmp.${SLURM_JOB_ID:-local}.$$"
        echo "Building shared Miniprot index: $genome" >&2
        "$miniprot_bin" -t "$threads" -d "$temporary" "$genome"
        [[ -s "$temporary" ]] || {
            echo "ERROR: Miniprot produced an empty cache index: $temporary" >&2
            return 1
        }
        mv -- "$temporary" "$index"
        {
            printf 'key\tvalue\n'
            printf 'fingerprint\t%s\n' "$fingerprint"
            printf 'genome\t%s\n' "$(readlink -f "$genome")"
            printf 'genome_size\t%s\n' "$(stat -c '%s' "$genome")"
            printf 'genome_mtime\t%s\n' "$(stat -c '%y' "$genome")"
            printf 'genome_ctime\t%s\n' "$(stat -c '%z' "$genome")"
            printf 'miniprot_path\t%s\n' "$(readlink -f "$(command -v "$miniprot_bin")")"
            printf 'miniprot_version\t%s\n' \
                "$("$miniprot_bin" --version 2>&1 | head -n 1 || true)"
        } > "$metadata.tmp.$$"
        mv -- "$metadata.tmp.$$" "$metadata"
    else
        echo "Reusing shared Miniprot index: $index" >&2
    fi
    if command -v flock >/dev/null 2>&1; then
        flock -u "$lock_fd"
    fi
    exec {lock_fd}>&-
    printf '%s\n' "$index"
}
