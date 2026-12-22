#!/usr/bin/env bash

# Publish a required artifact while preserving its path relative to the work dir.
publish_required_artifact() {
    local work_dir="$1"
    local final_dir="$2"
    local relative_path="$3"
    local source="$work_dir/$relative_path"
    local destination="$final_dir/$relative_path"
    [[ -e "$source" ]] || {
        echo "ERROR: required artifact is missing: $source" >&2
        return 1
    }
    mkdir -p "$(dirname "$destination")"
    mv -- "$source" "$destination"
}

# Publish an artifact when it exists. Empty QC files are valid artifacts.
publish_optional_artifact() {
    local work_dir="$1"
    local final_dir="$2"
    local relative_path="$3"
    [[ -e "$work_dir/$relative_path" ]] || return 0
    publish_required_artifact "$work_dir" "$final_dir" "$relative_path"
}

# Publish top-level files matching one or more shell patterns into a subdirectory.
publish_matching_artifacts() {
    local work_dir="$1"
    local destination_dir="$2"
    shift 2
    local pattern path
    mkdir -p "$destination_dir"
    for pattern in "$@"; do
        while IFS= read -r -d '' path; do
            mv -- "$path" "$destination_dir/$(basename "$path")"
        done < <(find "$work_dir" -maxdepth 1 -type f -name "$pattern" -print0)
    done
}

write_artifact_manifest() {
    local final_dir="$1"
    local manifest="$final_dir/artifact_manifest.tsv"
    local temporary="$(dirname "$final_dir")/.artifact_manifest.tsv.tmp.$$"
    {
        printf 'relative_path\tsize_bytes\n'
        find "$final_dir" -type f ! -name 'artifact_manifest.tsv' \
            -printf '%P\t%s\n' | sort
    } > "$temporary"
    mv -- "$temporary" "$manifest"
}

# Scratch deletion is restricted to a direct child of the caller-provided root.
cleanup_scratch_dir() {
    local scratch_root="$1"
    local scratch_dir="$2"
    local root_abs dir_abs
    root_abs=$(readlink -m "$scratch_root")
    dir_abs=$(readlink -m "$scratch_dir")
    case "$dir_abs" in
        "$root_abs"/*) ;;
        *)
            echo "ERROR: refusing to clean scratch outside $root_abs: $dir_abs" >&2
            return 1
            ;;
    esac
    [[ "$dir_abs" != "$root_abs" ]] || {
        echo "ERROR: refusing to clean the scratch root itself: $root_abs" >&2
        return 1
    }
    [[ -d "$dir_abs" ]] || return 0
    find "$dir_abs" -depth -delete
}
