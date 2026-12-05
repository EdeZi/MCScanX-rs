#!/usr/bin/env bash
# Build only the original MCScanX executable, without changing upstream sources.
set -euo pipefail

usage() {
    echo "Usage: bash validation/build_references.sh [--fetch-only|--offline] OUTPUT_DIR" >&2
    echo "Default: fetch pinned sources into a NEW directory and build both references." >&2
    echo "--fetch-only prepares sources on a networked node; --offline builds them later." >&2
}

mode=build
case "${1:-}" in
    --fetch-only) mode=fetch; shift ;;
    --offline) mode=offline; shift ;;
    -h|--help) usage; exit 0 ;;
esac
[[ $# == 1 ]] || { usage; exit 2; }
output=$1
upstream=https://github.com/wyp1125/MCScanX.git
modern=0956cb8f900c152e2be8ba3196829e50ab454b94
legacy=94745c45bbb5cbde2c8b37aeaaf53df319f066f1

if [[ $mode != offline ]]; then
    [[ ! -e $output && ! -L $output ]] || { echo "Refusing existing output: $output" >&2; exit 2; }
    mkdir -p -- "$output"
    output=$(cd -- "$output" && pwd -P)
    printf 'mode\tcommit\tupstream\nmodern\t%s\t%s\nlegacy\t%s\t%s\n' \
        "$modern" "$upstream" "$legacy" "$upstream" > "$output/references.tsv"
    for label in modern legacy; do
        ref=${!label}
        source_dir=$output/$label/source
        mkdir -p -- "$source_dir"
        git -C "$source_dir" init --quiet
        git -C "$source_dir" remote add origin "$upstream"
        git -C "$source_dir" fetch --depth 1 origin "$ref"
        git -C "$source_dir" checkout --quiet --detach FETCH_HEAD
        [[ $(git -C "$source_dir" rev-parse HEAD) == "$ref" ]]
    done
    printf '%s\n' 'Both pinned source trees fetched successfully.' > "$output/FETCH_COMPLETE"
else
    [[ -d $output && -f $output/FETCH_COMPLETE ]] || {
        echo "--offline requires an output prepared by --fetch-only: $output" >&2; exit 2;
    }
    output=$(cd -- "$output" && pwd -P)
fi
[[ $mode != fetch ]] || { echo "Sources ready: $output"; exit 0; }

# CXX is a single executable path/name, not a string of compiler flags.
cxx=${CXX:-g++}
command -v "$cxx" >/dev/null || { echo "Compiler unavailable: $cxx" >&2; exit 2; }
for label in modern legacy; do
    ref=${!label}
    source_dir=$output/$label/source
    [[ $(git -C "$source_dir" rev-parse HEAD) == "$ref" ]] || {
        echo "Unexpected upstream commit in $source_dir" >&2; exit 2;
    }
    [[ -z $(git -C "$source_dir" status --porcelain --untracked-files=all) ]] || {
        echo "Upstream source tree must be clean: $source_dir" >&2; exit 2;
    }
    [[ ! -e $output/$label/MCScanX && ! -L $output/$label/MCScanX ]] || {
        echo "Refusing to overwrite binary: $output/$label/MCScanX" >&2; exit 2;
    }
done

"$cxx" --version > "$output/compiler.txt"
uname -a > "$output/platform.txt"
date -u '+%Y-%m-%dT%H:%M:%SZ' > "$output/build_started_utc.txt"
for label in modern legacy; do
    source_dir=$output/$label/source
    command=("$cxx" -O3 -std=c++11 struct.cc mcscan.cc read_data.cc out_utils.cc
             dagchainer.cc msa.cc permutation.cc -o "$output/$label/MCScanX")
    printf '%q ' "${command[@]}" > "$output/$label/command.txt"
    printf '\n' >> "$output/$label/command.txt"
    (cd -- "$source_dir" && "${command[@]}") > "$output/$label/build.log" 2>&1 || {
        cat "$output/$label/build.log" >&2; exit 1;
    }
    if command -v sha256sum >/dev/null; then
        sha256sum "$output/$label/MCScanX" > "$output/$label/binary.sha256"
    fi
done
printf '%s\n' 'Both pinned reference binaries built successfully.' > "$output/BUILD_COMPLETE"
echo "References ready: $output/{modern,legacy}/MCScanX"
