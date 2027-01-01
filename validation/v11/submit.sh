#!/usr/bin/env bash
# Run from a login node. Checkout and stage immutable sources before submitting.
set -euo pipefail
umask 077
if [[ $# != 3 ]]; then
    echo "Usage: bash validation/v11/submit.sh NEW_RUN_DIR PANEL.gff PANEL.blast" >&2
    echo "   or: bash validation/v11/submit.sh --resume PREVIOUS_RUN NEW_RUN_DIR" >&2
    exit 2
fi
previous=
if [[ $1 == --resume ]]; then
    previous=$(realpath -e "$2")
    root=$(realpath -m "$3")
else
    root=$(realpath -m "$1")
    gff=$(realpath -e "$2")
    blast=$(realpath -e "$3")
    [[ -r $gff && -s $gff && -r $blast && -s $blast ]]
fi
repo=$(cd "$(dirname "$0")/../.." && pwd -P)
[[ $root != *[[:space:]]* && $previous != *[[:space:]]* ]]
command -v sbatch >/dev/null
git -C "$repo" diff --quiet HEAD -- || { echo "Commit or set aside tracked changes first."; exit 2; }
mkdir "$root"
cd "$root"
mkdir logs bin repo
git -C "$repo" archive HEAD | tar -xf - -C repo
git -C "$repo" rev-parse HEAD > revision.txt
v="$root/repo/validation/v11"
if [[ -n $previous ]]; then
    # Keep the original run intact. Never resume against a different engine or splitter.
    diff -qr "$previous/repo/src" repo/src
    for f in Cargo.lock Cargo.toml validation/v11/{compare,panel}.py; do
        cmp "$previous/repo/$f" "repo/$f"
    done
    for f in check/{report,build}.json panel/{pairs.tsv,inputs.json} panel/{0..65}.tsv; do
        [[ -s $previous/$f ]] || { echo "Missing or empty $previous/$f" >&2; exit 1; }
    done
    for d in check panel; do ln -s "$previous/$d" "$d"; done
    cp "$previous/input_paths.txt" .
    printf '%s\n' "$previous" > resumed-from.txt
    # Use the same pinned upstream sources without copying local build products.
    for d in GENESPACE data.table; do
        mkdir "$d"
        git -C "$previous/$d" archive HEAD | tar -xf - -C "$d"
        git -C "$previous/$d" rev-parse HEAD > "$d.revision"
    done
    if [[ -d $previous/Rlib/data.table ]]; then
        mkdir Rlib
        cp -a "$previous/Rlib/data.table" Rlib/
    fi
else
    bash "$v/fetch.sh" "$root" --cluster
    printf '%s\n%s\n' "$gff" "$blast" > input_paths.txt
fi
install -m 755 "$v/measure.py" bin/MCScanX_h
install -m 644 "$v/cxx_env.py" bin/
submit() {
    local step=$1 cpu=$2 ram=$3 hours=$4 id
    shift 4
    local -a opts=()
    while [[ $# -gt 0 && $1 == --* ]]; do opts+=("$1"); shift; done
    id=$(sbatch --parsable --partition=cpu-dedicated --account=dedicated-cpu@cirad-normal \
        --kill-on-invalid-dep=yes --output="logs/%x-%A_%a.log" --job-name="mx11_$step" \
        --cpus-per-task="$cpu" --mem="$ram" --time="$hours:00:00" "${opts[@]}" "$v/worker.slurm" "$step" "$@")
    id=${id%%;*}
    [[ $id =~ ^[0-9]+$ ]]
    printf '%s\t%s\n' "$step" "$id" | tee -a jobs.tsv >&2
    printf '%s' "$id"
}
if [[ -n $previous ]]; then
    rcheck=$(submit rcheck 2 8G 01)
    ready="afterok:$rcheck"
else
    check=$(submit check 4 16G 02)
    split=$(submit split 1 32G 06 "$gff" "$blast")
    rcheck=$(submit rcheck 2 8G 01 --dependency="afterok:$check")
    ready="afterok:$rcheck:$split"
fi
pairs=$(submit pair 4 48G 24 --array=0-65%4 --dependency="$ready")
# A cancelled array can release afterany before the split has even finished.
audit=$(submit audit 1 4G 01 --dependency="$ready,afterany:$pairs")
printf 'Working directory: %s\nFinal audit: %s\n' "$root" "$audit"
