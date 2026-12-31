#!/usr/bin/env bash
# Run from a login node. Checkout and stage immutable sources before submitting.
set -euo pipefail
umask 077
if [[ $# != 3 ]]; then
    echo "Usage: bash validation/v11/submit.sh NEW_RUN_DIR PANEL.gff PANEL.blast" >&2
    exit 2
fi
root=$(realpath -m "$1")
gff=$(realpath -e "$2")
blast=$(realpath -e "$3")
repo=$(cd "$(dirname "$0")/../.." && pwd -P)
[[ -r $gff && -s $gff && -r $blast && -s $blast && $root != *[[:space:]]* ]]
command -v sbatch >/dev/null
git -C "$repo" diff --quiet HEAD -- || { echo "Commit or set aside tracked changes first."; exit 2; }
mkdir "$root"
cd "$root"
mkdir logs bin repo
git -C "$repo" archive HEAD | tar -xf - -C repo
git -C "$repo" rev-parse HEAD > revision.txt
v="$root/repo/validation/v11"
bash "$v/fetch.sh" "$root" --cluster
install -m 755 "$v/measure.py" bin/MCScanX_h
printf '%s\n%s\n' "$gff" "$blast" > input_paths.txt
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
check=$(submit check 4 16G 02)
split=$(submit split 1 32G 06 "$gff" "$blast")
rcheck=$(submit rcheck 2 8G 01 --dependency="afterok:$check")
pairs=$(submit pair 4 48G 24 --array=0-65%4 --dependency="afterok:$rcheck:$split")
audit=$(submit audit 1 4G 01 --dependency="afterany:$pairs")
printf 'Working directory: %s\nFinal audit: %s\n' "$root" "$audit"
