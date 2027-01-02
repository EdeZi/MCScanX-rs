#!/usr/bin/env bash
# Optional end-to-end run. Use the original panel and an isolated Micromamba environment.
set -eo pipefail
umask 077
[[ $# == 2 ]] || { echo "Usage: submit_full.sh RUN_DIR PER_GENOME_DIR"; exit 2; }
scripts=$(cd "$(dirname "$0")" && pwd -P)
input=$(realpath -e "$2")
cd -P "$1"
root=$PWD
[[ ! -e full && ! -e full.job ]] || { echo "A full run already exists in $root" >&2; exit 1; }
[[ -s audit.json && -x check/rust && -x check/control && -x check/upstream ]]
command -v sbatch >/dev/null
python3 - <<'PY'
import json
with open("audit.json") as f:
    audit = json.load(f)
if audit["expected"] != 66 or audit["passed"] != 66 or audit["failures"]:
    raise SystemExit("Full run requires a clean 66-comparison audit")
PY
mapfile -t codes < <(awk 'NR>1 {print $2; print $3}' panel/pairs.tsv | sort -u)
[[ ${#codes[@]} == 12 ]]
for code in "${codes[@]}"; do
    test -s "$input/$code.gff"
    test -s "$input/$code.protein.fa"
done
# This launcher may come from a newer checkout than the frozen run directory.
bash "$scripts/setup_full.sh" "$root"
id=$(sbatch --parsable --partition=cpu-dedicated --account=dedicated-cpu@cirad-long \
    --job-name=mx11_full --output="logs/%x-%j.log" --cpus-per-task=16 --mem=256G \
    --time=168:00:00 "$scripts/worker.slurm" full "$input")
printf '%s\n' "$id" | tee full.job
