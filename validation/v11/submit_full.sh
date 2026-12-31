#!/usr/bin/env bash
# Optional end-to-end run. Uses an isolated prefix, including OrthoFinder.
set -eo pipefail
umask 077
[[ $# == 2 ]] || { echo "Usage: submit_full.sh RUN_DIR PER_GENOME_DIR"; exit 2; }
input=$(realpath -e "$2")
cd "$1"
[[ ! -e full && ! -e full.job && -s audit.json && -x check/rust && -x check/control ]]
root=$PWD
while read -r code; do
    test -s "$input/$code.gff"
    test -s "$input/$code.protein.fa"
done < <(awk 'NR>1 {print $2; print $3}' panel/pairs.tsv | sort -u)
# Use the software and input manifest from the completed panel.
module load bioinfo-cirad
module load anaconda/python3.8
python -c 'import json; d=json.load(open("audit.json")); assert d["expected"]==d["passed"]==66 and not d["failures"]'
base=$(conda info --base)
test -s "$base/etc/profile.d/conda.sh"
printf 'source %q\n' "$base/etc/profile.d/conda.sh" > env.sh
source env.sh
export CONDA_PKGS_DIRS="$root/gs-pkgs"
conda create --yes --prefix "$root/gs-env" --override-channels -c conda-forge -c bioconda \
    --file "$root/repo/validation/v11/environment.txt"
conda activate "$root/gs-env"
command -v orthofinder
command -v diamond
command -v Rscript
sbatch --parsable --partition=cpu-dedicated --account=dedicated-cpu@cirad-long \
    --job-name=mx11_full --output="logs/%x-%j.log" --cpus-per-task=16 --mem=256G \
    --time=168:00:00 "$root/repo/validation/v11/worker.slurm" full "$input" | tee full.job
