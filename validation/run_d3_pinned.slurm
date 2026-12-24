#!/bin/bash
#SBATCH --job-name=mcscanx_d3_pins
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@cirad-long
#SBATCH --time=168:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --array=0-1
#SBATCH --output=validation-d3-%A_%a.out
#SBATCH --error=validation-d3-%A_%a.err
# One full optimized C++ run per revision. Reuse the exact Rust build from run_release.
set -euo pipefail
module load io-local
module load GCC/14.3.0
module load Rust/1.91.1-GCCcore-14.3.0
module load Python/3.13.5-GCCcore-14.3.0
cd "${SLURM_SUBMIT_DIR:?Submit from the MCScanX-rs repository root}"
first="${1:?Pass the successful release job ID}"
[[ "$first" =~ ^[0-9]+$ ]]
release="$PWD/validation-runs/release-$first"
[[ $(git rev-parse HEAD) == "$(cat "$release/commit.txt")" ]]
[[ ! -s "$release/status.txt" && -z $(git status --porcelain) ]]
awk 'NF != 2 || $2 != 0 {bad=1} END {exit (NR != 6 || bad)}' "$release/status.tsv"
modes=(modern legacy)
mode=${modes[$SLURM_ARRAY_TASK_ID]}
python3 validation/run_pinned.py \
    --references "$PWD/validation-references/20261206-112348" \
    --rust "$release/target/release/mcscanx-rs" --mode "$mode" \
    --input-prefix "$PWD/../benchmarks/data/D3_11gen_rustscan" \
    --expected-inputs validation/results/cluster-12996148.json \
    --output "$PWD/validation-runs/d3-${SLURM_ARRAY_JOB_ID}-$mode"
