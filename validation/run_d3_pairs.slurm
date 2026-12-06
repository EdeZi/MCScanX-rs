#!/bin/bash
#SBATCH --job-name=mcscanx_d3_pairs
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@cirad-normal
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=validation-d3-pairs-%j.out
#SBATCH --error=validation-d3-pairs-%j.err
set -euo pipefail
module load io-local
module load GCC/14.3.0
module load Rust/1.91.1-GCCcore-14.3.0
module load Python/3.13.5-GCCcore-14.3.0
cd "${SLURM_SUBMIT_DIR:?Submit from the MCScanX-rs repository root}"
cargo test --offline
cargo build --release --offline
python3 validation/run_pair_diagnostic.py \
    --report "$PWD/validation-runs/d3-12996148/report.json" \
    --references "$PWD/validation-references/20261206-112348" \
    --module-cpp /nfs/work/agap_id-bin/img/MCScanX/2/MCScanX \
    --rust "$PWD/target/release/mcscanx-rs" \
    --output "$PWD/validation-runs/d3-pairs-${SLURM_JOB_ID}"
