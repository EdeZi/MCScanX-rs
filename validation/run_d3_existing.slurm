#!/bin/bash
#SBATCH --job-name=mcscanx_d3_check
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@cirad-normal
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --output=validation-d3-%j.out
#SBATCH --error=validation-d3-%j.err

# Submit from the repository root. Reuses completed C++ output; never runs C++.
set -euo pipefail
module load io-local
module load GCC/14.3.0
module load Rust/1.91.1-GCCcore-14.3.0
module load Python/3.13.5-GCCcore-14.3.0
cd "${SLURM_SUBMIT_DIR:?Submit from the MCScanX-rs repository root}"
[[ -f validation/run_existing_reference.py ]] || exit 2
base=/home/grardl/scratch_grardl/MCScanX-rs
source_root=/home/grardl/scratch_grardl/ABBA_BABA_Saccharum_Miscanthus/03_annotations/02_syntelogs_MCScanX_Olivier
output="$PWD/validation-runs/d3-${SLURM_JOB_ID}"
cargo test --offline
cargo build --release --offline
python3 validation/run_existing_reference.py \
    --rust "$PWD/target/release/mcscanx-rs" \
    --input-prefix "$base/benchmarks/data/D3_11gen_rustscan" \
    --reference "$source_root/results/all_11gen.collinearity" \
    --reference-mode legacy --reference-job 12973674 \
    --reference-log "$source_root/logs/mcscanx_11gen.12973674.out" \
    --reference-binary /nfs/work/agap_id-bin/img/MCScanX/2/MCScanX \
    --threads "1,${SLURM_CPUS_PER_TASK:-8}" --repeat 3 --output "$output"
