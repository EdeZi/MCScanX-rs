#!/bin/bash
#SBATCH --job-name=mcscanx_validate
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@cirad-normal
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=validation-%j.out
#SBATCH --error=validation-%j.err

# Submit from the repository root:
# sbatch validation/run_cluster.slurm /absolute/prepared/references [input-prefix ...]
set -euo pipefail
module load io-local
module load GCC/14.3.0
module load Rust/1.91.1-GCCcore-14.3.0
module load Python/3.13.5-GCCcore-14.3.0

cd "${SLURM_SUBMIT_DIR:?Submit with sbatch from the repository root}"
[[ -f Cargo.toml && -f validation/run_validation.py ]] || {
    echo 'Submit this job from the MCScanX-rs repository root.' >&2; exit 2;
}
[[ $# -ge 1 ]] || { echo 'Usage: sbatch validation/run_cluster.slurm REFERENCES [PREFIX ...]' >&2; exit 2; }
references=$(realpath "$1")
shift
threads=${SLURM_CPUS_PER_TASK:-8}
run_root="$PWD/validation-runs/${SLURM_JOB_ID}"
mkdir -p "$run_root"
module list > "$run_root/modules.txt" 2>&1
git rev-parse HEAD > "$run_root/rust-commit.txt"
git status --porcelain > "$run_root/rust-working-tree.txt"

cargo test --offline
cargo build --release --offline
bash validation/build_references.sh --offline "$references"

common=(--rust "$PWD/target/release/mcscanx-rs"
        --cpp "$references/modern/MCScanX"
        --cpp-legacy "$references/legacy/MCScanX"
        --threads "1,$threads" --repeat 3 --timeout 7200)
status=0
run_case() {
    local name="$1" rc=0
    shift
    python3 validation/run_validation.py "${common[@]}" --output "$run_root/$name" "$@" || rc=$?
    printf '%s\t%s\n' "$name" "$rc" >> "$run_root/exit-status.tsv"
    if (( rc > status )); then status=$rc; fi
}

# Both suites are strict: discrepancies remain visible and make the job nonzero.
# Finish all comparisons so one difference does not hide the rest of the report.
run_case synthetic-core --suite core
run_case synthetic-ties --suite stress
index=0
for prefix in "$@"; do
    index=$((index + 1))
    # Real data use pairwise mode, as in the original benchmarks.
    run_case "dataset-$index" --input-prefix "$prefix"
done

printf 'Reports: %s\nExit status: %s (0=equivalent, 1=differences, 2=execution/input error)\n' "$run_root" "$status"
exit "$status"
