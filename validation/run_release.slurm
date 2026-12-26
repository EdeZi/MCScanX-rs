#!/bin/bash
#SBATCH --job-name=mcscanx_release
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@cirad-normal
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=validation-release-%j.out
#SBATCH --error=validation-release-%j.err
# CIRAD project layout. Submit in the repository after pulling the tested commit.
set -euo pipefail
module load io-local
module load GCC/14.3.0
module load Rust/1.91.1-GCCcore-14.3.0
module load Python/3.13.5-GCCcore-14.3.0
cd "${SLURM_SUBMIT_DIR:?Submit from the MCScanX-rs repository root}"
[[ -z $(git status --porcelain) ]]
[[ -z ${1:-} || $(git rev-parse HEAD) == "$1" ]]
refs="$PWD/validation-references/20261206-112348"
data="$PWD/../benchmarks/data"
out="$PWD/validation-runs/release-${SLURM_JOB_ID}"
mkdir "$out"
git rev-parse HEAD > "$out/commit.txt"
git status --porcelain > "$out/status.txt"
module list > "$out/modules.txt" 2>&1
export CARGO_TARGET_DIR="$out/target"
cargo test --locked --offline
cargo build --release --locked --offline
prior=(--expected-inputs validation/results/cluster-12995787.json)
common=(--rust "$CARGO_TARGET_DIR/release/mcscanx-rs" --references "$refs")
for mode in modern legacy; do
    (cd "$refs/$mode" && sha256sum --check binary.sha256)
done
# Keep the independent checks even after a comparison failure.
status=0
record() {
    local name=$1 rc=0
    shift
    python3 "$@" --output "$out/$name" || rc=$?
    printf '%s\t%s\n' "$name" "$rc" >> "$out/status.tsv"
    if (( rc > status )); then status=$rc; fi
}
record public validation/run_public.py "${common[@]}" --threads 8 --benchmark
for mode in modern legacy; do
    record "D1-$mode" validation/run_pinned.py "${common[@]}" --mode "$mode" \
        "${prior[@]}" --campaign dataset-1 --threads 8 --input-prefix "$data/D1_2dip_mcscanx"
    record "D2-$mode" validation/run_pinned.py "${common[@]}" --mode "$mode" \
        "${prior[@]}" --campaign dataset-2 --threads 8 --input-prefix "$data/D2_4gen_mcscanx"
done
record pairs validation/run_pair_diagnostic.py "${common[@]}" \
    --report "$PWD/validation-runs/d3-12996148/report.json" \
    --module-cpp /nfs/work/agap_id-bin/img/MCScanX/2/MCScanX
if [[ $status == 0 && ${2:-} == "--recheck" ]]; then
    python3 validation/check_regression.py \
        --rust "$CARGO_TARGET_DIR/release/mcscanx-rs" \
        --d3-prefix "$data/D3_11gen_rustscan" --threads "$SLURM_CPUS_PER_TASK" \
        --output "$out/d3-recheck" || status=$?
fi
cat "$out/status.tsv"
exit "$status"
