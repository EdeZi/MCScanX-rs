#!/usr/bin/env bash
# Run by the operator in the CIRAD checkout. No network access on compute nodes.
set -euo pipefail
if (( $# > 1 )) || [[ ${1:-} != "" && ${1:-} != "--full" ]]; then
    echo "Usage: bash validation/submit_release.sh [--full]" >&2
    exit 2
fi
[[ -f Cargo.toml && -f validation/run_release.slurm ]] || {
    echo 'Start in the repository root.' >&2
    exit 2
}
[[ -z $(git status --porcelain) ]] || {
    echo 'Review local changes before running the release comparison.' >&2
    exit 2
}
for file in validation-references/20261206-112348/{modern,legacy}/MCScanX \
            validation-runs/d3-12996148/report.json \
            ../benchmarks/data/{D1_2dip_mcscanx,D2_4gen_mcscanx,D3_11gen_rustscan}.{gff,blast}; do
    [[ -s "$file" ]] || { echo "Missing file: $file" >&2; exit 2; }
done
commit=$(git rev-parse HEAD)
first=$(sbatch --parsable validation/run_release.slurm "$commit")
first=${first%%;*}
[[ "$first" =~ ^[0-9]+$ ]]
echo "Release checks: $first"
if [[ ${1:-} == "--full" ]]; then
    sbatch --dependency="afterok:$first" --kill-on-invalid-dep=yes validation/run_d3_pinned.slurm "$first"
fi
