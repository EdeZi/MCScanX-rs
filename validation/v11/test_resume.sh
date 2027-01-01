#!/usr/bin/env bash
# CI-only simulation, with no scheduler or cluster modules.
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
v=$repo/validation/v11
root=$(realpath "$1")
prior="$root/prior"
mkdir -p "$prior" "$root/mock-bin"
ln -s "$repo" "$prior/repo"
ln -s "$root/check" "$prior/check"
ln -s "$root/GENESPACE" "$prior/GENESPACE"
# The package is installed on the CI runner. A small Git tree stands in for its source.
ln -s "$root/GENESPACE" "$prior/data.table"
printf 'a.gff\na.blast\n' > "$prior/input_paths.txt"
(
    cd "$prior"
    python3 - <<'PY'
from itertools import combinations
codes = [f"sp{i:02}" for i in range(12)]
with open("a.gff","w") as a, open("a.blast","w") as b:
    for code in codes:
        for i in range(1,13):
            print(code+"1", f"{code}__{i}", i, i, sep="\t", file=a)
    for x,y in combinations(codes,2):
        for i in range(1,13):
            print(f"{x}__{i}", f"{y}__{i}", 95, 250, 1, 0, 1, 250,
                  1, 250, "1e-40", 100, sep="\t", file=b)
PY
    python3 "$v/panel.py" split a.gff a.blast panel
)
cat > "$root/mock-bin/sbatch" <<'STUB'
#!/usr/bin/env bash
echo "$*" >> mock-calls
wc -l < mock-calls
STUB
chmod +x "$root/mock-bin/sbatch"
export PATH="$root/mock-bin:$PATH"
test "$(command -v sbatch)" = "$root/mock-bin/sbatch"
bash "$v/submit.sh" --resume "$prior" "$root/resume"
cd "$root/resume"
test "$(wc -l < mock-calls)" = 3
grep -Fq -- '--array=0-65%4 --dependency=afterok:1' mock-calls
grep -Fq -- '--dependency=afterok:1,afterany:2' mock-calls
test -L panel && test -L check
# Resolve the local runner's GCC in place of loading a site module.
module() { return 0; }
export -f module
export SLURM_SUBMIT_DIR="$PWD"
bash "$v/worker.slurm" rcheck
SLURM_ARRAY_TASK_ID=0 bash "$v/worker.slurm" pair
test "$(wc -l < runs/0/parsed.tsv)" = 17
# A partial array must never pass the final audit.
if python3 "$v/panel.py" summarize "$PWD" > partial.log; then exit 1; fi
python3 - <<'PY'
import json
report = json.load(open("audit.json"))
assert report["passed"] == 1 and len(report["failures"]) == 65, report
PY
