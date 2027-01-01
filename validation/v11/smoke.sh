#!/usr/bin/env bash
# A miniature panel with one six-anchor and two twelve-anchor comparisons.
set -euo pipefail
root=$(realpath "$1")
scripts=$(cd "$(dirname "$0")" && pwd)
mkdir "$root/bin"
install -m 755 "$scripts/measure.py" "$root/bin/MCScanX_h"
install -m 644 "$scripts/cxx_env.py" "$root/bin/"
cd "$root"
python3 - <<'PY'
from itertools import combinations
with open("tiny.gff", "w") as gff, open("tiny.blast", "w") as blast:
    for code in "ABC":
        for i in range(1,13):
            print(code+"1", f"{code}__{i}", i, i, sep="\t", file=gff)
    for a,b in combinations("ABC",2):
        for i in range(1, 7 if a+b=="AB" else 13):
            for x,y,s in [(a,b,100),(b,a,90)]:
                print(f"{x}__{i}", f"{y}__{i}", 95, 250, 1, 0, 1, 250,
                      1, 250, "1e-40", s, sep="\t", file=blast)
PY
python3 "$scripts/panel.py" split tiny.gff tiny.blast panel --size 3
for i in 0 1 2; do
    Rscript --vanilla "$scripts/pair.R" "$root" "$i" 1 25
done
python3 "$scripts/panel.py" summarize "$root" --rounds 1
cat summary.tsv
python3 - <<'PY'
import csv
with open("summary.tsv") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
    if [int(r["control_anchors"]) for r in rows] != [0,12,12]:
        raise SystemExit("Incorrect parsed anchor counts")
PY

# Also exercise the full-run wrapper on the exact GENESPACE-style six-hit witness.
export MC_BIN="$root/check" MC_SCRIPT="$scripts/replay.py" MC_CALLS="$root/mock/calls"
mkdir -p "$MC_CALLS"
cp "$root/check/six-m25-default/"mcs.{gff,homology} mock/
bash "$scripts/full-engine.sh" -a -b 2 -c 2 -m 25 -s 5 mock/mcs
cmp mock/mcs.collinearity "$root/check/six-m25-default/control-1/mcs.collinearity"
bash "$scripts/full-engine.sh" -a -b 2 -c 2 -m 5 -s 5 mock/mcs
cmp mock/mcs.collinearity "$root/check/six-m5-default/control-1/mcs.collinearity"
test ! -e "$MC_CALLS/FAILED"
Rscript --vanilla -e 'invisible(parse(file=commandArgs(trailingOnly=TRUE)[1]))' "$scripts/full.R"
