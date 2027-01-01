"""Validate the completed checks and the panel inventory before releasing the array."""
import csv
import hashlib
import json
from pathlib import Path
import sys


def verify(root):
    check = root / "check"
    report = json.loads((check / "report.json").read_text())
    if report["failures"] or len(report["cases"]) != 10:
        raise ValueError("Incomplete or failed reference checks")
    build = json.loads((check / "build.json").read_text())
    for name in ("upstream", "control", "rust"):
        exe = check / name
        if hashlib.sha256(exe.read_bytes()).hexdigest() != build["binaries"][name]:
            raise ValueError(f"Changed binary: {exe}")
    panel = root / "panel"
    meta = json.loads((panel / "inputs.json").read_text())
    with (panel / "pairs.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    codes = meta["genomes"]
    expected = {(a,b) for a in codes for b in codes if a < b}
    if (len(codes) != 12 or len(rows) != 66 or len(expected) != 66
            or {(r["left"], r["right"]) for r in rows} != expected
            or [int(r["task"]) for r in rows] != list(range(66))
            or sum(int(r["rows"]) for r in rows) != meta["between_rows"]):
        raise ValueError("Incomplete panel inventory")
    for row in rows:
        path = panel / (row["task"] + ".tsv")
        if int(row["rows"]) < 1 or not path.stat().st_size:
            raise ValueError(f"Empty pair: {path}")
    if not (panel / "genes.tsv").stat().st_size:
        raise ValueError("Missing gene map")
    print("Validated the reference binaries and inventory of 66 comparisons.")


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
