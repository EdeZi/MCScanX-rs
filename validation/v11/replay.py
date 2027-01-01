#!/usr/bin/env python3
"""Replay the actual broad pass of a complete run. Rust output goes back to R."""
import hashlib
import json
import os
from pathlib import Path
import subprocess as sp
import sys
import tempfile
import time

from cxx_env import engine_env


def replay(args):
    out = Path(os.environ["MC_CALLS"])
    prefix = Path(args[-1])
    exe = Path(os.environ["MC_BIN"])
    report = {}
    anchors = {}
    for ext in (".gff", ".homology"):
        report[ext] = hashlib.sha256(prefix.with_suffix(ext).read_bytes()).hexdigest()
    for arm in ("upstream", "control", "rust"):
        cmd = [exe / arm]
        if arm == "rust":
            cmd.extend(["-t", "1"])
        # Use the same short prefix even when scratch paths exceed C++ buffers.
        env = engine_env(arm)
        start = time.perf_counter()
        sp.run([*cmd, *args[:-1], prefix.name], cwd=prefix.parent, env=env, check=True)
        seconds = time.perf_counter() - start
        path = prefix.with_suffix(".collinearity")
        digest = hashlib.sha256()
        pairs = set()
        with path.open("rb") as f:
            for line in f:
                digest.update(line)
                if line.strip() and not line.startswith(b"#"):
                    g1, g2 = line.split(b"\t")[1:3]
                    pairs.add(g1 + b" " + g2)
        report[arm] = dict(seconds=seconds, pairs=len(pairs), sha256=digest.hexdigest())
        anchors[arm] = pairs
        if arm != "rust":
            path.unlink()  # only this disposable GENESPACE temporary result
    report["upstream_only"] = len(anchors["upstream"] - anchors["control"])
    report["control_only"] = len(anchors["control"] - anchors["upstream"])
    report["match"] = report["control"]["sha256"] == report["rust"]["sha256"]
    with tempfile.NamedTemporaryFile("w", dir=out, suffix=".json", delete=False) as f:
        json.dump(report, f, indent=2)
    if not report["match"]:
        sys.exit("Rust disagrees with initialized C++ on a GENESPACE input")


def audit(root):
    calls = root / "calls"
    rows = [json.loads(p.read_text()) for p in calls.glob("*.json")]
    if (not (root / "finished.rds").is_file() or not rows or (calls / "FAILED").exists()
            or any(not r["match"] for r in rows)):
        sys.exit("GENESPACE or a child process failed, or no first-pass calls recorded")
    ledger = calls / "refinements.txt"
    summary = dict(first_pass_calls=len(rows), upstream_membership_differences=sum(
        bool(r["upstream_only"] or r["control_only"]) for r in rows),
        rust_only_refinements=len(ledger.read_text().splitlines()) if ledger.exists() else 0)
    print(summary)
    (root / "audit.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "--audit":
        audit(Path(sys.argv[2]))
    else:
        replay(sys.argv[1:])
