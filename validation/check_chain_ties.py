#!/usr/bin/env python3
"""Require matching chains AND a discriminating stable-sort negative control."""
import argparse
import json
from pathlib import Path
import sys

from run_validation import binary_info, compare_runs, execute, input_info, write_json


def fixture(prefix, blocks, reverse=False):
    # Each trunk has two competing endpoints with equal score and x+y.
    # Separated trunks create enough candidates to trigger introsort partitioning.
    size = blocks * 60 + 30
    genes = [f"{chrom}\t{chrom}_{i:05}\t{i*1000+100}\t{i*1000+800}\n"
             for chrom in ("aa1", "bb1") for i in range(size)]
    hits = []
    for block in range(blocks):
        base = block * 60 + 5
        points = [(base+k, base+k) for k in range(12)]
        points += [(base+12, base+13), (base+13, base+12)]
        for x, y in points:
            if reverse:
                y = size - 1 - y
            hits.append(f"aa1_{x:05}\tbb1_{y:05}\t95\t300\t10\t0\t1\t300\t1\t300\t1e-50\t500\n")
    Path(str(prefix)+".gff").write_text("".join(genes), encoding="ascii")
    Path(str(prefix)+".blast").write_text("".join(hits), encoding="ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("rust", "references", "stable-references", "output"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=False)
    comparisons = args.output / "comparisons"
    comparisons.mkdir()
    binaries = {"rust": args.rust.resolve()}
    for mode in ("modern", "legacy"):
        binaries[mode] = (args.references / mode / "MCScanX").resolve()
        binaries[mode+"_stable"] = (args.stable_references / mode / "MCScanX").resolve()
    report = {"binaries": {k: binary_info(v) for k, v in binaries.items()},
              "inputs": {}, "runs": [], "required": [], "negative_controls": []}
    for blocks, reverse in ((8, False), (24, False), (24, True)):
        name = f"b{blocks}_{'reverse' if reverse else 'forward'}"
        source = args.output / name
        fixture(source, blocks, reverse)
        report["inputs"][name] = input_info(source)
        for mode in ("modern", "legacy"):
            # The 8-block fixture also checks the full HTML/tandem path.
            full = blocks == 8
            flags = [] if full else ["-a"]
            rust_flags = flags + (["--legacy-evalue"] if mode == "legacy" else [])
            runs = {}
            for label, binary, options in (
                ("cpp", binaries[mode], flags),
                ("cpp_stable", binaries[mode+"_stable"], flags),
                ("rust", binaries["rust"], rust_flags+["-t", "1"]),
                ("rust4", binaries["rust"], rust_flags+["-t", "4"]),
                ("rust_stable", binaries["rust"], rust_flags+["-t", "1", "--stable-ties"]),
            ):
                run_id = f"{name}_{mode}_{label}"
                runs[label] = execute(args.output/"runs"/run_id, binary, source,
                                      options, 60, None, full, id=run_id)
                report["runs"].append(runs[label])
            for reference, candidate, kind in (("cpp", "rust", "upstream"),
                                                ("cpp_stable", "rust_stable", "upstream"),
                                                ("rust", "rust4", "rust_determinism")):
                report["required"].append(compare_runs(runs[reference], runs[candidate], full, kind, comparisons))
            report["negative_controls"].append(compare_runs(runs["cpp"], runs["rust_stable"], full, "upstream", comparisons))
    errors = any(r["status"] != "ok" for r in report["runs"]) or any(
        "error" in c for c in report["required"] + report["negative_controls"])
    # A test that both algorithms pass would not demonstrate the regression.
    discriminating = sum(not c["equivalent"] and "error" not in c for c in report["negative_controls"])
    passed = not errors and all(c["passed"] for c in report["required"]) and discriminating > 0
    report["summary"] = {"passed": passed, "errors": bool(errors), "runs": len(report["runs"]),
                         "required_comparisons": len(report["required"]),
                         "failed_required": sum(not c["passed"] for c in report["required"]),
                         "discriminating_negative_controls": discriminating}
    write_json(args.output/"report.json", report)
    print(json.dumps(report["summary"], sort_keys=True), flush=True)
    return 2 if errors else int(not passed)


if __name__ == "__main__":
    sys.exit(main())
