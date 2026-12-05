#!/usr/bin/env python3
"""Compare complete tied-candidate permutations against GNU C++, including heaps."""
import argparse
import json
import os
from pathlib import Path
import random
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="New output directory")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    root = Path(__file__).resolve().parent
    cxx = os.environ.get("CXX", "g++")
    rustc = os.environ.get("RUSTC", "rustc")
    cpp, rust = args.output.resolve() / "cpp-order", args.output.resolve() / "rust-order"
    subprocess.run([cxx, "-O3", "-std=c++11", str(root / "tie_sort_probe.cpp"), "-o", str(cpp)], check=True, timeout=120)
    subprocess.run([rustc, "--edition=2021", "-O", str(root / "tie_sort_probe.rs"), "-o", str(rust)], check=True, timeout=120)
    rng = random.Random(20261205)
    cases = []
    for size in [0, 1, 2, 15, 16, 17, 18, 31, 32, 33, 63, 64, 127, 256, 1024, 4096]:
        cases.extend([
            [(50, 10)] * size,
            [(float(i), i) for i in range(size)],
            [(float(size - i), i) for i in range(size)],
            [(float(min(i, size - i)), i % 3) for i in range(size)],
            [(float(i % 5), (i * 13) % 17) for i in range(size)],
        ])
    for _ in range(400):
        size = rng.randrange(1, 1500)
        cases.append([(rng.randrange(12) * 0.5, rng.randrange(25)) for _ in range(size)])
    payload = "".join(str(len(case)) + "\n" + "".join(f"{score} {rc}\n" for score, rc in case) for case in cases)
    report = {"seed": 20261205, "cases_per_method": len(cases), "candidates_per_method": sum(map(len, cases)),
              "cxx": subprocess.check_output([cxx, "--version"], text=True),
              "rustc": subprocess.check_output([rustc, "--version"], text=True), "methods": {}}
    failed = False
    for method in ("sort", "heap"):
        results = [subprocess.run([str(binary), method], input=payload, text=True, capture_output=True, check=True, timeout=120) for binary in (cpp, rust)]
        lines = [result.stdout.splitlines() for result in results]
        if any(len(result) != len(cases) for result in lines):
            raise RuntimeError("Incomplete ordering probe output")
        mismatches = [index for index, (left, right) in enumerate(zip(*lines)) if left != right]
        report["methods"][method] = {"different_permutations": len(mismatches), "cpp_library": results[0].stderr.strip()}
        for index in mismatches[:5]:
            (args.output / f"{method}-case-{index}.json").write_text(json.dumps({"input": cases[index], "cpp": lines[0][index], "rust": lines[1][index]}, indent=2) + "\n")
        failed |= bool(mismatches)
    report["passed"] = not failed
    (args.output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
