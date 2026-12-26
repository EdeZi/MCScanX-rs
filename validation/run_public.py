#!/usr/bin/env python3
"""Check all four upstream BLAST examples, optionally timing balanced pairwise runs."""

import argparse
import itertools
import json
import os
from pathlib import Path
import platform
from statistics import median
import sys

import scale
from build_stable_references import PINS
from compare_outputs import describe, read_collinearity
from run_validation import binary_info, capture, execute, gnu_time_available, input_info, sha256, write_json

HERE = Path(__file__).resolve().parent
INPUTS = json.loads((HERE / "public_inputs.json").read_text())
ENGINES = ("cpp", "rust_1", "rust_multi")


def verify_inputs(data):
    for case, files in INPUTS.items():
        for suffix, expected in files.items():
            path = data / (case + suffix)
            if sha256(path) != expected:
                raise ValueError(f"Unexpected input bytes in {path}")


def schedule(benchmark):
    # The first trio is also the warm-up in a timing campaign.
    yield "pairwise", 0, ENGINES
    if benchmark:
        for i, order in enumerate(itertools.permutations(ENGINES), 1):
            yield "pairwise", i, order
    yield "full", 0, ENGINES


def check_group(group, full, expected_html, pairwise_hash):
    """Require the entire file set and its bytes, even if a semantic comparator would pass."""
    reference = group["cpp"]
    if not reference.get(".collinearity"):
        return False
    if pairwise_hash and reference[".collinearity"] != pairwise_hash:
        return False
    if full and {key for key in reference if key.startswith(".html/")} != expected_html:
        return False
    return all(group[engine] == reference for engine in ENGINES)


def metrics(runs):
    result = {}
    for engine in ENGINES:
        rows = [r for r in runs if r["engine"] == engine and r["round"] > 0]
        times = [r.get("gnu_time_seconds") for r in rows]
        peaks = [r["max_rss_kib"] for r in rows]
        if len(rows) != 6 or not all(v is not None and v > 0 for v in times + peaks):
            raise ValueError("Incomplete or zero GNU time measurements")
        result[engine] = {"median_s": median(times), "range_s": [min(times), max(times)],
                          "median_rss_kib": median(peaks)}
    for key in ENGINES[1:]:
        result[key]["speedup"] = round(result["cpp"]["median_s"] / result[key]["median_s"], 3)
    return result


def run_case(args, data, name, mode, timer, records, *, side=None):
    prefix = data / name
    with prefix.with_suffix(".gff").open() as handle:
        expected_html = {".html/" + line.split("\t")[0] + ".html" for line in handle if line.strip()}
    baseline = None
    target = args.output / name / mode
    for output, repetition, order in schedule(args.benchmark):
        full = output == "full"
        if full and side is not None:
            continue
        group = {}
        for engine in order:
            flags = [] if full else ["-a"]
            binary = args.references / mode / "MCScanX"
            if engine != "cpp":
                binary = args.rust
                flags += ["-t", "1" if engine == "rust_1" else str(args.threads)]
                if mode == "legacy":
                    flags.append("--legacy-evalue")
            label = f"{output}_{repetition}_{engine}"
            row = execute(target / label, binary, prefix, flags, 600, timer, full,
                          id=label, engine=engine)
            records["runs"].append({k: row[k] for k in ("engine", "status", "returncode",
                                    "output_sha256", "gnu_time_seconds", "max_rss_kib") if k in row}
                                   | {"output": output, "round": repetition, "args": flags})
            if row["status"] != "ok":
                raise RuntimeError(f"Execution failed at {target / label}")
            group[engine] = row["output_sha256"]
            if engine == "cpp" and baseline is None:
                if side is not None:
                    scale.verify(target / label / "case.collinearity", side)
                    records["planted_chains_verified"] = True
                parsed = read_collinearity(target / label / "case.collinearity")
                if not parsed["blocks"]:
                    raise ValueError(f"Empty reference for {name} {mode}")
                records["reference"] = describe(parsed)
                baseline = group[engine][".collinearity"]
        exact = check_group(group, full, expected_html, baseline)
        if side is None and full:
            archive = json.loads((HERE / "results/public-0.2.1.json").read_text())
            expected = next(row["hashes"] for row in archive["cases"]
                            if row["case"] == name and row["mode"] == mode)
            records["matches_archive"] = group["cpp"] == expected
            if not records["matches_archive"]:
                raise ValueError(f"{name} {mode} differs from archived public output")
        if not exact:
            for engine in ENGINES[1:]:
                keys = set(group["cpp"]) | set(group[engine])
                print(engine, sorted(k for k in keys if group["cpp"].get(k) != group[engine].get(k)))
        records["checks"].append({"output": output, "round": repetition, "exact": exact})
        print(name, mode, output, repetition, "exact" if exact else "DIFFERENT", flush=True)
    records["exact"] = all(c["exact"] for c in records["checks"])
    if args.benchmark and records["exact"]:
        records["metrics"] = metrics(records["runs"])
    if args.benchmark:
        print("SAMPLES", json.dumps({"case": name, "mode": mode, "rows": [
            [r["round"], r["engine"], r["gnu_time_seconds"], r["max_rss_kib"]]
            for r in records["runs"] if r["round"] > 0
        ]}, separators=(",", ":")), flush=True)
    print("RESULT", json.dumps({"case": name, "mode": mode, "exact": records["exact"],
          "reference": records["reference"], "hashes": group["cpp"],
          "metrics": records.get("metrics")}, separators=(",", ":")), flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("references", "rust", "output"):
        parser.add_argument("--" + name, type=lambda s: Path(s).resolve(), required=True)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--benchmark", action="store_true", help="Add six measured pairwise rounds per input and mode")
    parser.add_argument("--synthetic-scaling", action="store_true",
                        help="Use three fixed-size simulated inputs, modern pairwise mode only")
    args = parser.parse_args(argv)
    timer = gnu_time_available()
    if args.threads < 2 or (args.benchmark and not timer):
        parser.error("Use at least two threads. Benchmarking requires GNU /usr/bin/time.")
    if not args.rust.is_file() or args.output.exists():
        parser.error("Rust executable required, output directory must be new.")
    data = args.references / "modern" / "source" / "data"
    if not args.synthetic_scaling:
        verify_inputs(data)
    binaries = {"rust": {"sha256": sha256(args.rust), "version": capture([str(args.rust), "-v"])}}
    for mode, pin in PINS.items():
        info = binary_info(args.references / mode / "MCScanX")
        if info.get("upstream_commit") != pin or info.get("upstream_status") != "":
            parser.error(f"Expected clean {mode} sources at {pin}")
        binaries[mode] = {k: info[k] for k in ("upstream_commit", "sha256", "compiler.txt", "command.txt")}
    args.output.mkdir(parents=True, exist_ok=False)
    report = {"inputs": {} if args.synthetic_scaling else INPUTS, "binaries": binaries, "benchmark": args.benchmark,
              "threads": args.threads, "platform": platform.platform(), "python": platform.python_version(),
              "rustc": capture(["rustc", "-Vv"]), "cpu": capture(["lscpu"]),
              "commit": capture(["git", "rev-parse", "HEAD"], HERE),
              "status": capture(["git", "status", "--porcelain"], HERE),
              "slurm_job": os.getenv("SLURM_JOB_ID"), "cases": {}, "passed": False}
    if args.benchmark:
        print("PLATFORM", json.dumps({k: report[k] for k in (
            "platform", "python", "rustc", "cpu", "binaries", "commit", "threads", "status"
        )}, separators=(",", ":")), flush=True)
    dest = args.output / "report.json"
    try:
        if args.synthetic_scaling:
            for side in (8, 32, 128):
                prefix = scale.generate(args.output / f"inputs-{side}", side)
                before = input_info(prefix)
                digests = {k: v["sha256"] for k, v in before.items()}
                report["inputs"][prefix.name] = digests
                print("GENERATED", prefix.name, json.dumps(digests), flush=True)
                records = {"runs": [], "checks": []}
                report["cases"][prefix.name] = records
                run_case(args, prefix.parent, prefix.name, "modern", timer, records, side=side)
                if input_info(prefix) != before:
                    raise ValueError(f"Changed input for {prefix.name}")
                write_json(dest, report)
        else:
            for name in INPUTS:
                for mode in PINS:
                    records = {"runs": [], "checks": []}
                    report["cases"][name + "_" + mode] = records
                    run_case(args, data, name, mode, timer, records)
                    write_json(dest, report)
            verify_inputs(data)
        report["passed"] = all(c["exact"] for c in report["cases"].values())
    except (OSError, ValueError, RuntimeError) as exc:
        report["error"] = str(exc)
        print(exc, file=sys.stderr)
        return 2
    finally:
        write_json(dest, report)
    print(f"Report at {dest}")
    return int(not report["passed"])


if __name__ == "__main__":
    sys.exit(main())
