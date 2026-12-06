#!/usr/bin/env python3
"""Benchmark Rust against a completed pairwise C++ output without rerunning C++."""
import argparse
import csv
import json
import os
from pathlib import Path
import platform
import sys

from compare_outputs import compare_prefixes, describe, read_collinearity, same_bytes
from run_validation import (binary_info, capture, execute, file_info, gnu_time_available,
                            input_info, write_json)


def reference_comparison(reference, candidate, reference_stats):
    candidate_file = Path(str(candidate) + ".collinearity")
    if same_bytes(reference, candidate_file):
        # Reference was parsed and validated once before running any candidate.
        return {"equivalent": True, "byte_identical": True, "errors": [], "differences": [],
                "collinearity": {"reference": reference_stats, "candidate": reference_stats}}
    return compare_prefixes(str(reference)[:-len(".collinearity")], candidate)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("rust", "input-prefix", "reference", "output"):
        parser.add_argument("--"+name, required=True, type=Path)
    parser.add_argument("--reference-mode", choices=("modern", "legacy"), default="legacy")
    parser.add_argument("--reference-job", default="unspecified")
    parser.add_argument("--reference-log", type=Path)
    parser.add_argument("--reference-binary", type=Path)
    parser.add_argument("--threads", default="1,8")
    parser.add_argument("--repeat", type=int, default=3)
    args = parser.parse_args(argv)
    args.rust, args.reference = args.rust.resolve(), args.reference.resolve()
    args.input_prefix, args.output = args.input_prefix.resolve(), args.output.resolve()
    if not str(args.reference).endswith(".collinearity"):
        parser.error("--reference must be a completed .collinearity file")
    try:
        threads = sorted({1} | {int(v) for v in args.threads.split(",")})
        if min(threads) < 1 or args.repeat < 1:
            raise ValueError()
    except ValueError:
        parser.error("Positive --threads and --repeat are required")
    if args.output.exists() or not args.rust.is_file() or not args.reference.is_file():
        parser.error("Executables/reference must exist and output directory must be new")
    before = input_info(args.input_prefix)
    reference_before = file_info(args.reference)
    args.output.mkdir(parents=True, exist_ok=False)
    repo = Path(__file__).resolve().parent.parent
    report = {"scope": "Pairwise only; modern and legacy Rust timings; one existing C++ output reference.",
              "reference_mode": args.reference_mode, "reference_job": args.reference_job,
              "reference_before": reference_before, "input_before": before,
              "provenance_note": "Input/output hashes are measured now. Original C++ source, flags and input hashes at execution time are not inferred from a module name.",
              "rust": binary_info(args.rust), "rust_commit": capture(["git", "rev-parse", "HEAD"], repo),
              "rust_status": capture(["git", "status", "--porcelain"], repo),
              "environment": {"rustc": capture(["rustc", "--version"]), "python": sys.version,
                              "platform": platform.platform(), "hostname": platform.node(),
                              "slurm": {k: v for k, v in os.environ.items() if k in ("SLURM_JOB_ID", "SLURM_CPUS_PER_TASK", "SLURM_MEM_PER_NODE")}},
              "runs": [], "comparisons": [], "statistics": {}, "errors": []}
    if args.reference_log:
        report["reference_log"] = dict(file_info(args.reference_log), text=args.reference_log.read_text())
    if args.reference_binary:
        report["reference_binary_observed_now"] = file_info(args.reference_binary)
        report["reference_binary_note"] = "Post-hoc fingerprint; not proof this exact binary produced the completed output."
    write_json(args.output/"report.json", report)
    try:
        parsed = read_collinearity(args.reference)
        ref_stats = describe(parsed)
        del parsed
        report["reference_statistics"] = ref_stats
    except (OSError, ValueError) as error:
        report["errors"].append(str(error))
        report["summary"] = {"passed": False, "execution_or_comparison_error": True}
        write_json(args.output/"report.json", report)
        return 2
    timer = gnu_time_available()
    for mode in ("modern", "legacy"):
        baseline, baseline_comparison = None, None
        for repetition in range(1, args.repeat+1):
            for count in threads:
                run_id = f"{mode}_t{count}_r{repetition}"
                flags = ["-a", "-t", str(count)] + (["--legacy-evalue"] if mode == "legacy" else [])
                print(f"Running {run_id}", flush=True)
                run = execute(args.output/"runs"/run_id, args.rust, args.input_prefix, flags,
                              7200, timer, False, id=run_id, mode=mode, threads=count, repetition=repetition)
                report["runs"].append(run)
                if run["status"] != "ok":
                    continue
                try:
                    output_file = Path(run["prefix"]+".collinearity")
                    identical_baseline = baseline is not None and same_bytes(Path(baseline["prefix"]+".collinearity"), output_file)
                    if baseline:
                        report["comparisons"].append({"kind": "rust_determinism", "candidate": run_id,
                            "reference": baseline["id"], "byte_identical": identical_baseline, "passed": identical_baseline})
                    if mode == args.reference_mode:
                        if identical_baseline and baseline_comparison is not None:
                            comparison = dict(baseline_comparison, reused_from=baseline["id"])
                        else:
                            comparison = reference_comparison(args.reference, run["prefix"], ref_stats)
                        report["comparisons"].append(dict(comparison, kind="existing_cpp", candidate=run_id,
                            passed=comparison["equivalent"] and not comparison["errors"]))
                        if comparison["errors"]:
                            report["errors"].extend(comparison["errors"])
                        if baseline is None:
                            baseline_comparison = comparison
                            report["statistics"][mode] = comparison.get("collinearity", {}).get("candidate")
                    elif baseline is None or not identical_baseline:
                        parsed = read_collinearity(output_file)
                        report["statistics"][mode] = describe(parsed)
                        del parsed
                    if baseline is None:
                        baseline = run
                except (OSError, ValueError) as error:
                    report["errors"].append(f"{run_id}: {error}")
                write_json(args.output/"report.json", report)
    report["input_after"] = input_info(args.input_prefix)
    report["reference_after"] = file_info(args.reference)
    report["unchanged"] = report["input_after"] == before and report["reference_after"] == reference_before
    errors = bool(report["errors"]) or any(r["status"] != "ok" for r in report["runs"]) or not report["unchanged"]
    failed = sum(not c["passed"] for c in report["comparisons"])
    report["summary"] = {"passed": not errors and failed == 0, "runs": len(report["runs"]),
                         "execution_or_comparison_error": errors, "failed_comparisons": failed,
                         "upstream_mode_not_tested": "modern" if args.reference_mode == "legacy" else "legacy"}
    columns = ["id", "mode", "threads", "repetition", "status", "gnu_time_seconds", "max_rss_kib"]
    with (args.output/"timings.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(report["runs"])
    write_json(args.output/"report.json", report)
    print(json.dumps(report["summary"], sort_keys=True), flush=True)
    return 2 if errors else int(failed > 0)


if __name__ == "__main__":
    sys.exit(main())
