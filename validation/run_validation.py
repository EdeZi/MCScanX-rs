#!/usr/bin/env python3
"""Run isolated MCScanX/Rust comparisons; Python >= 3.9, standard library only."""

import argparse
import csv
import hashlib
import json
import math
import os
import platform
import shutil
import signal
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

from compare_outputs import compare_prefixes


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def capture(command, cwd=None):
    try:
        result = subprocess.run(command, cwd=cwd, capture_output=True, text=True, timeout=15)
        return result.stdout.strip() if result.returncode == 0 else None
    except (OSError, subprocess.SubprocessError):
        return None


def file_info(path):
    path = Path(path).resolve()
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": sha256(path)}


def binary_info(path):
    info = file_info(path)
    source = path.parent / "source"
    if (source / ".git").exists():
        info["upstream_commit"] = capture(["git", "rev-parse", "HEAD"], source)
        info["upstream_status"] = capture(["git", "status", "--porcelain"], source)
    for name in ("command.txt", "build.log", "source-provenance.json"):
        metadata = path.parent / name
        if metadata.is_file():
            info[name] = metadata.read_text(encoding="utf-8", errors="replace")
    for name in ("compiler.txt", "references.tsv"):
        metadata = path.parent.parent / name
        if metadata.is_file():
            info[name] = metadata.read_text(encoding="utf-8", errors="replace")
    return info


def generate_fixture(prefix, stress=False):
    """Disjoint forward, reverse, same-species and self blocks plus tandem hits."""
    genes, hits = [], []
    for chrom in ("aa1", "aa2", "bb1"):
        for i in range(110):
            genes.append(f"{chrom}\t{chrom}_g{i:03}\t{i * 1000 + 100}\t{i * 1000 + 800}\n")

    def hit(a, x, b, y, evalue="1e-50"):
        hits.append(f"{a}_g{x:03}\t{b}_g{y:03}\t95\t300\t10\t0\t1\t300\t1\t300\t{evalue}\t500\n")

    for k in range(12):
        # A missing anchor exercises a short internal gap.
        if k != 5:
            hit("aa1", 2 + k, "bb1", 3 + k)
            hit("bb1", 3 + k, "aa1", 2 + k, "1e-20")
        hit("aa1", 55 + k, "bb1", 80 - k, "1e-45")
        hit("aa1", 20 + k, "aa2", 2 + k, "1e-60")
        hit("aa1", 35 + k, "aa1", 85 + k, "1e-42")
    for k in range(6):
        hit("aa1", k, "aa1", k + 1, "1e-40")
    hit("aa1", 0, "aa1", 0, "0")
    if stress:
        # Competing equally scored anchors deliberately probe unspecified tie order.
        for k in range(12):
            hit("aa1", 2 + k, "bb1", 4 + k)
            hit("aa1", 3 + k, "bb1", 3 + k)
    Path(str(prefix) + ".gff").write_text("".join(genes), encoding="ascii")
    Path(str(prefix) + ".blast").write_text("".join(hits), encoding="ascii")


def input_info(prefix):
    return {suffix: file_info(str(prefix) + suffix) for suffix in (".gff", ".blast")}


def prepare_inputs(source, target):
    for suffix in (".gff", ".blast"):
        original = Path(str(source) + suffix).resolve()
        destination = Path(str(target) + suffix)
        if os.name == "posix":
            destination.symlink_to(original)
        else:
            shutil.copyfile(original, destination)


def output_hashes(prefix, full):
    result = {}
    for suffix in (".collinearity", ".tandem") if full else (".collinearity",):
        path = Path(str(prefix) + suffix)
        if path.is_file():
            result[suffix] = sha256(path)
    if full:
        directory = Path(str(prefix) + ".html")
        if directory.is_dir():
            for path in sorted(directory.rglob("*")):
                if path.is_file():
                    result[".html/" + path.relative_to(directory).as_posix()] = sha256(path)
    return result


def gnu_time_available():
    timer = Path("/usr/bin/time")
    return str(timer) if timer.is_file() and "GNU" in (capture([str(timer), "--version"]) or "") else None


def execute(run_dir, binary, source, flags, timeout, timer, full, **labels):
    run_dir.mkdir(parents=True)
    prefix = run_dir / "case"
    prepare_inputs(source, prefix)
    # Short relative prefix avoids the original C++ fixed-size filename buffer.
    command = [str(binary), "case"] + flags
    timed_command = ([timer, "-f", "%e\t%M", "-o", "resources.tsv", "--"] + command) if timer else command
    result = dict(labels, directory=str(run_dir), prefix=str(prefix), command=command,
                  executed_command=timed_command, status="error", returncode=None,
                  elapsed_seconds=None, max_rss_kib=None)
    start = time.perf_counter()
    environment = dict(os.environ, LC_ALL="C", LANG="C")
    with (run_dir / "stdout.log").open("wb") as stdout, (run_dir / "stderr.log").open("wb") as stderr:
        try:
            process = subprocess.Popen(timed_command, cwd=run_dir, stdout=stdout, stderr=stderr,
                                       env=environment, start_new_session=(os.name == "posix"))
            try:
                result["returncode"] = process.wait(timeout=timeout)
                result["status"] = "ok" if process.returncode == 0 else "error"
            except subprocess.TimeoutExpired:
                result["status"] = "timeout"
                if os.name == "posix":
                    os.killpg(process.pid, signal.SIGKILL)
                else:
                    process.kill()
                process.wait()
                result["returncode"] = process.returncode
        except OSError as error:
            result["error"] = str(error)
    result["elapsed_seconds"] = round(time.perf_counter() - start, 6)
    resources = run_dir / "resources.tsv"
    if resources.is_file():
        for line in resources.read_text(encoding="ascii", errors="replace").splitlines():
            fields = line.split("\t")
            if len(fields) == 2:
                try:
                    result["gnu_time_seconds"] = float(fields[0])
                    result["max_rss_kib"] = int(fields[1])
                except ValueError:
                    pass
    result["output_sha256"] = output_hashes(prefix, full)
    write_json(run_dir / "run.json", result)
    return result


def compare_runs(reference, candidate, full, kind, output_dir):
    label = candidate["id"] + "__vs__" + reference["id"]
    comparison = {"kind": kind, "reference": reference["id"], "candidate": candidate["id"],
                  "equivalent": False, "byte_identical": False}
    if reference["status"] != "ok" or candidate["status"] != "ok":
        comparison["error"] = "Comparison unavailable because a process failed or timed out."
    else:
        try:
            comparison["details"] = compare_prefixes(reference["prefix"], candidate["prefix"], full=full)
            comparison["equivalent"] = bool(comparison["details"]["equivalent"])
            if comparison["details"].get("errors"):
                comparison["error"] = "; ".join(comparison["details"]["errors"])
            comparison["byte_identical"] = (reference["output_sha256"] == candidate["output_sha256"]
                                             and ".collinearity" in reference["output_sha256"])
        except Exception as error:
            comparison["error"] = f"{type(error).__name__}: {error}"
    # Repeated/threaded Rust output is promised to be byte-for-byte deterministic.
    comparison["passed"] = comparison["equivalent"] and (kind == "upstream" or comparison["byte_identical"])
    comparison["report"] = str(output_dir / (label + ".json"))
    write_json(comparison["report"], comparison)
    return comparison


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rust", required=True, type=Path, help="Release Rust executable")
    parser.add_argument("--cpp", required=True, type=Path, help="Pinned post-PR77 C++ executable")
    parser.add_argument("--cpp-legacy", required=True, type=Path, help="Pinned pre-PR77 C++ executable")
    parser.add_argument("--output", required=True, type=Path, help="NEW report directory; never overwritten")
    parser.add_argument("--threads", default="1,4", help="Comma-separated Rust thread counts; 1 always included")
    parser.add_argument("--timeout", type=float, default=120, help="Timeout in seconds PER execution")
    parser.add_argument("--repeat", type=int, default=1, help="Executions per binary/thread count and variant")
    parser.add_argument("--input-prefix", type=Path, help="Existing real PREFIX.gff and PREFIX.blast; linked, never edited")
    parser.add_argument("--full", action="store_true", help="Include tandem/HTML for real data (synthetic core already tests full mode)")
    parser.add_argument("--stable-ties", action="store_true", help="Rust only: preserve version 0.1.0 candidate ordering")
    parser.add_argument("--suite", choices=("core", "stress"), default="core", help="Synthetic core compatibility or equal-score stress fixtures")
    parser.add_argument("--report-only", action="store_true", help="Allow upstream differences; execution/comparison errors and Rust nondeterminism still fail")
    args = parser.parse_args(argv)
    try:
        args.threads = sorted({1} | {int(value) for value in args.threads.split(",")})
        if min(args.threads) < 1:
            raise ValueError()
    except ValueError:
        parser.error("--threads must be comma-separated positive integers")
    if args.repeat < 1 or not math.isfinite(args.timeout) or args.timeout <= 0:
        parser.error("--repeat and --timeout must be positive")
    for name in ("rust", "cpp", "cpp_legacy"):
        binary = getattr(args, name).resolve()
        if not binary.is_file() or (os.name == "posix" and not os.access(binary, os.X_OK)):
            parser.error(f"Executable not found or not executable: {binary}")
        setattr(args, name, binary)
    if args.input_prefix:
        args.input_prefix = args.input_prefix.resolve()
        for suffix in (".gff", ".blast"):
            if not Path(str(args.input_prefix) + suffix).is_file():
                parser.error(f"Missing input: {args.input_prefix}{suffix}")
        if args.suite != "core":
            parser.error("--suite stress is for generated inputs; omit --input-prefix")
    if args.output.exists() or args.output.is_symlink():
        parser.error(f"Refusing existing output directory: {args.output}")
    args.output = args.output.resolve()
    return args


def main(argv=None):
    args = parse_args(argv)
    args.output.mkdir(parents=True)
    comparisons_dir = args.output / "comparisons"
    comparisons_dir.mkdir()
    if args.input_prefix:
        source = args.input_prefix
        variants = [("external_full" if args.full else "external_pairwise", [] if args.full else ["-a"], args.full)]
    else:
        inputs_dir = args.output / "inputs"
        inputs_dir.mkdir()
        source = inputs_dir / args.suite
        generate_fixture(source, stress=args.suite == "stress")
        variants = [("pairwise", ["-a"], False), ("full", [], True)]
        if args.suite == "core":
            variants.extend([
                ("intra", ["-a", "-b", "1"], False),
                ("inter", ["-a", "-b", "2"], False),
                ("parameters", ["-a", "-k", "40", "-g", "-2", "-s", "6", "-m", "12", "-w", "3", "-e", "1"], False),
            ])
    repo = Path(__file__).resolve().parent.parent
    status = capture(["git", "status", "--porcelain", "--untracked-files=normal"], repo)
    timer = gnu_time_available()
    report = {
        "schema_version": 1,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "invocation": [sys.executable] + sys.argv,
        "options": {key: str(value) if isinstance(value, Path) else value for key, value in vars(args).items()},
        "environment": {"platform": platform.platform(), "python": sys.version, "hostname": platform.node(),
                        "rustc": capture(["rustc", "--version", "--verbose"]),
                        "cargo": capture(["cargo", "--version"]),
                        "cpu_count": os.cpu_count(), "locale": "C", "gnu_time": timer,
                        "slurm": {key: os.environ[key] for key in ("SLURM_JOB_ID", "SLURM_CPUS_PER_TASK", "SLURM_MEM_PER_NODE") if key in os.environ}},
        "rust_repository": {"path": str(repo), "commit": capture(["git", "rev-parse", "HEAD"], repo),
                            "dirty": bool(status) if status is not None else None, "status": status,
                            "note": "Repository state does not establish binary provenance; binary hash is recorded separately."},
        "binaries": {"rust": dict(binary_info(args.rust), version=capture([str(args.rust), "-v"])),
                     "modern": binary_info(args.cpp), "legacy": binary_info(args.cpp_legacy)},
        "input_before": input_info(source), "runs": [], "comparisons": [],
        "interpretation": "Synthetic fixtures exercise selected cases only. Timings include process startup and I/O; cache state is uncontrolled. No aggregate speedup is inferred.",
    }
    write_json(args.output / "report.json", report)
    for variant, flags, full in variants:
        for mode, cpp in (("modern", args.cpp), ("legacy", args.cpp_legacy)):
            rust_baseline = None
            for repetition in range(1, args.repeat + 1):
                cpp_id = f"{variant}_{mode}_cpp_r{repetition}"
                print(f"Running {cpp_id}", flush=True)
                cpp_run = execute(args.output / "runs" / cpp_id, cpp, source, flags, args.timeout, timer, full,
                                  id=cpp_id, variant=variant, mode=mode, engine="cpp", threads=1, repetition=repetition)
                report["runs"].append(cpp_run)
                for threads in args.threads:
                    rust_id = f"{variant}_{mode}_rust_t{threads}_r{repetition}"
                    print(f"Running {rust_id}", flush=True)
                    rust_flags = flags + ["-t", str(threads)] + (["--legacy-evalue"] if mode == "legacy" else [])
                    if args.stable_ties:
                        rust_flags.append("--stable-ties")
                    rust_run = execute(args.output / "runs" / rust_id, args.rust, source, rust_flags, args.timeout, timer, full,
                                       id=rust_id, variant=variant, mode=mode, engine="rust", threads=threads, repetition=repetition)
                    report["runs"].append(rust_run)
                    report["comparisons"].append(compare_runs(cpp_run, rust_run, full, "upstream", comparisons_dir))
                    if rust_baseline is None:
                        rust_baseline = rust_run
                    else:
                        report["comparisons"].append(compare_runs(rust_baseline, rust_run, full, "rust_determinism", comparisons_dir))
                write_json(args.output / "report.json", report)
    report["input_after"] = input_info(source)
    report["inputs_unchanged"] = report["input_before"] == report["input_after"]
    errors = sum(run["status"] != "ok" for run in report["runs"])
    comparison_errors = sum("error" in comparison for comparison in report["comparisons"])
    differences = sum(not comparison["passed"] for comparison in report["comparisons"] if "error" not in comparison)
    nondeterminism = sum(not comparison["passed"] for comparison in report["comparisons"] if comparison["kind"] == "rust_determinism" and "error" not in comparison)
    report["summary"] = {"runs": len(report["runs"]), "execution_errors": errors,
                         "comparison_errors": comparison_errors, "failed_comparisons": differences,
                         "rust_nondeterminism": nondeterminism,
                         "passed": not (errors or comparison_errors or differences) and report["inputs_unchanged"]}
    report["finished_utc"] = datetime.now(timezone.utc).isoformat()
    columns = ["id", "variant", "mode", "engine", "threads", "repetition", "status", "returncode", "elapsed_seconds", "gnu_time_seconds", "max_rss_kib"]
    with (args.output / "timings.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(report["runs"])
    write_json(args.output / "report.json", report)
    print(json.dumps(report["summary"], sort_keys=True), flush=True)
    print(f"Report: {args.output / 'report.json'}", flush=True)
    if errors or comparison_errors or not report["inputs_unchanged"]:
        return 2
    return int(bool(nondeterminism or (differences and not args.report_only)))


if __name__ == "__main__":
    sys.exit(main())
