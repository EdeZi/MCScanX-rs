#!/usr/bin/env python3
"""Run one pinned C++ comparison on a large prefix without repeated C++ runs."""
import argparse
import json
from pathlib import Path
import sys

from build_stable_references import PINS
from compare_outputs import compare_prefixes, describe, read_collinearity, same_bytes
from run_validation import (binary_info, capture, execute, gnu_time_available,
                            input_info, sha256, write_json)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("references", "rust", "input-prefix", "output"):
        parser.add_argument("--" + name, type=lambda s: Path(s).resolve(), required=True)
    parser.add_argument("--mode", choices=PINS, required=True)
    parser.add_argument("--expected-inputs", type=Path, help="Prior report with input hashes")
    parser.add_argument("--campaign", help="Dataset key in a multi-campaign report")
    parser.add_argument("--threads", type=int, default=1, help="Also compare this Rust worker count")
    args = parser.parse_args(argv)
    if args.threads < 1 or args.output.exists():
        parser.error("Use a positive thread count and a new output directory")
    cpp = args.references / args.mode / "MCScanX"
    info = binary_info(cpp)
    if (info.get("upstream_commit") != PINS[args.mode] or info.get("upstream_status") != ""
            or info["sha256"] != (cpp.parent / "binary.sha256").read_text().split()[0]):
        parser.error("Reference source revision, status or binary fingerprint mismatch")
    inputs = input_info(args.input_prefix)
    if args.expected_inputs:
        prior = json.loads(args.expected_inputs.read_text())
        if args.campaign:
            expected = prior["campaigns"][args.campaign]["input_sha256"]
        else:
            expected = {k: v["sha256"] for k, v in prior["input_before"].items()}
        if any(inputs[k]["sha256"] != expected[k] for k in inputs):
            parser.error("Dataset differs from the prior report")
    repo = Path(__file__).resolve().parent.parent
    report = {"rust_commit": capture(["git", "rev-parse", "HEAD"], repo),
              "rust_status": capture(["git", "status", "--porcelain"], repo),
              "rustc": capture(["rustc", "-Vv"]), "rust": binary_info(args.rust),
              "cpp": info, "mode": args.mode, "input_before": inputs,
              "runs": {}, "comparisons": {}, "passed": False}
    args.output.mkdir(parents=True, exist_ok=False)
    dest = args.output / "report.json"
    timer = gnu_time_available()
    commands = [(f"rust_{n}", args.rust, ["-a", "-t", str(n)]
                 + (["--legacy-evalue"] if args.mode == "legacy" else []))
                for n in sorted({1, args.threads})]
    commands.append(("cpp", cpp, ["-a"]))
    try:
        # Validate Rust input and output before spending hours on C++.
        for key, binary, flags in commands:
            print(f"Starting {key} ({args.mode})", flush=True)
            result = execute(args.output / key, binary, args.input_prefix, flags,
                             168 * 3600, timer, False, id=key)
            report["runs"][key] = result
            write_json(dest, report)
            if result["status"] != "ok":
                raise RuntimeError(f"Failed execution: {key}")
            if key == "rust_1":
                report["statistics"] = describe(read_collinearity(args.output / key / "case.collinearity"))
                if args.expected_inputs and not report["statistics"]["blocks"]:
                    raise ValueError("Unexpected empty result on a previously nonempty dataset")
        ref = args.output / "cpp" / "case.collinearity"
        for key, _, _ in commands[:-1]:
            candidate = args.output / key / "case.collinearity"
            exact = same_bytes(ref, candidate)
            check = {"byte_identical": exact}
            if not exact:
                check["details"] = compare_prefixes(str(ref.with_suffix("")), str(candidate.with_suffix("")))
            report["comparisons"][key] = check
        report["unchanged"] = (input_info(args.input_prefix) == inputs
                               and sha256(cpp) == info["sha256"]
                               and sha256(args.rust) == report["rust"]["sha256"])
        report["passed"] = report["unchanged"] and all(
            c["byte_identical"] for c in report["comparisons"].values())
    except (OSError, ValueError, RuntimeError) as exc:
        report["error"] = str(exc)
        print(exc, file=sys.stderr)
        return 2
    finally:
        write_json(dest, report)
    print(f"Byte identity: {report['passed']} ({dest})")
    return int(not report["passed"])


if __name__ == "__main__":
    sys.exit(main())
