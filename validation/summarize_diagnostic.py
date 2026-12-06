#!/usr/bin/env python3
"""Summarize default/reference and stable/stable-control campaigns without hiding failures."""
import argparse
import json
from pathlib import Path
import sys

from compare_outputs import compare_prefixes
from run_validation import write_json


def summarize(candidate, control):
    new = json.loads((candidate / "report.json").read_text())
    old = json.loads((control / "report.json").read_text())
    if not new["summary"] or not old["summary"]:
        raise ValueError("Incomplete campaign")
    if new["options"]["stable_ties"] or not old["options"]["stable_ties"]:
        raise ValueError("Expected default Rust and --stable-ties control")
    if new["options"]["full"] != old["options"]["full"]:
        raise ValueError("Output modes differ")
    if new["input_before"] != old["input_before"] or not all(r["inputs_unchanged"] for r in (new, old)):
        raise ValueError("Input provenance differs or inputs changed")
    if new["binaries"]["rust"]["sha256"] != old["binaries"]["rust"]["sha256"]:
        raise ValueError("Rust binaries differ")
    result = {"candidate_report": str(candidate / "report.json"),
              "stable_control_report": str(control / "report.json"),
              "candidate_summary": new["summary"], "stable_control_summary": old["summary"],
              "modes": {}, "errors": []}
    for mode in ("modern", "legacy"):
        baseline = new["binaries"][mode]
        provenance = json.loads(old["binaries"][mode]["source-provenance.json"])
        if not provenance["modified_control"] or provenance["commit"] != baseline["upstream_commit"]:
            raise ValueError("Reference/control provenance mismatch")
        selected = []
        for report in (new, old):
            runs = [r for r in report["runs"] if r["mode"] == mode and r["engine"] == "cpp" and r["repetition"] == 1]
            if len(runs) != 1 or runs[0]["status"] != "ok":
                raise ValueError("Expected one successful C++ baseline per external dataset and mode")
            selected.append(runs[0])
        difference = compare_prefixes(selected[0]["prefix"], selected[1]["prefix"], full=new["options"]["full"])
        if difference.get("errors"):
            result["errors"].extend(difference["errors"])
        both_pass = new["summary"]["passed"] and old["summary"]["passed"]
        result["modes"][mode] = {
            "unmodified_vs_stable_cpp": difference,
            "interpretation": (
                "Both matched controls pass; changing only candidate ordering reproduces a discrepancy on this input."
                if both_pass and not difference["equivalent"] and not difference.get("errors") else
                "Both matched controls pass; this input does not distinguish candidate ordering."
                if both_pass and difference["equivalent"] else
                "Unresolved: inspect failed comparisons; candidate ordering alone is not established as sufficient."
            ),
        }
    result["passed"] = bool(new["summary"]["passed"] and old["summary"]["passed"] and not result["errors"])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("candidate", "control", "output"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Refusing existing diagnostic report")
    try:
        report = summarize(args.candidate.resolve(), args.control.resolve())
        status = 2 if report["errors"] else int(not report["passed"])
    except (OSError, ValueError, KeyError) as error:
        report, status = {"passed": False, "errors": [f"{type(error).__name__}: {error}"]}, 2
    write_json(args.output, report)
    print(json.dumps({"report": str(args.output), "passed": report["passed"], "errors": report["errors"]}))
    return status


if __name__ == "__main__":
    sys.exit(main())
