#!/usr/bin/env python3
"""Isolate divergent chromosome pairs while preserving all GFF gene indices."""
import argparse
from contextlib import ExitStack
import json
import os
from pathlib import Path
import re
import shutil
import sys

from build_stable_references import PINS
from compare_outputs import ANCHOR, BLOCK, compare_prefixes, read_collinearity
from run_validation import binary_info, capture, execute, file_info, sha256, write_json


def project_output(source, destinations, all_genes):
    """Select whole blocks; rewrite only numbering and subset header statistics."""
    counts = {pair: {"blocks": 0, "genes": set(), "anchors": 0} for pair in destinations}
    header = []
    with ExitStack() as stack:
        bodies = {pair: stack.enter_context(path.with_suffix(".body").open("w"))
                  for pair, path in destinations.items()}
        selected = None
        with Path(source).open() as handle:
            for line in handle:
                block = BLOCK.fullmatch(line.rstrip("\r\n"))
                if block:
                    selected = block.group(5) if block.group(5) in bodies else None
                    if selected:
                        index = counts[selected]["blocks"]
                        bodies[selected].write(re.sub(r"^## Alignment \d+:", f"## Alignment {index}:", line))
                        counts[selected]["blocks"] += 1
                    continue
                if line.startswith("#") and not any(c["blocks"] for c in counts.values()):
                    if not line.startswith("## Alignment"):
                        header.append(line)
                if selected:
                    anchor = ANCHOR.fullmatch(line.rstrip("\r\n"))
                    if not anchor:
                        raise ValueError(f"Invalid selected anchor: {source}")
                    counts[selected]["genes"].update(anchor.group(3, 4))
                    counts[selected]["anchors"] += 1
                    bodies[selected].write(re.sub(r"^\s*\d+-", f"{counts[selected]['blocks']-1}-", line))
    result = {}
    for pair, path in destinations.items():
        values = counts[pair]
        if not values["blocks"]:
            raise ValueError(f"No blocks for {pair} in {source}")
        genes = len(values["genes"])
        with path.open("w") as output:
            for line in header:
                if line.startswith("# Number of collinear genes:"):
                    line = f"# Number of collinear genes: {genes}, Percentage: {100*genes/all_genes:.2f}\n"
                output.write(line)
            with path.with_suffix(".body").open() as body:
                shutil.copyfileobj(body, output)
        path.with_suffix(".body").unlink()
        # This validates declared block sizes and recomputed unique-gene counts.
        read_collinearity(path)
        result[pair] = {"blocks": values["blocks"], "anchors": values["anchors"], "genes": genes}
    return result


def extract_cases(report, output, pairs):
    inputs = {suffix: Path(info["path"]) for suffix, info in report["input_before"].items()}
    baseline = next(r for r in report["runs"] if r["mode"] == "legacy" and r["threads"] == 1 and r["repetition"] == 1)
    reference = Path(report["reference_before"]["path"])
    rust_output = Path(baseline["prefix"] + ".collinearity")
    checks = [(path, report["input_before"][suffix]["sha256"]) for suffix, path in inputs.items()]
    checks += [(reference, report["reference_before"]["sha256"]),
               (rust_output, baseline["output_sha256"][".collinearity"])]
    for path, digest in checks:
        if sha256(path) != digest:
            raise ValueError(f"Source changed since D3 report: {path}")
    selected_chromosomes = {part for pair in pairs for part in pair.split("&")}
    genes = {}
    # Keep only lookup names for the selected chromosomes; GFF itself is intact.
    with inputs[".gff"].open("rb") as handle:
        for line in handle:
            fields = line.split()
            if len(fields) >= 3 and fields[0].decode() in selected_chromosomes:
                genes[fields[1]] = fields[0].decode()
    cases, routes = [], {}
    for index, pair in enumerate(pairs, 1):
        directory = output / f"case-{index}"
        directory.mkdir()
        prefix = directory / "input"
        gff = Path(str(prefix) + ".gff")
        if os.name == "posix":
            gff.symlink_to(inputs[".gff"].resolve())
        else:
            shutil.copyfile(inputs[".gff"], gff)
        a, b = pair.split("&")
        routes[(a, b)] = routes[(b, a)] = index-1
        cases.append({"pair": pair, "prefix": str(prefix), "hits": 0,
                      "gff_note": "Complete original GFF retained, including all unused genes; global indices unchanged."})
    with ExitStack() as stack:
        files = [stack.enter_context(Path(c["prefix"] + ".blast").open("wb")) for c in cases]
        with inputs[".blast"].open("rb") as handle:
            for line in handle:
                fields = line.split(None, 2)
                if len(fields) < 2:
                    continue
                a, b = genes.get(fields[0]), genes.get(fields[1])
                index = routes.get((a, b))
                if index is not None:
                    files[index].write(line)
                    cases[index]["hits"] += 1
    all_genes = report["reference_statistics"]["statistics"]["all_genes"]
    for label, source in (("expected-module", reference), ("expected-rust", rust_output)):
        destinations = {c["pair"]: Path(c["prefix"]).parent / (label+".collinearity") for c in cases}
        project_output(source, destinations, all_genes)
    for case in cases:
        if not case["hits"]:
            raise ValueError(f"No BLAST hits for {case['pair']}")
        case["input"] = {s: file_info(case["prefix"] + s) for s in (".gff", ".blast")}
    for path, digest in checks:
        if sha256(path) != digest:
            raise ValueError(f"Source changed during extraction: {path}")
    return cases


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("report", "references", "module-cpp", "rust", "output"):
        parser.add_argument("--"+name, required=True, type=Path)
    parser.add_argument("--pair", action="append", help="Explicit chromosome pair; otherwise first two distinct divergent pairs")
    args = parser.parse_args(argv)
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    source_report = json.loads(args.report.read_text())
    pairs = args.pair or []
    if not pairs:
        comparison = next(c for c in source_report["comparisons"] if c["kind"] == "existing_cpp")
        diff = next(d for d in comparison["differences"] if d["kind"] == "block_membership")
        pairs = sorted({e["chromosome_pair"] for e in diff["missing_examples"]})[:2]
    if not pairs or len(set(pairs)) != len(pairs) or any(p.count("&") != 1 for p in pairs):
        parser.error("Expected distinct chromosome pairs")
    binaries = {"module": args.module_cpp.resolve(), "rust": args.rust.resolve()}
    for mode in PINS:
        binaries[mode] = (args.references / mode / "MCScanX").resolve()
    provenance = {name: binary_info(path) for name, path in binaries.items()}
    for mode, pin in PINS.items():
        if provenance[mode].get("upstream_commit") != pin or provenance[mode].get("upstream_status") != "":
            raise ValueError(f"Expected clean pinned reference for {mode}")
    # Fingerprint checks establish that projection compares the same executables.
    if provenance["module"]["sha256"] != source_report["reference_binary_observed_now"]["sha256"]:
        raise ValueError("Historical module binary has changed since D3 report")
    repo = Path(__file__).resolve().parent.parent
    report = {"source_report": file_info(args.report), "binaries": provenance,
              "rust_commit": capture(["git", "rev-parse", "HEAD"], repo),
              "rust_status": capture(["git", "status", "--porcelain"], repo),
              "cases": [], "errors": [], "scope": "Two selected chromosome pairs; no universal or whole-D3 inference."}
    write_json(output / "report.json", report)
    cases = extract_cases(source_report, output, pairs)
    for case in cases:
        directory = Path(case["prefix"]).parent
        runs = {}
        for name, binary, flags in (
            ("module", binaries["module"], ["-a"]),
            ("legacy", binaries["legacy"], ["-a"]),
            ("modern", binaries["modern"], ["-a"]),
            ("rust_legacy", binaries["rust"], ["-a", "--legacy-evalue", "-t", "1"]),
            ("rust_modern", binaries["rust"], ["-a", "-t", "1"]),
        ):
            print(f"Running {case['pair']}: {name}", flush=True)
            runs[name] = execute(directory / name, binary, Path(case["prefix"]), flags, 7200, None, False, id=name)
        case["runs"] = runs
        case["comparisons"] = {}
        for label, left, right in (
            ("module_projection", str(directory / "expected-module"), runs["module"]["prefix"]),
            ("rust_projection", str(directory / "expected-rust"), runs["rust_legacy"]["prefix"]),
            ("pinned_legacy_vs_rust", runs["legacy"]["prefix"], runs["rust_legacy"]["prefix"]),
            ("pinned_modern_vs_rust", runs["modern"]["prefix"], runs["rust_modern"]["prefix"]),
            ("module_vs_pinned_legacy", runs["module"]["prefix"], runs["legacy"]["prefix"]),
        ):
            case["comparisons"][label] = compare_prefixes(left, right)
        valid = all(case["comparisons"][k]["equivalent"] for k in ("module_projection", "rust_projection"))
        pinned_match = all(case["comparisons"][k]["equivalent"] for k in ("pinned_legacy_vs_rust", "pinned_modern_vs_rust"))
        module_match = case["comparisons"]["module_vs_pinned_legacy"]["equivalent"]
        case["interpretation"] = (
            "Isolation did not reproduce both original outputs; do not infer a cause." if not valid else
            "Rust matches both pinned modes; historical module differs from pinned legacy on this isolated pair." if pinned_match and not module_match else
            "A Rust/pinned-reference discrepancy remains on this isolated pair." if not pinned_match else
            "All selected comparisons agree; no discrepancy reproduced on this pair."
        )
        case["projection_valid"] = valid
        report["cases"].append(case)
        write_json(output / "report.json", report)
    errors = any(r["status"] != "ok" for c in report["cases"] for r in c["runs"].values())
    errors |= any(cmp["errors"] for c in report["cases"] for cmp in c["comparisons"].values())
    errors |= any(not c["projection_valid"] for c in report["cases"])
    pinned_pass = all(c["comparisons"][k]["equivalent"] for c in report["cases"]
                      for k in ("pinned_legacy_vs_rust", "pinned_modern_vs_rust"))
    report["summary"] = {"diagnostic_valid": not errors, "pinned_comparisons_pass": pinned_pass,
                         "pairs": len(cases), "historical_differences_are_recorded_not_suppressed": True}
    write_json(output / "report.json", report)
    print(json.dumps(report["summary"], sort_keys=True))
    return 2 if errors else int(not pinned_pass)


if __name__ == "__main__":
    sys.exit(main())
