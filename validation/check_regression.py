#!/usr/bin/env python3
"""Check release binaries against archived outputs without rerunning C++."""
import argparse
import gzip
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from run_validation import (capture, execute, gnu_time_available, input_info,
                            output_hashes, sha256, write_json)

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_inputs(prefix, expected):
    actual = {k: v["sha256"] for k, v in input_info(prefix).items()}
    require(actual == expected, f"Unexpected input hashes for {prefix}")


def check_d3(args, report):
    archive = json.loads((HERE / "results/cluster-13465876.json").read_text())
    inputs = {k: v["sha256"] for k, v in archive["input_before"].items()}
    verify_inputs(args.d3_prefix, inputs)
    report["input_sha256"] = inputs
    timer = gnu_time_available()
    for mode in ("modern", "legacy"):
        ref = archive["modes"][mode]
        expected = ref["cpp"]["output_sha256"]
        require(ref["byte_identical"] and ref["inputs_and_binaries_unchanged"]
                and expected == ref["rust_1"]["output_sha256"]
                and len(expected.get(".collinearity", "")) == 64, f"Invalid {mode} archive")
        for threads in sorted({1, args.threads}):
            label = f"{mode}-{threads}"
            flags = ["-a", "-t", str(threads)]
            if mode == "legacy":
                flags.append("--legacy-evalue")
            row = execute(args.output / label, args.rust, args.d3_prefix, flags,
                          6 * 3600, timer, False, id=label)
            report["runs"][label] = row
            require(row["status"] == "ok" and row["output_sha256"] == expected,
                    f"{label} differs from archived C++ output")
            print(label, "exact", flush=True)
    verify_inputs(args.d3_prefix, inputs)


def write_annotations(source, work):
    """Represent the same public positions in GFF3 and BED4 for format tests."""
    positions = {}
    with source.with_suffix(".gff").open() as rows, \
            gzip.open(work / "genes.gff3.gz", "wt") as gff, \
            gzip.open(work / "genes.bed.gz", "wt") as bed:
        gff.write("##gff-version 3\n")
        for line in rows:
            chrom, gene, start, end = line.split()
            require(0 < int(start) <= int(end) and gene not in positions, "Ambiguous public position")
            positions[gene] = (chrom, start)
            gff.write(f"{chrom}\tfixture\tgene\t{start}\t{end}\t.\t+\t.\tID={gene}\n")
            bed.write(f"{chrom}\t{int(start)-1}\t{end}\t{gene}\n")
    return positions


def check_public(args, report):
    archive = json.loads((HERE / "results/public-0.2.1.json").read_text())
    inputs = json.loads((HERE / "public_inputs.json").read_text())
    reference = {(row["case"], row["mode"]): row["hashes"] for row in archive["cases"]}
    require(len(reference) == len(inputs) * 2, "Incomplete public archive")
    for name, fingerprints in inputs.items():
        source = args.public_data / name
        verify_inputs(source, fingerprints)
        with tempfile.TemporaryDirectory(dir=args.output) as tmp:
            work = Path(tmp)
            for ext in (".gff", ".blast"):
                with source.with_suffix(ext).open("rb") as src:
                    with gzip.open(work / ("case" + ext + ".gz"), "wb", compresslevel=1) as dest:
                        shutil.copyfileobj(src, dest)
            positions = write_annotations(source, work)
            for mode in ("modern", "legacy"):
                expected = reference[name, mode]
                require(expected.get(".collinearity"), "Missing reference")
                for variant in ("full", "no-html", "gff3", "bed"):
                    label = f"{name}-{mode}-{variant}"
                    flags = ["--gff", "case.gff.gz", "--blast", "case.blast.gz",
                             "--out", label, "--threads", str(args.threads)]
                    if variant in ("gff3", "bed"):
                        flags[:2] = ["--" + variant, f"genes.{variant}.gz"]
                        flags.append("--tsv")
                    if variant == "no-html":
                        flags += ["--no-html", "--tsv"]
                    if mode == "legacy":
                        flags.append("--legacy-evalue")
                    subprocess.run([args.rust, *flags], cwd=work, stdout=subprocess.DEVNULL,
                                   check=True, timeout=600)
                    prefix = work / label
                    observed = output_hashes(prefix, True)
                    wanted = expected
                    if variant == "no-html":
                        wanted = {k: v for k, v in expected.items() if not k.startswith(".html/")}
                        require(not prefix.with_suffix(".html").exists(), "Unexpected HTML directory")
                    if variant != "full":
                        check_tsv(prefix, positions)
                    require(observed == wanted, f"Output mismatch for {label}")
                    report["runs"][label] = observed
                    print(label, "exact", flush=True)
        verify_inputs(source, fingerprints)


def check_tsv(prefix, positions):
    """Compare every occurrence, including reverse and repeated anchors."""
    with prefix.with_suffix(".tsv").open() as table, prefix.with_suffix(".collinearity").open() as blocks:
        header = next(table, "").split()
        require(header == "block_id chr1 gene1 pos1 chr2 gene2 pos2 strand block_score block_evalue hit_evalue".split(),
                "Wrong TSV header")
        count = 0
        for line in blocks:
            if line.startswith("## Alignment "):
                _, _, idx, score, ev, _, pair, orientation = line.split()
                left, right = pair.split("&")
                strand = "+" if orientation == "plus" else "-"
            elif not line.startswith("#"):
                _, a, b, hit = line.rstrip().split("\t")
                fields = next(table, "").split()
                require(len(fields) == 11 and fields[:3] + fields[4:6] + fields[7:] ==
                        [idx[:-1], left, a, right, b, strand, score.split("=")[1],
                         ev.split("=")[1], hit.strip()], f"TSV mismatch on anchor {count}")
                require(positions[a] == (left, fields[3]) and positions[b] == (right, fields[6]),
                        f"TSV position mismatch on anchor {count}")
                count += 1
        require(count > 0 and not table.readline(), "Missing or extra TSV anchors")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    def path(s):
        return Path(s).resolve()
    parser.add_argument("--rust", required=True, type=path)
    parser.add_argument("--output", required=True, type=path)
    parser.add_argument("--threads", type=int, default=4)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--public-data", type=path)
    source.add_argument("--d3-prefix", type=path)
    args = parser.parse_args()
    if args.threads < 1 or args.output.exists() or not args.rust.is_file():
        parser.error("Use a positive thread count, a new output directory and an existing executable")
    args.output.mkdir(parents=True)
    report = {"commit": capture(["git", "rev-parse", "HEAD"], HERE),
              "binary_sha256": sha256(args.rust), "threads": args.threads, "runs": {}, "passed": False}
    try:
        if args.d3_prefix:
            check_d3(args, report)
        else:
            check_public(args, report)
        require(sha256(args.rust) == report["binary_sha256"], "Executable changed")
        report["passed"] = True
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        report["error"] = str(error)
        print(error, file=sys.stderr)
        return 1
    finally:
        write_json(args.output / "report.json", report)
    return 0


if __name__ == "__main__":
    sys.exit(main())
