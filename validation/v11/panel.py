#!/usr/bin/env python3
"""Split a panel once, then audit and summarize all independent GENESPACE calls."""
import argparse
import csv
from collections import Counter
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import statistics
import sys


def split(gff, blast, output, size):
    output.mkdir(parents=True)
    by_code = {}
    genes = {}
    hashes = []
    digest = hashlib.sha256()
    with gff.open("rb") as stream:
        for i, line in enumerate(stream, 1):
            digest.update(line)
            chrom, name, start, end = line.decode().rstrip().split("\t")[:4]
            code, sep, rest = name.partition("__")
            if (not sep or not rest or not chrom or int(start) < 1 or int(end) < int(start)
                    or name in genes or not code.isalnum()):
                raise ValueError(f"Bad or repeated ID or interval at GFF row {i}")
            by_code.setdefault(code, []).append((chrom, int(start), name))
            genes[name] = None
    hashes.append(digest.hexdigest())
    codes = sorted(by_code)
    if len(codes) != size:
        raise ValueError(f"Expected {size} genomes, found {codes}")
    with (output / "genes.tsv").open("w") as out:
        out.write("genome\tgene\tofID\tchr\tord\n")
        for idx, code in enumerate(codes):
            last = None
            for number, (chrom, _, name) in enumerate(sorted(by_code.pop(code))):
                rank = rank + 1 if chrom == last else 1
                last = chrom
                label = f"{idx}_{number}"
                genes[name] = (idx, label)
                out.write(f"{code}\t{name}\t{label}\t{chrom}\t{rank}\n")
    pairs = list(combinations(range(size), 2))
    files = {pair: (output / f"{n}.tsv").open("w", buffering=262144) for n, pair in enumerate(pairs)}
    counts = Counter()
    digest = hashlib.sha256()
    try:
        with blast.open("rb") as stream:
            for i, line in enumerate(stream, 1):
                digest.update(line)
                cols = line.rstrip().split(b"\t")
                if len(cols) != 12:
                    raise ValueError(f"Expected DIAMOND outfmt 6 at row {i}")
                a, x = genes[cols[0].decode()]
                b, y = genes[cols[1].decode()]
                if a == b:
                    counts["self"] += 1
                    continue
                if a > b:
                    a, b, x, y = b, a, y, x
                score = float(cols[11])
                if not math.isfinite(score) or score < 0:
                    raise ValueError(f"Invalid bit score at row {i}")
                files[a,b].write(f"{x}\t{y}\t{score}\n")
                counts[a,b] += 1
    finally:
        for file in files.values():
            file.close()
    hashes.append(digest.hexdigest())
    with (output / "pairs.tsv").open("w") as out:
        out.write("task\tleft\tright\trows\n")
        for n, (a,b) in enumerate(pairs):
            out.write(f"{n}\t{codes[a]}\t{codes[b]}\t{counts[a,b]}\n")
    meta = dict(genomes=codes, genes=len(genes), self_rows=counts["self"],
                between_rows=sum(counts[p] for p in pairs), gff_sha256=hashes[0], blast_sha256=hashes[1])
    print(json.dumps(meta))
    (output / "inputs.json").write_text(json.dumps(meta, indent=2) + "\n")
    if any(not counts[p] for p in pairs):
        raise ValueError("Empty genome pair. See pairs.tsv.")


def records(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def summarize(root, rounds):
    engines = ["upstream", "control", "rust1", "rust4"]
    pairs = records(root / "panel/pairs.tsv")
    errors, table = [], []
    for pair in pairs:
        task = pair["task"]
        d = root / "runs" / task
        try:
            rows = records(d / "parsed.tsv")
            if len(rows) != rounds * len(engines):
                raise ValueError("incomplete replicate count")
            delta = {(int(x["round"]), x["engine"]): x for x in records(d / "membership.tsv")}
            info = {}
            for row in rows:
                key = (int(row["round"]), row["engine"])
                if key in info:
                    raise ValueError(f"duplicate {key}")
                result = json.loads((d / f"{key[0]}-{key[1]}.json").read_text())
                if (int(row["anchors"]) != result["anchors"] or result["seconds"] <= 0
                        or result["status"] != 0 or result["engine"] != key[1]):
                    raise ValueError(f"inconsistent parse or execution at {key}")
                if key[1] != "upstream" and any(int(delta[key][k]) for k in ["only_engine","only_control"]):
                    raise ValueError(f"anchor membership differs at {key}")
                info[key] = {**result, **row, **delta[key]}
            ref = info[1,"control"]
            if len({x["inputs"] for x in info.values()}) != 1:
                raise ValueError("inputs changed")
            summary = dict(pair, hits=ref["hits"])
            for name in engines:
                group = [info[i,name] for i in range(1, rounds + 1)]
                for field in ["anchors","blocks","output","parsed"]:
                    values = {x[field] for x in group}
                    if name != "upstream" and values != {ref[field]}:
                        raise ValueError(f"{field} differs from control for {name}")
                summary[name+"_median_s"] = round(statistics.median(x["seconds"] for x in group), 6)
                summary[name+"_max_rss_kib"] = max(x["rss_kib"] for x in group)
            up = [info[i,"upstream"] for i in range(1, rounds + 1)]
            summary.update(control_unique_pairs=ref["unique_pairs"],
                           max_upstream_only=max(int(x["only_engine"]) for x in up),
                           max_control_only=max(int(x["only_control"]) for x in up),
                           control_anchors=ref["anchors"], control_blocks=ref["blocks"],
                           upstream_min_anchors=min(int(x["anchors"]) for x in up),
                           upstream_max_anchors=max(int(x["anchors"]) for x in up),
                           upstream_file_equal=all(x["output"] == ref["output"] for x in up),
                           upstream_parse_equal=all(x["parsed"] == ref["parsed"] for x in up),
                           upstream_reproducible=len({x["output"] for x in up}) == 1)
            table.append(summary)
        except (OSError, ValueError, KeyError) as err:
            errors.append(f"{task}: {err}")
    if table:
        with (root / "summary.tsv").open("w", newline="") as out:
            writer = csv.DictWriter(out, list(table[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(table)
    audit = dict(expected=len(pairs), passed=len(table), failures=errors,
                 upstream_membership_differences=sum(bool(r["max_upstream_only"] or r["max_control_only"]) for r in table),
                 upstream_file_differences=sum(not r["upstream_file_equal"] for r in table),
                 upstream_parsed_differences=sum(not r["upstream_parse_equal"] for r in table))
    (root / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit))
    if errors or not table:
        sys.exit("Incomplete or discordant panel. Inspect audit.json and the task logs.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    command = sub.add_parser("split")
    for arg in ["gff","blast","output"]:
        command.add_argument(arg, type=Path)
    command.add_argument("--size", type=int, default=12)
    command = sub.add_parser("summarize")
    command.add_argument("root", type=Path)
    command.add_argument("--rounds", type=int, choices=[1,4], default=4)
    args = parser.parse_args()
    if args.action == "split":
        split(args.gff, args.blast, args.output, args.size)
    else:
        summarize(args.root, args.rounds)
