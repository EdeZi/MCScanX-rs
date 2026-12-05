#!/usr/bin/env python3
"""Compare MCScanX outputs without confusing equal counts with equal blocks.

Only block numbering/order and insignificant numeric spelling are ignored for
collinearity files. Anchor order, multiplicity, scores, E-values, parameters and
reported statistics remain significant. Numeric comparison uses relative
tolerance 1e-9 and zero absolute tolerance, including for very small E-values.
Full mode also checks tandem multiplicity and HTML content (ignoring whitespace
between tags). This checks output equivalence, not biological correctness.
"""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
import json
import math
from pathlib import Path
import re
import sys


REL_TOL = 1e-9
ABS_TOL = 0.0
PARAMETERS = {"MATCH_SCORE", "MATCH_SIZE", "GAP_PENALTY", "OVERLAP_WINDOW", "E_VALUE", "MAX GAPS"}
BLOCK = re.compile(r"^## Alignment (\d+): score=(\S+) e_value=(\S+) N=(\d+) (\S+) (plus|minus)$")
ANCHOR = re.compile(r"^\s*(\d+)-\s*(\d+):\s+(\S+)\s+(\S+)\s+(\S+)\s*$")
STATS = re.compile(r"^# Number of collinear genes: (\d+), Percentage: (\S+)$")


class InvalidOutput(ValueError):
    pass


@dataclass
class Alignment:
    number: int
    score: float
    evalue: float
    count: int
    chromosome_pair: str
    strand: str
    anchors: list

    def signature(self):
        return (self.chromosome_pair, self.strand, tuple((a, b) for a, b, _ in self.anchors))

    def numbers(self):
        return (self.score, self.evalue, *(ev for _, _, ev in self.anchors))


def finite_number(value, context, nonnegative=False):
    try:
        number = float(value)
    except ValueError as exc:
        raise InvalidOutput("{}: invalid number {!r}".format(context, value)) from exc
    if not math.isfinite(number) or (nonnegative and number < 0):
        raise InvalidOutput("{}: invalid finite {}number {!r}".format(context, "nonnegative " if nonnegative else "", value))
    return number


def read_lines(path):
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            yield line.rstrip("\r\n")


def same_bytes(left, right):
    """Bounded-memory identity check, including for large cluster outputs."""
    if left.stat().st_size != right.stat().st_size:
        return False
    with left.open("rb") as ref, right.open("rb") as cand:
        while True:
            chunk = ref.read(1024 * 1024)
            if chunk != cand.read(1024 * 1024):
                return False
            if not chunk:
                return True


def read_collinearity(path):
    params, stats, blocks = {}, {}, []
    ids = set()
    current = None
    for lineno, line in enumerate(read_lines(path), 1):
        context = "{}:{}".format(path, lineno)
        if not line.strip() or re.fullmatch(r"#+(?: Parameters | Statistics )?#+", line):
            continue
        match = BLOCK.fullmatch(line)
        if match:
            number, score, ev, count, pair, strand = match.groups()
            number, count = int(number), int(count)
            if number in ids or count == 0 or pair.count("&") != 1 or any(not part for part in pair.split("&")):
                raise InvalidOutput(context + ": duplicate block ID, empty block or invalid chromosome pair")
            ids.add(number)
            current = Alignment(number, finite_number(score, context), finite_number(ev, context, True), count, pair, strand, [])
            blocks.append(current)
            continue
        match = ANCHOR.fullmatch(line)
        if match:
            block_id, anchor_id, g1, g2, ev = match.groups()
            if current is None or int(block_id) != current.number or int(anchor_id) != len(current.anchors):
                raise InvalidOutput(context + ": anchor has no matching block or nonconsecutive index")
            # Genes recur across blocks and both outputs. Share their strings
            # instead of retaining millions of identical name allocations.
            current.anchors.append((sys.intern(g1), sys.intern(g2), finite_number(ev, context, True)))
            continue
        match = STATS.fullmatch(line)
        if match and not blocks and "collinear_genes" not in stats:
            stats["collinear_genes"] = int(match.group(1))
            stats["percentage"] = finite_number(match.group(2), context, True)
            if stats["percentage"] > 100:
                raise InvalidOutput(context + ": percentage exceeds 100")
            continue
        match = re.fullmatch(r"# Number of all genes: (\d+)", line)
        if match and not blocks and "all_genes" not in stats:
            stats["all_genes"] = int(match.group(1))
            continue
        match = re.fullmatch(r"# ([A-Z_ ]+): (\S+)", line)
        if match and not blocks and match.group(1) in PARAMETERS and match.group(1) not in params:
            key, value = match.groups()
            if key == "E_VALUE":
                params[key] = finite_number(value, context, True)
            else:
                try:
                    params[key] = int(value)
                except ValueError as exc:
                    raise InvalidOutput(context + ": invalid integer parameter") from exc
            continue
        raise InvalidOutput(context + ": unrecognized, duplicate or misplaced content")
    if set(params) != PARAMETERS or set(stats) != {"collinear_genes", "percentage", "all_genes"}:
        raise InvalidOutput(str(path) + ": missing required parameters or statistics")
    genes = set()
    for block in blocks:
        if len(block.anchors) != block.count:
            raise InvalidOutput("{}: block {} declares N={} but has {} anchors".format(path, block.number, block.count, len(block.anchors)))
        for g1, g2, _ in block.anchors:
            genes.update((g1, g2))
    if stats["collinear_genes"] != len(genes) or stats["all_genes"] < len(genes):
        raise InvalidOutput(str(path) + ": header gene counts do not match the anchors")
    return {"parameters": params, "statistics": stats, "blocks": blocks}


def close(left, right):
    return math.isclose(left, right, rel_tol=REL_TOL, abs_tol=ABS_TOL)


def describe(data):
    return {"parameters": data["parameters"], "statistics": data["statistics"], "blocks": len(data["blocks"]), "anchor_occurrences": sum(len(block.anchors) for block in data["blocks"])}


def compare_collinearity(reference, candidate, differences):
    if reference["parameters"] != candidate["parameters"]:
        differences.append({"kind": "parameters", "reference": reference["parameters"], "candidate": candidate["parameters"]})
    if reference["statistics"] != candidate["statistics"]:
        differences.append({"kind": "statistics", "reference": reference["statistics"], "candidate": candidate["statistics"]})
    left, right = defaultdict(list), defaultdict(list)
    for data, groups in ((reference, left), (candidate, right)):
        for block in data["blocks"]:
            groups[block.signature()].append(block)
    counts_left = Counter({key: len(value) for key, value in left.items()})
    counts_right = Counter({key: len(value) for key, value in right.items()})
    missing, extra = counts_left - counts_right, counts_right - counts_left
    if missing or extra:
        def examples(counter):
            return [{"chromosome_pair": key[0], "strand": key[1], "anchor_count": len(key[2]), "anchors": key[2][:20], "anchors_truncated": len(key[2]) > 20, "multiplicity": n} for key, n in sorted(counter.items())[:10]]
        differences.append({"kind": "block_membership", "missing_blocks": sum(missing.values()), "extra_blocks": sum(extra.values()), "missing_examples": examples(missing), "extra_examples": examples(extra)})
    anchor_counts = []
    for data in (reference, candidate):
        anchor_counts.append(Counter((a, b) for block in data["blocks"] for a, b, _ in block.anchors))
    missing_anchors = anchor_counts[0] - anchor_counts[1]
    extra_anchors = anchor_counts[1] - anchor_counts[0]
    if missing_anchors or extra_anchors:
        differences.append({"kind": "anchor_multiset", "missing_occurrences": sum(missing_anchors.values()), "extra_occurrences": sum(extra_anchors.values()), "missing_examples": [[*pair, n] for pair, n in sorted(missing_anchors.items())[:20]], "extra_examples": [[*pair, n] for pair, n in sorted(extra_anchors.items())[:20]]})
    numeric_blocks, numeric_examples = 0, []
    for signature in sorted(left.keys() & right.keys()):
        # Preserve duplicate blocks; sort numeric tuples to pair duplicates
        # deterministically rather than silently collapsing them into a set.
        ref_blocks = sorted(left[signature], key=lambda block: block.numbers())
        cand_blocks = sorted(right[signature], key=lambda block: block.numbers())
        for ref_block, cand_block in zip(ref_blocks, cand_blocks):
            fields = []
            if not close(ref_block.score, cand_block.score):
                fields.append({"field": "score", "reference": ref_block.score, "candidate": cand_block.score})
            if not close(ref_block.evalue, cand_block.evalue):
                fields.append({"field": "e_value", "reference": ref_block.evalue, "candidate": cand_block.evalue})
            for index, (ref_anchor, cand_anchor) in enumerate(zip(ref_block.anchors, cand_block.anchors)):
                if not close(ref_anchor[2], cand_anchor[2]):
                    fields.append({"field": "anchor_e_value", "anchor_index": index, "genes": ref_anchor[:2], "reference": ref_anchor[2], "candidate": cand_anchor[2]})
            if fields:
                numeric_blocks += 1
                if len(numeric_examples) < 20:
                    numeric_examples.append({"reference_block": ref_block.number, "candidate_block": cand_block.number, "chromosome_pair": signature[0], "strand": signature[1], "differing_fields": len(fields), "fields": fields[:20], "fields_truncated": len(fields) > 20})
    if numeric_blocks:
        differences.append({"kind": "block_numbers", "differing_blocks": numeric_blocks, "examples": numeric_examples, "examples_truncated": numeric_blocks > len(numeric_examples)})


def read_tandem(path):
    if not path.exists():
        return None
    pairs = Counter()
    for lineno, line in enumerate(read_lines(path), 1):
        parts = line.split(",")
        if len(parts) != 2 or any(not value or any(char.isspace() for char in value) for value in parts):
            raise InvalidOutput("{}:{}: malformed tandem pair".format(path, lineno))
        pairs[tuple(parts)] += 1
    return pairs


def compare_prefixes(reference, candidate, full=False):
    reference, candidate = Path(reference), Path(candidate)
    report = {"format_version": 1, "reference": str(reference), "candidate": str(candidate), "full": full, "numeric_tolerances": {"relative": REL_TOL, "absolute": ABS_TOL}, "equivalent": False, "byte_identical": False, "errors": [], "differences": []}
    ref_col, cand_col = Path(str(reference) + ".collinearity"), Path(str(candidate) + ".collinearity")
    try:
        left, right = read_collinearity(ref_col), read_collinearity(cand_col)
        report["collinearity"] = {"reference": describe(left), "candidate": describe(right), "byte_identical": same_bytes(ref_col, cand_col)}
        byte_identity = report["collinearity"]["byte_identical"]
        compare_collinearity(left, right, report["differences"])
        if full:
            ref_tandem, cand_tandem = Path(str(reference) + ".tandem"), Path(str(candidate) + ".tandem")
            ref_pairs, cand_pairs = read_tandem(ref_tandem), read_tandem(cand_tandem)
            tandem_bytes = ref_tandem.exists() == cand_tandem.exists() and (not ref_tandem.exists() or same_bytes(ref_tandem, cand_tandem))
            report["tandem"] = {"reference_present": ref_pairs is not None, "candidate_present": cand_pairs is not None, "byte_identical": tandem_bytes}
            if ref_pairs != cand_pairs:
                report["differences"].append({"kind": "tandem", "reference_pairs": None if ref_pairs is None else sum(ref_pairs.values()), "candidate_pairs": None if cand_pairs is None else sum(cand_pairs.values())})
            ref_dir, cand_dir = Path(str(reference) + ".html"), Path(str(candidate) + ".html")
            if not ref_dir.is_dir() or not cand_dir.is_dir():
                raise InvalidOutput("Full mode requires both .html directories: {}, {}".format(ref_dir, cand_dir))
            ref_files = {path.relative_to(ref_dir).as_posix(): path for path in ref_dir.rglob("*") if path.is_file()}
            cand_files = {path.relative_to(cand_dir).as_posix(): path for path in cand_dir.rglob("*") if path.is_file()}
            if not ref_files and left["statistics"]["all_genes"] > 0:
                raise InvalidOutput(str(ref_dir) + ": empty HTML output with nonempty gene set")
            if not cand_files and right["statistics"]["all_genes"] > 0:
                raise InvalidOutput(str(cand_dir) + ": empty HTML output with nonempty gene set")
            html_bytes = set(ref_files) == set(cand_files)
            if not html_bytes:
                report["differences"].append({"kind": "html_files", "missing": sorted(ref_files.keys() - cand_files.keys()), "extra": sorted(cand_files.keys() - ref_files.keys())})
            for filename in sorted(ref_files.keys() & cand_files.keys()):
                ref_content, cand_content = ref_files[filename].read_bytes(), cand_files[filename].read_bytes()
                html_bytes = html_bytes and ref_content == cand_content
                # Do not strip whitespace inside cells: gene IDs and display
                # content remain significant. MCScanX emits imperfect HTML, so
                # browser repair or generic HTML canonicalization is avoided.
                normalize = lambda content: re.sub(r">\s+<", "><", content.decode("utf-8"))
                if normalize(ref_content) != normalize(cand_content):
                    report["differences"].append({"kind": "html_content", "file": filename})
            report["html"] = {"reference_files": len(ref_files), "candidate_files": len(cand_files), "byte_identical": html_bytes}
            byte_identity = byte_identity and tandem_bytes and html_bytes
        report["byte_identical"] = byte_identity
        report["equivalent"] = not report["differences"]
    except (OSError, UnicodeError, InvalidOutput) as exc:
        report["errors"].append(str(exc))
    report["status"] = "error" if report["errors"] else "equivalent" if report["equivalent"] else "different"
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True, help="Reference output prefix, without extension")
    parser.add_argument("--candidate", required=True, help="Candidate output prefix, without extension")
    parser.add_argument("--report", required=True, type=Path, help="JSON report path")
    parser.add_argument("--full", action="store_true", help="Also compare .tandem and .html outputs")
    args = parser.parse_args(argv)
    report = compare_prefixes(args.reference, args.candidate, args.full)
    try:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    except OSError as exc:
        print("Cannot write report: {}".format(exc), file=sys.stderr)
        return 2
    print("{}: {}".format(report["status"], args.report))
    return 2 if report["errors"] else 0 if report["equivalent"] else 1


if __name__ == "__main__":
    sys.exit(main())
