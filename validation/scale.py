#!/usr/bin/env python3
"""Generate a known chain per chromosome pair or verify an existing output."""
import argparse
from pathlib import Path

from compare_outputs import ANCHOR, BLOCK

# (chromosomes per genome: genes per chromosome, anchors per pair)
# Small profiles have exactly two distinct partners per gene and reciprocal rows.
PROFILES = {8: (12288, 3072), 32: (3072, 192), 128: (768, 12), 700: (1093, 68)}


def chains(side):
    genes, length = PROFILES[side]

    def offset(i):
        if side == 700:
            return (i * length) % (genes - length + 1)
        return (i * length) % genes

    for a in range(side):
        for b in range(side):
            yield f"aa{a:03d}", f"bb{b:03d}", offset(b), offset(a), (a + b) % 2 == 0


def generate(directory, side):
    directory.mkdir(parents=True, exist_ok=False)
    genes, length = PROFILES[side]
    prefix = directory / f"scale{side}"
    with prefix.with_suffix(".gff").open("x", encoding="ascii", newline="\n") as out:
        for species in ("aa", "bb"):
            for i in range(side):
                chrom = f"{species}{i:03d}"
                for j in range(genes):
                    start = 1000 * (j + 1)
                    out.write(f"{chrom}\t{chrom}_{j:05d}\t{start:09d}\t{start+699:09d}\n")
    suffix = "\t95\t300\t10\t0\t1\t300\t1\t300\t1e-50\t500\n"
    with prefix.with_suffix(".blast").open("x", encoding="ascii", newline="\n") as out:
        for a, b, x, y, forward in chains(side):
            for i in range(length):
                u = f"{a}_{x + i:05d}"
                v = f"{b}_{y + (i if forward else length-1-i):05d}"
                out.write(f"{u}\t{v}{suffix}{v}\t{u}{suffix}")
    return prefix


def verify(path, side):
    """Streaming oracle. Check every planted block, strand, score and ordered ID."""
    _, length = PROFILES[side]
    with path.open(encoding="ascii") as inp:
        lines = (line.rstrip() for line in inp if not line.startswith("#") or line.startswith("## Alignment"))
        for index, (a, b, x, y, forward) in enumerate(chains(side)):
            header = BLOCK.fullmatch(next(lines, ""))
            if not header:
                raise ValueError(f"Expected block {index}")
            number, score, _, count, pair, strand = header.groups()
            if (int(number) != index or int(count) != length or float(score) != 50 * length
                    or pair != a + "&" + b or strand != ("plus" if forward else "minus")):
                raise ValueError(f"Unexpected block {header.group()}")
            for i in range(length):
                hit = ANCHOR.fullmatch(next(lines, ""))
                expected = (str(index), str(i), f"{a}_{x+i:05d}", f"{b}_{y+i if forward else y+length-1-i:05d}")
                if not hit or hit.groups()[:4] != expected or float(hit.group(5)) != 1e-50:
                    raise ValueError(f"Unexpected anchor in block {index} at position {i}")
        if next(lines, None) is not None:
            raise ValueError("Unexpected trailing blocks or anchors")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--side", type=int, required=True, choices=PROFILES)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--output", type=Path, help="New directory for generated files")
    action.add_argument("--check", type=Path, help="Check an existing .collinearity file")
    args = parser.parse_args()
    if args.check:
        verify(args.check, args.side)
        print(f"Verified all {args.side ** 2} planted blocks")
    else:
        print(generate(args.output, args.side))
