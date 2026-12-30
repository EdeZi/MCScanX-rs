#!/usr/bin/env python3
"""Verify the 0.4.0 large-input measurements and draw the SVGs (stdlib only)."""
import argparse
import csv
import hashlib
import json
import math
from decimal import Decimal
from html import escape
from pathlib import Path
from statistics import median

RESULTS = Path(__file__).resolve().parent / "results"
STEM = "large-0.4.0"
LABELS = {"D3": ("Sugarcane & relatives", "11 genomes"), "wheat": ("Wheat", "11 assemblies")}
ORDER = ("cpp", "rust", "rust", "cpp")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def measurements():
    info = json.loads((RESULTS / (STEM + ".json")).read_text(encoding="utf-8"))
    data = (RESULTS / (STEM + ".tsv")).read_bytes().replace(b"\r\n", b"\n")
    require(hashlib.sha256(data).hexdigest() == info["timings_sha256"], "TSV checksum")
    rows = list(csv.DictReader(data.decode("ascii").splitlines(), delimiter="\t"))
    require(len(rows) == 16, "Expected 16 timings")
    out = {}
    for key in LABELS:
        meta = info["datasets"][key]
        subset = [r for r in rows if r["dataset"] == key]
        require(len(meta["rounds"]) == 4 and len(subset) == 8, key)
        for i, first in enumerate(ORDER, 1):
            flags = meta["rounds"][i - 1]
            require(flags["round"] == i and flags["byte_identical"]
                    and flags["inputs_and_binaries_unchanged"], "Unverified comparison")
            pair = [r for r in subset if int(r["round"]) == i]
            require(len(pair) == 2 and [int(r["position"]) for r in pair] == [1, 2]
                    and pair[0]["program"] == first
                    and {r["program"] for r in pair} == {"cpp", "rust"}, "Execution order")
        require(all(r["sha256"] == meta["output_sha256"] for r in subset), "Output hash")
        stats = {"genes": meta["genes"]}
        for program in ("cpp", "rust"):
            sample = [r for r in subset if r["program"] == program]
            times = [Decimal(r["seconds"]) for r in sample]
            peaks = [int(r["peak_rss_kib"]) for r in sample]
            require(min(times) > 0 and min(peaks) > 0, "Invalid observation")
            stats[program] = median(times)
            stats[program + "_range"] = min(times), max(times)
            stats[program + "_gib"] = median(peaks) / (1024 ** 2)
            print(f"{key:5s} {program:4s}  median {median(times):.3f} s  "
                  f"[{min(times)}, {max(times)}]  {stats[program + '_gib']:.2f} GiB")
        stats["ratio"] = stats["cpp"] / stats["rust"]
        print(f"Ratio of medians: {stats['ratio']:.2f}x")
        out[key] = stats
    return out


class Figure:
    """Black ink on white, with a matching key for screen and print."""

    def __init__(self, width, height, title, description):
        self.lines = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
            f'viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
            f'<title id="title">{escape(title)}</title>',
            f'<desc id="desc">{escape(description)}</desc>',
            f'<rect width="{width}" height="{height}" fill="white"/>',
            '<g font-family="Arial, Helvetica, sans-serif" fill="black">',
        ]

    def text(self, x, y, label, size, anchor="start", bold=False):
        weight = 700 if bold else 400
        self.lines.append(f'<text x="{x:.2f}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
                          f'font-weight="{weight}">{escape(label)}</text>')

    def line(self, x, y, end, bottom, width=1.5):
        self.lines.append(f'<path d="M{x:.2f} {y} L{end:.2f} {bottom}" stroke="black" '
                          f'stroke-width="{width}" fill="none"/>')

    def marker(self, x, y, solid, r):
        if solid:
            self.lines.append(f'<circle cx="{x:.2f}" cy="{y}" r="{r}" fill="black"/>')
        else:
            side = 1.65 * r
            self.lines.append(f'<rect x="{x-side/2:.2f}" y="{y-side/2:.2f}" width="{side:.2f}" '
                              f'height="{side:.2f}" fill="white" stroke="black" stroke-width="{r/4}"/>')

    def interval(self, x, y, limits, small):
        lo, hi = map(x, limits)
        cap = 4 if small else 6
        self.line(lo, y, hi, y, 2 if small else 3)
        for end in (lo, hi):
            self.line(end, y-cap, end, y+cap, 1.2 if small else 1.8)

    def render(self):
        return "\n".join(self.lines + ["</g>", "</svg>", ""])


def chart(data, *, small=False, rss=False):
    """Use one row per panel. Whiskers cover the observed range of four times."""
    title = "Peak memory (GiB)" if rss else "Wall time (log scale)"
    desc = ["Median of four runs per program on one thread."]
    if not rss:
        desc.append("Whiskers span the minimum and maximum. Labels give C++ / Rust.")
    for key, d in data.items():
        a, b = ((f"{d[k + '_gib']:.2f} GiB" if rss else f"{d[k]} s") for k in ("cpp", "rust"))
        desc.append(f"{LABELS[key][0]}, C++ {a}, Rust {b}.")
    width, height = (400, 245) if small else (1000, 278)
    left, right = (24, 376) if small else (264, 968)
    g = Figure(width, height, title, " ".join(desc))
    mid = (left + right) / 2
    radius = 5 if small else 8
    for solid, label, offset in [(True, "MCScanX-rs", -111 if small else -174),
                                 (False, "MCScanX (C++)", 6 if small else 0)]:
        g.marker(mid+offset, 22 if small else 32, solid, radius)
        g.text(mid+offset+radius*2.2, 27 if small else 39, label, 15 if small else 22)

    def x(value):
        if rss:
            return left + (right-left) * float(value) / 16
        return left + (right-left) * math.log(float(value)/40) / math.log(86400/40)

    for (key, d), y in zip(data.items(), (85, 156) if small else (92, 161)):
        if small:
            g.text(left, y-18, LABELS[key][0], 15)
        else:
            g.text(left-29, y+8, LABELS[key][0], 22, "end")
        suffix = "_gib" if rss else ""
        a, b = x(d["rust"+suffix]), x(d["cpp"+suffix])
        require(left < a < b < right, "Unexpected point order or axis range")
        if rss:
            g.line(a, y, b, y, 1.15)
        else:
            gap = 24 if small else 41
            g.line(a, y, mid-gap, y, 0.9 if small else 1.15)
            g.line(mid+gap, y, b, y, 0.9 if small else 1.15)
            g.text(mid, y+(5 if small else 8), f"{d['ratio']:.0f}×",
                   16 if small else 24, "middle", bold=True)
            for name in ("cpp", "rust"):
                g.interval(x, y, d[name+"_range"], small)
        g.marker(a, y, True, radius)
        g.marker(b, y, False, radius)

    axis = 183 if small else 197
    g.line(left, axis, right, axis, 1.2 if small else 1.7)
    if rss:
        ticks = [(k, str(k)) for k in range(0, 17, 4)]
    else:
        ticks = [(60, "1 min"), (300, "5 min"), (900, "15 min"),
                 (3600, "1 h"), (14400, "4 h"), (57600, "16 h")]
    for value, label in ticks:
        g.line(x(value), axis, x(value), axis+(5 if small else 7), 1.2 if small else 1.7)
        g.text(x(value), axis+(21 if small else 30), label, 13 if small else 20, "middle")
    g.text(mid, height-(11 if small else 15), title, 15 if small else 22, "middle")
    return g.render()


def runtime(data):
    return chart(data)


def compact(data):
    return chart(data, small=True)


def memory(data):
    return chart(data, rss=True)


def memory_compact(data):
    return chart(data, rss=True, small=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Fail if any SVG is out of date")
    args = parser.parse_args()
    values = measurements()
    for draw in (runtime, compact, memory, memory_compact):
        file = RESULTS / f"{STEM}-{draw.__name__}.svg"
        content = draw(values)
        if args.check:
            require(file.read_text(encoding="utf-8") == content, f"Out of date: {file}")
        else:
            file.write_bytes(content.encode("utf-8"))
