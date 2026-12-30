#!/usr/bin/env python3
"""Regenerate the public speedup chart from the archived individual timings."""
import argparse
import csv
from collections import Counter, defaultdict
from html import escape
from itertools import permutations
from pathlib import Path
from statistics import median

ROOT = Path(__file__).parent / "results"
STEM = ROOT / "public-0.2.1.tsv"
KEYS = ["cpp1", "rust1", "rust4"]


def load():
    groups = defaultdict(list)
    with STEM.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            groups[(row["dataset"], row["mode"])].append(row)
    if len(groups) != 8:
        raise ValueError("Expected eight dataset / mode combinations")
    for key, rows in groups.items():
        order = defaultdict(list)
        times = defaultdict(list)
        for row in rows:
            arm = row["engine"] + row["threads"]
            order[row["round"]].append((int(row["position"]), arm))
            times[arm].append(float(row["wall_s"]))
        actual = Counter(tuple(a for _, a in sorted(v)) for v in order.values())
        if actual != Counter(permutations(KEYS)):
            raise ValueError(f"Unbalanced order for {key}")
        cpp, one, four = (median(times[k]) for k in KEYS)
        yield (*key, cpp / one, cpp / four)


def chart():
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="880" height="432" viewBox="0 0 880 432" role="img" aria-labelledby="title desc">',
           '<title id="title">Pairwise speedup over optimized MCScanX C++</title>',
           '<desc id="desc">Ratios of median wall times for the four public datasets and two E-value modes. Higher is faster.</desc>',
           '<rect width="880" height="432" rx="12" fill="#f7fafc"/>',
           '<g font-family="system-ui, sans-serif" fill="#152e45" font-size="14">']
    blue, teal = "#3057aa", "#007669"

    def label(x, y, text, size=14, weight=450, color="#152e45", align="start"):
        out.append(f'<text x="{x}" y="{y}" text-anchor="{align}" font-size="{size}" font-weight="{weight}" fill="{color}">{escape(text)}</text>')

    def axis(value):
        return 182 + value * 70

    label(26, 34, "Pairwise speedup over C++", 20, 700)
    label(26, 57, "Six runs per configuration  ·  Ratio of median wall times", 13, 450, "#526578")
    label(587, 35, "●  Rust 1 thread", 14, 650, blue)
    label(729, 35, "◆  Rust 4 threads", 14, 650, teal)
    for tick in range(1, 10):
        x = axis(tick)
        color = "#8b9caf" if tick == 1 else "#dce5eb"
        out.append(f'<path d="M{x} 98 V408" stroke="{color}" stroke-dasharray="3 3"/>')
        label(x, 88, f"{tick}×", 13, 500, "#526578", "middle")
    for i, (name, mode, one, four) in enumerate(load()):
        y = 116 + 35 * i + (i // 2) * 6
        if i % 2 == 0:
            label(26, y + 22, name, 15, 700)
            if i:
                out.append(f'<path d="M26 {y-20} H852" stroke="#dce5eb"/>')
        label(122, y + 5, mode, 13, 450, "#526578")
        a, b = axis(one), axis(four)
        out.append(f'<path d="M{a:.2f} {y} H{b:.2f}" stroke="#98b9c9" stroke-width="3"/>')
        out.append(f'<circle cx="{a:.2f}" cy="{y}" r="5.5" fill="{blue}"/>')
        out.append(f'<path d="M{b:.2f} {y-7} l7 7 -7 7 -7 -7Z" fill="{teal}"/>')
        label(round(a)-11, y+5, f"{one:.2f}×", 14, 650, blue, "end")
        label(round(b)+11, y+5, f"{four:.2f}×", 14, 650, teal)
    return "\n".join(out + ["</g></svg>", ""])


def paper_chart():
    """Two modes, identical horizontal scales. Raw values are in the adjacent table."""
    if __package__:
        from .plot_large import Figure
    else:
        from plot_large import Figure

    rows = {(name, mode): (one, four) for name, mode, one, four in load()}
    labels = [("at", "Arabidopsis"), ("at_vv", "Arabidopsis + grape"),
              ("os_sb", "Rice + sorghum"), ("example", "Rice + sorghum + maize")]
    fig = Figure(1000, 366, "Speedup relative to MCScanX (C++)",
                 "Ratios of median times over six runs. Dots show one Rust thread "
                 "and open squares show four. Both panels use the same scale.")
    for x, solid, text in [(442, True, "1 thread"), (622, False, "4 threads")]:
        fig.marker(x, 24, solid, 8)
        fig.text(x + 19, 31, text, 22)
    for i, (name, label) in enumerate(labels):
        fig.text(275, 123 + 48*i, label, 21, "end")
    for mode, left in [("modern", 304), ("legacy", 662)]:
        def x(ratio):
            return left + (ratio-1)*38

        fig.text(x(5), 77, mode.capitalize(), 22, "middle", bold=True)
        for i, (name, _) in enumerate(labels):
            y = 116 + 48*i
            a, b = rows[name, mode]
            if not (1 <= min(a, b) <= max(a, b) <= 9):
                raise ValueError("Check speedup axis")
            fig.line(x(a), y, x(b), y, 1.15)
            fig.marker(x(a), y, True, 8)
            fig.marker(x(b), y, False, 8)
        fig.line(left, 286, x(9), 286)
        for tick in (1, 3, 5, 7, 9):
            fig.line(x(tick), 286, x(tick), 293)
            fig.text(x(tick), 316, f"{tick}×", 20, "middle")
    fig.text(635, 353, "Speedup over MCScanX (C++)", 22, "middle")
    return fig.render()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", choices=("0.2.1", "0.4.0"), default="0.2.1")
    version = parser.parse_args().version
    STEM = ROOT / f"public-{version}.tsv"
    svg = paper_chart() if version == "0.4.0" else chart()
    STEM.with_suffix(".svg").write_bytes(svg.encode("utf-8"))
