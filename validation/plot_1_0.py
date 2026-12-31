#!/usr/bin/env python3
"""Regenerate the two 1.0 figures from the archived measurements (standard library)."""
import argparse
import csv
import hashlib
import json
import math
from decimal import Decimal
from statistics import median

import plot_large
import plot_public
from plot_large import Figure, RESULTS, require


def read_table(stem):
    info = json.loads((RESULTS / f"{stem}.json").read_bytes())
    data = (RESULTS / f"{stem}.tsv").read_bytes().replace(b"\r\n", b"\n")
    require(hashlib.sha256(data).hexdigest() == info["table_sha256"], stem)
    return info, list(csv.DictReader(data.decode().splitlines(), delimiter="\t"))


def large_inputs():
    report, timings = read_table("rc1-1.0.0")
    archive = json.loads((RESULTS / "large-0.4.0.json").read_bytes())["datasets"]
    out = {}
    for key in ("D3", "wheat"):
        meta = report["panels"][key]
        previous = archive[key]
        require(meta["inputs"] == previous["input_sha256"] and
                meta["output"] == previous["output_sha256"], key + " hashes")
        require(meta["counts"] == [previous[k] for k in ("genes", "blocks", "anchor_occurrences")],
                key + " counts")
        require(meta["byte_identical"] == [True] * 4, key + " pairs")
        rows = [r for r in timings if r["dataset"] == key and r["comparison"] == "engines"]
        require([r["program"] for r in rows] == ["cpp", "rust", "rust", "cpp", "rust", "cpp", "cpp", "rust"], key + " order")
        require(all(r["sha256"] == meta["output"] for r in rows), key + " output")
        values = {}
        for arm in ("cpp", "rust"):
            sample = [r for r in rows if r["program"] == arm]
            times = [Decimal(r["seconds"]) for r in sample]
            peaks = [int(r["peak_rss_kib"]) for r in sample]
            require(min(times) > 0 and min(peaks) > 0, "Invalid observation")
            values[arm] = median(times)
            values[arm + "_range"] = min(times), max(times)
            values[arm + "_gib"] = median(peaks) / 1024**2
        values["ratio"] = values["cpp"] / values["rust"]
        out[key] = values
    return out


def overview(data):
    """Align the same two datasets across the time and memory axes."""
    g = Figure(1280, 290, "Elapsed time and peak resident memory on one CPU",
               "Four runs per program. Median times and ranges on a logarithmic axis "
               "and median peak memory on a linear axis. " + " ".join(
                   f"{plot_large.LABELS[key][0]}: {v['cpp']} s vs {v['rust']} s, "
                   f"{v['cpp_gib']:.2f} vs {v['rust_gib']:.2f} GiB." for key, v in data.items()))
    for x, solid, text in [(500, True, "MCScanX-rs"), (690, False, "MCScanX (C++)")]:
        g.marker(x, 27, solid, 8)
        g.text(x + 19, 34, text, 22)
    g.text(260, 36, "A", 26, bold=True)
    g.text(922, 36, "B", 26, bold=True)

    def time_x(seconds):
        return 260 + 580 * math.log(float(seconds) / 40) / math.log(86400 / 40)

    def memory_x(gib):
        return 922 + 330 * gib / 16

    for (key, v), y in zip(data.items(), (90, 163)):
        g.text(235, y + 8, plot_large.LABELS[key][0], 22, "end")
        m = (time_x(v["rust"]) + time_x(v["cpp"])) / 2
        g.line(time_x(v["rust"]), y, m - 43, y, 1.3)
        g.line(m + 43, y, time_x(v["cpp"]), y, 1.3)
        g.text(m, y + 8, f"{v['ratio']:.0f}×", 23, "middle", bold=True)
        g.line(memory_x(v["rust_gib"]), y, memory_x(v["cpp_gib"]), y, 1.3)
        for arm in ("rust", "cpp"):
            lo, hi = map(time_x, v[arm + "_range"])
            require(260 < lo <= hi < 840 and 0 < v[arm + "_gib"] < 16, "Axis range")
            g.line(lo, y, hi, y, 2)
            for x in (lo, hi):
                g.line(x, y - 11, x, y + 11, 1.5)
            g.marker(time_x(v[arm]), y, arm == "rust", 7)
            g.marker(memory_x(v[arm + "_gib"]), y, arm == "rust", 7)

    def axis(start, end, ticks, label):
        g.line(start, 203, end, 203, 1.7)
        for x, text in ticks:
            g.line(x, 203, x, 210, 1.7)
            g.text(x, 235, text, 20, "middle")
        g.text((start + end) / 2, 274, label, 22, "middle")

    times = [(60, "1 min"), (300, "5 min"), (900, "15 min"),
             (3600, "1 h"), (14400, "4 h"), (57600, "16 h")]
    axis(260, 840, [(time_x(s), text) for s, text in times], "Elapsed time (log scale)")
    axis(922, 1252, [(memory_x(k), str(k)) for k in range(0, 17, 4)], "Peak RSS (GiB)")
    return g.render()


def figures():
    data = large_inputs()
    report, rows = read_table("public-1.0.0-rc.1")
    require(len(rows) == 144 and all(c["exact"] for c in report["cases"]), "Public comparisons")
    plot_public.STEM = RESULTS / "public-1.0.0-rc.1.tsv"
    return {"large-1.0.0.svg": overview(data),
            "large-1.0.0-compact.svg": plot_large.compact(data),
            "public-1.0.0-rc.1.svg": plot_public.paper_chart()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Check all SVGs without rewriting them")
    for_check = parser.parse_args().check
    for name, svg in figures().items():
        target = RESULTS / name
        if for_check:
            require(target.read_text(encoding="utf-8") == svg, f"Out of date: {name}")
        else:
            target.write_bytes(svg.encode("utf-8"))
        print(name)
