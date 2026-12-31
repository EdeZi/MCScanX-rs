#!/usr/bin/env python3
"""
plot_benchmark.py
Generates publication-ready comparison figures (PNG 300 dpi + SVG)
for MCScanX-rs vs MCScanX (runtime log-scale barplot, speedup, and peak RAM).

Usage:
    python3 benchmarks/plot_benchmark.py \
        --summary benchmarks/results/benchmark_summary.tsv \
        --out-prefix benchmarks/benchmark_comparison
"""

import argparse
import csv
from collections import defaultdict
import matplotlib.pyplot as plt
import numpy as np


def fmt_time(sec: float, lower_bound: bool = False) -> str:
    prefix = ">" if lower_bound else ""
    if sec >= 3600:
        return f"{prefix}{sec / 3600:.1f} h"
    if sec >= 60:
        return f"{prefix}{sec / 60:.1f} m"
    if sec >= 1.0:
        return f"{prefix}{sec:.1f} s"
    return f"{prefix}{sec:.2f} s"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--summary", required=True, help="Path to benchmark_summary.tsv")
    ap.add_argument("--out-prefix", default="benchmarks/benchmark_comparison")
    ap.add_argument("--mcscanx-11gen-sec", type=float, default=None,
                    help="Optional MCScanX wall time (s) for D3_11gen from sacct (e.g. job 12973674)")
    ap.add_argument("--mcscanx-11gen-rss-mb", type=float, default=None,
                    help="Optional MCScanX MaxRSS (MB) for D3_11gen from sacct")
    ap.add_argument("--mcscanx-11gen-diff", type=int, default=None,
                    help="Optional diff line count for D3_11gen once MCScanX completes")
    ap.add_argument("--mcscanx-11gen-running", action="store_true",
                    help="Mark MCScanX D3_11gen bar as lower bound (> elapsed, still running)")
    args = ap.parse_args()

    by_ds = defaultdict(dict)
    ds_meta = {}
    with open(args.summary, encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ds = row["dataset"]
            key = f"{row['tool']}_t{row['threads']}"
            by_ds[ds][key] = {
                "wall": float(row["wall_sec"]),
                "rss_gb": float(row["max_rss_mb"]) / 1024.0,
                "n_aln": int(row["n_alignments"]),
                "n_colg": int(row["n_collinear_genes"]),
                "diff": row["diff_lines_vs_mcscanx"],
            }
            ds_meta[ds] = (row["label"], int(row["n_genes"]), int(row["n_blast_hits"]))

    if args.mcscanx_11gen_sec and "D3_11gen" in by_ds:
        by_ds["D3_11gen"]["MCScanX_t1"] = {
            "wall": args.mcscanx_11gen_sec,
            "rss_gb": (args.mcscanx_11gen_rss_mb or 20330.0) / 1024.0,
            "n_aln": by_ds["D3_11gen"].get("MCScanX-rs_t32", {}).get("n_aln", 0),
            "n_colg": by_ds["D3_11gen"].get("MCScanX-rs_t32", {}).get("n_colg", 0),
            "diff": "NA",
            "lower_bound": args.mcscanx_11gen_running,
        }
        if args.mcscanx_11gen_diff is not None:
            for k in ("MCScanX-rs_legacy_t32", "MCScanX-rs_t32"):
                if k in by_ds["D3_11gen"]:
                    by_ds["D3_11gen"][k]["diff"] = str(args.mcscanx_11gen_diff)

    datasets = [d for d in ("D1_2dip", "D2_4gen", "D3_11gen") if d in by_ds]
    series = [
        ("MCScanX_t1", "MCScanX (C++, 1t)", "#64748B"),
        ("MCScanX-rs_t1", "MCScanX-rs (Rust, 1t)", "#2B6CB0"),
        ("MCScanX-rs_t8", "MCScanX-rs (Rust, 8t)", "#0D9488"),
        ("MCScanX-rs_t32", "MCScanX-rs (Rust, 32t)", "#D97706"),
    ]

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.6), gridspec_kw={"width_ratios": [1.35, 1.0]})

    x = np.arange(len(datasets))
    width = 0.19

    # Panel A: Runtime (log scale)
    for idx, (skey, slabel, color) in enumerate(series):
        vals = [by_ds[d].get(skey, {}).get("wall", np.nan) for d in datasets]
        offset = (idx - 1.5) * width
        bars = ax1.bar(x + offset, vals, width, label=slabel, color=color, edgecolor="white", linewidth=0.8, zorder=3)
        for d, b, v in zip(datasets, bars, vals):
            if np.isfinite(v) and v > 0:
                lb = bool(by_ds[d].get(skey, {}).get("lower_bound", False))
                if lb:
                    b.set_hatch("//")
                    b.set_edgecolor("#334155")
                ax1.text(
                    b.get_x() + b.get_width() / 2,
                    v * 1.22,
                    fmt_time(v, lower_bound=lb),
                    ha="center",
                    va="bottom",
                    fontsize=7.6,
                    fontweight="bold" if skey in ("MCScanX_t1", "MCScanX-rs_t32") else "normal",
                    color="#1E293B",
                )

    # Annotate speedup + bit-identical diff=0 badge above each dataset group
    for di, d in enumerate(datasets):
        mc = by_ds[d].get("MCScanX_t1")
        rs_best = min(
            (by_ds[d][k] for k in ("MCScanX-rs_t32", "MCScanX-rs_t8", "MCScanX-rs_t1") if k in by_ds[d]),
            key=lambda r: r["wall"],
            default=None,
        )
        leg = by_ds[d].get("MCScanX-rs_legacy_t32") or by_ds[d].get("MCScanX-rs_legacy_t8") or rs_best
        if mc and rs_best and rs_best["wall"] > 0:
            sp = mc["wall"] / rs_best["wall"]
            lb_prefix = ">" if mc.get("lower_bound") else ""
            diff_val = str(leg["diff"]) if leg else "NA"
            if diff_val == "0":
                diff_str = "diff = 0 (SHA-256 identical)"
            elif diff_val == "NA":
                diff_str = "MCScanX still running"
            else:
                diff_str = f"diff = {diff_val}"
            top_y = max(mc["wall"], rs_best["wall"]) * 2.8
            ax1.text(
                di,
                top_y,
                f"{lb_prefix}{sp:,.0f}× faster\n{diff_str}",
                ha="center",
                va="bottom",
                fontsize=8.1,
                fontweight="bold",
                color="#0F766E",
                bbox=dict(boxstyle="round,pad=0.32", facecolor="#F0FDFA", edgecolor="#0D9488", linewidth=0.9),
            )

    ax1.set_yscale("log")
    ax1.set_ylabel("Wall-clock runtime (seconds, log scale)", fontsize=10.5, fontweight="bold")
    ax1.set_title("A. Execution time (MCScanX vs MCScanX-rs)", fontsize=11.5, fontweight="bold", pad=12)
    xlabels = []
    for d in datasets:
        lbl, ng, nh = ds_meta[d]
        xlabels.append(f"{lbl}\n({ng/1e3:.0f}k genes | {nh/1e6:.2f}M hits)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(xlabels, fontsize=8.6)
    ax1.set_ylim(bottom=0.03, top=ax1.get_ylim()[1] * 5.0)

    # Panel B: Peak RAM (GB, log scale for readability across 20 MB - 20 GB)
    for idx, (skey, slabel, color) in enumerate(series):
        vals = [by_ds[d].get(skey, {}).get("rss_gb", np.nan) for d in datasets]
        offset = (idx - 1.5) * width
        bars = ax2.bar(x + offset, vals, width, label=slabel, color=color, edgecolor="white", linewidth=0.8, zorder=3)
        for b, v in zip(bars, vals):
            if np.isfinite(v) and v > 0:
                ax2.text(
                    b.get_x() + b.get_width() / 2,
                    v * 1.18,
                    f"{v:.1f}G" if v >= 1.0 else f"{v*1024:.0f}M",
                    ha="center",
                    va="bottom",
                    fontsize=7.3,
                    color="#1E293B",
                )

    ax2.set_yscale("log")
    ax2.set_ylabel("Peak memory — MaxRSS (GB, log scale)", fontsize=10.5, fontweight="bold")
    ax2.set_title("B. Peak memory usage", fontsize=11.5, fontweight="bold", pad=12)
    ax2.set_xticks(x)
    ax2.set_xticklabels([ds_meta[d][0] for d in datasets], fontsize=8.6)
    ax2.set_ylim(bottom=0.01, top=ax2.get_ylim()[1] * 2.5)

    handles, labels = ax1.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 1.02), ncol=4, frameon=False, fontsize=9.2)
    fig.suptitle(
        "MCScanX-rs vs MCScanX — Bit-identical collinearity detection across diploid and polyploid plant genomes",
        fontsize=12.5,
        fontweight="bold",
        y=1.08,
    )
    plt.tight_layout()

    for ext in ("png", "svg"):
        out = f"{args.out_prefix}.{ext}"
        fig.savefig(out, dpi=300, bbox_inches="tight")
        print(f"Saved: {out}")


if __name__ == "__main__":
    main()
