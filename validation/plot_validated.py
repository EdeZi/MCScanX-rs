#!/usr/bin/env python3
"""Plot all recorded D1/D2 timings and their medians (requires matplotlib)."""
import json
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    root = Path(__file__).resolve().parent / "results"
    data = json.loads((root / "cluster-12995787.json").read_text())
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.spines.left": False, "svg.fonttype": "none",
                         "svg.hashsalt": "mcscanx-validated-12995787"})
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 6.7))
    fig.subplots_adjust(left=.14, right=.97, top=.80, bottom=.16, wspace=.34, hspace=.65)
    fig.text(.05, .95, "MCScanX-rs · validated D1/D2 performance", fontsize=20, weight="bold", color="#152d3c")
    fig.text(.05, .895, "All 24 real-data comparisons are byte-identical to their pinned C++ reference.", fontsize=12, color="#286b60")
    groups = [("cpp", 1, "C++ · 1 thread", "#627381"),
              ("rust", 1, "Rust · 1 thread", "#168477"),
              ("rust", 8, "Rust · 8 threads", "#7257a5")]
    for row, dataset in enumerate(("dataset-1", "dataset-2")):
        for col, mode in enumerate(("modern", "legacy")):
            ax = axes[row, col]
            timings = data["campaigns"][dataset]["modes"][mode]["timings"]
            max_x = .78 if row == 0 else 35
            for y, (engine, threads, label, color) in enumerate(groups):
                values = [t["seconds"] for t in timings if t["engine"] == engine and t["threads"] == threads]
                ax.plot([min(values), max(values)], [y, y], color=color, lw=2, alpha=.5)
                ax.scatter(values, [y-.08, y, y+.08], s=29, color=color, zorder=3)
                ax.scatter([median(values)], [y], marker="D", s=72, facecolor="white", edgecolor=color, linewidth=1.8, zorder=4)
                ax.text(max(values)+max_x*.035, y, f"{median(values):.2f} s", va="center", fontsize=10, color="#152d3c")
            ax.set(yticks=range(3), yticklabels=[g[2] for g in groups], xlim=(0,max_x), ylim=(2.45,-.5), xlabel="Wall time (seconds)")
            ax.tick_params(axis="y", length=0)
            ax.grid(axis="x", color="#e4e9ec", lw=.8)
            ax.set_axisbelow(True)
            ax.set_title(f"D{row+1} · {mode}", loc="left", fontsize=13, weight="bold", pad=12)
    fig.text(.05,.065,"Dots: 3 individual runs. Diamonds and labels: medians. Startup and I/O included; cache state uncontrolled.",fontsize=10,color="#52616a")
    fig.text(.05,.025,"C++ -O3 · GCC 14.3.0 · Rust 1.91.1 release · job 12995787 · tested engine 3f69b48 · D3 excluded",fontsize=10,color="#52616a")
    for suffix in ("svg", "png"):
        fig.savefig(root / f"validated-d1-d2.{suffix}", dpi=160, facecolor="white", metadata={"Date": None} if suffix == "svg" else None)
    plt.close(fig)


if __name__ == "__main__":
    main()
