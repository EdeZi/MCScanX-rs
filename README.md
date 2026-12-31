# MCScanX-rs

MCScanX-rs finds blocks of genes whose order is conserved within or between genomes. It implements the [MCScanX](https://github.com/wyp1125/MCScanX) engine in Rust for **faster synteny and collinearity detection**. It can save hours on large comparisons, especially between polyploid genomes.

[**Download 1.0.1**](USAGE.md#prebuilt-binaries) · [User guide](USAGE.md) · [Input formats](USAGE.md#explicit-inputs-and-output-prefix) · [Benchmarks](BENCHMARKS.md) · [Citation](#citation)

> **1.1 development branch.** [Homology tables and duplicate gene classification](USAGE.md#companion-programs-in-11-development) are available from source. Rust initializes two coordinates left unset in the upstream homology reader. This can change the [blocks retained by `MCScanX_h`](validation/v11/README.md). The results below cover the classic engine.

**Already using MCScanX?** Replace `MCScanX` with `mcscanx-rs` and keep your files, prefix and classic options. The [filtering, chaining and scoring rules](USAGE.md#what-stays-the-same) are the same. Output files matched the C++ reference **byte for byte** in [all 32 comparisons on four public examples](BENCHMARKS.md#compatibility), including HTML and tandem files in full mode.

| Dataset (11 assemblies each) | MCScanX (C++) | MCScanX-rs | Speedup |
| :--- | ---: | ---: | ---: |
| Sugarcane and relatives | 9 h 37 min 19 s | 1 min 08 s | **510.75×** |
| Wheat | 1 h 06 min 46 s | 1 min 04 s | **62.74×** |

Medians of four paired runs per dataset with MCScanX-rs 1.0.0 on **one CPU** with precomputed similarity hits. All eight pairs produced byte-identical `.collinearity` files. [Figures, timings and data availability](BENCHMARKS.md#large-datasets).

**Why is it faster?** The [C++ engine](https://github.com/wyp1125/MCScanX/blob/0956cb8f900c152e2be8ba3196829e50ab454b94/read_data.cc#L254-L282) scans the full match list for each eligible chromosome or scaffold pair. MCScanX-rs [groups matches by pair](validation/large/structure.md) once, avoiding repeated scans even on a single thread. It can also process independent pairs in parallel while preserving MCScanX’s output order.

## Install and try it

Extract the [Linux, macOS or Windows archive](USAGE.md#prebuilt-binaries) and run this command from the extracted directory.

```bash
./bin/mcscanx-rs examples/tiny -a
```

On Windows, run `.\bin\mcscanx-rs.exe examples/tiny -a`. Compare `examples/tiny.collinearity` with the [expected result](examples/tiny.expected) of one block with 12 anchors. You can also [build from source](USAGE.md#build-from-source).

## Run on your data

With `mcscanx-rs` on your PATH, use the shared prefix of two [tab-separated files](USAGE.md#input-files), `genomes.gff` (gene positions) and `genomes.blast` (BLAST or DIAMOND hits in outfmt 6).

```bash
mcscanx-rs genomes -a
```

This writes `genomes.collinearity`. Omit `-a` for alignment HTML and tandem pairs. Use [`-t`](USAGE.md#choosing-a-thread-count) to set the thread count.

You can also read **GFF3, BED and gzip-compressed files** directly. Match the annotation IDs to those in your hits and use a fresh output prefix.

```bash
mcscanx-rs --gff3 genes.gff3.gz --blast hits.tsv.gz --out results/demo \
  --threads 4 --no-html --tsv
```

This skips HTML, keeps any tandem pairs and adds [one TSV row per anchor](USAGE.md#anchor-table). For multiple annotations, [assign distinct species codes](USAGE.md#gff3-conversion).

## Visualize synteny

- By default, MCScanX-rs writes one HTML alignment per chromosome.
- Open `genomes.collinearity` and its matching four-column `genomes.gff` in [SynVisio](https://synvisio.github.io/) for interactive plots.
- For local plots, [try the Java plotters](USAGE.md#plot-the-example) from the original MCScanX toolkit. They are distributed separately.

## Citation

MCScanX-rs is an independent implementation. Cite [Wang et al. (2012)](https://doi.org/10.1093/nar/gkr1293) for the method and [Grard, MCScanX-rs](CITATION.cff) for this implementation. Record the version and [E-value mode](USAGE.md#options).

[Changelog](CHANGELOG.md) · [BSD 2-Clause](LICENSE) · [Source and AI assistance](USAGE.md#provenance) · [Computing support](BENCHMARKS.md#computing-support) · [CI](https://github.com/EdeZi/MCScanX-rs/actions/workflows/ci.yml)
