# MCScanX-rs

MCScanX-rs is a multithreaded Rust reimplementation of the [MCScanX](https://github.com/wyp1125/MCScanX) engine for **faster synteny and collinearity detection**. The time savings are especially valuable in large-scale genome comparisons, including studies of polyploid species.

It supports the classic MCScanX command-line options and output formats. You can also use [GFF3, BED and gzip-compressed files](USAGE.md#explicit-inputs-and-output-prefix) directly.

[**Download 1.0.0**](USAGE.md#prebuilt-binaries) · [Usage](USAGE.md) · [Benchmarks](BENCHMARKS.md)

On one CPU, both programs produced **byte-identical `.collinearity` files** in all eight paired runs.

| 11 assemblies per dataset | MCScanX (C++) | MCScanX-rs | Speedup |
| :--- | ---: | ---: | ---: |
| Sugarcane and relatives | 9 h 37 min 19 s | 1 min 08 s | **510.75×** |
| Wheat | 1 h 06 min 46 s | 1 min 04 s | **62.74×** |

Medians of four runs per program with precomputed similarity hits. [Figures, raw timings and input availability](BENCHMARKS.md#large-datasets).

## Install and try it

Choose the [Linux, macOS or Windows archive](USAGE.md#prebuilt-binaries) for your machine. Extract it and run this example from the extracted directory.

```bash
./bin/mcscanx-rs examples/tiny -a
```

On Windows, run `.\bin\mcscanx-rs.exe examples/tiny -a`. Compare `examples/tiny.collinearity` with [the expected block of 12 anchors](examples/tiny.expected). You can also [build from source](USAGE.md#build-from-source).

## Run on your data

For a classic analysis, replace `MCScanX` with `mcscanx-rs` and keep the same prefix and options. The prefix `genomes` selects [`genomes.gff` (gene positions) and `genomes.blast` (similarity hits)](USAGE.md#input-files).

```bash
mcscanx-rs genomes -a
```

This writes `genomes.collinearity`. Omit `-a` for alignment HTML and tandem pairs. Use [`-t 1` or `-t 4`](USAGE.md#choosing-a-thread-count) to limit the number of threads.

To read **GFF3 and compressed BLAST or DIAMOND hits** directly, use matching gene IDs in both files.

```bash
mcscanx-rs --gff3 genes.gff3.gz --blast hits.tsv.gz --out results/demo \
  --threads 4 --no-html --tsv
```

The TSV contains one row per anchor occurrence. See [BED, transcript identifiers and output options](USAGE.md#explicit-inputs-and-output-prefix).

## Visualize synteny

Open `genomes.collinearity` and the matching four-column `genomes.gff` in [SynVisio](https://synvisio.github.io/) for interactive dot plots and chromosome comparisons. If you started from GFF3, use [`mcscanx-gff3`](USAGE.md#gff3-conversion) with the same feature and ID options to make the position table.

For local plots, the [original MCScanX toolkit](https://github.com/wyp1125/MCScanX#3-dot_plotter) includes `dot_plotter` and `dual_synteny_plotter`. Both also require a `.ctl` file specifying the chromosomes and plot dimensions.

## Compatibility and citation

MCScanX-rs matched the C++ output byte for byte in [all 32 comparisons on four public examples](BENCHMARKS.md#compatibility), including HTML and tandem files in full mode. The tests cover two C++ revisions, two output modes and one or four Rust threads. For `MCScanX_h`, `duplicate_gene_classifier` and other companion programs, use the [original toolkit](https://github.com/wyp1125/MCScanX).

Cite [Wang et al. (2012)](https://doi.org/10.1093/nar/gkr1293) for the method and [Grard, MCScanX-rs](CITATION.cff) for this implementation. Record the version and [E-value mode](USAGE.md#options).

[Changelog](CHANGELOG.md) · [BSD 2-Clause](LICENSE) · [Source and AI assistance](USAGE.md#provenance) · [Computing support](BENCHMARKS.md#computing-support) · [CI](https://github.com/EdeZi/MCScanX-rs/actions/workflows/ci.yml)
