# MCScanX-rs

MCScanX-rs is an independent, multithreaded Rust implementation of the [MCScanX](https://github.com/wyp1125/MCScanX) engine for **faster synteny and collinearity detection**. It can save hours in large-scale genome comparisons, particularly between polyploid genomes.

**Already using MCScanX?** Replace `MCScanX` with `mcscanx-rs` and keep your input files, prefix and classic options. Output files matched the C++ reference **byte for byte** in [all 32 comparisons on four public examples](BENCHMARKS.md#compatibility), including HTML and tandem files in full mode.

[**Download 1.0.0**](USAGE.md#prebuilt-binaries) · [Usage](USAGE.md) · [GFF3, BED and gzip](USAGE.md#explicit-inputs-and-output-prefix) · [How it works](USAGE.md#what-stays-the-same) · [Benchmarks](BENCHMARKS.md)

| Dataset (11 assemblies each) | MCScanX (C++) | MCScanX-rs | Speedup |
| :--- | ---: | ---: | ---: |
| Sugarcane and relatives | 9 h 37 min 19 s | 1 min 08 s | **510.75×** |
| Wheat | 1 h 06 min 46 s | 1 min 04 s | **62.74×** |

Median times on one CPU, starting from gene positions and precomputed similarity hits. All eight paired runs produced identical `.collinearity` files. [Figures, timings and data availability](BENCHMARKS.md#large-datasets).

## Install and try it

Extract the [Linux, macOS or Windows archive](USAGE.md#prebuilt-binaries) and run the example from the extracted directory.

```bash
./bin/mcscanx-rs examples/tiny -a
```

On Windows, run `.\bin\mcscanx-rs.exe examples/tiny -a`. The output should match [one block of 12 anchors](examples/tiny.expected). You can also [build from source](USAGE.md#build-from-source).

## Run on your data

With `mcscanx-rs` on your PATH, use the shared prefix of [`genomes.gff` and `genomes.blast`](USAGE.md#input-files).

```bash
mcscanx-rs genomes -a
```

This writes `genomes.collinearity`. Omit `-a` for alignment HTML and tandem pairs. Use [`-t`](USAGE.md#choosing-a-thread-count) to set the thread count.

You can also read **GFF3, BED and gzip-compressed files** directly. Match the annotation IDs to those in your BLAST or DIAMOND hits.

```bash
mcscanx-rs --gff3 genes.gff3.gz --blast hits.tsv.gz --out results/demo \
  --threads 4 --no-html --tsv
```

The optional TSV contains one row per anchor occurrence. [More input and output options](USAGE.md#explicit-inputs-and-output-prefix).

## Visualize synteny

- **Built in.** Run without `-a` to generate an HTML alignment for each chromosome.
- **Interactive plots.** Open `genomes.collinearity` and its matching four-column `genomes.gff` in [SynVisio](https://synvisio.github.io/).
- **Local plots.** The original MCScanX Java plotters are available separately. [Try both with the example](USAGE.md#plot-the-example).

## Compatibility and citation

For `MCScanX_h` and `duplicate_gene_classifier`, use the [original MCScanX toolkit](https://github.com/wyp1125/MCScanX).

Cite [Wang et al. (2012)](https://doi.org/10.1093/nar/gkr1293) for the method and [Grard, MCScanX-rs](CITATION.cff) for this implementation. Record the version and [E-value mode](USAGE.md#options).

[Changelog](CHANGELOG.md) · [BSD 2-Clause](LICENSE) · [Source and AI assistance](USAGE.md#provenance) · [Computing support](BENCHMARKS.md#computing-support) · [CI](https://github.com/EdeZi/MCScanX-rs/actions/workflows/ci.yml)
