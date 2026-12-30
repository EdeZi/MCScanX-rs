# MCScanX-rs

MCScanX-rs is a multithreaded Rust reimplementation of the [MCScanX](https://github.com/wyp1125/MCScanX) collinearity engine for **faster synteny detection in large-scale genome comparisons**. It supports the classic command-line options and output formats, and can also read [GFF3, BED and gzip-compressed inputs](USAGE.md#explicit-inputs-and-output-prefix) directly.

[**1.0.0-rc.1 pre-release**](https://github.com/EdeZi/MCScanX-rs/releases/tag/v1.0.0-rc.1) · [Stable 0.4.0](https://github.com/EdeZi/MCScanX-rs/releases/tag/v0.4.0) · [Usage](USAGE.md) · [Benchmarks](BENCHMARKS.md)

**62.74× faster on 11 wheat assemblies.** With precomputed similarity hits and one CPU, median runtime fell from **1 h 06 min 46 s to 1 min 04 s**. The `.collinearity` files were **byte-identical to MCScanX output** in all four paired runs.

[Sugarcane and relatives (11 assemblies) · Benchmark in progress](BENCHMARKS.md#large-datasets)

## Install and try it

[Download the pre-release for Linux, macOS or Windows](USAGE.md#prebuilt-binaries). Extract the archive and run the example from the extracted directory.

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
