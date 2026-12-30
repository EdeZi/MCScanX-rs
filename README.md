# MCScanX-rs

Fast, parallel synteny detection from gene positions and BLAST or DIAMOND hits. MCScanX-rs is an independent Rust implementation of the [MCScanX](https://github.com/wyp1125/MCScanX) collinearity engine. It writes the standard `.collinearity` file.

[**1.0.0-rc.1 pre-release**](https://github.com/EdeZi/MCScanX-rs/releases/tag/v1.0.0-rc.1) · [Stable 0.4.0](https://github.com/EdeZi/MCScanX-rs/releases/tag/v0.4.0) · [Usage](USAGE.md) · [Benchmarks](BENCHMARKS.md)

**11 wheat assemblies on one CPU.** Median detection time fell from **1 h 06 min 46 s to 1 min 04 s** (62.74×). All four pairs produced byte-identical files.

**Sugarcane and relatives (11 assemblies)** · [Comparison in progress](BENCHMARKS.md#large-datasets)

## Install and try it

[Download the pre-release for Linux, macOS or Windows](USAGE.md#prebuilt-binaries). Extract the archive and run the example from the extracted directory.

```bash
./bin/mcscanx-rs examples/tiny -a
```

On Windows, run `.\bin\mcscanx-rs.exe examples/tiny -a`. Compare `examples/tiny.collinearity` with [the expected block of 12 anchors](examples/tiny.expected). You can also [build from source](USAGE.md#build-from-source).

## Run on your data

With `mcscanx-rs` on your PATH, give the shared prefix of `genomes.gff` and `genomes.blast`. The [classic .gff file](USAGE.md#input-files) is a four-column gene table.

```bash
mcscanx-rs genomes -a -t 1
```

This writes `genomes.collinearity`. Omit `-a` for alignment HTML and tandem pairs. Try [four threads](USAGE.md#choosing-a-thread-count) to process chromosome pairs in parallel.

For **GFF3 and compressed hits**, use matching gene identifiers.

```bash
mcscanx-rs --gff3 genes.gff3.gz --blast hits.tsv.gz --out results/demo \
  --threads 4 --no-html --tsv
```

The TSV contains one row per anchor occurrence. See [BED, transcript identifiers and output options](USAGE.md#explicit-inputs-and-output-prefix).

## Compatibility and citation

The candidate matched the complete expected file sets in [32 of 32 primary comparisons](BENCHMARKS.md#compatibility) across four public examples, two C++ revisions, two output modes and two thread counts. The [original toolkit](https://github.com/wyp1125/MCScanX) supplies `MCScanX_h`, `duplicate_gene_classifier` and downstream analysis utilities.

Cite [Wang et al. (2012)](https://doi.org/10.1093/nar/gkr1293) for the method and [Grard, MCScanX-rs](CITATION.cff) for this implementation. Record the version and [E-value mode](USAGE.md#options).

[Changelog](CHANGELOG.md) · [BSD 2-Clause](LICENSE) · [Source and AI assistance](USAGE.md#provenance) · [Computing support](BENCHMARKS.md#computing-support) · [CI](https://github.com/EdeZi/MCScanX-rs/actions/workflows/ci.yml)
