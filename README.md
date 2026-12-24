# MCScanX-rs

[![Rust CI](https://github.com/EdeZi/MCScanX-rs/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/EdeZi/MCScanX-rs/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-BSD%202--Clause-blue.svg)](LICENSE)

Find syntenic blocks from gene positions and BLAST hits. **MCScanX-rs** is an independent, multithreaded Rust implementation of the [MCScanX](https://github.com/wyp1125/MCScanX) collinearity engine. It reads the same input pair and writes `.collinearity` files for existing pipelines.

[Usage and file formats](USAGE.md) · [Benchmarks and compatibility](BENCHMARKS.md) · [Changelog](CHANGELOG.md)

## Install and try it

With [Rust and Cargo](https://www.rust-lang.org/tools/install) and a system linker installed, run the following in a terminal. The program has no external crate dependencies.

```bash
git clone https://github.com/EdeZi/MCScanX-rs.git
cd MCScanX-rs
cargo install --path . --locked
mcscanx-rs examples/tiny -a
```

Open `examples/tiny.collinearity`. You should see [one forward block with 12 anchors](examples/tiny.expected) linking `aa1` and `bb1`.

## Run on your data

For `genomes.gff` (MCScanX gene positions) and `genomes.blast` (tabular BLAST hits), pass the shared prefix.

```bash
mcscanx-rs genomes -a -t 8
```

This writes `genomes.collinearity` using up to eight workers. Omit `-a` for alignment HTML and tandem pairs. Use `--legacy-evalue` to reproduce the calculation before [MCScanX PR #77](https://github.com/wyp1125/MCScanX/pull/77).

## How closely does it match?

**Version 0.2.1 produced byte-identical files in 32 primary comparisons** across four public MCScanX examples, two C++ revisions, pairwise and full output, and 1 or 4 Rust threads. On those examples in modern pairwise mode, median speedups ranged from **3.57× to 6.36×** with one thread and **5.00× to 8.00×** with four. [See the measurements and reproduce them](BENCHMARKS.md).

The original toolkit also includes `MCScanX_h`, `duplicate_gene_classifier` and downstream analysis utilities. Use [upstream MCScanX](https://github.com/wyp1125/MCScanX) for those programs. A separate [11-genome comparison](validation/results/cluster-12996148.md) found 908 differing block signatures between version 0.2.0 and a historical C++ build. Compatibility on that dataset remains open.

## Cite

Cite [Wang et al. (2012), *MCScanX*](https://doi.org/10.1093/nar/gkr1293) for the original method and [Louis Grard, *MCScanX-rs*](CITATION.cff) for this implementation. Record the version or commit and E-value mode used.

[BSD 2-Clause](LICENSE) · [Source and acknowledgements](USAGE.md#provenance)
