# MCScanX-rs

[![Rust CI](https://github.com/EdeZi/MCScanX-rs/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/EdeZi/MCScanX-rs/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-BSD%202--Clause-blue.svg)](LICENSE)

Find syntenic blocks from gene positions and BLAST hits. **MCScanX-rs** is an independent, multithreaded Rust implementation of the [MCScanX](https://github.com/wyp1125/MCScanX) collinearity engine. It writes `.collinearity` files for existing pipelines.

[Usage](USAGE.md) · [GFF3 conversion](USAGE.md#gff3-conversion) · [Benchmarks](BENCHMARKS.md) · [Changelog](CHANGELOG.md)

## Install and try it

With [Rust and Cargo](https://www.rust-lang.org/tools/install) and a system linker installed, run the following in a terminal. Both commands use only the Rust standard library.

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
mcscanx-rs genomes -a -t 4
```

This writes `genomes.collinearity`. Omit `-a` for alignment HTML and tandem pairs. Use `--legacy-evalue` for the calculation before [MCScanX PR #77](https://github.com/wyp1125/MCScanX/pull/77).

**Starting from GFF3?** If the `ID` values on your gene rows match the BLAST identifiers, prepare the position table first.

```bash
mcscanx-gff3 annotation.gff3 --check-blast genomes.blast -o genomes.gff
```

For transcript IDs or multiple species, see the [conversion examples](USAGE.md#gff3-conversion).

## How closely does it match?

**32 of 32 primary comparisons were byte-identical** across four public datasets, two pinned C++ versions, pairwise and full output, and 1 or 4 Rust threads. In modern pairwise mode the engine was **3.57–6.36× faster** at one thread and **5.00–8.00× faster** at four in the [public benchmark](BENCHMARKS.md). Performance depends on how matches are distributed across chromosome pairs.

A separate [11-genome comparison](validation/results/cluster-13465875.md) found differences with a historical C++ binary. Two isolated cases match both pinned references. Full equivalence on those 11 genomes remains open. Use the [original toolkit](https://github.com/wyp1125/MCScanX) for `MCScanX_h`, `duplicate_gene_classifier` and downstream utilities.

## Cite both projects

Cite [Wang et al. (2012), *MCScanX*](https://doi.org/10.1093/nar/gkr1293) for the method and [Grard, *MCScanX-rs*](CITATION.cff) for this implementation. Record the version or commit and E-value mode.

[BSD 2-Clause](LICENSE) · [Original source and AI assistance](USAGE.md#provenance)
