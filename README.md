# MCScanX-rs

[![Rust CI](https://github.com/EdeZi/MCScanX-rs/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/EdeZi/MCScanX-rs/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-BSD%202--Clause-blue.svg)](LICENSE)

Find syntenic blocks from gene positions and BLAST hits. **MCScanX-rs** is an independent, multithreaded Rust implementation of the [MCScanX](https://github.com/wyp1125/MCScanX) collinearity engine. It writes `.collinearity` files for existing pipelines.

[Usage](USAGE.md) · [Pipeline inputs](USAGE.md#explicit-inputs-and-output-prefix) · [Benchmarks](BENCHMARKS.md) · [Changelog](CHANGELOG.md)

## Install and try it

[Download a prebuilt archive](https://github.com/EdeZi/MCScanX-rs/releases/tag/v0.4.0) for Linux, macOS or Windows. Extract it and run this command from the extracted directory.

```bash
./bin/mcscanx-rs examples/tiny -a
```

In Windows PowerShell, use `.\bin\mcscanx-rs.exe examples/tiny -a`. To install from source with Rust and Cargo, run the following instead.

```bash
git clone --branch v0.4.0 https://github.com/EdeZi/MCScanX-rs.git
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

**Starting from GFF3 or BED?** Use explicit paths, including compressed inputs. The example below expects BLAST identifiers matching the GFF3 gene IDs.

```bash
mcscanx-rs --gff3 genes.gff3.gz --blast hits.tsv.gz --out results/demo \
  --threads 4 --no-html --tsv
```

This keeps tandem pairs and writes a table with one row per anchor alongside `demo.collinearity`. See [BED, transcript IDs and file formats](USAGE.md#explicit-inputs-and-output-prefix).

## How closely does it match?

**32 of 32 primary comparisons were byte-identical** across four public examples, two pinned C++ versions, pairwise and full output, and 1 or 4 Rust threads. In the [0.4.0 benchmark](validation/results/public-0.4.0.md), modern pairwise runs were **3.44–6.52× faster** at one thread and **4.58–8.26× faster** at four. Results depend on the input and machine.

On a separate [11-genome dataset](validation/results/cluster-13468396.md), 0.4.0 matched the archived C++ file hashes for both E-value modes at 1 and 8 threads. An older cluster executable with unknown build settings produced different blocks. Use the [original toolkit](https://github.com/wyp1125/MCScanX) for `MCScanX_h`, `duplicate_gene_classifier` and downstream utilities.

## Cite both projects

Cite [Wang et al. (2012), *MCScanX*](https://doi.org/10.1093/nar/gkr1293) for the method and [Grard, *MCScanX-rs*](CITATION.cff) for this implementation. Record the version or commit and E-value mode.

[BSD 2-Clause](LICENSE) · [Original source and AI assistance](USAGE.md#provenance)
