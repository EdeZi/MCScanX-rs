# MCScanX-rs

**An independent, multithreaded Rust reimplementation of the [MCScanX](https://github.com/wyp1125/MCScanX) collinearity engine.**

[![Rust CI](https://github.com/EdeZi/MCScanX-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/EdeZi/MCScanX-rs/actions/workflows/ci.yml)
[![License: BSD-2-Clause](https://img.shields.io/badge/License-BSD%202--Clause-blue.svg)](LICENSE)
[![Rust: std only](https://img.shields.io/badge/Rust-std%20only-orange.svg)](Cargo.toml)

Version **0.2.0**. Pairwise outputs are **byte-identical to pinned C++ references on D1 and D2**, in modern and legacy E-value modes, across three repetitions at 1 and 8 Rust threads. On D2 modern, the measured median speedup is **21.1× with one thread and 24.2× with eight threads**, against C++ compiled with `-O3`. [Validation evidence](validation/results/cluster-12995787.md) · [Changelog](CHANGELOG.md)

## Why it is faster

MCScanX-rs preserves the chaining approach while reorganizing expensive data handling:

- Group matches by chromosome pair once, replacing repeated scans of all matches: `O(M)` bucketing instead of `O(P × M)` lookup work, where `M` is the number of matches and `P` the number of chromosome pairs.
- Use compact integer gene identifiers during calculations.
- Process independent chromosome pairs concurrently and collect results in a fixed order.
- Use only the Rust standard library, with no external crate dependencies.

These implementation changes, compiler optimization and parallelism explain the measured comparison together. The benchmark does not isolate a language effect; similar data-structure optimizations are possible in C++. Most of the observed D2 gain already exists with one Rust thread.

## Installation

Rust and a platform linker are required. The engine is tested with Rust 1.91.1 on the cluster and stable Rust in CI; a minimum supported version has not been established.

```bash
git clone https://github.com/EdeZi/MCScanX-rs.git
cd MCScanX-rs
cargo test
cargo build --release
./target/release/mcscanx-rs -h
```

With a toolchain installed, builds can run offline.

## Usage

Input is the same prefix-based `.gff` and tabular `.blast` pair used by the main MCScanX program.

```bash
# Pairwise collinearity
./target/release/mcscanx-rs /path/to/prefix -a -t 8

# Full mode: collinearity, progressive alignment HTML and tandem output when found
./target/release/mcscanx-rs /path/to/prefix -t 8

# Match the E-value calculation before upstream PR #77
./target/release/mcscanx-rs /path/to/prefix -a -t 8 --legacy-evalue
```

| Option | Default | Meaning |
| :--- | :---: | :--- |
| `-k` | `50` | Match score |
| `-g` | `-1` | Gap penalty |
| `-s` | `5` | Minimum anchors per block |
| `-e` | `1e-5` | Significance threshold |
| `-m` | `25` | Maximum gene gaps |
| `-w` | `5` | Local match-collapse window |
| `-a` | off | Pairwise output only |
| `-b` | `0` | 0: intra + inter-species; 1: intra; 2: inter |
| `-t` | available CPUs | Worker threads |
| `--legacy-evalue` | off | Pre-PR #77 E-value calculation |
| `--stable-ties` | off | Candidate ordering from MCScanX-rs 0.1.0 |
| `-v`, `-h` | — | Version and help |

Upstream [PR #77](https://github.com/wyp1125/MCScanX/pull/77) corrected comparisons between gene indices and base-pair coordinates. The default uses that correction; `--legacy-evalue` uses the older calculation.

Version 0.2.0 also fixes tied chain-candidate ordering to the tested GNU libstdc++ reference profile. This resolves the observed D1/D2 discrepancies in 0.1.0. Use `--stable-ties` to replay the previous Rust ordering, combined with `--legacy-evalue` if the original run used it. C++ does not prescribe tie order across all standard-library implementations.

## Validated compatibility

| Capability | Status |
| :--- | :--- |
| Pairwise blocks, ordered anchors, scores, printed E-values and statistics | Exact file identity on D1/D2 for the tested references, parameters and compiler profile |
| Forward/reverse chains, intra/inter-species filtering, non-default parameters | Covered by synthetic differential tests |
| Full mode: tandem pairs and progressive alignment HTML | Implemented and compared on synthetic fixtures; real-data parity not established |
| `MCScanX_h`, `duplicate_gene_classifier` | Not implemented |
| Upstream plotting, Ka/Ks and gene-family utilities | Not implemented; use the original toolkit |
| D3 corrected-engine identity | Not established: 908 block signatures differ from the historical C++ file; see [D3 report](validation/results/cluster-12996148.md) |

The comparison targets are pinned:

| E-value mode | Upstream C++ commit |
| :--- | :--- |
| Modern | [`0956cb8f900c152e2be8ba3196829e50ab454b94`](https://github.com/wyp1125/MCScanX/commit/0956cb8f900c152e2be8ba3196829e50ab454b94) |
| Legacy | [`94745c45bbb5cbde2c8b37aeaaf53df319f066f1`](https://github.com/wyp1125/MCScanX/commit/94745c45bbb5cbde2c8b37aeaaf53df319f066f1) |

The tested engine commit is `3f69b48` (0.2.0-rc.1); the Rust engine source is unchanged in 0.2.0. The cluster campaign passed all 24 real-data reference comparisons, 84 synthetic reference comparisons and 90 Rust determinism checks in its main suites. Separate causal controls confirm the role of candidate ordering. [Protocol and commands](validation/README.md) · [Input, binary and output hashes](validation/results/cluster-12995787.json)

This establishes identity on the tested inputs and options, not on every possible input, compiler or upstream tool.

## Benchmarks

Three repetitions on CIRAD HPC, GCC 14.3.0, C++ `-O3 -std=c++11`, Rust 1.91.1 release. Wall times include startup and I/O; cache state and node contention were not controlled. Both engines produce identical files in every row below.

| Dataset / mode | C++ 1t | Rust 1t | Rust 8t | Speedup 1t / 8t |
| :--- | ---: | ---: | ---: | :--- |
| D1 modern — 64,852 genes | 0.64 s | 0.12 s | 0.10 s | 5.33× / 6.40× |
| D1 legacy | 0.59 s | 0.11 s | 0.10 s | 5.36× / 5.90× |
| D2 modern — 253,681 genes | 28.07 s | 1.33 s | 1.16 s | 21.11× / 24.20× |
| D2 legacy | 26.26 s | 1.34 s | 1.73 s | 19.60× / 15.18× |

![Individual measurements and medians for the validated engine](validation/results/validated-d1-d2.svg)

D2 median peak memory is about **402–403 MiB for C++** and **112–113 MiB for Rust**. The D2 legacy 8-thread median is slower than its 1-thread median in this campaign; all repetitions and ranges are retained in the [full report](validation/results/cluster-12995787.md).

### D3 — 1,529,926 genes, 11 genomes

The corrected engine has now been run three times per mode at 1 and 8 threads. All Rust output is deterministic within each mode.

| Rust mode | Rust 1t median [range] | Rust 8t median [range] | Peak RSS (median) |
| :--- | :--- | :--- | :--- |
| Modern | 49.73 s [49.65–51.18] | 42.78 s [40.88–43.14] | about 2.18 GiB |
| Legacy | 49.09 s [48.63–51.71] | 38.96 s [38.31–40.74] | about 2.18 GiB |

**D3 output identity is not established.** Legacy Rust and historical C++ both produce 259,755 blocks, but 908 signatures differ and the anchor multisets differ (336 missing / 330 extra occurrences in Rust). Rust reports 1,235,614 collinear genes, C++ 1,235,615. Modern Rust has no matching completed C++ reference in this campaign. [Full D3 results and hashes](validation/results/cluster-12996148.md).

The historical C++ job completed in 45 h 10 min 34 s of Slurm wall time, with 19.85 GiB batch peak RSS. Its exact source and optimization provenance are unknown, and its output differs from Rust. These observations are not an equivalent-output optimized-C++ speedup benchmark. [Historical C++ observation](validation/results/cluster-12973674.md) · [Focused discrepancy diagnosis](validation/README.md#d3-focused-discrepancy-diagnosis).

The [original benchmark table and figures](validation/results/historical-benchmarks.md) remain archived unchanged; their incomplete D3 observation and 0.1.0 results are not the current validation result.

## Provenance and citation

MCScanX-rs is an independent implementation by Louis Grard, developed with AI assistance (Google Gemini; subsequent validation and corrections with OpenAI Codex), based on the algorithm and C++ source of Wang et al.'s MCScanX. It is not an official upstream Rust release or a port of the entire toolkit.

Please cite the original paper and identify the actual MCScanX-rs version or commit used. [Machine-readable citation](CITATION.cff).

- **Original algorithm:** Wang Y., Tang H., DeBarry J. D., et al. (2012). *MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity.* Nucleic Acids Research, 40(7):e49. [doi:10.1093/nar/gkr1293](https://doi.org/10.1093/nar/gkr1293).
- **Original source:** [wyp1125/MCScanX](https://github.com/wyp1125/MCScanX); cite the pinned commit when reporting comparisons.
- **This implementation:** Grard L. (2026). *MCScanX-rs: multithreaded Rust reimplementation of the MCScanX collinearity engine*, version 0.2.0. [EdeZi/MCScanX-rs](https://github.com/EdeZi/MCScanX-rs).

## License

[BSD 2-Clause](LICENSE), preserving the upstream BSD attribution.
