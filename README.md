# MCScanX-rs

**An independent, multithreaded Rust reimplementation of the [MCScanX](https://github.com/wyp1125/MCScanX) collinearity engine, with optimized data handling and no external Rust crate dependencies.**

[![License: BSD-2-Clause](https://img.shields.io/badge/License-BSD%202--Clause-blue.svg)](LICENSE)
[![Rust: std only](https://img.shields.io/badge/Rust-pure%20std%20(0%20deps)-orange.svg)](Cargo.toml)
[![Rust CI](https://github.com/EdeZi/MCScanX-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/EdeZi/MCScanX-rs/actions/workflows/ci.yml)

**Current status: `0.2.0-rc.1`.** The candidate-order correction passes synthetic comparisons with pinned C++ references, including cases that failed with the previous ordering. Validation of the corrected version on D1/D2 is pending. See the [changelog](CHANGELOG.md), [recorded cluster results](validation/results/cluster-12991354.md) and [reproduction commands](validation/README.md).

---

## Why MCScanX-rs?

[MCScanX](https://doi.org/10.1093/nar/gkr1293) (Wang *et al.*, 2012) is a toolkit for detecting and analyzing gene synteny and collinearity. MCScanX-rs targets its main collinearity program, especially large polyploid multi-genome comparisons. It reorganizes several expensive parts of the original implementation:

1. **Chromosome-pair lookup (`O(P × M)`)**: in `read_data.cc` (`feed_dag`), MCScanX scans the entire `match_list` for every chromosome pair (`mol_pair`). Here, `P` is the number of chromosome pairs and `M` the number of matches.
2. **String-based storage**: `read_blast()` uses string-keyed maps to store anchor pairs, adding parsing and allocation overhead.
3. **Single-threaded execution**: all chromosome pairs are processed sequentially on one core.

**MCScanX-rs** follows the MCScanX chaining approach and supports its main input and output formats, with:

- **`O(M)` chromosome-pair bucketing** instead of `O(P × M)` linear scans,
- **Compact `u32` integer indexing** in place of repeated string operations during calculations,
- **Chromosome-pair multithreading (`-t <threads>`)** via `std::thread::scope`, with results collected in a fixed order,
- **Zero external crate dependencies** (Rust standard library only; building offline still requires an installed Rust toolchain and platform linker).

The published runtime gains reflect these implementation changes together with compiler settings and parallelism; they do not isolate an effect of the Rust language. Similar data-structure and scheduling optimizations are possible in C++. For example, the historical D2 legacy run improves from `112.14 s` in C++ to `1.26 s` in Rust with one thread (about `89×`), then to `0.93 s` with 32 threads (about `1.35×` additional speedup).

> **Scope and provenance:** MCScanX-rs is an independent implementation by Louis Grard, developed with AI assistance (Google Gemini; subsequent validation and corrections with OpenAI Codex), based on the algorithm and C++ source of [Wang et al.'s MCScanX](https://github.com/wyp1125/MCScanX). It is not an official upstream Rust release or a port of the entire MCScanX toolkit. General output equivalence has not been established; known differences and the validation scope are documented below.

## Capabilities and compatibility

| Capability | Implementation and validation status |
| :--- | :--- |
| Collinear blocks, forward/reverse orientation, intra/inter-species filtering | Implemented; synthetic Rust tests cover representative cases. Historical benchmarks cover larger pairwise runs, with differences from C++ documented below. |
| Pairwise `.collinearity` output (`-a`) | Implemented. Equal block counts do not establish equal block contents, scores or E-values. |
| Full mode: tandem pairs and progressive alignment HTML | Implemented. Existing Rust tests exercise full mode and a tandem pair; comprehensive agreement with upstream HTML and tandem outputs is not established. |
| `MCScanX_h` (predefined homology relationships) | Not implemented. |
| `duplicate_gene_classifier` | Not implemented. |
| Other upstream utilities (plots, Ka/Ks, gene-family analyses) | Not implemented. Use the original MCScanX toolkit where these are required. |

The [differential validation guide](validation/README.md) provides comparisons against pinned upstream versions and a Slurm workflow for cluster runs. A passing Rust test suite alone does not establish parity with upstream.

---

## Installation

Tested with Rust `1.91.1`; CI uses stable Rust. The minimum supported Rust version has not been verified. A platform linker is also required.

```bash
git clone https://github.com/EdeZi/MCScanX-rs.git
cd MCScanX-rs
cargo test
cargo build --release
./target/release/mcscanx-rs -h
```

---

## Usage

Input is the same prefix-based `.gff` and `.blast` pair used by the main MCScanX program. The supported options below follow its command-line conventions, with additional thread and legacy E-value controls. This does not imply complete behavioral compatibility with all upstream tools or inputs.

```bash
# Pairwise collinearity only (-a), 16 threads (recommended for large polyploid panels)
mcscanx-rs -a -t 16 /path/to/prefix

# Full mode (collinearity, HTML, and a tandem file when tandem pairs are found)
mcscanx-rs -t 16 /path/to/prefix
```

| Flag | Default | Meaning |
| :--- | :---: | :--- |
| `-k` | `50` | `MATCH_SCORE` |
| `-g` | `-1` | `GAP_PENALTY` |
| `-s` | `5` | `MATCH_SIZE` (minimum anchors per collinear block) |
| `-e` | `1e-5` | `E_VALUE` significance threshold |
| `-m` | `25` | `MAX_GAPS` maximum gene gaps allowed |
| `-w` | `5` | `OVERLAP_WINDOW` local collapse window (genes) |
| `-a` | `false` | Pairwise `.collinearity` output only (skip `.html`/`.tandem`) |
| `-b` | `0` | `0`: intra + inter-species, `1`: intra-species, `2`: inter-species |
| **`-t`** | auto CPUs | **Number of worker threads (new in MCScanX-rs)** |
| **`--legacy-evalue`** | `false` | **Use the older E-value calculation from before upstream PR #77; this does not guarantee identical outputs** |
| **`--stable-ties`** | `false` | **Use the stable candidate ordering of MCScanX-rs 0.1.0; default uses a fixed GNU reference profile** |

**E-value modes:** upstream [PR #77](https://github.com/wyp1125/MCScanX/pull/77) (December 2024, commit `8028209`) corrected comparisons between gene indices and base-pair coordinates in `dagchainer.cc`. MCScanX-rs uses the corrected coordinate calculation by default. `--legacy-evalue` selects the older calculation for comparison with older implementations. Neither mode guarantees identical chains, numeric values or files for every input.

**Candidate ordering:** version `0.2.0-rc.1` replaces the previous stable sort with an explicit permutation matching the tested GNU libstdc++ sorting profile. The C++ standard does not prescribe tie order, so this targets a defined reference implementation rather than every possible C++ build. Use `--stable-ties` to replay the old Rust ordering, combined with `--legacy-evalue` if the original run used that option. The [validation guide](validation/README.md#candidate-order-diagnostics) explains the independent controls.

New differential runs use these explicit upstream references:

| Rust mode | Pinned upstream comparison target |
| :--- | :--- |
| Default (corrected coordinate calculation) | [`0956cb8f900c152e2be8ba3196829e50ab454b94`](https://github.com/wyp1125/MCScanX/commit/0956cb8f900c152e2be8ba3196829e50ab454b94) |
| `--legacy-evalue` | [`94745c45bbb5cbde2c8b37aeaaf53df319f066f1`](https://github.com/wyp1125/MCScanX/commit/94745c45bbb5cbde2c8b37aeaaf53df319f066f1), the parent of the PR #77 fix |

These are reproducible validation targets, not provenance claims for the historical cluster benchmark binary. Its exact upstream commit and C++ compilation flags were not recorded in the published benchmark summary.

---

## Historical benchmarks and validation limits

The original benchmark compared MCScanX-rs with the cluster's `MCScanX/2` installation (CIRAD HPC, Intel Xeon node, `32` CPU / `32 GB` allocation) on three real *Saccharinae* datasets of increasing ploidy and scale. The original measurements, table and figures are retained unchanged; see [`benchmarks/run_benchmarks.slurm`](benchmarks/run_benchmarks.slurm) and [`benchmarks/results/benchmark_summary.tsv`](benchmarks/results/benchmark_summary.tsv).

**Read the table and figure as a frozen historical record.** In D3, “still running”, “running” and `> 21.7 h` describe the observation recorded when the benchmark was prepared, not the current state of Slurm job `12973674`. No completed C++ D3 result is provided. The `> 2 160×` and `> 2 120×` values are elapsed-time lower bounds from that observation; D3 output agreement and final peak memory are unverified. Percentages in the table compare totals, not block-by-block identity. The figure inherits these limitations.

![MCScanX-rs vs MCScanX benchmark](benchmarks/benchmark_comparison.svg)

### Original runtime, memory and count table

| Dataset | Genes | BLAST hits | Tool (threads) | Wall time | Peak RAM (`MaxRSS`) | Blocks | Collinear genes | Speedup / RAM |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | :--- |
| **D1 — 2 diploids** (*S. bicolor* + *E. rufipilus*) | `64 852` | `240 241` | `MCScanX` (1t) | `1.47 s` | `53.6 MB` | `252` | `35 655` | Ref. |
| | | | `MCScanX-rs` (1t / 8t / 32t) | **`0.10 s` / `0.09 s` / `0.09 s`** | **`21.3 MB`** | `226` *(PR #77)* | `35 501` | **`16×` faster** / `2.5×` less RAM |
| | | | `MCScanX-rs --legacy-evalue` (1t / 8t / 32t) | **`0.10 s` / `0.08 s` / `0.08 s`** | **`21.0 MB`** | **`252` (`100 %`)** | **`35 655` (`100 %`)** | **`18×` faster** / `2.6×` less RAM |
| **D2 — 4 genomes** (`Sb + Ruf + Mfl + Np-X`, up to 4×) | `253 681` | `2 171 032` | `MCScanX` (1t) | `112.14 s` | `433.6 MB` | `12 439` | `171 193` | Ref. |
| | | | `MCScanX-rs` (1t / 8t / 32t) | **`1.20 s` / `0.93 s` / `0.92 s`** | **`113.4 MB`** | `11 970` *(PR #77)* | `170 755` | **`122×` faster** / `3.8×` less RAM |
| | | | `MCScanX-rs --legacy-evalue` (1t / 8t / 32t) | **`1.26 s` / `0.95 s` / `0.93 s`** | **`113.4 MB`** | **`12 439` (`100 %`)** | **`171 192` (`99.999 %`)** | **`121×` faster** / `3.8×` less RAM |
| **D3 — 11 polyploids** (*Saccharinae*, up to 12× R570, `489 386` chr pairs) | `1 529 926` | `66 152 872` | `MCScanX` (1t, Slurm `12973674`) | **`> 21.7 h`** *(still running)* | **`19.85 GB`** | *running* | *running* | Ref. |
| | | | `MCScanX-rs` (1t / 8t / 32t) | **`57.46 s` / `39.55 s` / `36.21 s`** | **`2.18 GB`** | `249 684` *(PR #77)* | `1 234 097` | **`> 2 160×` faster** / **`9.1×` less RAM** |
| | | | `MCScanX-rs --legacy-evalue` (8t / 32t) | **`38.21 s` / `36.83 s`** | **`2.18 GB`** | `259 755` | `1 235 621` | **`> 2 120×` faster** / **`9.1×` less RAM** |

### What the published results establish

1. **Determinism within the recorded runs.** SHA-256 values match across `1`, `8` and `32` threads for default mode on D1, D2 and D3, and for legacy mode on D1 and D2. D3 legacy has matching `8`- and `32`-thread results; a one-thread legacy run is not present in the summary. These observations concern Rust output across thread counts, not equivalence to C++ or every possible input.
2. **Similar counts, with known differences.** Legacy D1 reports `252 / 252` blocks and `35 655 / 35 655` collinear genes, but its Rust and C++ SHA-256 values differ. Legacy D2 reports `12 439 / 12 439` blocks and `171 192 / 171 193` collinear genes, also with different SHA-256 values. Matching totals do not prove that the same anchors form the same blocks.
3. **Historical tie handling differed.** Version 0.1.0 used a stable candidate sort; the corresponding GNU C++ `std::sort` does not preserve equal-key order. Version `0.2.0-rc.1` corrects this difference for the tested GNU profile. Competing-chain tests demonstrate its effect on synthetic inputs; the real-data effect still needs the diagnostic cluster run.
4. **Default and legacy calculations must be compared separately.** The upstream coordinate correction can change significance filtering and block counts. A comparison of Rust default mode against a historical C++ binary using the older calculation does not isolate implementation differences.

Before claiming output parity, compare block contents and orientation, ordered anchor pairs, scores and E-values, as well as tandem and HTML output in full mode. The [validation guide](validation/README.md) describes the pinned differential runner and the Slurm preparation for longer cluster runs. Keep new validation outputs separate from the historical benchmark files. Record both compiler versions and optimization flags when measuring speed; the historical data do not establish how the C++ binary was optimized.

### Pinned, optimized C++ comparison (2026-12-05)

The [subsequent cluster campaign](validation/results/cluster-12991354.md) tested version 0.1.0 against pinned C++ sources compiled with `-O3`, with three repetitions. Rust was deterministic in all 90 thread/repetition comparisons. Real outputs differed in 4 blocks on D1 and 109/111 blocks on D2 (modern/legacy), despite equal block counts. On D2, median Rust timings were about **19× faster with one thread** and **22–25× faster with eight threads**. These measurements concern the preceding version and differing outputs; corrected-version timings and compatibility are pending.

---

## Citation

If you use MCScanX-rs in a publication, please cite the original MCScanX paper and identify this implementation with its version or commit and repository URL. Machine-readable software citation metadata is provided in [`CITATION.cff`](CITATION.cff).

- **Original algorithm:** Wang Y., Tang H., DeBarry J. D., Tan X., Li J., Wang X., Lee T.-h., Jin H., Marler B., Guo H., Kissinger J. C., Paterson A. H. (2012). *MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity.* **Nucleic Acids Research**, 40(7):e49. [doi:10.1093/nar/gkr1293](https://doi.org/10.1093/nar/gkr1293).
- **Original source code:** [wyp1125/MCScanX](https://github.com/wyp1125/MCScanX); include the relevant pinned commit when reporting a comparison.
- **MCScanX-rs implementation:** Grard L. (2026). *MCScanX-rs: multithreaded Rust reimplementation of the MCScanX collinearity engine*, version 0.2.0-rc.1. [EdeZi/MCScanX-rs](https://github.com/EdeZi/MCScanX-rs). Cite the actual version or commit used in your analysis.

---

## License

Released under the **BSD 2-Clause License** (see [`LICENSE`](LICENSE)), preserving the upstream BSD 2-Clause license of `wyp1125/MCScanX`.
