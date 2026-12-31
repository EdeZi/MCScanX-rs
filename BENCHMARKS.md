# MCScanX-rs 1.0.0 benchmarks

[Quick start](README.md) · [Raw timings](validation/results/rc1-1.0.0.tsv) · [Results and hashes](validation/results/rc1-1.0.0.json) · [Rebuild the wheat panel](validation/large/README.md) · [0.4.0 archive](BENCHMARKS-0.4.0.md)

## Large datasets

On one CPU, the median time to detect collinear blocks fell from **9 h 37 min 19 s to 1 min 08 s** for sugarcane and relatives, and from **1 h 06 min 46 s to 1 min 04 s** for wheat. All **eight paired comparisons** produced byte-identical `.collinearity` files, including block order, scores and E-values.

<picture>
  <source media="(max-width: 640px)" srcset="validation/results/large-1.0.0-compact.svg">
  <img src="validation/results/large-1.0.0.svg" alt="Sugarcane and relatives, 510.75-fold speedup and median peak memory down from 15.21 to 2.17 GiB. Wheat, 62.74-fold speedup and memory down from 11.86 to 2.43 GiB.">
</picture>

**Figure 1.** Each point shows the median of four runs. Time is on a logarithmic scale with the observed range and rounded speedup. The [full figure](validation/results/large-1.0.0.svg) also shows median peak resident memory on a linear scale. Each dataset contains 11 assemblies.

| Dataset | MCScanX C++ (s) | MCScanX-rs (s) | Speedup | Peak memory, C++ → Rust (GiB) |
| :--- | ---: | ---: | ---: | ---: |
| Sugarcane and relatives | 34,638.975 (31,888.40–37,447.71) | 67.820 (63.19–70.87) | **510.75×** | 15.21 → 2.17 |
| Wheat | 4,005.670 (3,796.55–4,054.71) | 63.845 (62.06–67.05) | **62.74×** | 11.86 → 2.43 |

### Inputs and results

| Dataset | Gene positions | Similarity hits | Blocks | Anchor occurrences |
| :--- | ---: | ---: | ---: | ---: |
| [Sugarcane and relatives](validation/large/grass-panel.md) | 1,529,926 | 66,152,872 | 249,685 | 18,231,222 |
| [Wheat](validation/large/README.md) | 1,468,531 | 66,036,911 | 209,713 | 14,197,895 |

The wheat data can be rebuilt from [public sources](validation/large/README.md). For sugarcane and relatives we provide the [assembly list, annotation choices, filters](validation/large/grass-panel.md) and [input hashes](validation/results/rc1-1.0.0.json). The prepared project files are not distributed.

**Why do the gains differ?** Similar gene counts can hide very different numbers of chromosome and scaffold pairs. In these inputs, 151,195 pairs reach the five-match threshold for sugarcane and relatives, versus 24,255 for wheat. C++ scans the match list for each eligible pair. Rust groups matches by pair while reading the input. The [operation counts](validation/large/structure.md) explain one source of extra work. They do not predict the full runtime.

### Measurement protocol

We compared [MCScanX C++](https://github.com/wyp1125/MCScanX/tree/0956cb8f900c152e2be8ba3196829e50ab454b94) and MCScanX-rs in pairwise mode (`-a`, modern E-values). The [37 files recorded at build time](validation/results/rc1-sources.sha256), including the Rust sources and both Cargo files, match version 1.0.0. The `rc1` filenames identify the verification campaign. The cluster executable was built with version string `1.0.0`.

Each dataset ran in its own one-CPU allocation on a shared AMD EPYC 9654 node under Linux with GCC 14.3.0 and rustc 1.91.1. Programs ran sequentially, with C++ first in rounds 1 and 4 and Rust first in rounds 2 and 3. GNU time measured elapsed seconds and peak resident memory from input reading through output writing. Similarity searches and validation were outside the timed interval. We checked the binary and input hashes, compared output bytes directly and checked each output against an archived C++ SHA-256 digest.

Times in parentheses span the four runs. Speedups divide the C++ median by the Rust median before rounding. Repeated runs measure technical variability on each fixed input. Hit selection, compiler, hardware and system load can affect the results. This experiment compares implementations and does not isolate a language effect.

## Smaller datasets

On the [four public MCScanX examples](validation/public_inputs.json), MCScanX-rs was **3.57–6.19× faster with one thread** and **5.00–8.08× faster with four** in pairwise mode with modern E-values. With one thread, the difference between medians was 0.18–2.02 seconds per run, compared with over an hour on wheat.

![Speedups at one and four threads for the four public examples in both E-value modes](validation/results/public-1.0.0-rc.1.svg)

**Figure 2.** Each point divides the C++ median by the Rust median over six timed runs. The panels use the same scale. Modern and legacy refer to the [two E-value calculations](USAGE.md#options).

The [GitHub Actions run](https://github.com/EdeZi/MCScanX-rs/actions/runs/52856136049) used the same Rust sources with the package version `1.0.0-rc.1` on a separate Linux runner with four logical CPUs. For each example and C++ revision, we warmed up each program, then ran all six orders of C++, Rust with one thread and Rust with four threads. We divided the C++ median by each Rust median. The [144 timings](validation/results/public-1.0.0-rc.1.tsv) and [build details and hashes](validation/results/public-1.0.0-rc.1.json) include both E-value modes.

## Choosing a thread count

We timed the same Rust binary separately with one and four threads on another node. Each row summarizes four balanced pairs in a four-CPU allocation. All eight file comparisons were byte-identical.

| Panel | One thread | Four threads | Time saved |
| :--- | ---: | ---: | ---: |
| 11 sugarcane and related assemblies | 45.015 s | 38.515 s | 14.4% |
| 11 wheat assemblies | 59.525 s | 47.05 s | 21.0% |

These medians belong to a separate experiment. Use the one-CPU table above for the C++ comparison.

## Compatibility

The [four public examples](validation/public_inputs.json) cover two [versions of the C++ engine](validation/build_stable_references.py), pairwise and full output, and one and four Rust threads. In all **32 primary comparisons**, each expected file had the same SHA-256 digest. The full runs also check HTML and tandem outputs. A separate set of **32 format checks** covers compressed inputs, GFF3, BED and suppression of HTML. The tests verify tabular anchors against the classic output. Another [64 full-mode comparisons](validation/README.md#full-output-with-classic-options) check synthetic inputs under eight option profiles, including cases with no blocks.

The checks establish agreement for these inputs and modes. See [compatibility details](USAGE.md#what-stays-the-same) for behavior with other inputs and filesystems. The [original toolkit](https://github.com/wyp1125/MCScanX) also includes programs outside this project's scope. These tests do not measure biological accuracy.

## Reproduce the comparison

Start from the [1.0.0 source](https://github.com/EdeZi/MCScanX-rs/tree/v1.0.0) so that the source hashes match the benchmark. In a fresh directory, run the following.

```bash
git clone --depth 1 --branch v1.0.0 https://github.com/EdeZi/MCScanX-rs.git
cd MCScanX-rs
```

Follow the [wheat protocol](validation/large/README.md) to prepare the public inputs. For a smaller comparison on Linux with Git, Bash, G++, Rust, Python 3.9+ and GNU time, run the following from the source directory.

```bash
cargo build --release --locked --bins
bash validation/build_references.sh validation-references/public
python3 validation/run_public.py \
  --rust target/release/mcscanx-rs \
  --references validation-references/public \
  --output validation-runs/public --threads 4 --benchmark
```

Omit `--benchmark` for the primary checks alone. To verify the source manifest, the large-dataset timings and the figures from a 1.0.0 checkout without downloading the genomes, run the following commands.

```bash
python3 validation/check_rc1.py
python3 validation/plot_1_0.py --check
```

Omit `--check` to regenerate the SVGs.

## Computing support

This work has been realized with the support of ISDM-MESO-Platform at the University of Montpellier.
