# MCScanX-rs benchmarks

[Quick start](README.md) · [Raw timings](validation/results/rc1-1.0.0.tsv) · [Results and hashes](validation/results/rc1-1.0.0.json) · [Rebuild the wheat panel](validation/large/README.md) · [0.4.0 archive](BENCHMARKS-0.4.0.md)

These measurements use the **1.0.0 release candidate**. The cluster build was labelled `1.0.0`. The pre-release uses the same Rust sources with the Cargo version set to `1.0.0-rc.1`. Each run starts with positions and precomputed similarity hits. The times cover detection and output, excluding the similarity search and subsequent checks.

## Large datasets

**11 wheat assemblies.** Both programs read 1,468,531 gene positions and 66,036,911 similarity hits. Across four paired runs on one CPU, median elapsed time fell from **1 h 06 min 46 s to 1 min 04 s**. Each pair produced byte-identical `.collinearity` files with 209,713 blocks and 14,197,895 anchor occurrences.

| Engine | Median time | Range | Median peak RAM |
| :--- | ---: | ---: | ---: |
| MCScanX C++ | 4,005.67 s | 3,796.55–4,054.71 s | 11.86 GiB |
| MCScanX-rs | 63.845 s | 62.06–67.05 s | 2.43 GiB |

The ratio of unrounded medians was **62.74×** on this input. The [wheat assemblies and preparation steps](validation/large/README.md) are public.

**11 sugarcane and related assemblies — In progress.** The single-CPU comparison with C++ is running. We will report the median after four verified pairs. The [panel](validation/large/grass-panel.md) uses published assemblies and project-specific inputs that are not distributed. The separate [thread comparison](#choosing-a-thread-count) is complete.

### Measurement protocol

We ran [MCScanX C++](https://github.com/wyp1125/MCScanX/tree/0956cb8f900c152e2be8ba3196829e50ab454b94) and the [candidate sources](validation/results/rc1-sources.sha256) in pairwise mode (`-a`, modern E-values). The C++ program ran first in rounds 1 and 4, Rust first in rounds 2 and 3. Each pair ran sequentially in the same one-CPU allocation on a shared AMD EPYC 9654 node under Linux. Compilers were GCC 14.3.0 and rustc 1.91.1. GNU time measured elapsed seconds and maximum resident memory for each process. We checked the binary and input hashes, compared output bytes directly and checked each output against an archived C++ SHA-256 digest.

The four paired runs measure technical variability on one fixed input. Identifiers, hit distributions, the number of chromosome pairs and machine load can all affect performance. This comparison does not isolate a language effect.

## Smaller datasets

On the [four public MCScanX examples](validation/public_inputs.json), MCScanX-rs was **3.57–6.19× faster with one thread** and **5.00–8.08× faster with four** in pairwise mode with modern E-values. With one thread, the difference between medians was 0.18–2.02 seconds per run, compared with over an hour on wheat.

[GitHub Actions](https://github.com/EdeZi/MCScanX-rs/actions/runs/52856136049) ran the same Rust sources as the large comparisons on a separate Linux runner with four logical CPUs. For each example and C++ revision, we warmed up each program, then ran all six orders of C++, Rust with one thread and Rust with four threads. We divided the C++ median by each Rust median. The [144 timings](validation/results/public-1.0.0-rc.1.tsv) and [build details and hashes](validation/results/public-1.0.0-rc.1.json) include both E-value modes.

## Choosing a thread count

We timed the same Rust binary separately with one and four threads on another node. Each row summarizes four balanced pairs in a four-CPU allocation. All eight file comparisons were byte-identical.

| Panel | One thread | Four threads | Time saved |
| :--- | ---: | ---: | ---: |
| 11 sugarcane and related assemblies | 45.015 s | 38.515 s | 14.4% |
| 11 wheat assemblies | 59.525 s | 47.05 s | 21.0% |

These medians belong to a separate experiment. Use the one-CPU table above for the C++ comparison.

## Compatibility

The [four public examples](validation/public_inputs.json) cover two [versions of the C++ engine](validation/build_stable_references.py), pairwise and full output, and one and four Rust threads. In all **32 primary comparisons**, each expected file had the same SHA-256 digest. The full runs also check HTML and tandem outputs. A separate set of **32 format checks** covers compressed inputs, GFF3, BED and suppression of HTML. The tests verify tabular anchors against the classic output. Another [64 full-mode comparisons](validation/README.md#full-output-with-classic-options) check synthetic inputs under eight option profiles, including cases with no blocks.

The checks establish agreement for these inputs and modes. The [original toolkit](https://github.com/wyp1125/MCScanX) also includes programs outside this project's scope. These tests do not measure biological accuracy.

## Reproduce the comparison

Follow the [wheat protocol](validation/large/README.md) to prepare the public inputs. For a smaller comparison on Linux with Git, Bash, G++, Rust, Python 3.9+ and GNU time, run the following from the source directory.

```bash
cargo build --release --locked --bins
bash validation/build_references.sh validation-references/public
python3 validation/run_public.py \
  --rust target/release/mcscanx-rs \
  --references validation-references/public \
  --output validation-runs/public --threads 4 --benchmark
```

Omit `--benchmark` for the primary checks alone. To check the saved measurements without downloading input data, run `python3 validation/check_rc1.py`.

## Computing support

This work has been realized with the support of ISDM-MESO-Platform at the University of Montpellier.
