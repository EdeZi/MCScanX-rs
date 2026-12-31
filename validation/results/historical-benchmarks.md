# Historical benchmark record (MCScanX-rs 0.1.0)

This archived section predates the candidate-order correction. The D3 C++ job has now completed: see [its final observation](cluster-12973674.md). For corrected-engine measurements, use [D1/D2 validation](cluster-12995787.md).


The original benchmark compared MCScanX-rs with the cluster's `MCScanX/2` installation (CIRAD HPC, Intel Xeon node, `32` CPU / `32 GB` allocation) on three real *Saccharinae* datasets of increasing ploidy and scale. The original measurements, table and figures are retained unchanged; see [`archive/v0.1.0/run_benchmarks.slurm`](../archive/v0.1.0/run_benchmarks.slurm) and [`archive/v0.1.0/results/benchmark_summary.tsv`](../archive/v0.1.0/results/benchmark_summary.tsv).

**Read the table and figure as a frozen historical record.** In D3, “still running”, “running” and `> 21.7 h` describe the observation recorded when the benchmark was prepared, not the current state of Slurm job `12973674`. No completed C++ D3 result is provided. The `> 2 160×` and `> 2 120×` values are elapsed-time lower bounds from that observation; D3 output agreement and final peak memory are unverified. Percentages in the table compare totals, not block-by-block identity. The figure inherits these limitations.

![MCScanX-rs vs MCScanX benchmark](../archive/v0.1.0/benchmark_comparison.svg)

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

Before claiming output parity, compare block contents and orientation, ordered anchor pairs, scores and E-values, as well as tandem and HTML output in full mode. The [validation guide](../README.md) describes the pinned differential runner and the Slurm preparation for longer cluster runs. Keep new validation outputs separate from the historical benchmark files. Record both compiler versions and optimization flags when measuring speed; the historical data do not establish how the C++ binary was optimized.

### Pinned, optimized C++ comparison (2026-12-05)

The [subsequent cluster campaign](../results/cluster-12991354.md) tested version 0.1.0 against pinned C++ sources compiled with `-O3`, with three repetitions. Rust was deterministic in all 90 thread/repetition comparisons. Real outputs differed in 4 blocks on D1 and 109/111 blocks on D2 (modern/legacy), despite equal block counts. On D2, median Rust timings were about **19× faster with one thread** and **22–25× faster with eight threads**. These measurements concern the preceding version and differing outputs; corrected-version timings and compatibility are pending.

