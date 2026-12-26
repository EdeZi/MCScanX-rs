# Compatibility and benchmarks

[Quick start](README.md) · [Reproduce the comparison](#reproduce-the-comparison) · [Individual measurements](validation/results/public-0.2.1.tsv) · [Output hashes](validation/results/public-0.2.1.json)

## Current checks

- [MCScanX-rs 0.4.0](validation/results/public-0.4.0.md) covers the classic command, direct GFF3 and BED input, compressed files, tandem pairs and TSV coordinates.
- [CIRAD replication of 0.4.0](validation/results/cluster-13468396.md) matched both archived C++ hashes on the 11-genome dataset at 1 and 8 Rust threads. Modern Rust runs took 46.04 and 38.37 seconds. No C++ timing was collected in this replay.
- [Full 11-genome comparison](validation/results/cluster-13465876.md) on version 0.2.1 matched both pinned C++ references. The modern run took 29,221.18 s in C++ and 56.28 s in Rust on one CPU. These are single observations on project data. The repeated public measurements are more suitable for estimating typical performance.

## Public datasets · MCScanX-rs 0.2.1

**All 32 primary comparisons produced byte-identical files.** Each of the four [upstream datasets](https://github.com/wyp1125/MCScanX/tree/0956cb8f900c152e2be8ba3196829e50ab454b94/data) was tested with two E-value implementations, two output modes and two Rust thread counts (1 and 4). Each Rust run was compared with the corresponding unmodified MCScanX executable compiled from source.

| Prefix | Input | Genes | Blocks | Anchors | HTML files |
| :--- | :--- | ---: | ---: | ---: | ---: |
| `at` | Arabidopsis | 27,169 | 201 / 211 | 4,192 / 4,252 | 5 |
| `at_vv` | Arabidopsis and grapevine | 51,452 | 1,205 / 1,288 | 19,125 / 19,635 | 37 |
| `os_sb` | Rice and sorghum | 67,274 | 676 / 739 | 28,157 / 28,544 | 22 |
| `example` | Rice, sorghum and maize | 103,995 | 1,284 / 1,358 | 56,085 / 56,539 | 32 |

Blocks and anchor occurrences are shown as **modern / legacy**. HTML counts are per full run. The two datasets with Arabidopsis overlap, and the two grass datasets share species. These are four software examples, not four independent biological replicates.

- **Pairwise** checks the entire `.collinearity` file, including block and anchor order, gene IDs, scores, printed E-values and statistics.
- **Full** requires the same pairwise output, the same `.tandem` file and exactly the expected HTML pages, with matching SHA-256 digests for every file. An empty reference fails validation.
- **Modern** uses [`0956cb8`](https://github.com/wyp1125/MCScanX/commit/0956cb8f900c152e2be8ba3196829e50ab454b94). **Legacy** uses [`94745c4`](https://github.com/wyp1125/MCScanX/commit/94745c45bbb5cbde2c8b37aeaaf53df319f066f1), before the [coordinate correction](https://github.com/wyp1125/MCScanX/pull/77). The two modes are expected to differ from each other.

The [Linux run](https://github.com/EdeZi/MCScanX-rs/actions/runs/51593324244) also checked 96 Rust/C++ comparisons during the timed rounds. All matched. That gives **128 exact comparisons** over 192 executions, including the primary checks. Repetitions test stability on the same inputs.

## Pairwise performance

![Ratios of median wall times for the four examples and two E-value modes, with one and four Rust threads](validation/results/public-0.2.1.svg)

The table gives median elapsed seconds [minimum–maximum] and median peak resident memory in MiB. Memory columns follow the same order as the time columns.

| Prefix | Mode | C++ | Rust 1 thread | Rust 4 threads | Peak MiB (C++ / 1 / 4) |
| :--- | :--- | ---: | ---: | ---: | ---: |
| `at` | modern | 0.250 [0.24–0.26] | 0.070 [0.07–0.07] | 0.050 [0.05–0.05] | 21.4 / 14.1 / 14.1 |
| `at` | legacy | 0.245 [0.24–0.25] | 0.070 [0.07–0.08] | 0.050 [0.05–0.06] | 21.4 / 14.1 / 14.1 |
| `at_vv` | modern | 1.520 [1.48–1.57] | 0.240 [0.23–0.25] | 0.190 [0.17–0.21] | 72.7 / 27.7 / 27.7 |
| `at_vv` | legacy | 1.425 [1.34–1.47] | 0.230 [0.21–0.26] | 0.165 [0.16–0.19] | 72.8 / 27.7 / 27.7 |
| `os_sb` | modern | 1.580 [1.56–1.66] | 0.260 [0.25–0.29] | 0.215 [0.21–0.24] | 107.0 / 34.3 / 34.3 |
| `os_sb` | legacy | 1.495 [1.46–1.53] | 0.255 [0.25–0.29] | 0.205 [0.19–0.21] | 107.1 / 34.3 / 34.2 |
| `example` | modern | 2.320 [2.18–2.48] | 0.365 [0.34–0.40] | 0.305 [0.26–0.33] | 150.3 / 37.9 / 37.9 |
| `example` | legacy | 2.380 [2.27–2.43] | 0.385 [0.36–0.40] | 0.295 [0.27–0.32] | 150.4 / 37.9 / 37.9 |

**Measurement protocol.** [Engine commit `da7eb11`](https://github.com/EdeZi/MCScanX-rs/commit/da7eb11b58fc6fa58ec45b308d6469a2133d146e), 24 December 2026. A single GitHub Actions Linux x86-64 runner reported four logical CPUs (AMD EPYC 9V74). GCC 15.2.0 with `-O3 -std=c++11` and rustc 1.100.1 with the Cargo release profile. The C++ program uses one thread.

For each input and mode, one warm-up per executable configuration preceded six timed rounds using each ordering of C++, Rust 1 and Rust 4 once. GNU time measured each process including startup and file I/O. Input preparation, compilation, hashing and output comparison are outside the timed interval. Full-mode runs are correctness checks only. The graph divides the C++ median by each Rust median. The [plot script](validation/plot_public.py) checks the six execution orders and regenerates the figure from the TSV.

**Interpretation.** Grouping matches by chromosome pair avoids repeatedly scanning every match. Compact gene IDs reduce repeated string operations. Independent pairs can then run in parallel. The one-thread results show that parallelism alone cannot explain the gain. This comparison cannot isolate the effect of the programming language. The runner was shared, caches were uncontrolled and elapsed time was recorded to 0.01 s. The shortest runs are especially sensitive to that resolution. Results describe these inputs and builds.

## Reproduce the comparison

Use Linux with Git, Bash, G++, Rust, Python 3.9+ and GNU `/usr/bin/time`. From a checkout of MCScanX-rs, choose fresh reference and output directories. Both source revisions include the data needed for this comparison. The script uses the [same eight input files](validation/public_inputs.json) from the modern revision for both binaries.

```bash
cargo build --release --locked
bash validation/build_references.sh validation-references/public
python3 validation/run_public.py \
  --rust target/release/mcscanx-rs \
  --references validation-references/public \
  --output validation-runs/public --threads 4 --benchmark
```

Omit `--benchmark` for the 32 primary comparisons. Inspect `validation-runs/public/report.json` for commands, hashes, file checks and timings. In GitHub Actions, a manual run of **Rust CI** also requests the timed rounds. Ordinary pushes run the primary checks.

## Additional checks

| Question | Result |
| :--- | :--- |
| Does version 0.3.0 still match the public examples? | [All 32 primary checks passed](https://github.com/EdeZi/MCScanX-rs/actions/runs/51598313676). The converter is a separate executable. The classic engine source is unchanged from 0.2.1. |
| Does the comparison hold on another machine? | [CIRAD replication](validation/results/cluster-13465875.md) with GCC 14.3.0 and Rust 1.91.1. All 128 comparisons matched, including repeated rounds. Output hashes also agree with GitHub. |
| Why do some workloads benefit more? | [Controlled simulations](validation/results/scaling-0.3.0.md) keep gene and hit counts fixed. With 64, 1,024 and 16,384 chromosome pairs, the single-thread speedups were 2.43×, 6.03× and 47.66×. Chain length changes too. |
| Can I test a large input without project data? | [Generate 1,530,200 synthetic genes](validation/results/scaling-0.3.0.md#large-synthetic-input). Rust recovered all 490,000 planted blocks and 33,320,000 anchors in 56.13 s with 1 worker and 51.07 s with 4. One execution each, Rust only. |
| How was the GFF3 converter tested? | [Arabidopsis TAIR10](validation/results/gff3-0.3.0.md). The 27,655 gene and 48,359 mRNA rows matched independent extractions. |

## Other controls and limits

**Synthetic controls** exercise forward and inverted chains, overlapping self matches, reciprocal hits, species filters, gap parameters and competing ties. The [small example](examples/tiny.expected) has 12 known ordered anchors. A separate [tie-order test](validation/check_chain_ties.py) deliberately changes the C++ candidate sort to check whether the suite can detect a regression. These tests assess agreement and known constructions. They do not measure biological sensitivity or specificity.

**Earlier cluster observations** below concern version 0.2.0 and project inputs outside this repository. They are separate from the reproducible public benchmark above.

| Dataset | Evidence |
| :--- | :--- |
| D1 and D2 · 64,852 and 253,681 genes | [24 exact pairwise comparisons](validation/results/cluster-12995787.md) with the pinned sources, 1 and 8 Rust threads, three repetitions in both modes. |
| D3 · 1,529,926 genes, 11 genomes | [Deterministic Rust output](validation/results/cluster-12996148.md). Both legacy files contained 259,755 blocks, but 908 signatures differed on each side, with 336 missing and 330 extra anchor occurrences in Rust. The [historical C++ build](validation/results/cluster-12973674.md) has unknown source and flags. That historical binary is excluded from speedup estimates. |

A [0.2.1 diagnostic](validation/results/cluster-13465875.md) reproduced the historical differences on two selected pairs. Rust matched both pinned builds on each pair. The [full D3 comparison](validation/results/cluster-13465876.md) subsequently matched both pinned builds. See the [cluster protocol](validation/README.md#release-checks-on-cirad) and [archived benchmarks](validation/results/historical-benchmarks.md).
