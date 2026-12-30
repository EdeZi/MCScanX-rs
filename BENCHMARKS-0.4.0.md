# MCScanX-rs 0.4.0 benchmarks

[Quick start](README.md) · [16 individual timings](validation/results/large-0.4.0.tsv) · [Builds and SHA-256 hashes](validation/results/large-0.4.0.json) · [Reproduce the wheat benchmark](validation/large/README.md)

The results below apply to **0.4.0**. They predate the change to identifier lookup in the 1.0.0 candidate.

## Large datasets

On [11 assemblies of sugarcane and relatives](validation/large/grass-panel.md), the median time to find collinear blocks fell from **13 h 52 min to 1 min 18 s**. On 11 public wheat assemblies it fell from **2 h 39 min to 5 min 17 s**. Both programs used one thread. Timing starts with gene coordinates and precomputed hits, so it excludes the similarity search.

<picture>
  <source media="(max-width: 640px)" srcset="validation/results/large-0.4.0-compact.svg">
  <img src="validation/results/large-0.4.0-runtime.svg" alt="Median time on one thread fell from 13 h 52 min to 1 min 18 s on 11 assemblies of sugarcane and relatives (641×) and from 2 h 39 min to 5 min 17 s on 11 public wheat assemblies (30×).">
</picture>

Points mark medians on a logarithmic time axis. Whiskers span the fastest and slowest of four runs. Labels give the ratio of the C++ median to the Rust median, calculated before rounding. The table reports seconds.

| Dataset | MCScanX C++ (s) | MCScanX-rs (s) | Speedup |
| :--- | ---: | ---: | ---: |
| Sugarcane and relatives | 49,926.37 (42,260.79–51,793.53) | 77.855 (59.61–84.30) | **641.27×** |
| Wheat | 9,529.14 (8,097.75–12,858.31) | 317.47 (295.85–344.94) | **30.02×** |

## Did the files match?

**Yes, in all eight pairs.** The checker compared each complete `.collinearity` file byte for byte, including block order, scores, E-values and statistics. All eight executions on each dataset produced one SHA-256 digest. The sugarcane panel output also matched its [archived C++ digest](validation/results/cluster-13465876.json).

| Dataset | Genes | Blocks | Anchor occurrences | Inputs |
| :--- | ---: | ---: | ---: | :--- |
| Sugarcane and relatives (D3) | 1,529,926 | 249,685 | 18,231,222 | [11 assemblies and sources](validation/large/grass-panel.md) |
| Wheat | 1,468,531 | 209,713 | 14,197,895 | [11 public assemblies](validation/large/wheat-sources.json) |

For **sugarcane and relatives**, we harmonized existing annotations and selected one protein per locus. A pooled all-against-all DIAMOND search returned 66,152,872 rows, including matches within assemblies. The [preparation notes](validation/large/grass-panel.md) list the sources, filters and counts. We provide checksums for the prepared files, which are outside this repository.

The **wheat** panel contains 11 assemblies of one species, *Triticum aestivum*. The [preparation script](validation/large/wheat.py) selects one protein per locus on 231 chromosomes from Ensembl Plants release 60. DIAMOND 2.1.13 returned 66,036,911 alignment rows across 110 directed comparisons between assemblies.

## Memory

Median peak resident memory fell from **15.21 to 2.17 GiB** on sugarcane and relatives and from **11.86 to 2.43 GiB** on wheat. These are per-process measurements during block detection.

<picture>
  <source media="(max-width: 640px)" srcset="validation/results/large-0.4.0-memory_compact.svg">
  <img src="validation/results/large-0.4.0-memory.svg" alt="Median peak RSS in GiB. Sugarcane and relatives, 15.21 in C++ and 2.17 in Rust. Wheat, 11.86 in C++ and 2.43 in Rust.">
</picture>

## How to interpret the gains

The C++ reference [scans all imported matches](https://github.com/wyp1125/MCScanX/blob/0956cb8f900c152e2be8ba3196829e50ab454b94/read_data.cc#L254-L282) for every [eligible sequence pair](https://github.com/wyp1125/MCScanX/blob/0956cb8f900c152e2be8ba3196829e50ab454b94/mcscan.cc#L142-L148). [MCScanX-rs](src/io.rs) groups the matches once. The sugarcane panel has 151,195 eligible pairs compared with 24,255 on wheat. That gives [4.74 times as many iterations](validation/large/structure.md) of this specific C++ loop, even though the panels have similar gene counts. [Controlled simulations](validation/results/scaling-0.3.0.md) vary the number of pairs at fixed gene and hit counts.

Sequence fragmentation, gene identifiers and DIAMOND settings also differ. These results apply to the measured inputs and builds. They cannot isolate the effect of ploidy or programming language. Byte agreement tests compatibility with the reference. Biological accuracy requires a separate evaluation.

### Measurement protocol

- **Software.** [MCScanX `0956cb8`](https://github.com/wyp1125/MCScanX/commit/0956cb8f900c152e2be8ba3196829e50ab454b94) compiled with GCC 14.3.0 and `-O3 -std=c++11`. [MCScanX-rs `6126713`](https://github.com/EdeZi/MCScanX-rs/commit/6126713c7f9eb009dd1bdd812f67d59a2545c8a4) compiled with rustc 1.91.1 in release mode. The Rust sources, Cargo manifest and lockfile match [v0.4.0](https://github.com/EdeZi/MCScanX-rs/tree/v0.4.0).
- **Commands.** `MCScanX -a case` and `mcscanx-rs case -a -t 1` use the modern E-value calculation and produce pairwise output only. GNU time measured elapsed time and peak RSS, including startup, reading and writing. Compilation, preparation, hashing and file comparisons took place outside the timed interval.
- **Schedule.** Linux, AMD EPYC 9654, 27–28 December 2026. Each pair ran sequentially in one CPU allocation, with C++ first in rounds 1 and 4 and Rust first in rounds 2 and 3. The four D3 pairs ran concurrently. The wheat pairs ran one after another on the same node while D3 was running. Shared load and cache state could affect timings. There was no separate warm-up.

## Other compatibility checks

| Test | Result |
| :--- | :--- |
| [Four upstream examples](validation/results/public-0.4.0.md) | 32/32 primary comparisons and 96/96 timed comparisons matched. On these smaller examples, modern pairwise speedups were 3.44–6.52× at one thread and 4.58–8.26× at four. |
| [Second Linux system](validation/results/cluster-13468396.md) | The same 128 comparisons matched with 1 and 8 Rust workers. Separate D3 runs matched both archived E-value modes at both thread counts. |
| [Gzip, GFF3, BED and TSV](validation/results/public-0.4.0.md#compatibility) | 32/32 additional runs matched the expected outputs. The checker verified 649,587 TSV rows. |

The primary checks use [modern](https://github.com/wyp1125/MCScanX/commit/0956cb8f900c152e2be8ba3196829e50ab454b94) and [legacy](https://github.com/wyp1125/MCScanX/commit/94745c45bbb5cbde2c8b37aeaaf53df319f066f1) C++ revisions. Full mode checks the tandem file and the complete set of HTML pages in addition to the pairwise file. Repeated runs test stability on the same inputs.

## Reproduce the comparison

**For the fully reproducible panel**, follow the [wheat protocol](validation/large/README.md). To verify the archived measurements and both figures locally, run `python3 validation/plot_large.py --check`. Omit `--check` to regenerate the SVGs.

**For a quick check**, use the four [upstream examples](validation/public_inputs.json). From a fresh checkout on Linux with Git, Bash, G++, Rust, Python 3.9+ and GNU time, run these commands.

```bash
cargo build --release --locked
bash validation/build_references.sh validation-references/public
python3 validation/run_public.py \
  --rust target/release/mcscanx-rs \
  --references validation-references/public \
  --output validation-runs/public --threads 4 --benchmark
```

Omit `--benchmark` for the 32 primary comparisons alone. Inspect `validation-runs/public/report.json` for commands, results and checksums. The [small-example report](validation/results/public-0.4.0.md#reproduction) also covers compressed inputs.

## Computing support

This work has been realized with the support of ISDM-MESO-Platform at the University of Montpellier.
