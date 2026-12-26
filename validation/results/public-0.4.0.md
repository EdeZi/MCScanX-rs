# MCScanX-rs 0.4.0 · Public validation

[Inputs and protocol](../../BENCHMARKS.md) · [Run 38fc694](https://github.com/EdeZi/MCScanX-rs/actions/runs/51993492255) · [144 timings](public-0.4.0.tsv) · [Build and output hashes](public-0.4.0.json)

## Compatibility

**32/32 classic comparisons matched** the corresponding unmodified C++ programs byte for byte. Four upstream examples cover Arabidopsis, Arabidopsis and grapevine, rice and sorghum, and rice, sorghum and maize. Each was run in two E-value modes, with pairwise and full output, at 1 and 4 Rust threads. A further 96 comparisons during timed rounds matched. The 208 reference file hashes across the eight full sets match the [0.2.1 archive](public-0.2.1.json) also verified by the [0.3.0 CI](https://github.com/EdeZi/MCScanX-rs/actions/runs/51640394967).

The [pipeline test](../check_regression.py) used the same four inputs in both modes with four Rust workers. **32/32 additional runs matched** the archived outputs expected for each configuration. They also passed on a local Windows x86-64 build (rustc 1.91.1). Only the Linux classic runs were timed.

| Compressed inputs | Output checks per dataset and E-value mode |
| :--- | :--- |
| MCScanX positions and hits | All classic files |
| Same files with `--no-html --tsv` | Same blocks and tandem pairs, no HTML directory, TSV checked |
| GFF3 and hits with `--tsv` | All classic files and TSV checked |
| BED4 and hits with `--tsv` | All classic files and TSV checked |

Test GFF3 and BED4 rows were generated from the original position tables. They represent the same loci and are not independent biological datasets. The checker verified the gene IDs, coordinates, block order, relative orientation, score and printed E-values of **649,587 TSV rows** (216,529 anchor occurrences across eight input/mode combinations, written three ways). Some public hits contain IDs absent from the position tables. GFF3 and BED explicitly report these ignored rows. See also the [independent Ensembl extraction](gff3-0.3.0.md) for the standalone converter in 0.3.0.

## Pairwise performance

![Ratio of C++ to Rust median times for each dataset and E-value mode](public-0.4.0.svg)

Median wall time in seconds over six balanced rounds per configuration after a warm-up. Ratios divide the C++ median by the corresponding Rust median. The public examples share species. Timing repetitions do not add independent datasets.

| Example | Mode | C++ | Rust 1 | Rust 4 | C++ / Rust 1 | C++ / Rust 4 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| `at` | modern | 0.275 | 0.080 | 0.060 | 3.44× | 4.58× |
| `at` | legacy | 0.260 | 0.080 | 0.060 | 3.25× | 4.33× |
| `at_vv` | modern | 1.630 | 0.250 | 0.200 | 6.52× | 8.15× |
| `at_vv` | legacy | 1.570 | 0.255 | 0.200 | 6.16× | 7.85× |
| `os_sb` | modern | 1.825 | 0.300 | 0.235 | 6.08× | 7.77× |
| `os_sb` | legacy | 1.755 | 0.300 | 0.235 | 5.85× | 7.47× |
| `example` | modern | 2.560 | 0.395 | 0.310 | 6.48× | 8.26× |
| `example` | legacy | 2.435 | 0.390 | 0.310 | 6.24× | 7.85× |

The Linux x86-64 GitHub Actions runner reported four logical CPUs (AMD EPYC 7763). GCC 15.2.0 used `-O3 -std=c++11` and rustc 1.101.0 used the Cargo release profile. GNU time measured each process including file I/O with 0.01 s resolution. Shared runner load and cache state were uncontrolled. The [earlier campaign](../../BENCHMARKS.md) ran on a different machine. These runs cannot establish a change in speed between Rust releases.

## Reproduction

Follow the [reference build instructions](../../BENCHMARKS.md#reproduce-the-comparison) and run `validation/run_public.py` with `--benchmark` for the timings. Then run the compressed checks from the same checkout with a fresh output directory.

```bash
python3 validation/check_regression.py --rust target/release/mcscanx-rs \
  --public-data validation-references/public/modern/source/data \
  --output validation-runs/pipeline --threads 4
python3 validation/plot_public.py --version 0.4.0
```

The [11-genome timings](cluster-13465876.md) are separate, single-run measurements of 0.2.1 on project data. They are excluded from this table.
