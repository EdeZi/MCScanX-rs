# Validating the 1.1 companion programs

[Usage](../../USAGE.md#companion-programs-in-11-development) · [Classic engine results](../../BENCHMARKS.md) · [Upstream source](https://github.com/wyp1125/MCScanX/tree/0956cb8f900c152e2be8ba3196829e50ab454b94)

## Which reference should match?

The classifier is compared with the unmodified C++ `duplicate_gene_classifier`. Homology mode has **two C++ references**. In [read_homology.cc](https://github.com/wyp1125/MCScanX/blob/0956cb8f900c152e2be8ba3196829e50ab454b94/read_homology.cc), `feed_dag` fills gene ranks but leaves `x_mid` and `y_mid` unset. [The significance calculation](https://github.com/wyp1125/MCScanX/blob/0956cb8f900c152e2be8ba3196829e50ab454b94/dagchainer.cc) reads those positions. The classic BLAST reader already sets both fields.

[compare.py](compare.py) builds the original at `-O0` and `-O2` and a separate `-O2` control that sets only those two fields from the supplied positions. It checks Rust at one and four threads against the initialized control. The original is observed separately. A difference from the original is possible even with identical input, parameters and block scores. The observed original values may depend on the compiler or execution environment.

## Linux observations

[Reproducible CI run](https://github.com/EdeZi/MCScanX-rs/actions/runs/53008418364) · [Tested revision](https://github.com/EdeZi/MCScanX-rs/tree/dbddde1a725f56e12e0120e8122575de5beae770) · [Pinned inputs](https://github.com/wyp1125/MCScanX/tree/0956cb8f900c152e2be8ba3196829e50ab454b94/data)

| Test | Original C++ | Initialized C++ | Rust, 1 and 4 threads |
| --- | ---: | ---: | ---: |
| Six consecutive pairs, block E-value with `-e 1` | 2e−7 | 1.5e−4 | 1.5e−4 |
| Same pairs, blocks at the default 1e−5 | 1 | 0 | 0 |
| Four species, blocks | 7,004 | 5,498 | 5,498 |
| Four species, anchor rows | 107,907 | 97,204 | 97,204 |

The six pairs use ranks 1–6, scores of 100 and `-a -b 2 -c 2 -s 5`. Both gap limits (5 and 25) gave the same contrast. The four-species example uses `at_gm_pt_vv` and `-a -c 1`. Its complete Rust files matched the initialized control byte for byte. The counts measure agreement between programs. There is no independent biological truth set for these calls.

For Arabidopsis (`at.gff`, `at.blast`), Rust reproduced the original classifier's `.gene_type` at both `-n 1` and `-n 10`. Reversed chains, reciprocal scores, HTML and tandem files are exercised separately. No speedup for either new program is inferred from the [1.0 benchmarks](../../BENCHMARKS.md).

## Reproduce the checks on Linux

With Git, GCC, Rust, Python 3, R and data.table available, run from the project root.

```bash
cargo test --locked
cargo build --release --bins --locked
run=$(mktemp -d)
bash validation/v11/fetch.sh "$run" --cluster
python3 validation/v11/compare.py "$run/MCScanX" target/release "$run/check"
bash validation/v11/smoke.sh "$run"
```

See `check/build.json`, `check/report.json`, `summary.tsv` and `audit.json`. The miniature panel exercises the real [GENESPACE 1.3.1 serializer and parser](https://github.com/jtlovell/GENESPACE/blob/7561036be821e333c1dfb52461ccec7222e95582/R/run_mcscanx.R). It has one six-pair and two twelve-pair comparisons. The injected program receives the arguments constructed by R.

## Twelve-genome Slurm panel

The scripts use CIRAD partitions, accounts and modules. Adapt these site settings elsewhere. Start on a networked login node with the Rust dependencies cached for offline builds. Use a new run directory without whitespace on shared scratch. All results, including IDs and logs, stay there. Stage the source from a clean Git checkout.

```bash
bash validation/v11/submit.sh /scratch/new-run /path/panel.gff /path/panel.blast
```

The position file has four columns with one-based inclusive coordinates and unique IDs of the form `code__gene`. The pooled similarity search is a plain 12-column outfmt 6 file with exactly those IDs. This protocol expects 12 distinct alphanumeric codes. It excludes within-genome hits, preserves chromosome order by position with ID as a tiebreaker, and keeps the highest bit score per unordered gene pair.

1. `check` builds and runs the Linux controls. Independently, `split` verifies inputs, hashes them and splits hits into 66 unordered comparisons.
2. `rcheck` exercises the miniature panel with the cluster's R module before the array starts.
3. `pair` runs four tasks concurrently at most. Each task reserves four CPUs and 48 GiB and uses [pair.R](pair.R) with `blkSize=5` and `nGaps=25`. Each of four rounds rotates the order of upstream, initialized C++, Rust 1 and Rust 4. Timings cover just the engine subprocess after reading inputs for hashing. Peak RSS is recorded in KiB.
4. `audit` checks all tasks, including failed ones. Read `jobs.tsv`, `panel/inputs.json`, `check/report.json`, `summary.tsv` and `audit.json`. A partial table is diagnostic only. Require 66 passed comparisons and zero failures.

The audit checks identical input hashes and separates exact output files, the block vector read by R, and the set of gene pairs used by [synteny.R](https://github.com/jtlovell/GENESPACE/blob/7561036be821e333c1dfb52461ccec7222e95582/R/synteny.R). A changed E-value alone need not change the anchor set. The per-round differences are in `runs/<task>/membership.tsv`.

This panel deliberately reuses precomputed hits. It probes the GENESPACE interface under load, omitting OrthoFinder, orthogroup filtering, tandem selection and local refinement. It cannot measure total GENESPACE speed or establish an effect on final pangenes.

### Resume after an R preflight failure

If both `check` and `split` completed and the array has not started, resume from an updated checkout using a **new destination** on the same filesystem.

```bash
bash validation/v11/submit.sh --resume /scratch/previous-run /scratch/new-run
```

Keep the previous directory available. The new run links to its `check` and `panel`, verifies source, binary and inventory consistency, and submits only the R preflight, array and audit. The audit requires successful prerequisites and waits for the entire array, including failed tasks. Use the new directory for the optional full run.

On CIRAD, the R module can select an older system `libstdc++` than the one required by GCC 14.3. The worker resolves the compiler's library directory separately and prepends it to the search path only for the C++ child processes. If an engine fails, inspect the matching `smoke/runs/<task>/<round>-<engine>.log` or `runs/<task>/<round>-<engine>.log`.

## Optional complete GENESPACE run

After a successful panel audit, use matching per-genome `code.gff` and `code.protein.fa` files.

```bash
bash validation/v11/submit_full.sh /scratch/new-run /path/per_genome
```

The launcher downloads [Micromamba 2.10.0-1](https://github.com/mamba-org/micromamba-releases/releases/tag/2.10.0-1) for Linux x86-64, verifies its SHA-256 digest and creates a [run-specific environment](environment.txt) under scratch. The login node needs curl, Python 3 and access to GitHub and the package channels. The compute node uses the prepared environment offline. A newer launcher can reuse a successful panel directory. It submits its own worker script while retaining the original inputs, analysis scripts and binaries. Allow space for the environment and new all-vs-all searches. The separate job requests 16 CPUs and 256 GiB for up to seven days. It converts coordinates to BED4, runs OrthoFinder 2.5.5 and DIAMOND, then completes `run_genespace()`. The technical baseline uses `ploidy=1`, `useHOGs=FALSE`, `orthofinderInBlk=FALSE`. Revisit those choices before interpreting copy number or homeology.

On each real broad pass (`-m 25`), [replay.py](replay.py) compares both C++ versions and Rust on the same input. Rust supplies the output read by R. Subsequent local calls use one Rust thread per process. See `gs-environment.txt`, `full/calls/`, `full/audit.json` and `full/finished.rds`. The pipeline includes diagnostic replays, so elapsed job time includes their overhead. This single run does not compare final pangenes from two independent pipelines.

GitHub Actions also supports a small end-to-end software test via the `[genespace]` commit marker. [miniature.py](miniature.py) creates artificial peptides for that purpose. No private panel inputs are committed.
