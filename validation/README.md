# Differential validation

Compare MCScanX-rs with two pinned versions of the original C++ engine, and check Rust output across thread counts and repeated runs. This protocol tests selected behavior; it cannot establish compatibility with every input or with the whole MCScanX toolkit.

## References and builds

`build_references.sh` fetches unmodified sources from [wyp1125/MCScanX](https://github.com/wyp1125/MCScanX):

| Target | Commit | Rust mode |
| :--- | :--- | :--- |
| Modern | `0956cb8f900c152e2be8ba3196829e50ab454b94` | Default |
| Legacy, before the PR #77 fix | `94745c45bbb5cbde2c8b37aeaaf53df319f066f1` | `--legacy-evalue` |

Both C++ binaries are compiled with `-O3 -std=c++11`. Rust is built with `cargo build --release`. Compiler version, commands, binary hashes and source commits are recorded. These pins are new validation targets, not the undocumented provenance of the historical cluster C++ binary.

Requirements: Linux, Git, Bash, a C++ compiler, Rust with a platform linker, and Python 3.9 or later. No Python packages are needed. GNU `/usr/bin/time`, when present, records peak resident memory in KiB.

```bash
cargo test
cargo build --release
python3 -m unittest discover -s validation -p 'test_*.py' -v
bash validation/build_references.sh "$PWD/validation-references/local"
python3 validation/run_validation.py \
  --rust "$PWD/target/release/mcscanx-rs" \
  --cpp "$PWD/validation-references/local/modern/MCScanX" \
  --cpp-legacy "$PWD/validation-references/local/legacy/MCScanX" \
  --output "$PWD/validation-runs/local-core" \
  --suite core --threads 1,4 --repeat 2 --timeout 120
```

Reference and report directories must be new. For another campaign, choose new names. `--fetch-only` downloads sources without compiling; `--offline` verifies and builds those sources without network access. Neither mode overwrites an existing reference binary.

## What is compared

The core suite generates forward and reverse blocks, intra-species and self comparisons, a short internal gap, reciprocal hits and tandem hits. It exercises pairwise and full modes, intra/inter-species filtering and a non-default parameter combination. `--suite stress` adds competing equal-score anchors to expose tie-breaking differences. These fixtures are intentionally small; they do not cover every edge case.

For each mode and repetition, the runner executes the matching C++ binary and Rust with the requested thread counts (always including one thread). Rust results are also compared with the first single-thread run of the same mode and variant. Each execution uses a separate directory and a short relative input prefix, avoiding the upstream fixed-size filename buffer.

The comparator checks:

- Required headers, parameter values, gene statistics, declared block sizes and valid finite numbers.
- The multiset of blocks: chromosome pair, orientation and ordered gene pairs. Duplicate blocks remain significant. Block numbering and the order of whole blocks may differ.
- Scores, block E-values and anchor E-values, with relative tolerance `1e-9` and absolute tolerance zero. Tiny nonzero E-values are not treated as zero.
- In full mode, tandem pairs including multiplicity and file presence, plus the HTML file set and contents. Only whitespace between HTML tags is normalized; gene names and cell contents remain significant.
- Exact output hashes separately. Rust must produce byte-identical output across the tested thread counts and repetitions.

Exit status is **0** for equivalence within these checks, **1** for differences, or **2** for execution, input or comparison errors. `--report-only` permits upstream differences while still failing on errors or Rust nondeterminism; it does not change `summary.passed` to true. The default commands and Slurm job are strict.

## Reports and real datasets

Each output directory contains `report.json`, `timings.tsv`, per-comparison JSON reports, and per-execution logs and outputs under `runs/`. The report records input and binary SHA-256 values, source state, environment, commands, timings and peak memory where available. Input hashes are checked before and after the campaign. Existing input files are linked on Linux and are never intentionally edited.

Use `--input-prefix /path/to/data` for existing `data.gff` and `data.blast`. Real datasets default to pairwise mode; add `--full` to compare tandem and HTML output too. `--timeout` applies to each execution, not the entire campaign. Timings include process startup and I/O; cache state is uncontrolled. Repeated timings are provided without an automatic aggregate speedup claim.

The parser streams the source files, but retains parsed anchors and block signatures for comparison. Memory therefore grows with output size. Large D3 runs and full HTML comparisons should be scheduled separately after D1/D2, with suitable memory and time. Historical benchmark files and figures are not rewritten by this protocol.

## CIRAD Slurm: D1 and D2

The job requests 8 CPUs, 32 GB and 48 hours on `cpu-dedicated`, account `dedicated-cpu@cirad-normal`. It loads `io-local`, `GCC/14.3.0`, `Rust/1.91.1-GCCcore-14.3.0` and `Python/3.13.5-GCCcore-14.3.0`. Adapt the account and modules if your allocation differs.

From a network-enabled login node, prepare a separate checkout inside the existing project directory. This leaves the historical source tree and datasets in place:

```bash
base=/home/grardl/scratch_grardl/MCScanX-rs
repo="$base/repository"
git clone https://github.com/EdeZi/MCScanX-rs.git "$repo"
cd "$repo"
refs="$PWD/validation-references/$(date +%Y%m%d-%H%M%S)"
bash validation/build_references.sh --fetch-only "$refs"
sbatch validation/run_cluster.slurm "$refs" \
  "$base/benchmarks/data/D1_2dip_mcscanx" \
  "$base/benchmarks/data/D2_4gen_mcscanx"
```

If that checkout already exists, use `cd "$repo"` and `git pull --ff-only` instead of cloning again. Prepare a fresh reference directory for each submission. Compilation runs on the allocated compute node, offline. The job runs the core and equal-score suites, then D1 and D2, with three repetitions at 1 and 8 Rust threads and a two-hour limit per execution. It continues after a difference so that later datasets still produce reports.

Results are under `validation-runs/JOB_ID/`: `synthetic-core/`, `synthetic-ties/`, `dataset-1/` and `dataset-2/`. Check `exit-status.tsv` and each `report.json`; a Slurm failure with status 1 may mean a detected compatibility difference rather than a crash. Status 2 indicates an error that needs investigation. The standard Slurm output and error files are `validation-JOB_ID.out` and `validation-JOB_ID.err`.

## Continuous integration

GitHub Actions runs Rust tests, a release build, comparator unit tests, shell syntax checks, builds both pinned C++ references and runs the strict synthetic core comparison. Reports are uploaded as `compatibility-reports`, including when comparison fails. Larger real-data and equal-score stress runs remain explicit cluster checks. A green run describes the tested commit and fixtures only.

The [first differential CI run](https://github.com/EdeZi/MCScanX-rs/actions/runs/47514951611) on 2026-12-05 passed on commit `624f9d66e891d4a6324458c391b75e800385641d`: 60 executions, no execution or comparison errors, no upstream differences and no Rust byte nondeterminism across 1 and 4 threads, with two repetitions. The 5 existing Rust tests and 12 comparator tests also passed. D1/D2 and the equal-score stress suite are not results of that run.
