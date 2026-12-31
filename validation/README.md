# Differential validation

For the 1.1 companion programs, see [homology, duplicate classes and GENESPACE](v11/README.md).

Compare MCScanX-rs with two pinned versions of the original C++ engine, and check Rust output across thread counts and repeated runs. This protocol tests selected behavior; it cannot establish compatibility with every input or with the whole MCScanX toolkit.

## Large datasets

The [1.0.0 results](../BENCHMARKS.md) and [0.4.0 archive](../BENCHMARKS-0.4.0.md) refer to different executables. The [wheat protocol](large/README.md) rebuilds the public panel from 11 assemblies and compares four paired runs. From the [v1.0.0 checkout](../BENCHMARKS.md#reproduce-the-comparison), run `python3 validation/check_rc1.py` and `python3 validation/plot_1_0.py --check`. For 0.4.0, use `python3 validation/plot_large.py --check` to verify the archived measurements and figures offline.

## Public checks

Start with the [public comparison and reproducible benchmark](../BENCHMARKS.md). The four input pairs are already present in the pinned modern source checkout. Their SHA-256 values are in [public_inputs.json](public_inputs.json). `run_public.py` requires the same output file names and bytes for every comparison. The semantic comparator below provides more detail when investigating differences.

The [0.4.0 regression tests](results/public-0.4.0.md) also compare archived file hashes and check every TSV anchor against both positions and classic output. See the [0.4.0 large-input results](../BENCHMARKS-0.4.0.md#large-datasets), [controlled scaling workloads](results/scaling-0.3.0.md), [GFF3 check](results/gff3-0.3.0.md) and [CIRAD replication](results/cluster-13468396.md).

### Full output with classic options

On Linux, [check_full_options.py](check_full_options.py) compares the complete file set and bytes for two synthetic fixtures, eight option profiles, two upstream revisions and one or four Rust threads. These tests cover species filters, non-default scores, zero gaps, tied anchors and runs with no reported blocks. They are separate from the four public examples and are not timing measurements.

```bash
python3 validation/check_full_options.py --rust target/release/mcscanx-rs \
  --references validation-references/public
```

## Release checks on CIRAD

[Results of the 0.4.0 replay](results/cluster-13468396.md)

The following commands are **project-specific**. Set `MCX_ROOT` to the project directory containing `repository/` if it differs from the default. These checks assume the two reference builds and earlier D3 report are still in place. Submit from the login node. Leave the checkout at the submitted commit until all jobs have completed.

```bash
cd "${MCX_ROOT:-$HOME/scratch_${USER}/MCScanX-rs}/repository"
git pull --ff-only
bash validation/submit_release.sh --recheck
```

The helper requires a clean checkout and runs `cargo fetch --locked` on the login node to fill the shared cache before the offline compute job. It stops before submission if the dependencies cannot be fetched.

**Recommended for a new build:** `--recheck` runs the six release checks and then compares D3 in both modes at 1 and 8 Rust threads against the archived C++ SHA-256 values from array 13465876. It verifies both input files before and after the runs. Require job success, six zero exit codes in `status.tsv` and `"passed": true` with four entries in `validation-runs/release-JOB_ID/d3-recheck/report.json`. This does not remeasure C++.

With no argument the helper runs the six release checks only. Use `--full` instead of `--recheck` only for fresh C++ executions.

1. `run_release.slurm` uses 8 CPUs and 32 GiB with a 48 h limit. It builds Rust offline, verifies the retained C++ binaries, measures all four public examples with 1 and 8 Rust workers and checks both pinned modes on D1/D2. A separate diagnostic isolates two historical D3 differences. Read `validation-runs/release-JOB_ID/status.tsv` and each subdirectory's `report.json`. All six checks must pass. Historical module differences are recorded even when the pinned builds match.
2. With `--full`, Slurm schedules a two-task array **only after success**. `run_d3_pinned.slurm` compares the full D3 data against the modern and legacy references separately. Each task requests 1 CPU, 64 GiB and a 168 h time limit, reuses the release binary, checks the original input hashes and runs Rust before starting C++. Outputs go to `validation-runs/d3-ARRAY_ID-modern/` and `validation-runs/d3-ARRAY_ID-legacy/`. A single run per program checks file identity. It cannot provide a repeated timing estimate.
3. `run_pinned.py` requires byte identity and records a semantic comparison for differing files. The 2021 module is a separate historical target. The full pinned results and the historical module discrepancy are recorded separately.

The other sections describe the standalone tools and earlier campaigns.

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

The core suite generates forward and reverse blocks, intra-species and self comparisons, a short internal gap, reciprocal hits and tandem hits. It exercises pairwise and full modes, intra/inter-species filtering and a non-default parameter combination. `--suite stress` adds equal-score anchors but did not distinguish 0.1.0 from C++ in the first cluster campaign. The separate `check_chain_ties.py` regression deliberately distinguishes their candidate ordering. These fixtures do not cover every edge case.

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

From a network-enabled login node, update the validation checkout inside the existing project directory. This leaves the historical source tree and datasets in place:

```bash
base="${MCX_ROOT:-$HOME/scratch_${USER}/MCScanX-rs}"
repo="$base/repository"
# First use only: git clone https://github.com/EdeZi/MCScanX-rs.git "$repo"
cd "$repo"
git pull --ff-only
refs="$PWD/validation-references/$(date +%Y%m%d-%H%M%S)"
bash validation/build_references.sh --fetch-only "$refs"
sbatch validation/run_cluster.slurm "$refs" \
  "$base/benchmarks/data/D1_2dip_mcscanx" \
  "$base/benchmarks/data/D2_4gen_mcscanx"
```

Prepare a fresh reference directory for each submission. Compilation runs on the allocated compute node, offline. The job runs the permutation and competing-chain checks, core and equal-score suites, then D1 and D2 in two configurations: default Rust against unmodified C++, and `--stable-ties` against the stable-sort C++ control. Each real-data configuration uses three repetitions at 1 and 8 Rust threads, with a two-hour limit per execution. It continues after a difference so that later datasets still produce reports.

Results are under `validation-runs/JOB_ID/`: `tie-order/`, `chain-ties/`, `synthetic-core/`, `synthetic-ties/`, `dataset-N/`, `dataset-N-stable-control/`, and `dataset-N-diagnosis.json`. The latter compares the C++ outputs across the single changed sort and reports whether both matched configurations pass. Check `exit-status.tsv` and each `report.json`; a Slurm failure with status 1 may mean a detected compatibility difference rather than a crash. Status 2 indicates an execution/input/comparison error in the runner. Setup errors stop the job. The standard logs are `validation-JOB_ID.out` and `validation-JOB_ID.err`.

## Candidate-order diagnostics

The original C++ comparator orders candidate chains by score and anti-diagonal position, without breaking remaining ties. Version 0.1.0 used a stable sort; GNU `std::sort` permutes those ties. Greedy extraction can then choose different competing anchors. The corrected default fixes the tested GNU profile explicitly in safe Rust (median-of-three introsort, threshold 16, heap fallback and insertion completion), without a runtime C++ dependency. [GNU libstdc++ implementation reference](https://gcc.gnu.org/onlinedocs/gcc-14.2.0/libstdc%2B%2B/api/a00428_source.html). C++ does not guarantee that another standard library or future version uses the same permutation.

Three independent checks are used:

1. `check_tie_sort.py` compares full candidate-ID permutations against the installed GNU C++ library: 480 arrays / 329,827 candidates for sorting and again for the heap path. Compiler and library versions are recorded; a mismatch fails.
2. `check_chain_ties.py` constructs forward/reverse chains sharing a trunk and competing for equal-score endpoints. Default Rust must match unmodified C++; old Rust ordering must match a C++ control using `stable_sort`; the old ordering must also differ from unmodified C++ on at least one case. Full output is checked on one fixture, and thread determinism on all fixtures.
3. D1/D2 are run against both matched configurations. `summarize_diagnostic.py` compares the original and modified C++ outputs, verifies input and binary provenance, and preserves failures. If both configurations agree with their respective C++ control while the C++ outputs differ, the single sort change explains an observed discrepancy on that input. If either configuration fails, remaining differences stay unresolved.

`build_stable_references.py` copies clean pinned sources into a new control directory and changes exactly one statement in `dagchainer.cc`: `sort (high.begin(), high.end(), Descending_Score);` becomes `stable_sort (...)`. It records the exact replacement and source hashes. These are explicitly **modified diagnostic controls**, not upstream releases; the primary compatibility test always uses unmodified C++.

`--stable-ties` affects candidate ordering only and can be combined with either E-value mode. No benchmark inputs, historical results or figures are edited by these scripts.

## Continuous integration

GitHub Actions runs Rust tests, a release build, comparator unit tests, shell syntax checks, candidate permutation tests, strict core comparisons and the discriminating competing-chain regression against both reference versions. It also exercises the diagnostic report on a generated input. Reports are uploaded as `compatibility-reports`, including when comparison fails. Real datasets remain explicit cluster checks. A green run describes the tested commit and fixtures only.

The [first differential CI run](https://github.com/EdeZi/MCScanX-rs/actions/runs/47514951611) on 2026-12-05 passed on commit `624f9d66e891d4a6324458c391b75e800385641d`: 60 executions, no execution or comparison errors, no upstream differences and no Rust byte nondeterminism across 1 and 4 threads, with two repetitions. The 5 existing Rust tests and 12 comparator tests also passed. D1/D2 and the equal-score stress suite are not results of that run.

The [candidate-order regression run](https://github.com/EdeZi/MCScanX-rs/actions/runs/47518994255) on commit `26346ecf1bc5dce3eb15db0ebee8e61d8fe5712f` passed all 960 permutation comparisons, 7 Rust tests, 12 comparator tests, the 60-execution core campaign and the 30-execution competing-chain regression. All 18 required comparisons passed; all 6 negative controls detected an old-order discrepancy. This establishes the correction's effect on those synthetic cases. The [preceding cluster campaign](results/cluster-12991354.md) concerns 0.1.0.

## Validated D1/D2 results

Cluster job `12995787` on 2026-12-06 tested clean commit `3f69b48` (0.2.0-rc.1). All 24 real-data comparisons are byte-identical to unmodified pinned C++, with no execution/comparison errors or Rust nondeterminism. Stable-sort controls confirm that the candidate-order change resolves the previously observed D1/D2 discrepancies. Version 0.2.0 retains that Rust engine source. [Full results](results/cluster-12995787.md) · [Hashes and every timing](results/cluster-12995787.json).

## D3: reuse the completed C++ output

Historical C++ job `12973674` completed in 45 h 10 min 34 s of Slurm wall time. It produced 259,755 blocks and 1,235,615 collinear genes. The corrected engine was tested in job `12996148`: 12 successful runs and deterministic output, but all six legacy comparisons differ from the historical C++ output (908 block signatures). [Corrected D3 results](results/cluster-12996148.md) · [Historical observation](results/cluster-12973674.md).

The following job reruns only Rust, in modern and legacy modes at 1 and 8 threads with three repetitions, and checks determinism. It compares legacy output against the completed historical C++ file. Modern output has no corresponding completed C++ reference in this job. Original inputs and C++ outputs are read only.

```bash
cd "${MCX_ROOT:-$HOME/scratch_${USER}/MCScanX-rs}/repository"
git pull --ff-only
sbatch validation/run_d3_existing.slurm
```

It requests 8 CPUs, 128 GiB and 48 hours. The generous memory allocation covers the existing semantic comparator on roughly 18 million anchor occurrences if files differ. Reference format and gene counts are validated once; byte-identical candidates use a bounded-memory file comparison. Repeated identical Rust outputs reuse the already computed comparison. Timings cover only each Rust execution, not comparison and hashing work.

Results are under `validation-runs/d3-JOB_ID/`, including `report.json`, `timings.tsv`, logs and outputs. A successful report establishes compatibility with this completed C++ file in the stated mode. Its source commit and compiler flags remain unknown; a fingerprint collected now is not proof of the binary used earlier. Original input hashes were not captured at C++ execution time, so present-day hashes are recorded without retroactive provenance claims. A modern/pinned-C++ D3 benchmark remains a separate experiment.

## D3: focused discrepancy diagnosis

The next step uses the existing failed comparison to select two divergent chromosome pairs, not all D3 pairs. Complete GFF gene ordering is preserved. BLAST rows are filtered by chromosome pair with reciprocal rows retained, without selecting anchors based on desired output. Source hashes are checked against the D3 report before and after extraction.

The job runs the historical module, pinned legacy/modern C++, and matching Rust modes on each selected input. Before attributing differences, it verifies that the historical-module and Rust results reproduce their respective selected blocks from the full D3 run. Only block numbering and subset header statistics are recomputed for the projected expected files. Failure to reproduce makes the diagnostic invalid. All differences remain in `report.json`; a diagnostic exit 0 means the isolation is valid and Rust matches pinned references on these selected pairs, not that whole-D3 historical identity has been obtained.

```bash
cd "${MCX_ROOT:-$HOME/scratch_${USER}/MCScanX-rs}/repository"
git pull --ff-only
sbatch validation/run_d3_pairs.slurm
```

The script uses the retained report `validation-runs/d3-12996148/report.json` and the previously built references `validation-references/20261206-112348/`; those paths are specific to this diagnosis. It requests 8 CPUs, 32 GiB and 48 hours, loads the recorded compiler/Rust/Python modules and writes `validation-runs/d3-pairs-JOB_ID/report.json`. No whole-D3 C++ calculation is relaunched. The source files and previous outputs are read only. The extractor and complete diagnostic path are exercised in CI on generated inputs; [the two real pairs have also been checked](results/cluster-13465875.md).
