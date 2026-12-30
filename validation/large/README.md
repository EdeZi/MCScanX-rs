# Reproduce the 11-assembly wheat benchmark

[Results](../../BENCHMARKS.md#large-datasets) · [Raw timings](../results/rc1-1.0.0.tsv) · [Candidate hashes](../results/rc1-1.0.0.json) · [Source files](wheat-sources.json)

Use this recipe to rebuild the public input and compare the MCScanX-rs 1.0.0 candidate against [MCScanX C++ `0956cb8`](https://github.com/wyp1125/MCScanX/tree/0956cb8f900c152e2be8ba3196829e50ab454b94). See [sugarcane and relatives](grass-panel.md) for the other panel’s source annotations, filters and input hashes.

The candidate comparison took about **4½ hours for four pairs** after preparing the input. For a smaller test, run the [four upstream examples](../../BENCHMARKS.md#reproduce-the-comparison).

## 1. Prepare the executables

Work from the repository root in a checkout containing this guide. Use a fresh working directory for data. Requirements are Linux, Bash, Git, Python 3.9+, GNU `/usr/bin/time`, G++, Rust with Cargo and [DIAMOND 2.1.13](https://github.com/bbuchfink/diamond/releases/tag/v2.1.13) on PATH. The archived runs used GCC 14.3.0 and rustc 1.91.1.

```bash
set -euo pipefail
mkdir -p validation-runs
work=$(mktemp -d "$PWD/validation-runs/wheat.XXXXXXXX")
scripts="$PWD/validation/large"
bash validation/build_references.sh "$work/references"
cargo build --release --locked --target-dir "$work/target"
diamond version
```

Run `python3 validation/check_rc1.py` to verify the [candidate source hashes](../results/rc1-sources.sha256). The script accounts for the change of Cargo version from `1.0.0` on the cluster to `1.0.0-rc.1` for distribution. The replay script checks the inputs and expected C++ output against the original 0.4.0 reference archive. The same input and output hashes were verified for the 1.0.0 candidate.

## 2. Prepare positions and similarity hits

The [source manifest](wheat-sources.json) pins eleven Ensembl Plants release 60 protein FASTA files (441 MB compressed) by URL and SHA-256. The scripts use only Python's standard library. The following loop runs one target at a time. The archived Slurm array ran up to three targets concurrently, with 16 CPUs each.

```bash
python3 "$scripts/wheat.py" fetch "$work/inputs"
python3 "$scripts/wheat.py" prep "$work/inputs"
for i in {0..10}; do
  python3 "$scripts/wheat.py" search "$work/inputs" --index "$i" --threads 16
done
python3 "$scripts/wheat.py" join "$work/inputs"
```

- **Selection.** Keep chromosomes 1–7 of subgenomes A, B and D. Remove terminal stop symbols and require at least 30 letters A–Z. Choose the longest protein per gene, breaking ties by ascending protein identifier. Use the coordinates in the selected FASTA header.
- **Identifiers.** Assign the assemblies the prefixes `wa` through `wk` in manifest order and append six digits to each prefix (e.g. `wa000001`). Retain these exact IDs when repeating the benchmark. Each `.ids` file maps the short ID to the original gene and protein. The script checks the [expected counts and SHA-256 hashes](wheat-expected.json) of the positions, proteins and ID maps.
- **Search.** Each target proteome receives queries from the other ten assemblies. The command uses `diamond blastp --fast --max-target-seqs 5 --evalue 1e-10 --outfmt 6 --block-size 1 --index-chunks 1`. The limit applies per target proteome. The join checks all 110 directions and concatenates target files in manifest order.

Expect **1,468,531 genes** in `wheat.gff` and **66,036,911 rows** in `wheat.blast`. Inspect `$work/inputs/wheat.json` for counts, commands and input digests. If the hits differ, compare the target digests with `hits_sha256_by_target` in the [archive](../results/large-0.4.0.json) before interpreting a timing difference.

## 3. Time the two programs

Use one CPU for this step. The [portable replay script](compare.py) runs four sequential pairs. C++ runs first in rounds 1 and 4. Each process receives the same files through symbolic links. GNU time measures elapsed seconds and peak resident memory in KiB.

```bash
python3 "$scripts/compare.py" \
  --cpp "$work/references/modern/MCScanX" \
  --rust "$work/target/release/mcscanx-rs" \
  --prefix "$work/inputs/wheat" --output "$work/timed"
```

The script verifies the two input digests, records the local executable hashes and checks that the files remain unchanged. After each pair it compares the complete outputs byte for byte and checks both digests against the archived result. Expect **209,713 blocks** and **14,197,895 anchor occurrences**. The first pair of output files, all logs and `timings.tsv` remain in `$work/timed`.

Compare the median time per executable across the four runs. Hardware, compiler versions and concurrent jobs can change the times. The archive describes [the original shared node and scheduling](../../BENCHMARKS.md#measurement-protocol). This portable script uses the same comparison order without requiring Slurm.

## Verify the archived numbers offline

Run `python3 validation/check_rc1.py` for the candidate. The [0.4.0 comparison](../../BENCHMARKS-0.4.0.md) has its own check, `python3 validation/plot_large.py --check`.
