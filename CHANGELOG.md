# Changelog

## 1.1.0 — in development

- Add [homology tables and duplicate gene classification](USAGE.md#companion-programs-in-11-development) with separate commands and opt-in compatibility names in test archives.
- Document and [test the significance calculation](validation/v11/README.md) against both the original homology reader and an initialized C++ control.
- Accept `--option=value` for long options that take a value. Allow chromosome names containing path separators when no HTML is written.

## 1.0.1 — 2026-12-31

- Match the C++ `.tandem` row order when one gene ID extends another with punctuation, as in `a` and `a!`. The pairs themselves are unchanged.
- Report a filename conflict if two chromosomes would write to the same HTML page, for example `AA1` and `aa1` on a case-insensitive filesystem. Use distinct names or `--no-html`.

Both changes affect optional outputs only. The collinearity engine is unchanged.

## 1.0.0 — 2026-12-31

[Version 1.0.0](https://github.com/EdeZi/MCScanX-rs/releases/tag/v1.0.0) of the MCScanX collinearity engine in Rust.

- Keep classic MCScanX options and output formats, with optional GFF3, BED and gzip inputs and tabular anchor output.
- Verify identical files in [32 comparisons on four public examples](BENCHMARKS.md#compatibility), including HTML and tandem output in full mode. Check [64 additional full-mode comparisons](validation/README.md#full-output-with-classic-options) with synthetic data.
- Publish [single-CPU benchmarks on two panels of 11 assemblies](BENCHMARKS.md#large-datasets). All eight paired runs produced byte-identical `.collinearity` files.

## 1.0.0-rc.1 (pre-release)

- Use Rust's standard hash table to retrieve gene indices from hit identifiers. Only the name lookup changes. Coordinates, hit scores, chaining, E-values and file formats retain the 0.4.0 rules.
- Test fixed-width gene names against the complete expected output, including reversed reciprocal hit rows and different thread counts.

## 0.4.0 — 2026-12-26

- Ship native archives for Linux x86-64 and ARM64, macOS Intel and Apple Silicon, and Windows x86-64. Both executables are checked after extraction.
- Verify [0.4.0 on the 11-genome input](validation/results/cluster-13468396.md) against both archived C++ output hashes, using one and eight workers.
- Read GFF3 and named BED intervals directly with explicit input paths and an output prefix. Stream gzip files, including concatenated members. The classic prefix and the standalone GFF3 converter remain available.
- Add `--threads`, `--no-html` (retain tandem pairs) and `--tsv` (ordered anchor occurrences). See [pipeline examples](USAGE.md#explicit-inputs-and-output-prefix).
- The first build now uses Cargo to fetch the locked pure-Rust gzip dependencies. Run `cargo fetch --locked` before an offline build.
- Compare [classic and compressed runs](validation/results/public-0.4.0.md) with archived outputs and test Windows builds. The chaining, tie ordering and E-value algorithms are unchanged.
- Complete the [0.2.1 comparison on 11 genomes](validation/results/cluster-13465876.md). Both pinned C++ outputs matched. The earlier cluster module remains a distinct reference.

## 0.3.0 — 2026-12-24

- Install a separate [GFF3 converter](USAGE.md#gff3-conversion) with explicit feature and ID selection, multiple species, optional BLAST coverage checks and no overwrites. The classic collinearity engine is unchanged.
- Verify gene and mRNA position extraction on [Ensembl Plants TAIR10](validation/results/gff3-0.3.0.md). Add [reproducible simulations](validation/results/scaling-0.3.0.md) with known blocks, including a large profile.
- Record the [CIRAD replication](validation/results/cluster-13465875.md) on 0.2.1. On two selected D3 pairs, Rust and the pinned builds match while the historical module differs. Full D3 compatibility remains open.

## 0.2.1 — 2026-12-24

- Match GNU C++ endpoint ordering for tied HTML tracks. Add public whole-file comparisons against both upstream revisions in pairwise and full modes.
- Add a [worked example](examples/tiny.expected), Cargo.lock, an installation check and a [reproducible benchmark](BENCHMARKS.md) with all measured times and peak memory.
- Use the C++ order of floating-point operations for path score addition. Reject ambiguous prefixes, out-of-range options, invalid positions, invalid E-values and records after an empty line. Escape HTML gene labels and reject unsafe chromosome paths.
- Add a staged CIRAD protocol for a fresh D1/D2 check, a focused historical diagnostic and full D3 comparisons against both pinned sources. Earlier cluster results retain their original version labels.

## 0.2.0 — 2026-12-06

- Promote the candidate-order correction after cluster job `12995787`: all 24 D1/D2 comparisons are byte-identical to pinned C++ references in both E-value modes, at 1 and 8 Rust threads with three repetitions.
- Preserve the Rust engine source from tested commit `3f69b48`. Update package/citation metadata, validation tooling and documentation.
- Publish all repeated D1/D2 timings, memory measurements, output hashes and a reproducible figure. Record the completed historical D3 C++ run separately.
- Add a tested runner and Slurm job that reuse completed C++ output for D3 comparisons without rerunning C++.
- Record corrected-engine D3 job `12996148`: deterministic Rust output and 12 successful executions, but 908 legacy block signatures differ from the historical C++ file. Do not extend the D1/D2 identity claim to D3. Add a focused chromosome-pair diagnostic against both pinned sources and the historical module.

## 0.2.0-rc.1

- Change the default ordering of tied chain candidates to a fixed GNU libstdc++ reference profile. This can change selected anchors and blocks; rerunning old analyses may change outputs.
- Add `--stable-ties` to reproduce the candidate ordering of 0.1.0. It is independent of `--legacy-evalue`, which controls the E-value calculation.
- Test complete candidate permutations, heap fallback, competing chains, thread determinism and both upstream E-value versions in CI. Modified stable-sort C++ binaries are diagnostic controls only; primary comparisons still use unmodified pinned references.
- Add a cluster campaign that tests D1/D2 against both controls and writes a diagnostic report. Publish the preceding 0.1.0 cluster results separately from historical benchmarks.

At this candidate stage the correction passed synthetic differential tests and D1/D2 validation was pending; it is now recorded under 0.2.0 above. No upstream auxiliary toolkit programs or universal output-equivalence claim are added.

## 0.1.0

Initial independent collinearity engine with chromosome-pair bucketing, integer gene indexing, multithreading, pairwise and full output, and modern/legacy E-value calculations. Subsequent differential validation found reproducible D1/D2 block differences; see [the recorded campaign](validation/results/cluster-12991354.md).
