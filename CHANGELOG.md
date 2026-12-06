# Changelog

## 0.2.0-rc.1

- Change the default ordering of tied chain candidates to a fixed GNU libstdc++ reference profile. This can change selected anchors and blocks; rerunning old analyses may change outputs.
- Add `--stable-ties` to reproduce the candidate ordering of 0.1.0. It is independent of `--legacy-evalue`, which controls the E-value calculation.
- Test complete candidate permutations, heap fallback, competing chains, thread determinism and both upstream E-value versions in CI. Modified stable-sort C++ binaries are diagnostic controls only; primary comparisons still use unmodified pinned references.
- Add a cluster campaign that tests D1/D2 against both controls and writes a diagnostic report. Publish the preceding 0.1.0 cluster results separately from historical benchmarks.

This is a release candidate: the correction passes synthetic differential tests, but D1/D2 validation of the corrected version is pending. It does not add the upstream auxiliary toolkit programs or establish universal output equivalence.

## 0.1.0

Initial independent collinearity engine with chromosome-pair bucketing, integer gene indexing, multithreading, pairwise and full output, and modern/legacy E-value calculations. Subsequent differential validation found reproducible D1/D2 block differences; see [the recorded campaign](validation/results/cluster-12991354.md).
