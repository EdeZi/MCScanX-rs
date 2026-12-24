# How chromosome-pair count affects runtime

[Measured times](scaling-0.3.0.tsv) · [Build details and hashes](scaling-0.3.0.json) · [Linux run](https://github.com/EdeZi/MCScanX-rs/actions/runs/51598804205) · [Generator](../scale.py)

## Fixed input volume

Every synthetic input contains two genomes, **196,608 genes, 196,608 distinct matches and 393,216 BLAST rows**. Each gene has exactly two partners. Each pair of chromosomes contains one uninterrupted chain, alternating between forward and reverse orientation. GFF and BLAST sizes are fixed at 7,471,104 and 22,806,528 bytes respectively.

| Chromosomes per genome | Chromosome pairs | Anchors per block | C++ (s) | Rust 1 (s) | Rust 4 (s) | C++ / Rust 1 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 64 | 3,072 | 1.455 | 0.600 | 0.455 | 2.43× |
| 32 | 1,024 | 192 | 2.020 | 0.335 | 0.310 | 6.03× |
| 128 | 16,384 | 12 | 15.250 | 0.320 | 0.320 | 47.66× |

Median wall times over six balanced rounds per configuration after a warm-up. Pairwise mode, modern reference [`0956cb8`](https://github.com/wyp1125/MCScanX/commit/0956cb8f900c152e2be8ba3196829e50ab454b94), GCC 15.2.0 with `-O3 -std=c++11` and rustc 1.100.1 in release mode. A single shared GitHub Actions runner reported four logical CPUs (AMD EPYC 7763). Each first C++ file was checked against every constructed block, score, strand and ordered anchor. The 42 Rust comparisons matched the reference files byte for byte, including warm-ups.

### What changes with scale?

For each eligible chromosome pair, [upstream `feed_dag`](https://github.com/wyp1125/MCScanX/blob/0956cb8f900c152e2be8ba3196829e50ab454b94/read_data.cc) loops over the complete match list. In the first row that loop visits about 12.6 million entries. In the last it visits about 3.22 billion. [Rust groups matches by pair](../../src/io.rs) before chaining. Each worker can then read just its assigned groups.

The number of pairs, number of blocks and chain lengths change together. This experiment illustrates sensitivity to the distribution of hits. It cannot isolate a single cost, predict the speedup on a particular genome or assess the biological accuracy of the algorithm. The 47.66× result belongs to this constructed case.

### Repeat on Linux

With [both C++ references built](../../BENCHMARKS.md#reproduce-the-comparison), run from the project root using a fresh output directory.

```bash
python3 validation/run_public.py --synthetic-scaling --benchmark \
  --rust target/release/mcscanx-rs --references validation-references/public \
  --threads 4 --output validation-runs/scaling
```

## Large synthetic input

A separate profile has **1,530,200 genes, 66,640,000 BLAST rows and 490,000 pairs**. The design has 700 chromosomes per genome, with 1,093 genes per chromosome and 68 anchors per pair. Its simple chains are unlike the competing matches in the 11-genome dataset. The generated inputs contain no project sequences or identifiers. Allow at least 7 GB free for inputs and one output.

A [separate Linux run](https://github.com/EdeZi/MCScanX-rs/actions/runs/51598963977) verified **490,000 blocks and all 33,320,000 ordered anchors**, including gene IDs, strand and score. Rust produced identical files with 1 and 4 workers. GNU time recorded 56.13 s and 51.07 s, respectively, and 2.26 GiB peak RSS in both runs. These are single runs. The large profile checks the constructed answer and determinism only. No C++ speedup was measured on this input.

```bash
python3 validation/scale.py --side 700 --output validation-runs/large
target/release/mcscanx-rs validation-runs/large/scale700 -a -t 4
python3 validation/scale.py --side 700 --check validation-runs/large/scale700.collinearity
```
