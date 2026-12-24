# Using MCScanX-rs

[Quick start](README.md) · [Compatibility and measurements](BENCHMARKS.md)

## Installation options

Install the current GitHub version directly with Cargo.

```bash
cargo install --git https://github.com/EdeZi/MCScanX-rs.git --locked
mcscanx-rs --version
```

For reproducible work, add `--rev COMMIT` with the full Git commit. From a local checkout, the build also works offline with an installed Rust toolchain and platform linker.

```bash
cargo test --locked --offline
cargo build --release --locked --offline
./target/release/mcscanx-rs examples/tiny -a
diff -u examples/tiny.expected examples/tiny.collinearity
```

If an installed command is missing from your shell, check that Cargo's binary directory (usually `$HOME/.cargo/bin`) is on `PATH`. Linux is the platform used for the C++ comparisons.

## Input files

Use the same prefix for both tab-separated files. Do not include an extension on the command line. The [example positions](examples/tiny.gff) and [example hits](examples/tiny.blast) can be inspected directly.

**`genomes.gff`** is a simplified MCScanX position table. Supply chromosome, unique gene ID, start and end. The program orders genes using column 3, then the ID to resolve ties. Convert nine-column GFF3 annotations first. The first two bytes of each chromosome name define the species for `-b`, so use distinct two-letter prefixes.

```text
aa1	aa01	1000	1700
bb1	bb01	1000	1700
```

**`genomes.blast`** uses standard BLAST tabular output (outfmt 6, 12 columns, no header). The engine reads the query ID, subject ID and E-value in columns 1, 2 and 11. IDs must match the position file. Self hits and pairs missing either gene are ignored. Repeated and reciprocal hits retain the lowest E-value.

```text
aa01	bb01	95	300	10	0	1	300	1	300	1e-50	500
```

Keep IDs free of whitespace and `&`. Supply nonnegative 32-bit positions, one record per line and no embedded blank lines. Full mode uses chromosome names as file names. Invalid numeric fields and malformed records can cause an error with the file and line number. Check ID overlap and the species prefixes if the run finds no blocks.

## Output

| Command | Files |
| :--- | :--- |
| `mcscanx-rs genomes -a` | `genomes.collinearity` with parameters, statistics, blocks and ordered anchor pairs |
| `mcscanx-rs genomes` | The same pairwise file plus `genomes.html/` with one page per chromosome and `genomes.tandem` when tandem pairs are found |

Use a fresh output prefix for each analysis. Repeating a prefix can overwrite files or leave older full-mode files in place. In a block header, `N` counts anchors and `plus` or `minus` gives the relative direction. Use `-t` to match a scheduler's CPU allocation.

## Options

| Option | Default | Meaning |
| :--- | :--- | :--- |
| `-a` | off | Write only pairwise collinearity |
| `-t` | available CPUs | Maximum worker threads |
| `-b` | 0 | All pairs (0), within species (1) or between species (2) |
| `-k` | 50 | Match score |
| `-g` | −1 | Gap penalty |
| `-s` | 5 | Block score threshold in units of the match score |
| `-e` | 1e-5 | Require a block E-value below this threshold |
| `-m` | 25 | Maximum gap in genes |
| `-w` | 5 | Local match-collapse window in genes |
| `--legacy-evalue` | off | Use the calculation before upstream [PR #77](https://github.com/wyp1125/MCScanX/pull/77) |
| `--stable-ties` | off | Apply the chain candidate ordering of MCScanX-rs 0.1.0 |
| `-v`, `-h` | | Print version or help |

The default E-value calculation uses base-pair coordinates for the bounding box. The older calculation mixes gene indices and base-pair coordinates. `--legacy-evalue` selects that calculation independently of chain tie ordering. C++ does not specify the order of tied elements in `std::sort`. The Rust implementation follows the GNU libstdc++ ordering tested in the [validation suite](validation/README.md).

## Provenance

Louis Grard developed MCScanX-rs with AI assistance from Google Gemini and OpenAI Codex, based on the algorithm and C++ source of [Wang et al.](https://doi.org/10.1093/nar/gkr1293). This project is maintained independently of [wyp1125/MCScanX](https://github.com/wyp1125/MCScanX). The [license](LICENSE) retains upstream attribution.

When reporting a discrepancy, include both versions, compiler, full commands and a small shareable input if available. [Open an issue](https://github.com/EdeZi/MCScanX-rs/issues).
