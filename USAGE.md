# Using MCScanX-rs

[Quick start](README.md) · [Compatibility and measurements](BENCHMARKS.md)

## Installation options

### Prebuilt binaries

The [**1.0.0-rc.1 release candidate**](https://github.com/EdeZi/MCScanX-rs/releases/tag/v1.0.0-rc.1) includes both executables and a small example. For a previous analysis, download the matching version from the [release history](https://github.com/EdeZi/MCScanX-rs/releases).

Choose the archive matching the **machine that will run the analysis**. Linux servers commonly report `x86_64` or `aarch64` with `uname -m`. On macOS, `arm64` means Apple Silicon. Download [SHA256SUMS.txt](https://github.com/EdeZi/MCScanX-rs/releases/download/v1.0.0-rc.1/SHA256SUMS.txt) to check your archive.

| Platform | Download |
| --- | --- |
| Linux | [x86-64](https://github.com/EdeZi/MCScanX-rs/releases/download/v1.0.0-rc.1/MCScanX-rs-1.0.0-rc.1-linux-x86_64.tar.gz) · [ARM64](https://github.com/EdeZi/MCScanX-rs/releases/download/v1.0.0-rc.1/MCScanX-rs-1.0.0-rc.1-linux-aarch64.tar.gz) |
| macOS | [Apple Silicon](https://github.com/EdeZi/MCScanX-rs/releases/download/v1.0.0-rc.1/MCScanX-rs-1.0.0-rc.1-macos-aarch64.tar.gz) · [Intel](https://github.com/EdeZi/MCScanX-rs/releases/download/v1.0.0-rc.1/MCScanX-rs-1.0.0-rc.1-macos-x86_64.tar.gz) |
| Windows | [x86-64 ZIP](https://github.com/EdeZi/MCScanX-rs/releases/download/v1.0.0-rc.1/MCScanX-rs-1.0.0-rc.1-windows-x86_64.zip) |

For Linux x86-64, run the following in a fresh directory.

```bash
url=https://github.com/EdeZi/MCScanX-rs/releases/download/v1.0.0-rc.1
archive=MCScanX-rs-1.0.0-rc.1-linux-x86_64.tar.gz
curl -fLO "$url/$archive"
curl -fLO "$url/SHA256SUMS.txt"
grep -F "  $archive" SHA256SUMS.txt | sha256sum --check -
tar -xzf "$archive"
cd MCScanX-rs-1.0.0-rc.1-linux-x86_64
./bin/mcscanx-rs examples/tiny -a
diff -u examples/tiny.expected examples/tiny.collinearity
export PATH="$PWD/bin:$PATH"
```

On macOS, compare `shasum -a 256 ARCHIVE` with the checksum file. For Windows, use `Get-FileHash ARCHIVE` in PowerShell and extract the ZIP. Both commands are in the extracted `bin` directory. These builds do not carry a developer signature or Apple notarization. If your system requires signed binaries, use a local source build.

### Build from source

To install version 1.0.0-rc.1 from its Git tag, use Cargo.

```bash
cargo install --git https://github.com/EdeZi/MCScanX-rs.git --tag v1.0.0-rc.1 --locked
mcscanx-rs --version
```

For a specific commit, replace `--tag v1.0.0-rc.1` with `--rev COMMIT` and supply the full Git commit. For offline builds from a checkout, first populate the Cargo cache on a networked machine with the same shared Cargo home. The gzip decoder uses the pure Rust backend of flate2.

```bash
cargo fetch --locked  # once with network access
cargo test --locked --offline
cargo build --release --locked --offline
./target/release/mcscanx-rs examples/tiny -a
diff -u examples/tiny.expected examples/tiny.collinearity
```

If an installed command is missing from your shell, check that Cargo's binary directory (usually `$HOME/.cargo/bin`) is on `PATH`. Linux is the platform used for the C++ comparisons.

## Input files

In classic mode, use the same prefix for both tab-separated files. Do not include an extension on the command line. The [example positions](examples/tiny.gff) and [example hits](examples/tiny.blast) can be inspected directly.

**`genomes.gff`** is a simplified MCScanX position table. Supply chromosome, unique gene ID, start and end. The program orders genes using column 3, then the ID to resolve ties. For nine-column GFF3, [pass the annotation directly](#explicit-inputs-and-output-prefix) or [convert it](#gff3-conversion). The first two bytes of each chromosome name define the species for `-b`, so use distinct two-letter prefixes.

```text
aa1	aa01	1000	1700
bb1	bb01	1000	1700
```

**`genomes.blast`** uses standard BLAST tabular output (outfmt 6, 12 columns, no header). The engine reads the query ID, subject ID and E-value in columns 1, 2 and 11. IDs must match the position file. Self hits and pairs missing either gene are ignored. Repeated and reciprocal hits retain the lowest E-value.

```text
aa01	bb01	95	300	10	0	1	300	1	300	1e-50	500
```

Keep IDs free of whitespace and `&`. Supply nonnegative 32-bit positions, one record per line and no embedded blank lines. Full mode uses chromosome names as file names. Invalid numeric fields and malformed records can cause an error with the file and line number. Check ID overlap and the species prefixes if the run finds no blocks.

## Explicit inputs and output prefix

Choose either a classic positional prefix or three paths. The two forms use the same collinearity engine. The following example runs directly from a checkout.

```bash
mcscanx-rs --gff3 examples/tiny.gff3 --blast examples/tiny.blast \
  --out results/demo --threads 4 --no-html --tsv
diff -u examples/tiny.expected results/demo.collinearity
```

`--out` is a prefix. Its parent directories are created as needed. Explicit mode refuses to overwrite an existing requested output, including an HTML directory. Use a fresh prefix on each run. Either input can be `-` for an uncompressed stream on standard input. Supply at most one such stream.

| Position argument | Interpretation |
| :--- | :--- |
| `--gff positions.tsv` | MCScanX positions. A path ending in `.gff3` or `.gff3.gz` selects GFF3 instead. |
| `--gff3 annotation.gff` | Force GFF3 with any filename. Defaults to `--feature gene --id-attr ID`. |
| `--bed genes.bed.gz` | [BED4 or wider](https://samtools.github.io/hts-specs/BEDv1.pdf), tab separated. Column 4 must be a unique ID matching BLAST. Extra columns are ignored, including strand and BED12 blocks. |

BED intervals must be nonempty. The program adds one to the zero-based start and preserves the exclusive end as the inclusive one-based end. For example, BED `aa1 999 1700 aa01` corresponds to MCScanX `aa1 aa01 1000 1700`. Input coordinates must fit signed 32-bit integers. GFF3 and BED reject duplicate IDs and zero matched non-self hit rows. Partial ID coverage produces a warning. The classic table retains its original duplicate and unmatched-ID handling.

```bash
mcscanx-rs --gff annotation.gff3.gz --feature mRNA --strip-id-prefix transcript: \
  --blast similarities.tsv.gz --out results/transcripts -a --tsv

mcscanx-rs --bed genes.bed.gz --blast hits.blast.gz --out results/genes --no-html
```

The first command assumes transcript identifiers in the hits. It retains all selected transcripts. Choose the [feature and ID rule](#gff3-conversion) that match your search. Use the standalone converter to combine annotations and assign species codes.

### Gzip inputs

Files ending in `.gz` are read incrementally with the [multi-member gzip decoder](https://docs.rs/flate2/latest/flate2/bufread/struct.MultiGzDecoder.html). No decompressed copy is written. The engine still holds the gene index and deduplicated hits in memory. In classic mode, `genomes.gff` and `genomes.blast` each take priority over their `.gz` counterparts when both exist. In explicit mode pass the exact file names. Outputs are plain text.

## GFF3 conversion

`cargo install --path . --locked` installs the optional `mcscanx-gff3` converter alongside the original command. If you already have the four-column position table, skip conversion.

```bash
# From the repository root, using a fresh output prefix
cp examples/tiny.blast demo.blast
mcscanx-gff3 examples/tiny.gff3 --check-blast demo.blast -o demo.gff
mcscanx-rs demo -a
diff -u examples/tiny.expected demo.collinearity
```

For two annotations, assign different two-letter species codes. This prefixes chromosome names, leaving gene IDs unchanged so they can be matched against the BLAST file.

```bash
mcscanx-gff3 --species at plant-a.gff3 --species vv plant-b.gff3 \
  --check-blast genomes.blast -o genomes.gff
mcscanx-rs genomes -a -t 4
```

**Match the identifiers first.** A gene, its transcripts and its proteins may have different IDs. Inspect columns 1 and 2 of the BLAST file and attribute column 9 of the annotation before choosing the feature type.

| Annotation convention | Converter options |
| :--- | :--- |
| BLAST IDs match `gene` rows with `ID=AT1G01010` | Defaults (`--feature gene --id-attr ID`) |
| BLAST IDs match a unique `locus_tag` on gene rows | `--id-attr locus_tag` |
| Gene rows have `ID=gene:AT1G01010`, BLAST uses `AT1G01010` | `--strip-id-prefix gene:` |
| BLAST IDs are transcript IDs such as `AT1G01010.1` | `--feature mRNA --strip-id-prefix transcript:` if the attribute starts with that prefix |

All selected features are retained, including multiple transcripts of one gene. The converter never chooses a canonical transcript or infers protein-to-gene mappings. For one locus per gene, prepare a matching set of IDs first. One global feature type and ID rule apply to all inputs. Repeated IDs fail even across species. The same rule is unsuitable for split CDS or exon rows.

The converter reads plain or gzip-compressed [GFF3](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md) or standard input (`-`), preserves one-based inclusive coordinates and input order, decodes percent escapes and stops at `##FASTA`. Output uses chromosome, selected ID, start and end. The output path must be new. This is a position extractor with selected validation checks, not a general annotation validator.

`--check-blast` optionally reads the hits once and reports how many non-self rows have both IDs in the converted table. Partial overlap produces a warning. Zero overlap stops conversion. This checks identifier coverage only. It cannot prove a correct mapping or selection of isoforms.

For compressed Ensembl-style input, pass the file directly.

```bash
mcscanx-gff3 --species at annotation.gff3.gz --strip-id-prefix gene: -o at.gff
```

[Independent check on an Ensembl Plants annotation](validation/results/gff3-0.3.0.md)

## Output

| Command | Files |
| :--- | :--- |
| `mcscanx-rs genomes -a` | `genomes.collinearity` with parameters, statistics, blocks and ordered anchor pairs |
| `mcscanx-rs genomes` | The same pairwise file plus `genomes.html/` with one page per chromosome and `genomes.tandem` when tandem pairs are found |
| `mcscanx-rs genomes --no-html` | Pairwise output and tandems if present. Skip HTML layout and pages. |

Use a fresh output prefix for each analysis. In classic mode, repeating a prefix can overwrite files or leave older full-mode files in place. In a block header, `N` counts anchors and `plus` or `minus` gives the relative direction. Use `-t` to match a scheduler's CPU allocation.

### Anchor table

Add `--tsv` to any run for an additional `PREFIX.tsv`. Each row is an anchor occurrence in the same order as `.collinearity`, including repeated pairs. An empty result has just the header.

| Columns | Meaning |
| :--- | :--- |
| `block_id` | Zero-based alignment number |
| `chr1`, `gene1`, `pos1`, `chr2`, `gene2`, `pos2` | Chromosome, ID and input start on each side. Positions use column 3 unchanged for classic input and one-based starts for BED and GFF3. |
| `strand` | Relative block orientation, `+` or `-` |
| `block_score`, `block_evalue`, `hit_evalue` | The same printed values and precision as the classic file. The last column belongs to the individual hit. |

```r
anchors <- read.delim("results/demo.tsv", quote = "", comment.char = "", na.strings = character())
```

## Choosing a thread count

Start with `-t 1` when running many independent jobs. In a [separate comparison](BENCHMARKS.md#choosing-a-thread-count), four workers reduced median elapsed time by 14.4% on the sugarcane panel and 21.0% on wheat. For one large analysis, try `-t 4` on your inputs. On Slurm, set `-t "$SLURM_CPUS_PER_TASK"` if you want to use your full CPU allocation. Extra workers help most when several chromosome pairs have enough work to keep them busy. Reading the hits and writing the result also take time. In the [fixed-volume simulations](validation/results/scaling-0.3.0.md), four workers gave little additional benefit on the most fragmented case.

## Options

| Option | Default | Meaning |
| :--- | :--- | :--- |
| `-a` | off | Write only pairwise collinearity |
| `--no-html` | off | Skip HTML but keep tandems. With `-a`, no tandems are produced. |
| `--tsv` | off | Add the [anchor table](#anchor-table) |
| `-t`, `--threads` | available CPUs | Maximum worker threads |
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

Louis Grard started this project to reduce the time required for large comparative genomics analyses. He identified the use case, supplied project inputs, set the compatibility goal and ran the cluster experiments. The method and original C++ implementation come from [Wang et al.](https://doi.org/10.1093/nar/gkr1293) and [wyp1125/MCScanX](https://github.com/wyp1125/MCScanX). This project is independent. See the [original BSD notice](LICENSES/MCScanX.txt) and the [project license](LICENSE).

Generative AI contributed substantially to the software. Google Gemini generated the initial Rust implementation. OpenAI Codex helped compare it with the original source, write and revise code, build the test harness and converter, run comparisons, and prepare the documentation. The [validation reports](BENCHMARKS.md) describe what was verified. Agreement with the C++ program does not establish that the biological interpretation of any particular block is correct.

When reporting a discrepancy, include both versions, compiler, full commands and a small shareable input if available. [Open an issue](https://github.com/EdeZi/MCScanX-rs/issues).
