# GFF3 conversion check · 0.3.0

A Windows release build of `mcscanx-gff3` (rustc 1.91.1) was tested with the [Ensembl Plants release 60 Arabidopsis thaliana TAIR10 annotation](https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-60/gff3/arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.60.gff3.gz). Input SHA-256 is `aa845e700335e44cfbccfaa233fe1d648bc0b9efa1f8cbfc8c5c5b5550a9eba7`.

| Feature | Prefix removed | Rows | SHA-256 of four-column table |
| :--- | :--- | ---: | :--- |
| gene | `gene:` | 27,655 | `4b8d2c2308e9a87a56d0645866ff3b33f1f3aaf143768dc9a270541854dc8bcc` |
| mRNA | `transcript:` | 48,359 | `4f72ab0fc6eb2636f17a0708abcf73250ea6c0268316f8b8be72f28db4cf4c7a` |

Both outputs matched an independent Python extraction byte for byte. It selected rows by column 3, read the literal ID from column 9, removed the indicated prefix, prepended `at_` to the sequence name and copied columns 4 and 5. This checks two extraction rules on this annotation. It does not choose representative transcripts or validate protein mappings.

From a checkout, download the source annotation and run the [standalone check](../check_ensembl.py).

```bash
cargo build --release --locked
curl -fLO https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-60/gff3/arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.60.gff3.gz
python3 validation/check_ensembl.py target/release/mcscanx-gff3 Arabidopsis_thaliana.TAIR10.60.gff3.gz
```
