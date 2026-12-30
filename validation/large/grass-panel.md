# Sugarcane and relatives

[Archived 0.4.0 results](../../BENCHMARKS-0.4.0.md#large-datasets) · [Input filenames](grass-sources.tsv) · [Selection counts](grass-counts.tsv) · [File hashes](../results/large-0.4.0.json)

The archived **0.4.0** comparison used 11 published assemblies, labelled D3 in the archived measurements. We harmonized existing annotations and retained one protein per locus. The timed step starts with **1,529,926 gene positions** and **66,152,872 precomputed similarity hits**.

## Which assemblies were used?

The last column counts loci retained for this benchmark. Source links identify the assembly, annotation release or associated study. The [file list](grass-sources.tsv) records the exact filenames used during preparation, including intermediate coordinate tables.

| ID | Assembly | Annotation or study | Loci |
| :--- | :--- | :--- | ---: |
| Sb | *Sorghum bicolor* | [Phytozome v5.1](https://phytozome-next.jgi.doe.gov/info/Sbicolor_v5_1) | 32,160 |
| R570 | Sugarcane hybrid R570 | [Phytozome v2.1](https://phytozome-next.jgi.doe.gov/info/SofficinarumxspontaneumR570_v2_1) · [Healey et al.](https://doi.org/10.1038/s41586-024-07231-4) | 194,591 |
| POJ | Sugarcane hybrid POJ2878 | [Wang et al.](https://doi.org/10.1038/s41586-026-10576-7) · [GCA_060231685.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_060231685.1/) | 397,643 |
| LAP | *Saccharum officinarum* LA Purple | [GWHHOJF00000000.1](https://ngdc.cncb.ac.cn/gwh/Assembly/111529/show) · [Zhu et al.](https://doi.org/10.1038/s41586-026-10863-3) | 304,494 |
| Npx | *Saccharum spontaneum* Np-X | [Np-X v2021](https://doi.org/10.1038/s41588-022-01084-1) · [GCA_022457205.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_022457205.1/) | 122,421 |
| Mfl | *Miscanthus floridulus* | [RefSeq GCF_019320115.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_019320115.1/) · RS 2024-07 | 66,408 |
| Msi | *Miscanthus sinensis* | [Phytozome v7.1](https://phytozome-next.jgi.doe.gov/info/Msinensis_v7_1) · [Mitros et al.](https://doi.org/10.1038/s41467-020-18923-6) | 67,760 |
| Mlu | *Miscanthus lutarioriparius* | Mlu_HiC · [Miao et al.](https://doi.org/10.1038/s41467-021-22738-4) | 68,328 |
| Ruf | *Erianthus rufipilus* Yunnan 2009-3 | [Erufi v20220328](https://doi.org/10.1038/s41477-023-01378-0) · [GWHBRAN00000000](https://ngdc.cncb.ac.cn/gwh/Assembly/30858/show) | 32,692 |
| Rok | *Erianthus rockii* YN83-224 | [YN83-224 v2024](https://doi.org/10.1016/j.xplc.2025.101464) | 63,281 |
| Tar | *Tripidium arundinaceum* Hainan92-105 | [GWHGGGG00000000.1](https://ngdc.cncb.ac.cn/gwh/Assembly/98824/show) · [Li et al.](https://doi.org/10.1038/s41467-026-74742-1) | 180,148 |
| | **Total** | | **1,529,926** |

## How were the inputs prepared?

1. **Match records.** Join transcript coordinates, proteins and coding sequences by identifier using each source's format. POJ and Msi used coordinate tables. Mfl used the 19 main chromosomes. For Mlu, translate the coding sequences with EMBOSS `transeq` 6.6.0 (`-frame 1 -table 0 -trim Y`). Normalize the Ruf identifier prefix from `Srufi.` to `Erufi.`.
2. **Select one model per locus.** Start with 1,796,762 matched records. Strip terminal stop symbols and exclude 712 proteins shorter than 30 amino acids and 123 with internal stops. Keep the longest remaining protein per locus, breaking ties by ascending transcript ID. This removes 266,001 additional isoforms. Prefix sequence names with `ID_` and transcript names with `ID__` using the IDs above.
3. **Compute hits.** Search the pooled proteins against the same database with DIAMOND 2.1.13. The limit of 200 targets applies to the pooled database. The result includes 1,522,039 self hits. The remaining 64,630,833 rows yield 33,614,298 distinct gene pairs after import.

```bash
diamond makedb --in all_11gen.protein.fa --db panel --threads 32
diamond blastp --query all_11gen.protein.fa --db panel --out all_11gen.blast \
  --sensitive --evalue 1e-10 --max-target-seqs 200 --id 70 \
  --query-cover 70 --subject-cover 70 --outfmt 6 \
  --block-size 2.0 --index-chunks 1 --threads 32
```

## What can be reproduced?

The [archive](../results/large-0.4.0.json) records SHA-256 digests for the exact `all_11gen.gff`, `all_11gen.blast` and output files under `datasets.D3`. The inputs match the [earlier validation](../results/cluster-13465876.json). The prepared files and intermediate coordinate tables are outside this repository. For a complete replay from public downloads, use the [wheat benchmark](README.md). Its search uses five targets per other assembly and excludes within-assembly comparisons. Both input preparation and assembly composition differ between the panels.
