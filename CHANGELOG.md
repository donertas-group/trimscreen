# donertas-group/trimscreen: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [date]

Initial release of donertas-group/trimscreen, created with the [nf-core](https://nf-co.re/) template. Parts of the pipeline are based on [nf-core/ampliseq](https://github.com/nf-core/ampliseq) and [nf-core/detaxizer](https://github.com/nf-core/detaxizer).

### `Added`

- Screening of trimming lengths for paired-end amplicon reads: pairs of forward and reverse lengths are chosen from the read length and the size of the marker gene, or from ranges set by the user.
- Analysis of each pair of lengths with DADA2, from quality filtering to taxonomic classification.
- Comparison of the runs, by default after rarefaction, and a score based on the reads kept and the diversity of genera, which is used to suggest the trimming lengths.
- HTML summary report that explains the suggested run with plots, and a short text report with the settings for nf-core/ampliseq.
- Optional removal of host sequences with BBDuk and BLAST (`enable_filter`).
- Optional primer removal with Cutadapt.
- Optional run with trimming lengths based on read quality (`add_quality_based_trimming`).
- Optional repeat of the suggested run on all samples, including controls (`rerun_best_run`).
- Option to screen on a subset of the samples (`subset_samples`), and to process the reads with fixed lengths or without trimming instead of screening (`skip_trim_screening`).
- Reference databases for 16S rRNA (SILVA, RDP, GTDB, SBDI-GTDB, Greengenes2), 18S rRNA (PR2), COI (COIDB) and nifH (zehr-nifH). Those for 18S rRNA, COI and nifH have not been tested with real data yet.

### `Dependencies`

| Tool     | Version |
| -------- | ------- |
| Nextflow | 24.04.2 |
| BBMap    | 39.10   |
| BLAST    | 2.15.0  |
| Cutadapt | 4.6     |
| DADA2    | 1.30.0  |
| FastQC   | 0.12.1  |
| MultiQC  | 1.27    |
| SeqKit   | 2.8.2   |

Nextflow 24.04.2 is the oldest version that can be used.
