# donertas-group/trimscreen: Output

This page lists the files written by the pipeline. All paths are relative to the results directory given with `--outdir`.

## Where to start

1. `summary_report/summary_report.html`: which trimming lengths are suggested, and why, with plots.
2. `compare_runs/report.txt`: the same suggestion as a short text, with the settings to copy into nf-core/ampliseq.
3. `multiqc/multiqc_report.html`: quality of the reads.

A _run_ is the analysis of your samples with one pair of trimming lengths. Its name contains both lengths: in `run_235215`, forward reads are cut to 235 bases and reverse reads to 215 bases.

## Overview

| Folder                                                                                                 | Content                                    | Written                                                         |
| ------------------------------------------------------------------------------------------------------ | ------------------------------------------ | --------------------------------------------------------------- |
| [`summary_report/`](#summary-report)                                                                   | Report that explains the suggested run     | Unless `skip_summary_report` or `skip_run_comparison` is true   |
| [`compare_runs/`](#run-comparison)                                                                     | Suggested run, scores and summary tables   | Unless `skip_run_comparison` is true                            |
| [`runs/`](#results-of-each-run)                                                                        | ASV tables and taxonomy of each run        | If `publish_all_runs` is true                                   |
| [`best_run/`](#suggested-run-on-all-samples)                                                           | Suggested run, repeated on all samples     | If `rerun_best_run` is true                                     |
| [`multiqc/`, `fastqc/`, `cutadapt/`](#read-quality-and-primer-removal)                                 | Read quality and primer removal            | Unless `skip_multiqc`, `skip_fastqc` or `skip_cutadapt` is true |
| [`filter/`, `downstream_samplesheets/`](#host-removal)                                                 | Reads without host sequences               | If `enable_filter` is true                                      |
| [`generate_params/`, `dada2_general/`, `input/`, `pipeline_info/`](#settings-and-pipeline-information) | Settings, input sheets and run information | Always                                                          |

By default, both `publish_all_runs` and `rerun_best_run` are false. The pipeline then only suggests a run and does not save any ASV tables or taxonomy.

## Summary report

- `summary_report/`
  - `summary_report.html`: explains how the runs were scored and why the run was suggested, and shows how the runs and samples compare. Open it in a web browser.

## Run comparison

- `compare_runs/`
  - `report.txt`: suggested run, the runs with the highest scores, and the settings for nf-core/ampliseq.
  - `run_scores.csv`: final score of each run.
  - `sample_scores.csv`: score of each sample in each run.
  - `run_summaries.csv`: one row per run, with the number of ASVs, reads kept and mean diversity. Includes beta diversity if a metadata sheet is given.
  - `samplerun_summaries.csv`: the same kind of values for each sample in each run.
  - `run_summaries.filtered.rarefied.csv`, `samplerun_summaries.filtered.rarefied.csv`: as above, but only for the runs that were compared, and after rarefying all samples to the same number of reads. The scores are based on these values. Only written if `compare_rarefied_runs` is true (default).

Names of columns: `nasvs` is the number of ASVs, `retained_reads_percent` the fraction of reads kept (0.8 means 80%), and `shannon_Genus` the Shannon diversity of genera.

A run can be missing from these tables if a sample failed or had too few reads left with its trimming lengths.

## Results of each run

- `runs/<run>/`
  - `overall_summary.tsv`: number of reads left after each DADA2 step, for each sample.
  - `run_summary.csv`, `samplerun_summary.csv`: summary of this run, as in `compare_runs/`. The files ending in `.rarefied.csv` are based on the rarefied ASV table.
  - `dada2/`
    - `ASV_table.tsv.gz`: number of reads of each ASV in each sample.
    - `ASV_table_rarefied.tsv.gz`: the same after rarefying, for runs that were compared.
    - `ASV_seqs.fasta.gz`: ASV sequences.
    - `ASV_tax.<database>.tsv.gz`: taxonomy of each ASV.
    - `ASV_tax_species.<database>.tsv.gz`: taxonomy with species added by exact matching, if `skip_dada_addspecies` is false.
    - `DADA2_table.tsv.gz`, `DADA2_table.rds`: ASV table that includes the sequences, as text and as R object.
    - `DADA2_stats.tsv.gz`: number of reads left after each DADA2 step.
    - `QC/`: error rates learned by DADA2.
    - `args/`, `log/`: DADA2 settings and log files.
  - `asv_length_filter/`: ASV table, sequences and ASV lengths after filtering by length, if `min_len_asv` or `max_len_asv` is set.

> [!NOTE]
> If you filter ASVs by length, use the table and sequences in `asv_length_filter/`. Those in `dada2/` still contain all ASVs, except for `ASV_table_rarefied.tsv.gz` and the taxonomy, which are made after the filtering.

These runs do not include all your samples: controls marked in the metadata sheet are left out, and with `subset_samples` only some of the samples are used. If `skip_trim_screening` is true, all samples are included.

## Suggested run on all samples

- `best_run/`
  - `<run>_all_samples/`: results of the suggested run for all samples, including controls. The files are the same as in [`runs/<run>/`](#results-of-each-run), but without the rarefied tables and the run summaries.
  - `multiqc/`, `cutadapt/`, `pipeline_info/`: MultiQC report, primer removal summary and software versions of this repeated run.

Use these files if you want to continue directly with the results of trimscreen.

## Read quality and primer removal

- `multiqc/`
  - `multiqc_report.html`: read quality of all samples in one report, with software versions and a text for your methods section.
  - `multiqc_data/`, `multiqc_plots/`: data and plots of the report.
- `fastqc/`
  - `*_fastqc.html`: [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) report of each read file, before primer removal.
- `cutadapt/`
  - `cutadapt_summary.tsv`: number of reads before and after primer removal, for each sample. Reads without primers are removed by default.
  - `*.cutadapt.log`: [Cutadapt](https://cutadapt.readthedocs.io/) log of each sample.

## Host removal

- `filter/`
  - `filtered/*_filtered.fastq.gz`: reads without host sequences.
  - `removed/*_removed.fastq.gz`: reads that were removed, if `output_removed_reads` is true.
  - `summary.tsv`: number of reads identified as host, for each sample.
- `downstream_samplesheets/`
  - `samplesheet.csv`: sample sheet with the paths of the filtered reads, to use as input for nf-core/ampliseq.

If `save_intermediates` is true, the results of BBDuk and BLAST are also saved, in `bbduk/`, `blast/` and `classification/`.

## Settings and pipeline information

- `generate_params/`
  - `summary_params_settings.csv`: all pairs of trimming lengths that were screened.
- `dada2_general/`
  - `ref_taxonomy.<database>.txt`: name, version and citation of the reference database.
  - `QC/`: read quality plots, if `add_quality_based_trimming` is true.
- `input/`: copies of your sample sheet and metadata sheet.
- `pipeline_info/`
  - `params_<date>.json`: all parameters of this analysis.
  - `software_versions.yml`: versions of all tools.
  - `execution_report_<date>.html`, `execution_timeline_<date>.html`, `execution_trace_<date>.txt`: run time and resources used by each step.
  - `pipeline_dag_<date>.html`: diagram of the pipeline steps.
