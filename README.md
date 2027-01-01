# donertas-group/trimscreen

[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A524.04.2-23aa62.svg)](https://www.nextflow.io/)

## Introduction

**donertas-group/trimscreen** is a bioinformatics pipeline that systematically evaluate the influence of different trimming strategies on 16S amplicon sequencing data. This pipeline screens all possible combinations of forward and reverse read trimming lengths, ranging from no trimming to aggressive trimming that still ensures a minimum overlap between paired-end reads. By processing each combination through a standard bioinformatics workflow, the pipeline aims to identify the trimming lengths that maximize observed taxonomic richness. This approach provides a data-driven method to optimize preprocessing parameters and improve the accuracy and resolution of microbial community profiling.

## Download and usage

Create a project directory and then download the `dev` branch

```bash
mkdir <YOUR_DIR>
cd <YOUR_DIR>
git clone -b dev --single-branch https://github.com/donertas-group/trimscreen.git
```

Preparing for input files:
First, prepare a samplesheet with the _full path_ of your input data file that looks as follows. There should only be `A`-`Z`, `0`-`9` and `_` in sample names.

`samplesheet.csv` (the examples below assumes you have two samples `S10A`, `S10B` and a control `C01`):

```csv
sampleID,forwardReads,reverseReads
S10A,/<full_path_to>/E10A_R1.fastq.gz,/<full_path_to>/E10A_R2.fastq.gz
S10B,/<full_path_to>/E10B_R1.fastq.gz,/<full_path_to>/E10B_R2.fastq.gz
C01,/<full_path_to>/control_R1.fastq.gz,/<full_path_to>/control_R2.fastq.gz
```

Each row represents a pair of fastq files (paired end). Single-end is not enabled for this pipeline. Do not change the header line.

Then prepare a metadata sheet that looks as follows:

`metadata.csv`:

```csv
sampleID,condition,replicated,bio_sample
S10A,sample,TRUE,S10
S10B,sample,TRUE,S10
C01,control,FALSE,C01
```

`condition`: `sample` or `control`. Controls are not used for the screening.
`replicated`: `TRUE` if the sample has replicates, otherwise `FALSE`.
`bio_sample`: name of the biological sample. Replicates share the same name.

Lastly prepare a parameter file:
`params.yaml`

```yaml
enable_filter: true
classification_bbduk: true
validation_blastn: true
fasta_blastn: "/scratch/shire/data/nj/reference/genome/nothobranchius_furzeri/NfurGRZ-RIMD1/GCF_043380555.1_NfurGRZ-RIMD1_genomic.fna.gz"
fasta_bbduk: "/scratch/shire/data/nj/reference/genome/nothobranchius_furzeri/NfurGRZ-RIMD1/GCF_043380555.1_NfurGRZ-RIMD1_genomic.fna.gz"

dada_ref_taxonomy: "silva=138.2"
FW_primer: "CAATGGRSGVRASYCTGAHS"
RV_primer: "AGGGTATCTAATCCT"
marker_size_min: 440
screen_interval: 5

publish_all_runs: false
```

`enable_filter`: whether host sequence removal should be performed. If set to `true`:
`classification_bbduk`: whether bbduk should be run.
`validation_blastn`: whether blastn should be run.
`fasta_bbduk` and `fasta_blastn` are the reference genome of the host.

`dada_ref_taxonomy`: reference database used to classify the sequences, see [Taxonomic classification](#taxonomic-classification).

Parameters required for setting trimming length screening:
`marker_size_min`: minimum size of the expected marker amplicon. E.g. for 16s V4, expected marker size is 280 to 400 bp.
`screen_interval`: Difference between two adjacent trimming lengths to be screened, can be set to 1 to 10.

Parameters optional for refined screening. When this is set then extreme screening will be overwritten.

```yaml
trunclenf_range: 216:2:220
trunclenr_range: 246:2:250
```

Now, you can run the pipeline using:

```bash
git clone -b dev --single-branch https://github.com/donertas-group/trimscreen.git
nextflow run trimscreen \
    -profile apptainer \
    --outdir <OUTDIR> \
    --input <INPUT_DIR>/samplesheet.csv \
    -params-file <INPUT_DIR>/params.yaml \
    --metadata <INPUT_DIR>/metadata.csv
```

Do not add the `test` or `test_full` profile when analysing your own data, as it changes parameters and limits computing resources.

## Trimscreen-specific parameters

# General

    `publish_all_runs`:         default = false
    `subset_samples`:           default  = null
    `rerun_best_run`:           default = false. If true, re-runs the suggested run on all samples (including controls) and writes to `best_run/<run>_all_samples`. If both this and `publish_all_runs` are false, the run is only suggested and no ASV tables or taxonomy are saved
    `ignore_failed_adapter_trimming`: default = false, the pipeline stops if a sample has no reads left after primer removal, which often means that the primers are wrong. If true, such samples (e.g. blank controls) are left out with a warning

# Screening parameters

    `minimum_overlap`:           default = 20
    `screen_interval`:          default = 10
    `trunclenf_range`:           default = null
    `trunclenr_range`:           default = null
    `add_quality_based_trimming`:default = false. If true, adds a run with trimming lengths based on read quality, which is compared with the screened runs and can be suggested
    `compare_rarefied_runs`:     default = true
    `min_sample_reads`:          default = 2000. Runs are only compared if every sample has more than this number of reads after DADA2

# Controlling subworkflows

    `enable_filter`:              default = false
    `skip_trim_screening`:        default = false. If true, only the lengths given with `trunclenf` and `trunclenr` (0 for no trimming) and/or the quality-based run (`add_quality_based_trimming`) are run, on all samples including controls. Also set `skip_run_comparison` and `publish_all_runs` to true
    `skip_run_comparison`:        default = false
    `skip_summary_report`:        default = false. If true, `summary_report/summary_report.html`, which explains the suggested run with plots, is not written

To process the reads without trimming them to a fixed length, add this to `params.yaml`:

```yaml
skip_trim_screening: true
skip_run_comparison: true
publish_all_runs: true
trunclenf: 0
trunclenr: 0
```

The results are written to `runs/run_no_trimming`. Primers are still removed (unless `skip_cutadapt` is true), and reads are still filtered by quality. If many reads are lost at the filtering step, increase `max_ee` (default = 2).

## Taxonomic classification

The sequences of each run are classified with DADA2 against a reference database. This matters for the result of the screening: runs are compared by the percentage of reads kept and by the **diversity of genera**, so choose a database that fits your marker gene and use the same one for all runs you want to compare.

### Choosing a database

Set the database with `dada_ref_taxonomy`, e.g. `dada_ref_taxonomy: "silva=138.2"` (default). It is downloaded and formatted automatically. Without a version, e.g. `"silva"`, the first version in the table is used. We recommend to always give the version, so that your results stay reproducible.

| Database      | Marker gene                | Versions                                                                                                               | Notes                                                                                                                                                      |
| ------------- | -------------------------- | ---------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `silva`       | 16S rRNA                   | `138.2`, `138`, `132`                                                                                                  | Default. For bacteria and archaea; use `pr2` for eukaryotes. Commercial use of `132` needs a [licence](https://www.arb-silva.de/silva-license-information) |
| `rdp`         | 16S rRNA                   | `18`                                                                                                                   | Small, so it is fast and good for tests                                                                                                                    |
| `gtdb`        | 16S rRNA                   | `R11-RS232`, `R10-RS226`, `R09-RS220`, `R08-RS214`, `R07-RS207`, `R06-RS202`, `R05-RS95`                               | Set `dada_taxonomy_rc: true`                                                                                                                               |
| `sbdi-gtdb`   | 16S rRNA                   | `R11-RS232-1`, `R10-RS226-2`, `R09-RS220-2`, `R09-RS220-1`, `R08-RS214-1`, `R07-RS207-1`, `R06-RS202-3`, `R06-RS202-1` | Curated version of GTDB                                                                                                                                    |
| `greengenes2` | 16S rRNA                   | `2024.09`                                                                                                              |                                                                                                                                                            |
| `pr2`         | 18S rRNA                   | `5.1.0`, `5.0.0`, `4.14.0`, `4.13.0`                                                                                   | Protists and other eukaryotes                                                                                                                              |
| `coidb`       | Cytochrome oxidase I (COI) | `221216`                                                                                                               | See the note on protein-coding genes                                                                                                                       |
| `zehr-nifh`   | Nitrogenase (nifH)         | `2.5.0`                                                                                                                | See the note on protein-coding genes. No species level                                                                                                     |

> [!NOTE]
>
> - `trimscreen` was developed and tested for 16S rRNA. The databases for other marker genes (`pr2`, `coidb`, `zehr-nifh`) are available, but have not been tested with real data yet. Please check your results carefully.
> - ITS is not supported: its length varies a lot between species, so trimming all reads to a fixed length can remove some of them.
> - Protein-coding genes (COI, nifH): sequences with stop codons, e.g. from non-functional gene copies, are not removed and can increase the diversity slightly.

The databases and their citations are listed in [`conf/ref_databases.config`](conf/ref_databases.config). Please cite the database you use.

### Other taxonomy parameters

The defaults work for most datasets.

| Parameter                       | Default       | Description                                                                                                                                                                                                                                          |
| ------------------------------- | ------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `dada_ref_taxonomy`             | `silva=138.2` | Reference database, see above                                                                                                                                                                                                                        |
| `dada_taxonomy_rc`              | `false`       | If true, the reverse complement of each sequence is also compared with the database, and the better match is used. Set it to true for `gtdb`, or if many sequences stay unclassified because the reads are in reverse orientation                    |
| `cut_dada_ref_taxonomy`         | `false`       | If true, the reference sequences are cut to your amplicon with `FW_primer` and `RV_primer`, which can improve the classification. References in which the primers are not found are left out. The primers are needed even if `skip_cutadapt` is true |
| `skip_dada_addspecies`          | `true`        | If false, species are also assigned by exact matches, in the additional column `Species_exact`. This needs more memory and does not change which run is suggested                                                                                    |
| `dada_addspecies_allowmultiple` | `false`       | Only used if `skip_dada_addspecies` is false. If true, all exactly matching species are reported, instead of only unambiguous matches                                                                                                                |
| `dada_assign_taxlevels`         | not set       | Names of the taxonomic ranks, separated by commas. Only needed to change the names set for the database. The ranks have to match those in the database and include `Genus`                                                                           |

For example, to use GTDB:

```yaml
dada_ref_taxonomy: "gtdb=R11-RS232"
dada_taxonomy_rc: true
```

## Quick test

To test that `trimscreen` is running correctly, run it with the built-in test data (small public 16S V4 samples, downloaded automatically):

```bash
nextflow run trimscreen -profile test,apptainer --outdir <OUTDIR>
```

To save time, this test does not include the quality-based run or the re-run of the suggested run on all samples. To test them as well:

```bash
nextflow run trimscreen -profile test_full,apptainer --outdir <OUTDIR>
```

> [!NOTE]
> Set true/false and number options in a parameter file (`-params-file`), not on the command line. Nextflow 26 reads command-line values as text, so options such as `--rerun_best_run true` or `--skip_cutadapt` are not understood correctly. Text options such as `--outdir` work on the command line.
> `--help` does not work with Nextflow 26 yet; see the parameters described in this README instead.

## Test with your own input files

To practise preparing the input files, run a second test with data you download yourself:

```bash
mkdir test
mkdir test/input
cd test/input
```

Download sequence data from two samples in Schirmer et al. 2015

```bash
for srr in ERR777734 ERR777735
do
        # 1) Download the SRA file
        prefetch $srr

        # 2) Convert to FASTQ (for paired-end, split into two files)
        fasterq-dump --split-files $srr

        # gzip files
        gzip "${srr}_1.fastq"
        gzip "${srr}_2.fastq"

done
```

Then complete and save the samplesheet:

```csv
sampleID,forwardReads,reverseReads
metaID_82,<full_path>/test/input/ERR777734_1.fastq.gz,<full_path>/test/input/ERR777734_2.fastq.gz
metaID_83,<full_path>/test/input/ERR777735_1.fastq.gz,<full_path>/test/input/ERR777735_2.fastq.gz
```

Save the parameter file:

```yaml
enable_filter: false
classification_bbduk: true
validation_blastn: true
fasta_blastn:
fasta_bbduk:

screen_interval: 20
marker_size_min: 230
min_sample_reads: 500

skip_cutadapt: true

min_len_asv: 230
max_len_asv: 300

publish_all_runs: true
```

Save the metadata file:

```csv
sampleID,condition,replicated,bio_sample,mock
metaID_82,sample,TRUE,MB,MB
metaID_83,sample,TRUE,MB,MB
```

Change to the directory where trimscreen is located and run:

```bash
    nextflow -log "test/log" \
        run donertas-group-trimscreen \
        -w "test/work" \
        --outdir "test/output" \
        --input "test/input/samplesheet.csv" \
        -profile apptainer \
        -params-file "test/input/params.yaml" \
        --metadata test/input/metadata.csv

```

## Credits

`trimscreen` was written by Yi Wang.

Parts of it are adapted from two nf-core pipelines, both available under the MIT License:

- [nf-core/ampliseq](https://github.com/nf-core/ampliseq), originally written by Daniel Straub and Alexander Peltzer: the amplicon processing steps (primer trimming, DADA2 and taxonomic classification)
- [nf-core/detaxizer](https://github.com/nf-core/detaxizer), originally written by Jannik Seidel: the host sequence removal steps

These parts were modified for `trimscreen` and are not maintained by the nf-core teams. Please report problems with them to the `trimscreen` repository.

If you use `trimscreen`, please also cite these pipelines. The references are in [`CITATIONS.md`](CITATIONS.md).
