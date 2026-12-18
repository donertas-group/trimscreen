/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    INPUT AND VARIABLES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Input

    //standard ref taxonomy input from params.dada_ref_taxonomy & conf/ref_databases.config
    ch_dada_ref_taxonomy = params.dada_ref_databases.containsKey(params.dada_ref_taxonomy) ? Channel.fromList(params.dada_ref_databases[params.dada_ref_taxonomy]["file"]).map { file(it) } : Channel.empty()
    val_dada_ref_taxonomy = params.dada_ref_taxonomy.replace('=','_').replace('.','_')

if (params.metadata) {
    ch_metadata = Channel.fromPath("${params.metadata}", checkIfExists: true)
} else { ch_metadata = Channel.empty() }


// Set non-params Variables
single_end = false

if ( params.add_quality_based_trimming && !single_end){// && !params.input_fasta ) {
    //find_truncation_values = true
    log.warn "`add_quality_based_trimming` is set to true. A run will be included where reads are truncated where median quality drops below ${params.trunc_qmin} (defined by `--trunc_qmin`) but at least a fraction of ${params.trunc_rmin} (defined by `--trunc_rmin`) of the reads will be retained.\nThe chosen cutoffs do not account for required overlap for merging, therefore DADA2 might have poor merging efficiency or even fail.\n"
} //else { find_truncation_values = false }



//use custom taxlevels from --dada_assign_taxlevels or database specific taxlevels if specified in conf/ref_databases.config
if ( params.dada_ref_taxonomy ) {
    taxlevels = params.dada_assign_taxlevels ? "${params.dada_assign_taxlevels}" :
        params.dada_ref_databases.containsKey(params.dada_ref_taxonomy) && params.dada_ref_databases[params.dada_ref_taxonomy]["taxlevels"] ? params.dada_ref_databases[params.dada_ref_taxonomy]["taxlevels"] : ""
} else { taxlevels = params.dada_assign_taxlevels ? "${params.dada_assign_taxlevels}" : "" }

// This tracks tax tables produced during pipeline and each table will be used during phyloseq
ch_tax_for_phyloseq = Channel.empty()

// channel for reads under quality-based trimming
ch_filt_reads_q = Channel.empty()

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MODULE & SUBWORKFLOW: Installed directly from nf-core/modules & nf-core/subworkflows
//

include { FASTQC                            } from '../../../modules/nf-core/fastqc/main'
include { MULTIQC                           } from '../../../modules/nf-core/multiqc/main'
//include { VSEARCH_CLUSTER                   } from '../../../modules/nf-core/vsearch/cluster/main'
//include { FASTA_NEWICK_EPANG_GAPPA          } from '../../../subworkflows/nf-core/fasta_newick_epang_gappa/main'

//
// MODULE: Installed directly from nf-core/modules
//
include { RENAME_RAW_DATA_FILES                      } from '../../../modules/local/ampliseq/rename_raw_data_files'
//include { RENAME_RAW_DATA_FILES                      } from '../../../modules/local/ampliseq/rename_raw_data_files_modified'
include { DADA2_ERR                                  } from '../../../modules/local/ampliseq/dada2_err_modified'
include { NOVASEQ_ERR                                } from '../../../modules/local/ampliseq/novaseq_err'
include { DADA2_DENOISING                            } from '../../../modules/local/ampliseq/dada2_denoising'
include { DADA2_RMCHIMERA                            } from '../../../modules/local/ampliseq/dada2_rmchimera'
include { DADA2_STATS                                } from '../../../modules/local/ampliseq/dada2_stats_modified'
include { DADA2_MERGE                                } from '../../../modules/local/ampliseq/dada2_merge_modified'
include { DADA2_SPLITREGIONS                         } from '../../../modules/local/ampliseq/dada2_splitregions'
include { MERGE_STATS as MERGE_STATS_STD             } from '../../../modules/local/ampliseq/merge_stats_modified'
include { WRITE_SINGLE_STATS                         } from '../../../modules/local/ampliseq/write_single_stats'
include { MERGE_STATS as MERGE_STATS_FILTERSSU      } from '../../../modules/local/ampliseq/merge_stats_modified'
include { MERGE_STATS as MERGE_STATS_FILTERLENASV   } from '../../../modules/local/ampliseq/merge_stats_modified'
include { MERGE_STATS as MERGE_STATS_CODONS         } from '../../../modules/local/ampliseq/merge_stats_modified'
include { FILTER_SSU                                } from '../../../modules/local/ampliseq/filter_ssu'
include { FILTER_LEN as FILTER_LEN_ASV              } from '../../../modules/local/ampliseq/filter_len_modified'
include { FILTER_LEN as FILTER_LEN_ITSX             } from '../../../modules/local/ampliseq/filter_len_modified'
include { FILTER_CODONS                             } from '../../../modules/local/ampliseq/filter_codons'
include { FORMAT_FASTAINPUT                         } from '../../../modules/local/ampliseq/format_fastainput'
include { FORMAT_TAXONOMY                           } from '../../../modules/local/ampliseq/format_taxonomy'
include { FILTER_STATS                              } from '../../../modules/local/ampliseq/filter_stats'
include { MERGE_STATS as MERGE_STATS_FILTERTAXA     } from '../../../modules/local/ampliseq/merge_stats'
include { PICRUST                                   } from '../../../modules/local/ampliseq/picrust_modified'
include { METADATA_ALL                              } from '../../../modules/local/ampliseq/metadata_all'
include { METADATA_PAIRWISE                         } from '../../../modules/local/ampliseq/metadata_pairwise'
include { SUMMARY_REPORT                            } from '../../../modules/local/ampliseq/summary_report'

//
// SUBWORKFLOW: Consisting of a mix of ampliseq and nf-core/modules
//

include { PARSE_INPUT                   } from '../../../subworkflows/local/ampliseq/parse_input'
include { CUTADAPT_WORKFLOW             } from '../../../subworkflows/local/ampliseq/cutadapt_workflow_modified'
include { DADA2_PREPROCESSING           } from '../../../subworkflows/local/ampliseq/dada2_preprocessing_modified'
include { DADA2_PREPROCESSING as DADA2_PREPROCESSING_Q       } from '../../../subworkflows/local/ampliseq/dada2_preprocessing_modified'
include { DADA2_TAXONOMY_WF             } from '../../../subworkflows/local/ampliseq/dada2_taxonomy_wf'
include { PHYLOSEQ_WORKFLOW             } from '../../../subworkflows/local/ampliseq/phyloseq_workflow_modified'


//
// FUNCTIONS
//
//include { samplesheetToList      } from '../../plugin/nf-schema'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../../../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../../../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../../../subworkflows/local/ampliseq/utils_nfcore_ampliseq_pipeline'
include { makeComplement         } from '../../../subworkflows/local/ampliseq/utils_nfcore_ampliseq_pipeline'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow AMPLISEQ_SIMPLIFIED {
    take:
    ch_samplesheet
    ch_params
    //trunclenf
    //trunclenr

    main:
    //
    // Create input channels
    //
    ch_versions = Channel.empty()
    ch_multiqc_files = Channel.empty()
    //ch_input_fasta = Channel.empty()


    ch_input_reads = ch_samplesheet
        .map{ meta, readfw, readrv -> 
            meta.single_end = single_end.toBoolean()
            return [meta, [readfw, readrv]]
        }

 // long_read option in detaxizer is disabled from here
/*        
        def reads = single_end ? readfw : [readfw,readrv]
        if ( !meta.single_end && !readrv ) { error("Entry `reverseReads` is missing in $params.input for $meta.sample, either correct the samplesheet or use `--single_end`, `--pacbio`, or `--iontorrent`") } // make sure that reverse reads are present when single_end isn't specified
        if ( !meta.single_end && ( readfw.getSimpleName() == meta.sample || readrv.getSimpleName() == meta.sample ) ) { error("Entry `sampleID` cannot be identical to simple name of `forwardReads` or `reverseReads`, please change `sampleID` in $params.input for sample $meta.sample") } // sample name and any file name without extensions aren't identical, because rename_raw_data_files.nf would forward 3 files (2 renamed +1 input) instead of 2 in that case
        if ( meta.single_end && ( readfw.getSimpleName() == meta.sample+"_1" || readfw.getSimpleName() == meta.sample+"_2" ) ) { error("Entry `sampleID`+ `_1` or `_2` cannot be identical to simple name of `forwardReads`, please change `sampleID` in $params.input for sample $meta.sample") } // sample name and file name without extensions aren't identical, because rename_raw_data_files.nf would forward 2 files (1 renamed +1 input) instead of 1 in that case

        return [meta, reads] }
*/
    //
    // Add primer info to sequencing files
    //
    // single region (simplified by disabling multiple region analysis)
    ch_input_reads
        .map{ info, reads ->
            def meta = info +
                [region: null, region_length: null] +
                [fw_primer: params.FW_primer, rv_primer: params.RV_primer] +
                //[id: info.id] +
                [fw_primer_revcomp: params.FW_primer ? makeComplement(params.FW_primer.reverse()) : null] +
                [rv_primer_revcomp: params.RV_primer ? makeComplement(params.RV_primer.reverse()) : null]
            return [ meta, reads ] }
        .set { ch_input_reads }

    //Filter empty files
    ch_input_reads.dump(tag:'ch_input_reads')
        .branch {
            failed: it[0].single_end ? it[1].countFastq() < params.min_read_counts : it[1][0].countFastq() < params.min_read_counts || it[1][1].countFastq() < params.min_read_counts
            passed: true
        }
        .set { ch_reads_result }

    ch_reads_result.passed.set { ch_reads }

    ch_reads_result.failed
        .map { meta, reads -> [ meta.id ] }
        .collect()
        .subscribe {
            samples = it.join("\n")
            if (params.ignore_empty_input_files) {
                log.warn "At least one input file for the following sample(s) had too few reads (<$params.min_read_counts):\n$samples\nThe threshold can be adjusted with `--min_read_counts`. Ignoring failed samples and continue!\n"
            } else {
                error("At least one input file for the following sample(s) had too few reads (<$params.min_read_counts):\n$samples\nEither remove those samples, adjust the threshold with `--min_read_counts`, or ignore that samples using `--ignore_empty_input_files`.")
            }
        }

    ch_reads.dump(tag: 'ch_reads')

    //
    // MODULE: Rename files
    //

    RENAME_RAW_DATA_FILES ( ch_reads )
    ch_versions = ch_versions.mix(RENAME_RAW_DATA_FILES.out.versions.first())

    //
    // MODULE: Run FastQC
    //
    if (!params.skip_fastqc) {
        FASTQC ( RENAME_RAW_DATA_FILES.out.fastq )
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.collect{it[1]})
        ch_versions = ch_versions.mix(FASTQC.out.versions.first())
    }

    //
    // MODULE: Cutadapt
    //
    if (!params.skip_cutadapt) {
        CUTADAPT_WORKFLOW (
            RENAME_RAW_DATA_FILES.out.fastq,//ch_renamed_w_params,
            false, //replacing params.illumina_pe_its,
            false //replacing params.double_primer
        ).reads.set { ch_trimmed_reads }

        ch_multiqc_files = ch_multiqc_files.mix(CUTADAPT_WORKFLOW.out.logs.collect{it[1]})
        ch_versions = ch_versions.mix(CUTADAPT_WORKFLOW.out.versions)
    } else {
        ch_trimmed_reads = RENAME_RAW_DATA_FILES.out.fastq//ch_renamed_w_params
    }

    // Add truncation values as params for later screening
    ch_trimmed_reads
        .combine(ch_params)
        .map { meta, reads, run, trunclenf, trunclenr, run_type ->
               def new_meta = meta + [ sample: meta.id, id: "${meta.id}.${run}", run: run,
                                       trunclenf: trunclenf, trunclenr: trunclenr, run_type: run_type]
               tuple(new_meta, reads)}
        .set{ ch_trimmed_w_meta }

    //
    // SUBWORKFLOW: Read preprocessing & QC plotting with DADA2
    //
    DADA2_PREPROCESSING (
        ch_trimmed_w_meta, 
        false, // replacing single_end
        false // replacing find_truncation_values
        //trunclenr
        //trunclenr
    ).reads.set { ch_filt_reads }


    // When including quality based trimming

    if (params.add_quality_based_trimming) {//&& should not run when rerunning with all samples
        ch_trimmed_reads
            .map { meta, reads -> 
            def new_meta = meta + [ sample: meta.id, run: "run_qualitybased", run_type: "quality_based"]
            tuple(new_meta, reads)}
            .set{ ch_trimmed_w_qparams }

        DADA2_PREPROCESSING_Q (
            ch_trimmed_w_qparams,
            false, // replacing single_end
            params.add_quality_based_trimming, // replacing find_truncation_values
            //trunclenr
            //trunclenr
        ).reads.set { ch_filt_reads_q }
        
        ch_filt_reads = ch_filt_reads.mix(ch_filt_reads_q)
    }

    ch_versions = ch_versions.mix(DADA2_PREPROCESSING.out.versions) 
    
    //
    // MODULES: ASV generation with DADA2
    //
    //run error model
    DADA2_ERR ( ch_filt_reads )


// Filter out the failed error models BEFORE joining with reads
    DADA2_ERR.out.errormodel
        .branch { meta, rds ->
            // Convert the rds path(s) to a list and check each one
            def rdsList = rds instanceof List ? rds : [rds]
            
            // This R script returns 'failed' if ANY rds file contains NULL
            def rdsCheckCmd = [
                "Rscript", "-e", 
                "results <- sapply(c('${rdsList.join("','")}'), function(f) is.null(readRDS(f))); cat(if(any(results)) 'failed' else 'passed')"
            ]
            def checkResult = rdsCheckCmd.execute().text.trim()
            
            passed: checkResult == "passed"
            failed: checkResult == "failed"
        }
        .set { ch_err_branched }

    // Log the failed runs
    ch_err_branched.failed
        .map { meta, rds -> meta.run }
        .collect()
        .subscribe { 
            if (it) {
                log.warn "The following runs failed DADA2_ERR and will be skipped: \n${it.join('\n')}" 
            }
        }

    // IMPORTANT: Join only the PASSED error models
    ch_filt_reads
        .join( ch_err_branched.passed )
        .set { ch_derep_errormodel }

    // Now DADA2_DENOISING only receives valid matrices
    DADA2_DENOISING ( ch_derep_errormodel )



    ch_versions = ch_versions.mix(DADA2_DENOISING.out.versions)

    DADA2_DENOISING.out.seqtab
        .branch {meta, rds ->
            def cmd = ["Rscript", "-e", 
                "obj <- readRDS('${rds}'); cat(if(length(obj) == 0) 'empty' else 'passed')"
            ]
            def result = cmd.execute().text.trim()
            passed: result == "passed"
                return [meta, rds]
            failed: result == "empty"
                return [meta, rds]
        }
        .set { ch_denoised_seqtab }

    ch_denoised_seqtab.failed
        .map { meta, rds -> [ meta.id ] }
        .collect()
        .subscribe {
            samples = it.join("\n")
            log.warn "$samples yield(s) empty output files and will be ignored. \n"
        }
    

 //   DADA2_RMCHIMERA ( DADA2_DENOISING.out.seqtab )

    //group by sequencing run & group by meta
    DADA2_RMCHIMERA ( ch_denoised_seqtab.passed )
    DADA2_PREPROCESSING.out.logs
        .join( DADA2_DENOISING.out.denoised )
        .join( DADA2_DENOISING.out.mergers )
        .join( DADA2_RMCHIMERA.out.rds )
        .set { ch_track_numbers }

    ch_versions = ch_versions.mix(DADA2_RMCHIMERA.out.versions)
    DADA2_STATS ( ch_track_numbers )
    ch_versions = ch_versions.mix(DADA2_STATS.out.versions)

    
    // modified: process each run separately
    DADA2_MERGE(
        DADA2_STATS.out.stats.map { meta, stats -> tuple(meta, stats) }, 
        DADA2_RMCHIMERA.out.rds.map { meta, rds -> tuple(meta, rds) }
    )

    ch_versions = ch_versions.mix(DADA2_MERGE.out.versions)

    WRITE_SINGLE_STATS (DADA2_MERGE.out.dada2stats)
    ch_stats = DADA2_MERGE.out.dada2stats 

    ch_dada2_fasta = DADA2_MERGE.out.fasta
    ch_dada2_asv = DADA2_MERGE.out.asv//.map { meta, asv -> tuple(meta, asv) }
    
    ch_unfiltered_fasta = ch_dada2_fasta

    //
    // Modules : amplicon length filtering
    //
    if ( (params.min_len_asv || params.max_len_asv)){// && !params.multiregion ) {
        FILTER_LEN_ASV ( ch_dada2_fasta.combine(ch_dada2_asv.ifEmpty( [] ),by:0 )) // combine the two channels as they both contain meta now
        ch_versions = ch_versions.mix(FILTER_LEN_ASV.out.versions)
        MERGE_STATS_FILTERLENASV ( ch_stats, FILTER_LEN_ASV.out.stats )
        ch_stats = MERGE_STATS_FILTERLENASV.out.tsv
        ch_dada2_fasta = FILTER_LEN_ASV.out.fasta
        ch_dada2_asv = FILTER_LEN_ASV.out.asv
        // Make sure that not all sequences were removed. Modified: report by run
       //ch_dada2_fasta.subscribe { if (it.countLines() == 0) error("ASV length filtering activated by '--min_len_asv' or '--max_len_asv' removed all ASVs, please adjust settings.") }
       /* ch_dada2_fasta.subscribe { 
            meta, file -> 
            if (file.countLines() == 0) 
                error("ASV length filtering activated by '--min_len_asv' or '--max_len_asv' removed all ASVs for ${meta.run}, please adjust settings.") 
        }*/
    
        ch_dada2_fasta = ch_dada2_fasta.filter { meta, file ->
            if (file.countLines() == 0) {
                log.warn "ASV length filtering activated by '--min_len_asv' or '--max_len_asv' removed all ASVs for ${meta.run}. This run is dropped. Please adjust settings."
                return false   // drop this tuple
            }
            return true        // keep it
        }
    }

    ch_full_fasta = ch_dada2_fasta    
    ch_fasta = ch_dada2_fasta




    //
    // SUBWORKFLOW / MODULES : Taxonomic classification with DADA2, SINTAX and/or QIIME2
    //

    //DADA2
    FORMAT_TAXONOMY ( ch_dada_ref_taxonomy.collect(), val_dada_ref_taxonomy )

    ch_versions = ch_versions.mix(FORMAT_TAXONOMY.out.versions)
    ch_assigntax = FORMAT_TAXONOMY.out.assigntax
    ch_addspecies = FORMAT_TAXONOMY.out.addspecies
   
    DADA2_TAXONOMY_WF (
        ch_assigntax,
        ch_addspecies,
        val_dada_ref_taxonomy,
        ch_fasta,
        ch_full_fasta,
        taxlevels
    ).tax.set { ch_dada2_tax }
    ch_versions = ch_versions.mix(DADA2_TAXONOMY_WF.out.versions)
        ch_tax_for_phyloseq = ch_tax_for_phyloseq.mix ( ch_dada2_tax.map {meta, file -> [meta, "dada2", file ] } )



    ch_kraken2_tax = Channel.empty()
    ch_sintax_tax = Channel.empty()
    ch_pplace_tax = Channel.empty()
    ch_qiime2_tax = Channel.empty()

    //
    // MODULE: Predict functional potential of a bacterial community from marker genes with Picrust2
    //

    run_qiime2=false //temporary

    if ( params.picrust ) {
        PICRUST ( ch_fasta, ch_dada2_asv, "DADA2", "This Picrust2 analysis is based on unfiltered reads from DADA2" ) 
        ch_versions = ch_versions.mix(PICRUST.out.versions)
    } 



    //
    // SUBWORKFLOW: Create phyloseq objects
    //
    ch_tree_for_phyloseq = []
    PHYLOSEQ_WORKFLOW (
        ch_tax_for_phyloseq, 
        ch_dada2_asv, 
        ch_metadata.ifEmpty([]),
        ch_tree_for_phyloseq,
        false//replacing: run_qiime2
    )
    ch_versions = ch_versions.mix(PHYLOSEQ_WORKFLOW.out.versions.first())




    //
    // Collate and save software versions
    //
    softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'software_versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }

    ch_multiqc_report_list = Channel.empty()

    //
    // MODULE: MultiQC
    //
    if (!params.skip_multiqc) {
        ch_multiqc_config        = Channel.fromPath(
            "$projectDir/assets/multiqc_config.yml", checkIfExists: true)
        ch_multiqc_custom_config = params.multiqc_config ?
            Channel.fromPath(params.multiqc_config, checkIfExists: true) :
            Channel.empty()
        ch_multiqc_logo          = params.multiqc_logo ?
            Channel.fromPath(params.multiqc_logo, checkIfExists: true) :
            Channel.empty()

        summary_params      = paramsSummaryMap(
            workflow, parameters_schema: "nextflow_schema.json")
        ch_workflow_summary = Channel.value(paramsSummaryMultiqc(summary_params))

        ch_multiqc_custom_methods_description = params.multiqc_methods_description ?
            file(params.multiqc_methods_description, checkIfExists: true) :
            file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)
        ch_methods_description                = Channel.value(
            methodsDescriptionText(ch_multiqc_custom_methods_description))

        ch_multiqc_files = ch_multiqc_files.mix(
            ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
        ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
        ch_multiqc_files = ch_multiqc_files.mix(
            ch_methods_description.collectFile(
                name: 'methods_description_mqc.yaml',
                sort: true
            )
        )

        MULTIQC (
            ch_multiqc_files.collect(),
            ch_multiqc_config.toList(),
            ch_multiqc_custom_config.toList(),
            ch_multiqc_logo.toList(),
            [],
            []
        )

        ch_multiqc_report_list = MULTIQC.out.report.toList()
    } else {
        ch_multiqc_report_list = Channel.empty()
    }

    ch_multiqc_report_list = Channel.empty()

/*
    //
    // MODULE: Summary Report
    //
    if (!params.skip_report && !params.multiregion) {
        SUMMARY_REPORT (
            ch_report_template,
            ch_report_css,
            ch_report_logo,
            ch_report_abstract,
            ch_metadata.ifEmpty( [] ),
            params.input ? file(params.input) : [], // samplesheet input
            ch_input_fasta.ifEmpty( [] ), // fasta input
            [],//ampliseq original: !params.input_fasta && !params.skip_fastqc && !params.skip_multiqc ? MULTIQC.out.plots : [], //.collect().flatten().collectFile(name: "fastqc_per_sequence_quality_scores_plot.svg")
            !params.skip_cutadapt ? CUTADAPT_WORKFLOW.out.summary.collect().ifEmpty( [] ) : [],
            false,//replacing find_truncation_values,
            DADA2_PREPROCESSING.out.args.first().ifEmpty( [] ),
            !params.skip_dada_quality ? DADA2_PREPROCESSING.out.qc_svg.ifEmpty( [] ) : [],
            !params.skip_dada_quality ? DADA2_PREPROCESSING.out.qc_svg_preprocessed.ifEmpty( [] ) : [],
            DADA2_ERR.out.svg
                .map {
                    meta_old, svgs ->
                    def meta = [:]
                    meta.single_end = meta_old.single_end
                    [ meta, svgs, meta_old.run ] }
                .groupTuple(by: 0 )
                .map {
                    meta_old, svgs, runs ->
                    def meta = [:]
                    meta.single_end = meta_old.single_end
                    meta.run = runs.flatten()
                    [ meta, svgs.flatten() ]
                }.ifEmpty( [[],[]] ),
            DADA2_MERGE.out.asv.ifEmpty( [] ),
            ch_unfiltered_fasta.ifEmpty( [] ), // this is identical to DADA2_MERGE.out.fasta if !params.input_fasta
            DADA2_MERGE.out.dada2asv.ifEmpty( [] ),
            DADA2_MERGE.out.dada2stats.ifEmpty( [] ),
            params.vsearch_cluster ? FILTER_CLUSTERS.out.asv.ifEmpty( [] ) : [],
            [], // replacing: !params.skip_barrnap ? BARRNAPSUMMARY.out.summary.ifEmpty( [] ) : [],
            params.filter_ssu ? FILTER_SSU.out.stats.ifEmpty( [] ) : [],
            params.filter_ssu ? FILTER_SSU.out.fasta.ifEmpty( [] ) : [],
            params.min_len_asv || params.max_len_asv ? FILTER_LEN_ASV.out.stats.ifEmpty( [] ) : [], // if using this line, make sure to rm meta from FILTER_LEN_ASV.out.stats
            params.min_len_asv || params.max_len_asv ? FILTER_LEN_ASV.out.len_orig.ifEmpty( [] ) : [],//if using this line, make sure to rm meta from FILTER_LEN_ASV.out.len_orig
            params.filter_codons ? FILTER_CODONS.out.fasta.ifEmpty( [] ) : [],
            params.filter_codons ? FILTER_CODONS.out.stats.ifEmpty( [] ) : [],
            [],//replacing: params.cut_its != "none" ? ITSX_CUTASV.out.summary.ifEmpty( [] ) : [],
            !params.skip_taxonomy && params.dada_ref_taxonomy && !params.skip_dada_taxonomy ? ch_dada2_tax.ifEmpty( [] ) : [],
            !params.skip_taxonomy && params.dada_ref_taxonomy && !params.skip_dada_taxonomy ? DADA2_TAXONOMY_WF.out.cut_tax.ifEmpty( [[],[]] ) : [[],[]],
            !params.skip_taxonomy && params.sintax_ref_taxonomy ? ch_sintax_tax.ifEmpty( [] ) : [],
            !params.skip_taxonomy && ( params.kraken2_ref_taxonomy || params.kraken2_ref_tax_custom ) ? KRAKEN2_TAXONOMY_WF.out.tax_tsv.ifEmpty( [] ) : [],
            !params.skip_taxonomy && params.pplace_tree ? ch_pplace_tax.ifEmpty( [] ) : [],
            !params.skip_taxonomy && params.pplace_tree ? FASTA_NEWICK_EPANG_GAPPA.out.heattree.ifEmpty( [[],[]] ) : [[],[]],
            !params.skip_taxonomy && ( params.qiime_ref_taxonomy || params.qiime_ref_tax_custom || params.classifier ) && run_qiime2_taxonomy ? QIIME2_TAXONOMY.out.tsv.ifEmpty( [] ) : [],
            run_qiime2,
            run_qiime2 ? val_used_taxonomy : "",
            run_qiime2 && ( params.exclude_taxa != "none" || params.min_frequency != 1 || params.min_samples != 1 ) ? ch_dada2_asv.countLines()+","+QIIME2_TABLEFILTERTAXA.out.tsv.countLines() : "",
            run_qiime2 && ( params.exclude_taxa != "none" || params.min_frequency != 1 || params.min_samples != 1 ) ? FILTER_STATS.out.tsv.ifEmpty( [] ) : [],
            run_qiime2 && !params.skip_barplot ? QIIME2_BARPLOT.out.folder.ifEmpty( [] ) : [],
            run_qiime2 && !params.skip_abundance_tables ? QIIME2_EXPORT.out.abs_tsv.ifEmpty( [] ) : [],
            run_qiime2 && !params.skip_alpha_rarefaction && params.metadata ? "done" : "",
            run_qiime2 && !params.skip_diversity_indices && params.metadata ? QIIME2_DIVERSITY.out.depth.ifEmpty( [] ) : [],
            run_qiime2 && !params.skip_diversity_indices && params.metadata ? QIIME2_DIVERSITY.out.alpha.collect().ifEmpty( [] ) : [],
            run_qiime2 && !params.skip_diversity_indices && params.metadata ? QIIME2_DIVERSITY.out.beta.collect().ifEmpty( [] ) : [],
            run_qiime2 && !params.skip_diversity_indices && params.metadata ? QIIME2_DIVERSITY.out.adonis.collect().ifEmpty( [] ) : [],
            run_qiime2 && params.ancom && params.metadata ? QIIME2_ANCOM.out.ancom.collect().ifEmpty( [] ) : [],
            run_qiime2 && params.ancombc && params.metadata ? QIIME2_ANCOM.out.ancombc.collect().ifEmpty( [] ) : [],
            run_qiime2 && params.ancombc_formula && params.metadata ? QIIME2_ANCOM.out.ancombc_formula.collect().ifEmpty( [] ) : [],
            params.picrust ? PICRUST.out.pathways.ifEmpty( [] ) : [],
            params.sbdiexport ? SBDIEXPORT.out.sbditables.mix(SBDIEXPORTREANNOTATE.out.sbdiannottables).collect().ifEmpty( [] ) : [],
            !params.skip_taxonomy ? PHYLOSEQ_WORKFLOW.out.rds.map{meta,info,rds -> [rds]}.collect().ifEmpty( [] ) : []//meta before info is newly added but not tested
        )
        ch_versions    = ch_versions.mix(SUMMARY_REPORT.out.versions)
    }
*/
    //
    // Save input files in results folder
    //
    if ( params.input ) {
        file("${params.outdir}/input").mkdir()
        file("${params.input}").copyTo("${params.outdir}/input")
    }
    if ( params.metadata ) {
        file("${params.outdir}/input").mkdir()
        file("${params.metadata}").copyTo("${params.outdir}/input")
    }

    emit:
    runs_summary   =  ch_stats
    runs_asv_table =  DADA2_MERGE.out.asv
    runs_asv_tax   =  DADA2_TAXONOMY_WF.out.tax
    runs_asv_fasta =  ch_fasta 
    run_qtrim  = ch_filt_reads_q
    multiqc_report =  ch_multiqc_report_list      // MULTIQC.out.report.toList() // channel: /path/to/multiqc_report.html
    versions       =  ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
