include { PROCESS_AMPLICONS                                       } from '../process_amplicons/main'
include { PROCESS_AMPLICONS as PROCESS_AMPLICONS_RERUN          } from '../process_amplicons/main'
include { GENERATE_PARAMS                                           } from '../../../modules/local/generate_params'
include { COMPARE_RUNS                                              } from '../../../subworkflows/local/compare_runs/main'


workflow TRIM_SCREENING {
    take:
    ch_samplesheet
    
    main:
    // Input
    if (params.metadata) {
        //ch_metadata = Channel.fromPath("${params.metadata}", checkIfExists: true)
        ch_metadata = Channel
            .fromPath(params.metadata, checkIfExists: true)
            .splitCsv(header: true)
    
        ch_metadata_samples = ch_metadata.filter { row -> row.condition == "sample" }
            .map { row -> 
                // Normalize the string: lowercase it and take the first character
                def val = row.replicated?.toString()?.toLowerCase()?.trim()
                def isReplicated = (val == 'true' || val == 't')
            
                return [row.sampleID, isReplicated]
            }

    } else { 
        ch_metadata = Channel.empty() 
        ch_metadata_samples = Channel.empty()
    }


    //def skip_comparison = params.skip_run_comparison || params.skip_trim_screening
    
    // generate sets of parameters based on input ranges
    FW_primer_len = (params.FW_primer && !params.skip_cutadapt) ? params.FW_primer.size() : 0
    RV_primer_len = (params.RV_primer && !params.skip_cutadapt) ? params.RV_primer.size() : 0

    trunclenf_range = params.trunclenf_range ?: ""
    trunclenr_range = params.trunclenr_range ?: ""

    // restrict to samples only; without screening there is no re-run on all samples, so controls are kept
    if (params.metadata && !params.skip_trim_screening) {
        ch_samplesheet_samples = ch_samplesheet
            .map { meta, read1, read2 -> [meta.id, [meta, read1, read2]] }
            .join (ch_metadata_samples)
            .map { id, tuple, replicated -> [tuple, replicated] }            
    
    } else {     
        ch_samplesheet_samples = ch_samplesheet.map { tuple -> [tuple, false] } 
    }

    // Read length per sample: longest of the first 1000 forward reads, as single reads can be much shorter.
    // The shortest of these values is used for screening, so that the lengths suit all samples.
    ch_read_length = ch_samplesheet_samples
        .map { sample, replicated -> [sample[0].id, sample[1]] }
        .splitFastq(record: true, limit: 1000, elem: 1)
        .map { id, record -> [id, record.readString.length()] }
        .groupTuple()
        .map { id, lengths -> [id, lengths.max()] }
        .toList()
        .map { sample_lengths ->
            if (!sample_lengths) {
                error "Could not determine the read length: no reads found. Please check that the FASTQ files are not empty and that the sample names in `--input` and `--metadata` match."
            }
            def shortest = sample_lengths.min { item -> item[1] }
            def longest = sample_lengths.max { item -> item[1] }
            if (shortest[1] != longest[1] && !params.skip_trim_screening) {
                log.warn "Samples have different read lengths, from ${shortest[1]} (${shortest[0]}) to ${longest[1]} (${longest[0]}). The shortest is used for screening."
            }
            return shortest[1]
        }

    // Report extracted read length:
    if (!params.skip_trim_screening) {
        ch_read_length.subscribe { read_len ->
            log.info "Read length used for screening: ${read_len}"
        }
    }

    // Screening skipped without fixed lengths: only the quality-based run is processed
    def quality_only = params.skip_trim_screening && params.add_quality_based_trimming && params.trunclenf == null

    if (quality_only) {
        ch_params = Channel.empty()
    } else {
        GENERATE_PARAMS (
            params.marker_size_min ?: 0, // only used if lengths are chosen automatically
            params.minimum_overlap, 
            params.screen_interval, 
            ch_read_length,
            FW_primer_len,
            RV_primer_len,
            trunclenf_range,
            trunclenr_range,
            params.skip_trim_screening ?: false,
            params.trunclenf ?: 0, // fixed lengths, only used with --skip_trim_screening
            params.trunclenr ?: 0
        )

        ch_params = GENERATE_PARAMS.out.params_csv
            .splitCsv(header: true, sep: ',')
            .map { row -> 
                def run_type = row.run_type ?: "screened" 
                return tuple(row.run, row.trunclenf, row.trunclenr, run_type) } 
    }

    // Subset samples 
    ch_is_best_run = quality_only ? Channel.of("quality_based") : ch_params
        .map { run, trunclenf, trunclenr, run_type -> run_type }
        .unique()

    subset_samples = params.subset_samples ?: false

    ch_samplesheet_subset = ch_samplesheet_samples.collect()
        .combine (ch_is_best_run)
        .map { tuple ->
            def run_type = tuple[-1]
            def all_items = tuple[0..-2].collate(2)

            // DEBUG: Check the structure
            //log.info "DEBUG: all_items size = ${all_items.size()}"
            //log.info "DEBUG: first item = ${all_items[0]}"
            //log.info "DEBUG: first item class = ${all_items[0].getClass()}"

            if (subset_samples && run_type == "screened" ) {
                // Sort by sample ID first, so that the seeded shuffle does not depend on input order
                def rng = new Random(params.seed as long)
                all_items = all_items.sort(false) { item -> item[0][0].id }
                // Replicates come first, shuffled within each group
                def replicates = all_items.findAll { item -> item[1] }.collect { item -> item[0] }.shuffled(rng)
                def non_replicates = all_items.findAll { item -> !item[1] }.collect { item -> item[0] }.shuffled(rng)
                def sorted_samples = replicates + non_replicates
                
                if (subset_samples < sorted_samples.size()) {
                    log.info "Selecting ${subset_samples} samples (prioritizing ${replicates.size()} replicates) out of ${sorted_samples.size()} total"
                    return sorted_samples.take(subset_samples)
                } else {
                    log.info "Requested ${subset_samples} samples but only ${sorted_samples.size()} available - using all samples for screening"
                    return sorted_samples
                }
            } else {
                def all_samples = all_items.collect { item -> item[0]}
                log.info params.skip_trim_screening ?
                    "Screening is skipped: processing all ${all_samples.size()} samples, including controls" :
                    "Using all ${all_samples.size()} non-control samples for screening"
                return all_samples
            }
        }
        .flatMap { it }

    // Check the number of individual runs before running the workflow
    ch_samplesheet_subset
        .combine(ch_params.mix( params.add_quality_based_trimming ? Channel.of(["run_qualitybased"]) : Channel.empty() ))
        .count()
        .subscribe { count ->
            if (count > 10000) {
                log.warn """
        ================================================================================
        WARNING: Too many sample-runs 
        ================================================================================
        Sample numbers and parameter settings result in ${count} sample-runs.
        This can take a long time to finish, or take too much computing resources.
        
        Recommendations:
        - Consider subsetting your samples further with `--subset_samples`
        - Reduce the number of parameters to be screened by 
          1. increasing `--screen_interval` or
          2. adjusting `--trunclenf_range` and/or `--trunclenr_range`
        ================================================================================
                """
            } else {
                log.info "Number of sample-runs: ${count}"
            }
        }


    // Process the samples with each set of trimming lengths
    PROCESS_AMPLICONS(ch_samplesheet_subset, ch_params, false)

    ch_runs_summary = PROCESS_AMPLICONS.out.runs_summary
    ch_runs_asv_table = PROCESS_AMPLICONS.out.runs_asv_table
    ch_runs_asv_tax = PROCESS_AMPLICONS.out.runs_asv_tax
    ch_run_qtrim = PROCESS_AMPLICONS.out.run_qtrim
 
    //
    // SUBWORKFLOW: Compare runs 
    //
    if (!params.skip_run_comparison) {
        COMPARE_RUNS ( 
            ch_runs_summary, 
            ch_runs_asv_table, 
            ch_runs_asv_tax, 
            ch_run_qtrim
        )

        // Process comparison results to identify best run
        COMPARE_RUNS.out
            .map{ stdout, report -> stdout }
            .splitJson()
            .flatten()
            .set{ ch_best_run }

    } else {
        // No run is suggested if comparison is skipped
        ch_best_run = Channel.empty()
    }


    //
    // SUBWORKFLOW: Re-run the suggested run on all samples (including controls)
    //
    if (params.rerun_best_run && !params.skip_run_comparison) {

        // Create updated metadata channel with run_type = "suggested" for best runs
        ch_best_run_annotated = ch_best_run
            .map { run -> [run, "suggested"] }        

        // The quality-based run is not in ch_params, so its lengths are added here
        ch_params_best = ch_params
            .map {run, trunclenf, trunclenr, run_type -> [run, trunclenf, trunclenr] }
            .mix( ch_run_qtrim.map { meta, reads -> [meta.run, meta.trunclenf, meta.trunclenr] } )
            .unique { item -> item[0] }
            .join( ch_best_run_annotated )

        // Re-run the suggested run on all samples and publish it to best_run/
        PROCESS_AMPLICONS_RERUN(ch_samplesheet, ch_params_best, true)
    
    }



    emit:
    best_run         = ch_best_run
    multiqc_report   = PROCESS_AMPLICONS.out.multiqc_report
    versions         = PROCESS_AMPLICONS.out.versions
    /*
    runs_summary     = PROCESS_AMPLICONS.out.runs_summary
    runs_asv_table   = PROCESS_AMPLICONS.out.runs_asv_table
    runs_asv_tax     = PROCESS_AMPLICONS.out.runs_asv_tax
    best_asv_fasta   = ch_best_fasta
    comparison_results = params.skip_run_comparison ? Channel.empty() : COMPARE_RUNS.out
    */
}

