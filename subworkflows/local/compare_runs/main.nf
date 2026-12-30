include { SUMMARISE_RUN                                              } from '../../../modules/local/summarise_run'
include { SUMMARISE_RUN as SUMMARISE_RAREFIED_RUN                    } from '../../../modules/local/summarise_run'
include { MERGE_SUMMARIES as MERGE_RUN_SUMMARIES                     } from '../../../modules/local/merge_summaries'
include { MERGE_SUMMARIES as MERGE_SAMPLERUN_SUMMARIES               } from '../../../modules/local/merge_summaries'
include { MERGE_SUMMARIES as MERGE_RAREFIED_RUN_SUMMARIES            } from '../../../modules/local/merge_summaries'
include { MERGE_SUMMARIES as MERGE_RAREFIED_SAMPLERUN_SUMMARIES      } from '../../../modules/local/merge_summaries'
include { FILTER_RUNS                                                } from '../../../modules/local/filter_runs'
include { RAREFY_RUNS                                                } from '../../../modules/local/rarefy_runs'
include { SCORE_BASED_OPTIMISATION                                   } from '../../../modules/local/score_based_optimisation'
include { SUMMARY_REPORT                                             } from '../../../modules/local/summary_report'

// Stop if no run is left to compare, warn if there are only one or two
def checkRunsLeft(run_ids) {
    def advice = "use `--trunclenf_range`, `--trunclenr_range` or decrease `--screen_interval` to screen more runs"
    if (run_ids.size() == 0) {
        error("No run is left to compare. A run is only compared if all its samples passed every step and have more than ${params.min_sample_reads} reads (`--min_sample_reads`). Please check the warnings above and remove samples that failed in every run, or ${advice}.")
    } else if (run_ids.size() == 1) {
        log.warn "Only one run (${run_ids[0]}) is left, so it is suggested without comparing it to other runs. Consider to ${advice}."
    } else if (run_ids.size() == 2) {
        log.warn "Only two runs (${run_ids.join(', ')}) are left to compare. Consider to ${advice}."
    } else {
        log.info "${run_ids.size()} runs left to compare"
    }
}

// Parameters shown in the summary report, as JSON
def reportSettings() {
    def names = [
        'input', 'metadata', 'enable_filter', 'skip_cutadapt', 'FW_primer', 'RV_primer',
        'marker_size_min', 'minimum_overlap', 'screen_interval', 'trunclenf_range', 'trunclenr_range',
        'subset_samples', 'seed', 'add_quality_based_trimming', 'trunc_qmin', 'trunc_rmin',
        'max_ee', 'min_len', 'max_len', 'sample_inference', 'min_len_asv', 'max_len_asv',
        'dada_ref_taxonomy', 'dada_taxonomy_rc', 'compare_rarefied_runs', 'min_sample_reads', 'min_read_counts'
    ]
    def settings = names.collectEntries { name -> [ name, params[name] == null ? 'not set' : params[name].toString() ] }
    return groovy.json.JsonOutput.toJson(settings) // on one line, as it is written into the script of the report
}

workflow COMPARE_RUNS {
    take:
    runs_summary
    runs_asv_table
    runs_asv_tax
    run_qtrim
    screened_runs // csv with all screened trimming lengths

    main:
    ch_run_data = runs_summary
        .combine(runs_asv_table, by:0)
        .combine(runs_asv_tax, by:0)

    def run_qtrim_string = run_qtrim
        .ifEmpty([[run: ''], []])
        .map { meta, file -> meta.run }
        .first()

    if (params.metadata) {
        ch_metadata = Channel.fromPath("${params.metadata}", checkIfExists: true)
    } else {
        ch_metadata = Channel.value(file('NO_FILE'))  // Creates a single-item channel
    }

    SUMMARISE_RUN (ch_run_data, ch_metadata)

    ch_run_table = SUMMARISE_RUN.out.csv

    MERGE_SAMPLERUN_SUMMARIES (
        ch_run_table.map { meta, samplerun_csv, run_csv -> samplerun_csv }.collect(),
        'samplerun_summaries'
    )

    MERGE_RUN_SUMMARIES (
        ch_run_table.map { meta, samplerun_csv, run_csv -> run_csv }.collect(),
        'run_summaries'
    )

    full_table = MERGE_SAMPLERUN_SUMMARIES.out.csv


    //
    // If run comparision is to be based on rarefied runs, filter by reads retention first and then rarefy
    //
    if (params.compare_rarefied_runs) {

        FILTER_RUNS( full_table, '.filtered' )

        ch_runs_filtered = FILTER_RUNS.out.filtered
            .map {stdout, csv -> stdout}
            .splitJson()
            .map { [it[0], it[1]] }


        // Safety check: count items and validate
        ch_runs_filtered
            .toList()
            .map { runs_list ->
                checkRunsLeft( runs_list.collect { id, depth -> id } )
                return runs_list
            }
            .flatMap { v -> v }
            .set { ch_runs_filtered_valid }


        logged = false
        ch_runs_filtered_valid.subscribe { value ->
            // only log for the first element
            if (!logged) {
                def reads = value[1]
                log.info "Rarefy filtered runs to ${reads} reads per sample."
                logged = true
            }
        }

        ch_runs_to_rarefy = ch_run_data
            .map { meta, stats, asv, tax -> [meta.run, meta, asv] }
            .join ( ch_runs_filtered_valid )
            .map { run, meta, asv, depth -> [meta, asv, depth]}


        RAREFY_RUNS(ch_runs_to_rarefy)

        asv_table_rarefied = RAREFY_RUNS.out.tsv

        ch_rarefied_run_data = runs_summary
            .combine(asv_table_rarefied, by:0)
            .combine(runs_asv_tax, by:0)

        SUMMARISE_RAREFIED_RUN( ch_rarefied_run_data, ch_metadata )
        ch_rarefied_run_table = SUMMARISE_RAREFIED_RUN.out.csv


        MERGE_RAREFIED_SAMPLERUN_SUMMARIES(
            ch_rarefied_run_table.map { meta, samplerun_csv, run_csv -> samplerun_csv }.collect(),
            'samplerun_summaries.filtered.rarefied')

        MERGE_RAREFIED_RUN_SUMMARIES(
            ch_rarefied_run_table.map { meta, samplerun_csv, run_csv -> run_csv }.collect(),
            'run_summaries.filtered.rarefied')

        scored_table = MERGE_RAREFIED_SAMPLERUN_SUMMARIES.out.csv
        scored_runs = MERGE_RAREFIED_RUN_SUMMARIES.out.csv

        SCORE_BASED_OPTIMISATION (scored_table, ch_metadata, run_qtrim_string)

    } else {

        ch_run_data
            .map { items -> items[0].run }
            .toList()
            .map { run_ids -> checkRunsLeft( run_ids ) }

        scored_table = full_table
        scored_runs = MERGE_RUN_SUMMARIES.out.csv

        SCORE_BASED_OPTIMISATION (scored_table, ch_metadata, run_qtrim_string)

    }

    //
    // MODULE: HTML report with plots, explaining the suggested run
    //
    if (!params.skip_summary_report) {
        SUMMARY_REPORT (
            file("${projectDir}/assets/summary_report.Rmd", checkIfExists: true),
            SCORE_BASED_OPTIMISATION.out.info
                .combine( SCORE_BASED_OPTIMISATION.out.scores )
                .map { best_run, report, run_scores, sample_scores ->
                    [ new groovy.json.JsonSlurper().parseText(best_run)[0], report, run_scores, sample_scores ]
                },
            full_table,
            scored_table,
            scored_runs,
            screened_runs,
            run_qtrim_string,
            reportSettings()
        )
    }

    emit:
    best_runs = SCORE_BASED_OPTIMISATION.out.info

}
