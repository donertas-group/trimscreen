process SUMMARY_REPORT {
    tag "$best_run"
    label 'process_single'

    conda "conda-forge::r-base=4.2.3 conda-forge::r-rmarkdown=2.22 conda-forge::r-tidyverse=2.0.0 conda-forge::r-knitr=1.43 conda-forge::r-ggplot2=3.4.2 conda-forge::r-dplyr=1.1.2"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mulled-v2-b2ec1fea5791d428eebb8c8ea7409c350d31dada:a447f6b7a6afde38352b24c30ae9cd6e39df95c4-1' :
        'biocontainers/mulled-v2-b2ec1fea5791d428eebb8c8ea7409c350d31dada:a447f6b7a6afde38352b24c30ae9cd6e39df95c4-1' }"

    input:
    path template
    tuple val(best_run), path(report), path(run_scores), path(sample_scores)
    path all_samples, stageAs: 'all_samples.csv'
    path scored_samples, stageAs: 'scored_samples.csv'
    path scored_runs, stageAs: 'scored_runs.csv'
    path screened_runs
    val quality_run
    val settings // parameters shown in the report, as JSON

    output:
    path "summary_report.html", emit: report
    path "versions.yml"       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    cat <<'END_SETTINGS' > settings.json
    ${settings}
    END_SETTINGS

    # Work on a copy, as R Markdown writes temporary files next to the template
    cp -L $template report_copy.Rmd
    export HOME="\$PWD"

    cat <<'END_RENDER' > render.R
    rmarkdown::render(
        "report_copy.Rmd",
        output_file = "summary_report.html",
        params = list(
            run_scores = "$run_scores", sample_scores = "$sample_scores", report = "$report",
            all_samples = "all_samples.csv", scored_samples = "scored_samples.csv", scored_runs = "scored_runs.csv",
            screened_runs = "$screened_runs", quality_run = "$quality_run", settings = "settings.json"
        )
    )
    END_RENDER
    Rscript render.R

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e 'cat(paste(R.version[c("major", "minor")], collapse = "."))')
        rmarkdown: \$(Rscript -e 'cat(as.character(packageVersion("rmarkdown")))')
    END_VERSIONS
    """
}
