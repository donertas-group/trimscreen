process FILTER_RUNS {
    tag "filter"
    label "process_single"

    conda "conda-forge::python=3.13.2 conda-forge::scikit-bio=0.6.3 conda-forge::pandas=2.2.3 conda-forge::numpy=2.2.4 conda-forge::scipy=1.15.2"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/scikit-bio:0.6.3--60b3440d8dded0f7' :
        'community.wave.seqera.io/library/scikit-bio:0.6.3--d9c3c59e2ad6b2b9' }"

    input:
    path table
    val suffix

    output:
    tuple stdout, path("samplerun_summaries${suffix}.csv"), emit: filtered

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    filter_runs.py -i $table -o samplerun_summaries${suffix}.csv -n ${params.min_sample_reads}
    """
}
