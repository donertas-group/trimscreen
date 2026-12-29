process MERGE_SUMMARIES {
    tag "merge"
    label "process_single"

    conda "conda-forge::python=3.13.2 conda-forge::scikit-bio=0.6.3 conda-forge::pandas=2.2.3 conda-forge::numpy=2.2.4 conda-forge::scipy=1.15.2"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/scikit-bio:0.6.3--60b3440d8dded0f7' :
        'community.wave.seqera.io/library/scikit-bio:0.6.3--d9c3c59e2ad6b2b9' }"

    input:
    path(csv_files, stageAs: 'summary_?.csv')
    val filename

    output:
    path "${filename}.csv" , emit: csv

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    merge_summaries.py -i summary_*.csv -o ${filename}.csv
    """
}
