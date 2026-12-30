process SCORE_BASED_OPTIMISATION {
    tag "decide"
    label "process_single"

    conda "conda-forge::python=3.13.2 conda-forge::scikit-bio=0.6.3 conda-forge::pandas=2.2.3 conda-forge::numpy=2.2.4 conda-forge::scipy=1.15.2"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/scikit-bio:0.6.3--60b3440d8dded0f7' :
        'community.wave.seqera.io/library/scikit-bio:0.6.3--d9c3c59e2ad6b2b9' }"

    input:
    path table
    path metadata
    val run_id

    output:
    tuple stdout, path("report.txt"), emit: info
    tuple path("run_scores.csv"), path("sample_scores.csv"), emit: scores

    when:
    task.ext.when == null || task.ext.when

    script:
    def qrun_param = run_id != '' ? "-q ${run_id}" : ""
    def primer_args = params.skip_cutadapt ? "--skip_cutadapt" : "--FW_primer '${params.FW_primer}' --RV_primer '${params.RV_primer}'"
    """
    score_based_optimisation.py -i $table -m $metadata ${qrun_param} ${primer_args} --metrics retained_reads_percent shannon_Genus --metric_directions + + --metric_weights 0.5 1
    """

}
