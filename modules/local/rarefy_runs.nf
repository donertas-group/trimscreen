process RAREFY_RUNS {
    tag "rarefy $meta.run"
    label "process_single"

    conda "conda-forge::python=3.13.2 conda-forge::scikit-bio=0.6.3 conda-forge::pandas=2.2.3 conda-forge::numpy=2.2.4 conda-forge::scipy=1.15.2"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/scikit-bio:0.6.3--60b3440d8dded0f7' :
        'community.wave.seqera.io/library/scikit-bio:0.6.3--d9c3c59e2ad6b2b9' }"

    publishDir path: { "${params.outdir}/runs/${meta.run}/dada2" },
        mode: params.publish_dir_mode,
        pattern: "*.tsv.gz",
        enabled: params.publish_all_runs


    input:
    tuple val(meta), path(asv_table), val(depth)

    output:
    tuple val(meta), path("ASV_table_rarefied.tsv.gz"), emit: tsv

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    rarefy_runs.py -i $asv_table -d $depth
    """
}

