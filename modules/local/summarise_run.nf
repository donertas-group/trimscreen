process SUMMARISE_RUN {
    tag "$meta.run"
    label "process_single"

    conda "conda-forge::python=3.13.2 conda-forge::scikit-bio=0.6.3 conda-forge::pandas=2.2.3 conda-forge::numpy=2.2.4 conda-forge::scipy=1.15.2"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/scikit-bio:0.6.3--60b3440d8dded0f7' :
        'community.wave.seqera.io/library/scikit-bio:0.6.3--d9c3c59e2ad6b2b9' }"

    publishDir path: { "${params.outdir}/runs/${meta.run}" },
        mode: "$params.publish_dir_mode",
        pattern: "*.csv",
        saveAs: { filename -> task.process.endsWith('SUMMARISE_RAREFIED_RUN') ? filename.replace('.csv', '.rarefied.csv') : filename },
        enabled: params.publish_all_runs


    input:
    tuple val(meta), path(stats), path(asv), path(tax)
    each path(metadata)

    output:
    tuple val(meta), path("samplerun_summary.csv"), path("run_summary.csv"), emit: csv
    path "versions.yml"   , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def metadata_arg = metadata.name != 'NO_FILE' ? "-m ${metadata}" : ""
    """
    summarise_run.py -i $stats $asv $tax ${meta.run} ${metadata_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """


}


