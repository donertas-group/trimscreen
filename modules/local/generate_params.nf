process GENERATE_PARAMS {
    label 'process_single'

    conda "conda-forge::python=3.13.2 conda-forge::scikit-bio=0.6.3 conda-forge::pandas=2.2.3 conda-forge::numpy=2.2.4 conda-forge::scipy=1.15.2"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/scikit-bio:0.6.3--60b3440d8dded0f7' :
        'community.wave.seqera.io/library/scikit-bio:0.6.3--d9c3c59e2ad6b2b9' }"

    input:
      val marker_size_min
      val minimum_overlap
      val screen_interval
      val read_length
      val FW_primer_len
      val RV_primer_len
      val trunclenf_range
      val trunclenr_range
      val skip_trim_screening
      val trunclenf
      val trunclenr

    output:
      path "summary_params_settings.csv", emit: params_csv

    script:
    def trunclen_arg = (trunclenf_range != '' &&
                       trunclenr_range != '') ?
                       "--trunclenf_range ${trunclenf_range} --trunclenr_range ${trunclenr_range}" : ""
    def skip_arg = skip_trim_screening ? "--skip_trim_screening --trunclenf ${trunclenf} --trunclenr ${trunclenr}" : ""
    """
    set -euo pipefail
    set -C  # prevent overwriting files

    generate_params.py --marker_size_min $marker_size_min \\
        --FW_primer_len $FW_primer_len --RV_primer_len $RV_primer_len \\
        --minimum_overlap $minimum_overlap \\
        --screen_interval $screen_interval \\
        ${trunclen_arg} \\
        ${skip_arg} \\
        --read_length $read_length -o .

    # Check if file has meaningful content (more than just a newline)
    file_size=\$(stat -c%s summary_params_settings.csv)

    if [ "\$file_size" -le 1 ]; then
        echo "ERROR: CSV file is empty or contains only a newline"
        exit 1
    fi
    """
}
