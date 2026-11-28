process PIPELINE_MANIFEST {
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.9--1'
        : 'biocontainers/python:3.9--1'}"

    input:
    path files
    path versions
    path threshold_json
    val aligner
    val host_aligner
    val count_unit
    val downsample_depth

    output:
    path "md5sums.txt"  , emit: md5sums
    path "manifest.json", emit: manifest
    path "versions.yml" , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    build_manifest.py \\
        --files ${files} ${threshold_json} \\
        --versions ${versions} \\
        --threshold-json ${threshold_json} \\
        --pipeline-version ${workflow.manifest.version} \\
        --aligner ${aligner} \\
        --host-aligner ${host_aligner} \\
        --count-unit ${count_unit} \\
        --downsample-depth ${downsample_depth} \\
        --md5sums md5sums.txt \\
        --manifest manifest.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    build_manifest.py \\
        --files ${files} ${threshold_json} \\
        --versions ${versions} \\
        --threshold-json ${threshold_json} \\
        --pipeline-version ${workflow.manifest.version} \\
        --aligner ${aligner} \\
        --host-aligner ${host_aligner} \\
        --count-unit ${count_unit} \\
        --downsample-depth ${downsample_depth} \\
        --md5sums md5sums.txt \\
        --manifest manifest.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
