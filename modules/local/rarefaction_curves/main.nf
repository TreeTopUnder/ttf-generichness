process RAREFACTION_CURVES {
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.9--1'
        : 'biocontainers/python:3.9--1'}"

    input:
    path tables

    output:
    path "rarefaction_curves.tsv"      , emit: table
    path "rarefaction_curves.png"      , emit: png
    path "rarefaction_curves.svg"      , emit: svg
    path "rarefaction_curves_mqc.json" , emit: mqc
    path "versions.yml"                , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    plot_rarefaction.py \\
        --tables ${tables} \\
        --out-tsv rarefaction_curves.tsv \\
        --out-png rarefaction_curves.png \\
        --out-svg rarefaction_curves.svg \\
        --out-mqc rarefaction_curves_mqc.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    echo -e "sample\\tdepth\\treplicate\\tn_genes\\tn_genes_mean\\tn_genes_sd\\tis_full_depth" > rarefaction_curves.tsv
    echo -e "stub\\t0\\t1\\t0\\t0\\t0\\ttrue" >> rarefaction_curves.tsv
    echo '<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10"/>' > rarefaction_curves.svg
    printf '\\x89PNG\\r\\n\\x1a\\n' > rarefaction_curves.png
    printf '{"id":"rarefaction_curves","plot_type":"linegraph","data":{}}\\n' > rarefaction_curves_mqc.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
