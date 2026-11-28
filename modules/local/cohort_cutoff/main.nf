process COHORT_CUTOFF {
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/seaborn:0.12.2--pyhdfd78af_0'
        : 'biocontainers/seaborn:0.12.2--pyhdfd78af_0'}"

    input:
    path stats_files
    val downsample_depth
    val min_samples
    val keep_below_depth
    val richness_threshold

    output:
    path "gene_richness.tsv"            , emit: table
    path "threshold.json"               , emit: threshold
    path "gene_richness_density.png"    , emit: png
    path "gene_richness_density.svg"    , emit: svg
    path "gene_richness_mqc.tsv"        , emit: mqc
    path "versions.yml"                 , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def keep_flag = keep_below_depth ? '--keep-below-depth' : ''
    def thresh_flag = (richness_threshold != null && richness_threshold.toString() != '' && richness_threshold.toString() != 'null') ? "--richness-threshold ${richness_threshold}" : ''
    """
    estimate_cutoff.py \\
        --stats ${stats_files} \\
        --downsample-depth ${downsample_depth} \\
        --min-samples ${min_samples} \\
        ${keep_flag} \\
        ${thresh_flag} \\
        --out-tsv gene_richness.tsv \\
        --out-json threshold.json \\
        --out-png gene_richness_density.png \\
        --out-svg gene_richness_density.svg \\
        --out-mqc gene_richness_mqc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    echo -e "sample\\tinput_reads\\tpost_qc\\tpost_host\\taligned\\tmapped_frac\\trichness_${downsample_depth}\\tbelow_depth\\tclass" > gene_richness.tsv
    echo '{"status":"stub","threshold":null,"n_samples":0,"bandwidth_method":"scott"}' > threshold.json
    echo '<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10"/>' > gene_richness_density.svg
    printf '\\x89PNG\\r\\n\\x1a\\n' > gene_richness_density.png
    echo -e "# id: gene_richness\\nsample\\trichness\\tclass" > gene_richness_mqc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
