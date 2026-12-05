process COUNT_RICHNESS {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.9--1'
        : 'biocontainers/python:3.9--1'}"

    input:
    tuple val(meta), path(sam), path(input_nreads), path(postqc_nreads), path(posthost_nreads)
    val min_mapq
    val count_unit
    val downsample_depth
    val extra_depths
    val seed
    val min_reads_per_gene
    val rarefaction_depths
    val rarefaction_seed
    val rarefaction_replicates

    output:
    tuple val(meta), path("${prefix}.gene_counts.tsv.gz"), emit: gene_counts
    tuple val(meta), path("${prefix}.sample_stats.tsv")  , emit: stats_tsv
    tuple val(meta), path("${prefix}.sample_stats.json") , emit: stats_json
    tuple val(meta), path("${prefix}.rarefaction.tsv")   , emit: rarefaction
    path "versions.yml"                                 , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def se_flag = meta.single_end ? '--single-end' : ''
    """
    downsample_and_count.py \\
        --sam ${sam} \\
        --sample ${meta.id} \\
        --min-mapq ${min_mapq} \\
        --count-unit ${count_unit} \\
        --downsample-depth ${downsample_depth} \\
        --extra-depths '${extra_depths}' \\
        --seed ${seed} \\
        --min-reads-per-gene ${min_reads_per_gene} \\
        --input-reads-file ${input_nreads} \\
        --post-qc-file ${postqc_nreads} \\
        --post-host-file ${posthost_nreads} \\
        ${se_flag} \\
        --gene-counts ${prefix}.gene_counts.tsv.gz \\
        --stats-tsv ${prefix}.sample_stats.tsv \\
        --stats-json ${prefix}.sample_stats.json \\
        --rarefaction-depths '${rarefaction_depths}' \\
        --rarefaction-seed ${rarefaction_seed} \\
        --rarefaction-replicates ${rarefaction_replicates} \\
        --rarefaction-tsv ${prefix}.rarefaction.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "gene_id\\tcount\\tlength\\tcopy_number\\trel_abundance" | gzip > ${prefix}.gene_counts.tsv.gz
    echo -e "sample\\tinput_reads\\tpost_qc\\tpost_host\\taligned\\tmapped_frac\\tbelow_depth\\trichness_${downsample_depth}" > ${prefix}.sample_stats.tsv
    echo -e "${meta.id}\\t0\\t0\\t0\\t0\\t0\\ttrue\\t0" >> ${prefix}.sample_stats.tsv
    printf '{"sample":"%s","input_reads":0,"post_qc":0,"post_host":0,"aligned":0,"mapped_frac":0,"below_depth":true,"richness":{"%s":0},"count_unit":"%s","downsample_depth":%s,"seed":%s,"richness_available":0}\\n' \\
        "${meta.id}" "${downsample_depth}" "${count_unit}" "${downsample_depth}" "${seed}" > ${prefix}.sample_stats.json
    echo -e "sample\\tdepth\\treplicate\\tn_genes\\tn_genes_mean\\tn_genes_sd\\tis_full_depth" > ${prefix}.rarefaction.tsv
    echo -e "${meta.id}\\t0\\t1\\t0\\t0\\t0\\ttrue" >> ${prefix}.rarefaction.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
