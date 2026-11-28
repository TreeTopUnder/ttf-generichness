process STAGE_INDEX {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/52/52ccce28d2ab928ab862e25aae26314d69c8e38bd41ca9431c67ef05221348aa/data'
        : 'community.wave.seqera.io/library/coreutils_grep_gzip_lbzip2_pruned:838ba80435a629f8'}"

    input:
    tuple val(meta), path(source)

    output:
    tuple val(meta), path("index"), emit: index

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    mkdir -p index
    if [ -d "${source}" ]; then
        cp -a ${source}/. index/
    else
        case "${source}" in
            *.tar.gz|*.tgz)
                tar -xzf ${source} -C index
                ;;
            *.tar)
                tar -xf ${source} -C index
                ;;
            *)
                # Directory contents, a tarball, or a prefix glob of *.bt2 / *.bt2l files.
                cp -a ${source} index/
                ;;
        esac
    fi
    """

    stub:
    """
    mkdir -p index
    touch index/${meta.id}.amb index/${meta.id}.ann index/${meta.id}.bwt index/${meta.id}.pac index/${meta.id}.sa
    touch index/${meta.id}.1.bt2 index/${meta.id}.2.bt2 index/${meta.id}.3.bt2 index/${meta.id}.4.bt2
    touch index/${meta.id}.rev.1.bt2 index/${meta.id}.rev.2.bt2
    """
}
