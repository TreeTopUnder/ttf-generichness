process HOST_FILTER {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/samtools:1.21--h50ea8bc_0'
        : 'biocontainers/samtools:1.21--h50ea8bc_0'}"

    input:
    tuple val(meta), path(bam)
    val min_mapq

    output:
    tuple val(meta), path("*.nonhost*.fastq.gz"), emit: reads
    tuple val(meta), path("${prefix}.host_filter.tsv"), emit: counts
    path "versions.yml"                         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def host_q = (min_mapq as int) + 1
    if (meta.single_end) {
        """
        # Discard primary unique human alignments with MAPQ > ${min_mapq}
        # (paper BWA: higher than Q20; Bowtie2 end-to-end: MAPQ>20 ≈ unique).
        samtools view -F 2308 -q ${host_q} ${bam} | cut -f1 | sort -u > unique_host_qnames.txt
        n_unique=\$(wc -l < unique_host_qnames.txt | tr -d ' ')

        if [ "\$n_unique" -eq 0 ]; then
            samtools fastq -n -0 /dev/null -s /dev/null ${bam} | gzip > ${prefix}.nonhost.fastq.gz
        else
            samtools view -b -N unique_host_qnames.txt --output-unselected kept.bam -o discarded.bam ${bam}
            samtools fastq -n -0 /dev/null -s /dev/null kept.bam | gzip > ${prefix}.nonhost.fastq.gz
        fi

        n_kept=\$(gzip -dc ${prefix}.nonhost.fastq.gz | awk 'END { print int(NR/4) }')

        printf "sample\\tunique_host_qnames\\tkept_reads\\n" > ${prefix}.host_filter.tsv
        printf "${meta.id}\\t%s\\t%s\\n" "\$n_unique" "\$n_kept" >> ${prefix}.host_filter.tsv

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
        END_VERSIONS
        """
    } else {
        """
        samtools view -F 2308 -q ${host_q} ${bam} | cut -f1 | sort -u > unique_host_qnames.txt
        n_unique=\$(wc -l < unique_host_qnames.txt | tr -d ' ')

        if [ "\$n_unique" -eq 0 ]; then
            samtools fastq -n -0 /dev/null -s /dev/null -1 ${prefix}.nonhost_1.fastq.gz -2 ${prefix}.nonhost_2.fastq.gz ${bam}
        else
            samtools view -b -N unique_host_qnames.txt --output-unselected kept.bam -o discarded.bam ${bam}
            samtools fastq -n -0 /dev/null -s /dev/null -1 ${prefix}.nonhost_1.fastq.gz -2 ${prefix}.nonhost_2.fastq.gz kept.bam
        fi

        n_kept=\$(gzip -dc ${prefix}.nonhost_1.fastq.gz ${prefix}.nonhost_2.fastq.gz | awk 'END { print int(NR/4) }')

        printf "sample\\tunique_host_qnames\\tkept_reads\\n" > ${prefix}.host_filter.tsv
        printf "${meta.id}\\t%s\\t%s\\n" "\$n_unique" "\$n_kept" >> ${prefix}.host_filter.tsv

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
        END_VERSIONS
        """
    }

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    if (meta.single_end) {
        """
        echo '' | gzip > ${prefix}.nonhost.fastq.gz
        printf "sample\\tunique_host_qnames\\tkept_reads\\n${meta.id}\\t0\\t0\\n" > ${prefix}.host_filter.tsv

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
        END_VERSIONS
        """
    } else {
        """
        echo '' | gzip > ${prefix}.nonhost_1.fastq.gz
        echo '' | gzip > ${prefix}.nonhost_2.fastq.gz
        printf "sample\\tunique_host_qnames\\tkept_reads\\n${meta.id}\\t0\\t0\\n" > ${prefix}.host_filter.tsv

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
        END_VERSIONS
        """
    }
}
