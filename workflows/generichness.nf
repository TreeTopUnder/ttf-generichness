include { FASTQC as FASTQC_RAW } from '../modules/nf-core/fastqc/main'
include { FASTQC as FASTQC_TRIM } from '../modules/nf-core/fastqc/main'
include { TRIMMOMATIC } from '../modules/nf-core/trimmomatic/main'
include { BWA_MEM as BWA_MEM_HOST } from '../modules/nf-core/bwa/mem/main'
include { BWA_MEM as BWA_MEM_IGC } from '../modules/nf-core/bwa/mem/main'
include { BWA_INDEX as BWA_INDEX_HOST } from '../modules/nf-core/bwa/index/main'
include { BWA_INDEX as BWA_INDEX_IGC } from '../modules/nf-core/bwa/index/main'
include { BOWTIE2_ALIGN as BOWTIE2_ALIGN_HOST } from '../modules/nf-core/bowtie2/align/main'
include { BOWTIE2_ALIGN as BOWTIE2_ALIGN_IGC } from '../modules/nf-core/bowtie2/align/main'
include { BOWTIE2_BUILD as BOWTIE2_BUILD_HOST } from '../modules/nf-core/bowtie2/build/main'
include { BOWTIE2_BUILD as BOWTIE2_BUILD_IGC } from '../modules/nf-core/bowtie2/build/main'
include { GUNZIP as GUNZIP_HOST } from '../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_IGC } from '../modules/nf-core/gunzip/main'
include { SAMTOOLS_VIEW } from '../modules/nf-core/samtools/view/main'
include { MULTIQC } from '../modules/nf-core/multiqc/main'
include { COUNT_FASTQ as COUNT_FASTQ_INPUT } from '../modules/local/count_fastq/main'
include { COUNT_FASTQ as COUNT_FASTQ_QC } from '../modules/local/count_fastq/main'
include { COUNT_FASTQ as COUNT_FASTQ_HOST } from '../modules/local/count_fastq/main'
include { HOST_FILTER } from '../modules/local/host_filter/main'
include { COUNT_RICHNESS } from '../modules/local/count_richness/main'
include { RAREFACTION_CURVES } from '../modules/local/rarefaction_curves/main'
include { COHORT_CUTOFF } from '../modules/local/cohort_cutoff/main'
include { PIPELINE_MANIFEST } from '../modules/local/pipeline_manifest/main'
include { STAGE_INDEX as STAGE_INDEX_HOST } from '../modules/local/stage_index/main'
include { STAGE_INDEX as STAGE_INDEX_IGC } from '../modules/local/stage_index/main'

def hasValue(raw) {
    if (raw == null) {
        return false
    }
    def value = raw.toString().trim()
    return value && value != 'null' && value.toLowerCase() != 'false'
}

def as_singleton(ch) {
    // collect() turns one [meta, path] emission into a reusable value tuple.
    ch.collect()
}

def existing_paths(pattern) {
    def hit = file(pattern)
    if (hit instanceof Collection) {
        return hit.findAll { path ->
            try {
                return path.exists()
            } catch (Exception ignored) {
                return true
            }
        }
    }
    try {
        return hit.exists() ? [hit] : []
    } catch (Exception ignored) {
        return [hit]
    }
}

def resolveBowtie2Index(raw) {
    // Dir, tarball, or index prefix. Collects both standard *.bt2 and large *.bt2l.
    def value = raw.toString().trim()
    def lower = value.toLowerCase()
    if (lower.endsWith('.tar') || lower.endsWith('.tgz') || lower.endsWith('.tar.gz')) {
        return file(value)
    }
    def src = file(value)
    try {
        if (src.exists() && src.isDirectory()) {
            return src
        }
    } catch (Exception ignored) {
    }
    def collected = []
    collected.addAll(existing_paths("${value}*.bt2"))
    collected.addAll(existing_paths("${value}*.bt2l"))
    if (!collected) {
        collected.addAll(existing_paths("${value}/*.bt2"))
        collected.addAll(existing_paths("${value}/*.bt2l"))
    }
    collected = collected.unique()
    if (collected) {
        return collected.size() == 1 ? collected[0] : collected
    }
    return src
}

workflow TTF_GENERICHNESS {
    take:
    ch_reads

    main:
    ch_versions = Channel.empty()
    ch_multiqc  = Channel.empty()

    COUNT_FASTQ_INPUT(ch_reads.map { meta, reads -> [meta, reads, 'input'] })
    ch_versions = ch_versions.mix(COUNT_FASTQ_INPUT.out.versions)

    FASTQC_RAW(ch_reads)
    ch_versions = ch_versions.mix(FASTQC_RAW.out.versions)
    ch_multiqc  = ch_multiqc.mix(FASTQC_RAW.out.zip.collect { it[1] }.ifEmpty([]))

    TRIMMOMATIC(ch_reads)
    ch_versions = ch_versions.mix(TRIMMOMATIC.out.versions)
    ch_trimmed  = TRIMMOMATIC.out.trimmed_reads
    ch_multiqc  = ch_multiqc.mix(TRIMMOMATIC.out.summary.collect { it[1] }.ifEmpty([]))
    ch_multiqc  = ch_multiqc.mix(TRIMMOMATIC.out.out_log.collect { it[1] }.ifEmpty([]))

    FASTQC_TRIM(ch_trimmed)
    ch_versions = ch_versions.mix(FASTQC_TRIM.out.versions)
    ch_multiqc  = ch_multiqc.mix(FASTQC_TRIM.out.zip.collect { it[1] }.ifEmpty([]))

    COUNT_FASTQ_QC(ch_trimmed.map { meta, reads -> [meta, reads, 'postqc'] })
    ch_versions = ch_versions.mix(COUNT_FASTQ_QC.out.versions)

    dummy_fasta = Channel.value([[id: 'dummy'], []])

    host_aligner = params.host_aligner.toString().trim().toLowerCase()
    if (!(host_aligner in ['bwa', 'bowtie2'])) {
        error "Parameter --host_aligner must be 'bwa' or 'bowtie2'"
    }

    if (params.skip_host_removal) {
        ch_microbial = ch_trimmed
    } else if (host_aligner == 'bowtie2') {
        if (hasValue(params.host_bowtie2_index)) {
            STAGE_INDEX_HOST(Channel.of([[id: 'host'], resolveBowtie2Index(params.host_bowtie2_index)]))
            ch_host_index = as_singleton(STAGE_INDEX_HOST.out.index)
            ch_host_fasta = dummy_fasta
        } else if (hasValue(params.host_fasta)) {
            host_fa = file(params.host_fasta)
            if (host_fa.name.endsWith('.gz')) {
                GUNZIP_HOST(Channel.of([[id: 'host'], host_fa]))
                ch_versions = ch_versions.mix(GUNZIP_HOST.out.versions)
                BOWTIE2_BUILD_HOST(GUNZIP_HOST.out.gunzip)
                ch_host_fasta = as_singleton(GUNZIP_HOST.out.gunzip)
            } else {
                BOWTIE2_BUILD_HOST(Channel.of([[id: 'host'], host_fa]))
                ch_host_fasta = Channel.value([[id: 'host'], host_fa])
            }
            ch_versions   = ch_versions.mix(BOWTIE2_BUILD_HOST.out.versions)
            ch_host_index = as_singleton(BOWTIE2_BUILD_HOST.out.index)
        } else {
            def hint = hasValue(params.host_bwa_index) ? " (a BWA index was set; pass --host_aligner bwa or --host_bowtie2_index)" : ""
            error "Bowtie2 host removal requires --host_bowtie2_index or --host_fasta${hint} (or set --skip_host_removal)"
        }

        BOWTIE2_ALIGN_HOST(
            ch_trimmed,
            ch_host_index,
            ch_host_fasta,
            false,
            false
        )
        ch_versions = ch_versions.mix(BOWTIE2_ALIGN_HOST.out.versions)
        ch_multiqc  = ch_multiqc.mix(BOWTIE2_ALIGN_HOST.out.log.collect { it[1] }.ifEmpty([]))
        ch_host_bam = BOWTIE2_ALIGN_HOST.out.bam
    } else {
        if (hasValue(params.host_bwa_index)) {
            STAGE_INDEX_HOST(Channel.of([[id: 'host'], file(params.host_bwa_index)]))
            ch_host_index = as_singleton(STAGE_INDEX_HOST.out.index)
            ch_host_fasta = dummy_fasta
        } else if (hasValue(params.host_fasta)) {
            host_fa = file(params.host_fasta)
            if (host_fa.name.endsWith('.gz')) {
                GUNZIP_HOST(Channel.of([[id: 'host'], host_fa]))
                ch_versions = ch_versions.mix(GUNZIP_HOST.out.versions)
                BWA_INDEX_HOST(GUNZIP_HOST.out.gunzip)
                ch_host_fasta = as_singleton(GUNZIP_HOST.out.gunzip)
            } else {
                BWA_INDEX_HOST(Channel.of([[id: 'host'], host_fa]))
                ch_host_fasta = Channel.value([[id: 'host'], host_fa])
            }
            ch_versions   = ch_versions.mix(BWA_INDEX_HOST.out.versions)
            ch_host_index = as_singleton(BWA_INDEX_HOST.out.index)
        } else {
            def hint = hasValue(params.host_bowtie2_index) ? " (a Bowtie2 index was set; pass --host_aligner bowtie2 or --host_bwa_index)" : ""
            error "BWA host removal requires --host_bwa_index or --host_fasta${hint} (or set --skip_host_removal)"
        }

        BWA_MEM_HOST(
            ch_trimmed,
            ch_host_index,
            ch_host_fasta,
            false
        )
        ch_versions = ch_versions.mix(BWA_MEM_HOST.out.versions)
        ch_host_bam = BWA_MEM_HOST.out.bam
    }

    if (!params.skip_host_removal) {
        HOST_FILTER(
            ch_host_bam,
            params.host_min_mapq
        )
        ch_versions  = ch_versions.mix(HOST_FILTER.out.versions)
        ch_microbial = HOST_FILTER.out.reads
        ch_multiqc   = ch_multiqc.mix(HOST_FILTER.out.counts.collect { it[1] }.ifEmpty([]))
    }

    COUNT_FASTQ_HOST(ch_microbial.map { meta, reads -> [meta, reads, 'posthost'] })
    ch_versions = ch_versions.mix(COUNT_FASTQ_HOST.out.versions)

    aligner = params.aligner.toString().trim().toLowerCase()
    if (!(aligner in ['bwa', 'bowtie2'])) {
        error "Parameter --aligner must be 'bwa' or 'bowtie2'"
    }

    if (aligner == 'bwa') {
        if (hasValue(params.igc_bwa_index)) {
            STAGE_INDEX_IGC(Channel.of([[id: 'igc'], file(params.igc_bwa_index)]))
            ch_igc_index = as_singleton(STAGE_INDEX_IGC.out.index)
            ch_igc_fasta = dummy_fasta
        } else if (hasValue(params.igc_fasta)) {
            igc_fa = file(params.igc_fasta)
            if (igc_fa.name.endsWith('.gz')) {
                GUNZIP_IGC(Channel.of([[id: 'igc'], igc_fa]))
                ch_versions = ch_versions.mix(GUNZIP_IGC.out.versions)
                BWA_INDEX_IGC(GUNZIP_IGC.out.gunzip)
                ch_igc_fasta = as_singleton(GUNZIP_IGC.out.gunzip)
            } else {
                BWA_INDEX_IGC(Channel.of([[id: 'igc'], igc_fa]))
                ch_igc_fasta = Channel.value([[id: 'igc'], igc_fa])
            }
            ch_versions = ch_versions.mix(BWA_INDEX_IGC.out.versions)
            ch_igc_index = as_singleton(BWA_INDEX_IGC.out.index)
        } else {
            error "BWA IGC mapping requires --igc_bwa_index (production) or --igc_fasta (test builds only)"
        }

        BWA_MEM_IGC(
            ch_microbial,
            ch_igc_index,
            ch_igc_fasta,
            false
        )
        ch_versions = ch_versions.mix(BWA_MEM_IGC.out.versions)
        ch_igc_bam  = BWA_MEM_IGC.out.bam
    } else {
        if (hasValue(params.igc_bowtie2_index)) {
            STAGE_INDEX_IGC(Channel.of([[id: 'igc'], resolveBowtie2Index(params.igc_bowtie2_index)]))
            ch_igc_index = as_singleton(STAGE_INDEX_IGC.out.index)
            ch_igc_fasta = dummy_fasta
        } else if (hasValue(params.igc_fasta)) {
            igc_fa = file(params.igc_fasta)
            if (igc_fa.name.endsWith('.gz')) {
                GUNZIP_IGC(Channel.of([[id: 'igc'], igc_fa]))
                ch_versions = ch_versions.mix(GUNZIP_IGC.out.versions)
                BOWTIE2_BUILD_IGC(GUNZIP_IGC.out.gunzip)
                ch_igc_fasta = as_singleton(GUNZIP_IGC.out.gunzip)
            } else {
                BOWTIE2_BUILD_IGC(Channel.of([[id: 'igc'], igc_fa]))
                ch_igc_fasta = Channel.value([[id: 'igc'], igc_fa])
            }
            ch_versions  = ch_versions.mix(BOWTIE2_BUILD_IGC.out.versions)
            ch_igc_index = as_singleton(BOWTIE2_BUILD_IGC.out.index)
        } else {
            error "Bowtie2 IGC mapping requires --igc_bowtie2_index (production) or --igc_fasta (test builds only)"
        }

        BOWTIE2_ALIGN_IGC(
            ch_microbial,
            ch_igc_index,
            ch_igc_fasta,
            false,
            false
        )
        ch_versions = ch_versions.mix(BOWTIE2_ALIGN_IGC.out.versions)
        ch_multiqc  = ch_multiqc.mix(BOWTIE2_ALIGN_IGC.out.log.collect { it[1] }.ifEmpty([]))
        ch_igc_bam  = BOWTIE2_ALIGN_IGC.out.bam
    }

    SAMTOOLS_VIEW(
        ch_igc_bam.map { meta, bam -> [meta, bam, []] },
        [[:], []],
        [],
        ''
    )
    ch_versions = ch_versions.mix(SAMTOOLS_VIEW.out.versions)

    COUNT_RICHNESS(
        SAMTOOLS_VIEW.out.sam
            .join(COUNT_FASTQ_INPUT.out.nreads)
            .join(COUNT_FASTQ_QC.out.nreads)
            .join(COUNT_FASTQ_HOST.out.nreads),
        params.min_mapq,
        params.count_unit,
        params.downsample_depth,
        params.extra_depths,
        params.seed,
        params.min_reads_per_gene,
        params.rarefaction_depths,
        params.rarefaction_seed,
        params.rarefaction_replicates
    )
    ch_versions = ch_versions.mix(COUNT_RICHNESS.out.versions)

    RAREFACTION_CURVES(
        COUNT_RICHNESS.out.rarefaction.map { _meta, tsv -> tsv }.collect()
    )
    ch_versions = ch_versions.mix(RAREFACTION_CURVES.out.versions)
    ch_multiqc  = ch_multiqc.mix(RAREFACTION_CURVES.out.mqc)
    ch_multiqc  = ch_multiqc.mix(RAREFACTION_CURVES.out.png)

    COHORT_CUTOFF(
        COUNT_RICHNESS.out.stats_json.map { _meta, stats -> stats }.collect(),
        params.downsample_depth,
        params.min_samples_for_cutoff,
        params.keep_below_depth,
        params.richness_threshold != null ? params.richness_threshold : ''
    )
    ch_versions = ch_versions.mix(COHORT_CUTOFF.out.versions)
    ch_multiqc  = ch_multiqc.mix(COHORT_CUTOFF.out.mqc)
    ch_multiqc  = ch_multiqc.mix(COHORT_CUTOFF.out.png)
    ch_multiqc  = ch_multiqc.mix(COHORT_CUTOFF.out.table)

    ch_tool_versions = ch_versions
        .map { path -> path.text }
        .unique()
        .collectFile(name: 'tool_versions.yml', newLine: true)
        .ifEmpty(file("${projectDir}/assets/EMPTY_VERSIONS.yml"))

    ch_versions
        .map { path -> path.text }
        .unique()
        .mix(
            Channel.of(
                """
                Workflow:
                    ttf-generichness: ${workflow.manifest.version}
                    nextflow: ${workflow.nextflow.version}
                """.stripIndent()
            )
        )
        .collectFile(
            name: 'software_versions.yml',
            storeDir: "${params.outdir}/pipeline_info",
            sort: true,
            newLine: true
        )

    ch_mqc_config = Channel.fromPath("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)

    MULTIQC(
        ch_multiqc.collect(),
        ch_mqc_config.toList(),
        [],
        [],
        [],
        []
    )
    ch_versions = ch_versions.mix(MULTIQC.out.versions)

    ch_manifest_inputs = COHORT_CUTOFF.out.table
        .mix(COHORT_CUTOFF.out.png)
        .mix(COHORT_CUTOFF.out.svg)
        .mix(COUNT_RICHNESS.out.gene_counts.map { _meta, counts -> counts })
        .mix(RAREFACTION_CURVES.out.table)
        .mix(RAREFACTION_CURVES.out.png)
        .mix(RAREFACTION_CURVES.out.svg)
        .mix(MULTIQC.out.report)
        .collect()

    PIPELINE_MANIFEST(
        ch_manifest_inputs,
        ch_tool_versions,
        COHORT_CUTOFF.out.threshold,
        aligner,
        host_aligner,
        params.count_unit,
        params.downsample_depth
    )

    emit:
    richness    = COHORT_CUTOFF.out.table
    rarefaction = RAREFACTION_CURVES.out.table
    versions    = ch_versions
}
