#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { samplesheetToList } from 'plugin/nf-schema'
include { TTF_GENERICHNESS } from './workflows/generichness'

def helpMessage() {
    log.info(
        """
        ttf-generichness ${workflow.manifest.version}
        Microbial gene richness (IGC) for TreeTopFlow

        Research use only. Not for clinical or diagnostic use.

        Reproduces Guillén, Noguera-Julian et al., Mucosal Immunology 2019
        doi:10.1038/s41385-018-0083-7

        Required:
          --input             Samplesheet CSV with columns sample,fastq_1,fastq_2
          --outdir            Output directory (pipeline writes only here)
          --igc_bowtie2_index Prebuilt Bowtie2 IGC index dir/tarball (default aligner)
          --igc_bwa_index     Prebuilt BWA IGC index when --aligner bwa

        Host removal (unless --skip_host_removal):
          --host_aligner         bowtie2 (default, GRCh38_noalt_as .bt2/.bt2l) or bwa (paper)
          --host_bowtie2_index   Prebuilt Bowtie2 human index dir or prefix
          --host_bwa_index       Prebuilt BWA human index dir or tarball
          --host_fasta           Optional FASTA used to build the host index for host_aligner
          --host_min_mapq        Unique-host discard MAPQ > this (default 20)

        Optional:
          --aligner           bowtie2 (default, ttf-index .bt2l) or bwa (paper-faithful)
          --downsample_depth  Aligned units to retain (default 10000000)
        """.stripIndent()
    )
}

def hasValue(raw) {
    if (raw == null) {
        return false
    }
    def value = raw.toString().trim()
    return value && value != 'null' && value.toLowerCase() != 'false'
}

def resolveFile(raw) {
    if (raw == null) {
        return null
    }
    def value = raw.toString().trim()
    if (!value || value.toLowerCase() == 'null') {
        return null
    }
    if (value.startsWith('s3://') || value.startsWith('http://') || value.startsWith('https://')) {
        return file(value)
    }
    def candidate = file(value)
    if (candidate.exists()) {
        return candidate
    }
    def fromProject = file("${workflow.projectDir}/${value}")
    if (fromProject.exists()) {
        return fromProject
    }
    return candidate
}

def createReadsChannel(LinkedHashMap row) {
    def sample = row.sample?.toString()?.trim()
    if (!sample) {
        error "Samplesheet rows must include a non-empty 'sample' value"
    }
    def fq1 = resolveFile(row.fastq_1)
    if (!fq1) {
        error "Sample ${sample} is missing fastq_1"
    }
    def fq2raw = row.fastq_2?.toString()?.trim()
    def single_end = !fq2raw || fq2raw.toLowerCase() in ['null', 'none', 'na', '']
    def reads
    def meta = [id: sample, single_end: single_end]
    if (single_end) {
        reads = [fq1]
    } else {
        def fq2 = resolveFile(row.fastq_2)
        if (!fq2) {
            error "Sample ${sample} has fastq_2 set but the file could not be resolved"
        }
        reads = [fq1, fq2]
    }
    return [meta, reads]
}

workflow {
    workflow.onComplete = {
        log.info(workflow.success ? "ttf-generichness completed successfully (research use only)" : "ttf-generichness failed")
    }

    if (params.help) {
        helpMessage()
        exit 0
    }

    if (!params.outdir) {
        error "Missing required parameter --outdir"
    }

    if (!hasValue(params.input)) {
        error "Missing required parameter --input samplesheet CSV"
    }

    if (!(params.aligner.toString().trim().toLowerCase() in ['bwa', 'bowtie2'])) {
        error "Parameter --aligner must be one of: bwa, bowtie2"
    }

    if (!(params.host_aligner.toString().trim().toLowerCase() in ['bwa', 'bowtie2'])) {
        error "Parameter --host_aligner must be one of: bwa, bowtie2"
    }

    if (!(params.count_unit.toString().trim().toLowerCase() in ['fragment', 'read'])) {
        error "Parameter --count_unit must be one of: fragment, read"
    }

    ch_input = Channel
        .fromList(samplesheetToList(file(params.input).toString(), "${projectDir}/assets/schema_input.json"))
        .map { items ->
            def meta = items[0]
            def fq1 = items.size() > 1 ? items[1] : null
            def fq2 = items.size() > 2 ? items[2] : null
            def row = [sample: meta.id, fastq_1: fq1, fastq_2: fq2]
            createReadsChannel(row)
        }

    TTF_GENERICHNESS(ch_input)
}
