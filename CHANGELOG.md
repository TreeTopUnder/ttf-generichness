# Changelog

All notable changes to this project are documented in this file.

## 0.1.1 - 2026-11-28

- Host removal: `--host_aligner bowtie2` (default) or `bwa`. Default matches the platform human Bowtie2 index (`GRCh38_noalt_as`, standard `.bt2` or large `.bt2l`). The paper used BWA vs human.
- New `--host_bowtie2_index` (dir, prefix, or tarball; `s3://` / `https://` / local) and `--host_min_mapq` (default 20). `--host_fasta` builds an index for the chosen host aligner (`BOWTIE2_BUILD` in the test profile).
- Same unique-host rule as 0.1.0: discard reads aligning uniquely to host with MAPQ > 20 and keep everything else. Bowtie2 MAPQ is not BWA MAPQ; under end-to-end defaults, MAPQ>20 roughly means unique.
- nf-core `bowtie2/align` aliased as `BOWTIE2_ALIGN_HOST` plus existing `HOST_FILTER` (`samtools`). Host mapping stays within 8 vCPU / 32 GB / 12 h.

## 0.1.0 - 2026-11-28

Initial TreeTopFlow gene-richness pipeline reproducing Guillén, Noguera-Julian *et al.*, *Mucosal Immunology* 2019 (doi:10.1038/s41385-018-0083-7).

- Samplesheet contract: CSV header `sample,fastq_1,fastq_2` (`fastq_2` optional for single-end; URIs may be `s3://`, `https://`, or local paths).
- Trimmomatic defaults LEADING:30 TRAILING:30 SLIDINGWINDOW:30:20 MINLEN:75; optional adapter clipping off.
- FastQC before and after trimming.
- Host removal: BWA-MEM vs a human index (dir, tarball, or FASTA-built); discard unique MAPQ > 20; `samtools` filter then FASTQ; `--skip_host_removal` supported.
- IGC mapping: `--aligner bowtie2` (default, ttf-index `.bt2l`; a substitute for the paper's BWA) or `bwa` (paper-faithful). Production indexes from ttf-index (`--igc_bowtie2_index` / `--igc_bwa_index`); unique primary MAPQ ≥ 20. Host removal remains BWA-MEM.
- Fragment (default) or read downsampling with a single seeded draw; extra nested depths (1M); gene presence, sparse length-normalised abundance.
- Cohort Scott Gaussian KDE; bimodal local-minimum LGC/HGC cutoff; do not reuse 621,808.
- MultiQC, `pipeline_info/` (trace, timeline, report, software versions), `manifest.json` / `md5sums.txt`.
- CI: helper-script tests and nf-core schema lint, Nextflow lint, stub-run, and a real `-profile test,docker` job.
