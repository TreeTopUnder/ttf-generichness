# ttf-generichness

Microbial gene richness against the integrated gene catalog (IGC) — a Nextflow DSL2 pipeline for TreeTopFlow.

**Research use only. Not for clinical or diagnostic use.**

Version `0.1.1` reproduces the shotgun gene-richness method of Guillén, Noguera-Julian *et al.*, *Mucosal Immunology* 2019 ([doi:10.1038/s41385-018-0083-7](https://doi.org/10.1038/s41385-018-0083-7)). TreeTopFlow writes a managed `--input` samplesheet and `--outdir`. IGC indexes are built by the sibling pipeline [ttf-index](https://github.com/sjoclaudi/ttf-index) and passed in; this pipeline does not build the production IGC catalog.

## Method

Paired-end (or single-end) FASTQ → FastQC → Trimmomatic → FastQC → **Bowtie2 vs human** (discard unique MAPQ > 20; optional `--host_aligner bwa` for the paper's mapper) → **Bowtie2 vs IGC** (keep unique primary MAPQ ≥ 20; optional `--aligner bwa` for the paper's mapper) → fragment downsampling → gene presence / richness → cohort Gaussian KDE LGC/HGC cutoff → MultiQC.

| Pipeline step | Paper Methods | Default here |
|---|---|---|
| FastQC before and after trimming | “Sequence quality was assessed using the FastQC software.” | `FASTQC` on raw and trimmed reads |
| Trimmomatic PE/SE | LEADING:30 TRAILING:30 SLIDINGWINDOW:30:20 MINLEN:75 | same, as params; adapter clipping **off** |
| Host removal | BWA vs human; discard reads that uniquely aligned with mapping quality **higher than Q20** | `--host_aligner bowtie2` (default; platform `GRCh38_noalt_as` `.bt2`/`.bt2l`) + `samtools`; optional `--host_aligner bwa` (paper). Unique-host QNAMEs dropped as a pair. Bowtie2 MAPQ>20 ≈ unique under end-to-end defaults |
| IGC mapping | BWA vs IGC; unique alignments with **minimum quality of Q20** | `--aligner bowtie2` (default, ttf-index `.bt2l`) or `bwa` (paper-faithful); `SAMTOOLS_VIEW -F 2308 -q 20` |
| Downsampling | 10 million aligned sequences; 1M vs 10M correlation QC | `--downsample_depth 10000000`, `--extra_depths 1000000`, one seeded permutation (`--seed 42`) |
| Gene presence | ≥1 mapped sequence; richness = distinct genes, ignoring abundance and length | `--min_reads_per_gene 1` |
| Copy number / relative abundance | reads / gene length, then divide by the sum | sparse `*.gene_counts.tsv.gz` |
| LGC / HGC | bimodal density; threshold = local minimum between modes (621,808 **in that cohort**) | Scott Gaussian KDE; `--richness_threshold` override; **do not reuse 621,808** |

### Counting units

`--count_unit fragment` (default) treats each QNAME as one unit: one draw per read pair, documented. Both mates of a retained fragment can increment gene counts if they map to different (or the same) genes. `--count_unit read` counts each mate separately. The paper reports “sequences”; fragment mode is the TreeTopFlow default so PE libraries are not double-counted at the rarefaction step.

Samples with fewer aligned units than `--downsample_depth` are flagged `below_depth`. They are excluded from the cutoff unless `--keep_below_depth true`.

### Cutoff

The cohort process estimates a 1-D Gaussian KDE of richness at `--downsample_depth` using **Scott's bandwidth** \(h = n^{-1/5} s\) (the `scipy.stats.gaussian_kde` default). Modes are local maxima at least 20% of the peak density, merged if closer than \(2h\). If two modes remain, the threshold is the grid minimum between them and samples are labelled `LGC` / `HGC`. Otherwise status is `not_bimodal` and `class` is left empty, unless `--richness_threshold` is set. At least `--min_samples_for_cutoff` (default 10) eligible samples are required.

## Caveats

- **Bowtie2 is a substitute for the paper's BWA.** Guillén *et al.* mapped IGC with BWA-MEM. This pipeline defaults to `--aligner bowtie2` so TreeTopFlow can use the large `*.bt2l` IGC index from ttf-index. Richness values are not guaranteed identical to BWA. Use `--aligner bwa` for the paper-faithful mapper.
- **Host removal defaults to Bowtie2.** The TreeTopFlow reference store ships a human Bowtie2 index (`GRCh38_noalt_as`, standard `.bt2` files) and not a BWA index. The paper used BWA for host removal. Use `--host_aligner bwa` with `--host_bwa_index` for the paper's mapper.
- **Bowtie2 MAPQ is not BWA MAPQ.** Host unique-human discard still uses MAPQ **>** `--host_min_mapq` (default 20). Under Bowtie2 end-to-end defaults (this pipeline does not set `--local`), MAPQ > 20 roughly means a unique alignment. IGC unique keep uses MAPQ **≥** `--min_mapq`, matching the paper’s two wordings (“higher than Q20” vs “minimum quality of Q20”).
- **The 621,808-gene cutoff is cohort-specific.** It is the local minimum of *that* 2019 density at 10M sequences. Do not reuse it on a new cohort.
- Production IGC indexes are **not** built here. Pass `--igc_bowtie2_index` (default) or `--igc_bwa_index` from ttf-index (`bowtie2/<id>.*.bt2l` or `bwa/<id>.*`). `--igc_fasta` is for the tiny test profile only.

## Inputs

`--input` samplesheet CSV (what TreeTopFlow writes). Header is `sample,fastq_1,fastq_2`:

```csv
sample,fastq_1,fastq_2
sampleA,s3://bucket/reads/sampleA_R1.fastq.gz,s3://bucket/reads/sampleA_R2.fastq.gz
sampleSE,s3://bucket/reads/sampleSE.fastq.gz,
```

- `sample` matches `^[A-Za-z0-9._-]{1,100}$`
- `fastq_1` / `fastq_2` are URI strings (`s3://`, `https://`) or local paths, `.fastq`/`.fq`, optional `.gz`
- Omit `fastq_2` or leave it empty for single-end

## Parameters

| Parameter | Default | Description |
|---|---|---|
| `--input` | required | Samplesheet CSV |
| `--outdir` | required | Output directory (local or `s3://`). The pipeline writes **only** here |
| `--aligner` | `bowtie2` | IGC mapper: `bowtie2` (default, substitute for the paper's BWA) or `bwa` (paper-faithful) |
| `--host_aligner` | `bowtie2` | Host mapper: `bowtie2` (default, platform `GRCh38_noalt_as`) or `bwa` (paper) |
| `--host_bowtie2_index` | `null` | Prebuilt human Bowtie2 index dir or prefix (`.bt2` or `.bt2l`; `s3://` / `https://` / local) |
| `--host_bwa_index` | `null` | Prebuilt human BWA index dir or tarball (`--host_aligner bwa`) |
| `--host_fasta` | `null` | Build a host index for the chosen `--host_aligner` (tests / when no prebuilt index) |
| `--skip_host_removal` | `false` | Skip human filtering |
| `--host_min_mapq` | `20` | Host unique discard MAPQ > this |
| `--igc_bwa_index` | `null` | Prebuilt IGC BWA index from ttf-index |
| `--igc_bowtie2_index` | `null` | Prebuilt IGC Bowtie2 index from ttf-index |
| `--igc_fasta` | `null` | Tiny test IGC FASTA (do not use to build production IGC) |
| `--trim_leading` / `--trim_trailing` | `30` | Trimmomatic LEADING/TRAILING |
| `--trim_window_size` / `--trim_window_quality` | `30` / `20` | SLIDINGWINDOW |
| `--trim_minlen` | `75` | MINLEN |
| `--adapter_fasta` | `null` | Optional ILLUMINACLIP FASTA (off by default) |
| `--min_mapq` | `20` | IGC unique MAPQ ≥ this |
| `--count_unit` | `fragment` | `fragment` or `read` |
| `--downsample_depth` | `10000000` | Aligned units to retain |
| `--extra_depths` | `1000000` | Extra nested depths from the same draw |
| `--seed` | `42` | Downsampling RNG seed |
| `--keep_below_depth` | `false` | Keep under-depth samples in the cutoff |
| `--min_reads_per_gene` | `1` | Presence threshold |
| `--min_samples_for_cutoff` | `10` | Minimum eligible samples for KDE |
| `--richness_threshold` | `null` | Override LGC/HGC threshold |

## Outputs

```
outdir/
  fastqc/raw/
  fastqc/trim/
  trimmomatic/
  host_filter/<sample>.host_filter.tsv
  alignment/<sample>/<sample>.igc.bam
  richness/<sample>/<sample>.gene_counts.tsv.gz
  richness/<sample>/<sample>.sample_stats.tsv
  richness/gene_richness.tsv
  richness/threshold.json
  richness/gene_richness_density.png
  richness/gene_richness_density.svg
  multiqc/multiqc_report.html
  manifest.json
  md5sums.txt
  pipeline_info/software_versions.yml
  pipeline_info/execution_trace.txt
  pipeline_info/execution_timeline.html
  pipeline_info/execution_report.html
```

`gene_richness.tsv` columns: `sample`, `input_reads`, `post_qc`, `post_host`, `aligned`, `mapped_frac`, `richness_<depth>…`, `below_depth`, `class`.

Sparse gene tables: `gene_id`, `count`, `length`, `copy_number`, `rel_abundance`. Lengths come from the IGC `@SQ` headers (each IGC sequence is a gene).

## Resources

Mapping (`BWA_MEM`, `BOWTIE2_ALIGN`, including host aliases) and any on-the-fly index build stay at **process_high: 8 vCPU / 32 GB / 12 h**. Requests are scaled by `process.resourceLimits` (`--max_cpus` / `--max_memory` / `--max_time`); the test profile caps at 2 vCPU / 4 GB / 1 h.

## Run

```bash
nextflow run . \
  --input samplesheet.csv \
  --outdir results \
  --host_bowtie2_index /indexes/GRCh38_noalt_as \
  --igc_bowtie2_index /indexes/IGC/bowtie2 \
  -profile docker
```

AWS Batch (TreeTopFlow controllers pass the worker config with `-c`; do not require `--aws_queue`):

```bash
nextflow run . \
  -profile awsbatch \
  -c /path/to/worker/awsbatch.config \
  -work-dir s3://bucket/work \
  --input samplesheet.csv \
  --outdir s3://bucket/results \
  --host_bowtie2_index s3://bucket/ref/GRCh38_noalt_as \
  --igc_bowtie2_index s3://bucket/ref/IGC/bowtie2
```

Stub-run (DAG compile, no containers required):

```bash
nextflow run . -profile test -stub-run --outdir results_bt2
nextflow run . -profile test -stub-run --aligner bwa --outdir results_bwa
nextflow run . -profile test -stub-run --host_aligner bwa --outdir results_host_bwa
nextflow run . -profile test -stub-run --skip_host_removal --outdir results_nohost
```

Helper-script tests:

```bash
python tests/test_scripts.py
```

If Docker is available (CI also runs this on GitHub Actions):

```bash
nextflow run . -profile test,docker --outdir results_docker
```

The test profile uses a committed synthetic mini-IGC, mini-human FASTA, and two PE samples, with `downsample_depth=50` and `min_samples_for_cutoff=2`. Building those tiny indexes in the test profile is intentional.

## Modules

Standard `nf-core/modules` (see `modules.json`):

- `nf-core/fastqc`
- `nf-core/trimmomatic`
- `nf-core/bwa/mem`, `nf-core/bwa/index`
- `nf-core/bowtie2/align`, `nf-core/bowtie2/build`
- `nf-core/samtools/view`
- `nf-core/gunzip`
- `nf-core/multiqc`

Local modules: `HOST_FILTER` (unique-human `samtools` filter then `samtools fastq`), `COUNT_FASTQ`, `COUNT_RICHNESS`, `COHORT_CUTOFF`, `PIPELINE_MANIFEST`, `STAGE_INDEX`.

## License

MIT. nf-core modules retain their upstream MIT license. Trimmomatic, BWA, Bowtie2, FastQC, samtools, and MultiQC retain their respective licenses.
