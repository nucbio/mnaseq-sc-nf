# mnaseq-sc-nf

Nextflow pipeline for paired-end MNase-seq and Cut&Run data (yeast by default):
FASTQ → trimmed FASTQ → BAM with duplicates flagged → filtered BAM → alignment statistics.

```
reads ──→ FastQC (raw)
      └─→ cutadapt ──→ FastQC (trimmed)
                   └─→ bowtie2 ──→ Picard MarkDuplicates ──→ filter ──→ <id>.bam
--reference_genome → bowtie2-build ┘                │                  ↑
                                                    └→ <id>_md.bam     --filter_bed
cutadapt JSON + <id>_md.bam + <id>.bam → alignment_stats.py → alignment_statistics.tsv
```

It replaces the bash script `mnaseq_yeast.sh`. Changes:

- Picard MarkDuplicates replaces GATK MarkDuplicates. It always runs; `<id>_md.bam` keeps every alignment, with duplicates flagged (0x400).
- Reads align to the full genome, including chrM. Reads overlapping `--filter_bed` (default: mtDNA and the rDNA locus) are counted per region in the statistics and removed in the filtering step, after duplicate marking.
- `--rm_dups` decides whether flagged duplicates are removed from the final BAM.
- Statistics come from `bin/alignment_stats.py`, which fixes several counts of the old script (see [Statistics](#statistics)).

## Quick start

```bash
module load nextflow/26.10.7                        # Nextflow >= 25.10
containers/build.sh                                 # once: builds containers/mnaseq-sc-nf.sif

nextflow run main.nf -profile local,apptainer \
    --fastq_dir /path/to/fastq \
    --outdir results

# remove duplicates in the final BAM
nextflow run main.nf -profile local,apptainer --fastq_dir /path/to/fastq --rm_dups

# Slurm
nextflow run main.nf -profile slurm,apptainer --slurm_queue <partition> --fastq_dir /path/to/fastq

# test data (assets/test/wt_R{1,2}.fastq.gz, see below)
nextflow run main.nf -profile test,local,apptainer
```

Without a container, the `nocontainer` profile uses tools from `PATH`. Load the modules `cutadapt/5.2 samtools/1.25 bowtie2/2.5.5 picard/3.5.0 fastqc/0.13.0 pigz/2.8`, plus a Python with `pysam` for the statistics.

## Parameters

| parameter | default | meaning |
|---|---|---|
| `--fastq_dir` | required | directory with paired FASTQ files |
| `--fastq_pattern` | `*{1,2}.fastq.gz` | pair glob; the text before `1`/`2` (minus a trailing `_`, `_R`, `.`) is the sample id, so `wt_1.fastq.gz` gives `wt` |
| `--reference_genome` | `assets/S288C_R64-4-1_genome_reference.fa.gz` | FASTA, plain or gzipped (`.fa`, `.fa.gz`; not `.tar.gz`); the bowtie2 index is built from it |
| `--filter_bed` | `assets/S288C_R64-4-1_mtDNA_rDNA.bed` | named regions (`chr start end name`): reads overlapping them are counted per name in the statistics and **removed** from `<id>.bam` |
| `--rm_dups` | `false` | `true`: also remove duplicate-flagged reads from `<id>.bam` |
| `--min_mapq` | `20` | MAPQ cutoff of the final BAM (and of the NRF/PBC fragments) |
| `--flags_keep_dups` / `--flags_rm_dups` | `780` / `1804` | `samtools view -F` flags without / with `--rm_dups` |
| `--adapter_r1`, `--adapter_r2` | `AGATCGGAAGAGC` | cutadapt `-a` / `-A` |
| `--trim_qual`, `--min_len` | `20`, `10` | cutadapt `-q`, `-m` |
| `--max_insert`, `--bowtie2_args` | `500`, `--very-sensitive --no-discordant --no-mixed` | bowtie2 `-X` and extra options |
| `--spikein_ref_seq` | none | spike-in contig, counted separately in the statistics |
| `--container`, `--bind` | `containers/mnaseq-sc-nf.sif`, none | image; extra bind paths (e.g. `/mnt/data1`) |
| `--slurm_queue` | none | Slurm partition |
| `--outdir` | `results` | output directory; also holds `work/` and `pipeline_info/`. It is created (and checked for write access) at start. `.nextflow/` (resume cache) and `.nextflow.log` stay in the launch directory, so start `-resume` runs from the same place |

Resources per process are in `conf/base.config`. To override them, pass your own config with `-c my.config`.

### Default genome and filter BED

- `S288C_R64-4-1_genome_reference.fa.gz`: *S. cerevisiae* S288C R64-4-1 (SGD 2023-08-23), chrI–chrXVI and chrM. The nuclear chromosome lengths are the same as UCSC sacCer3.
- `S288C_R64-4-1_mtDNA_rDNA.bed`:
  ```
  chrM    0       85779   mtDNA     # mitochondrial genome
  chrXII  451000  469000  rDNA      # rDNA locus
  ```

One BED file does two jobs:
1. **Filtering:** reads that overlap any region are removed from `<id>.bam`. samtools ignores the 4th column, so the file is used as it is. `-U` writes everything outside the regions, so no complement and no inclusion BED are needed.
2. **Statistics:** reads in `<id>_md.bam` that overlap the regions are counted per name, giving the columns `<name>_reads` and `Ratio_<name>`.

Format: tab-separated `chr start end name`, 0-based and half-open (standard BED).
- The name becomes part of the column names, so it must match `[A-Za-z0-9_]+`.
- Several lines can share a name (a region in pieces). A read is counted once per name.
- A line without a name is counted as `excluded`.

At start-up the pipeline checks every line against the contig names and lengths of `--reference_genome`. A missing contig, `end` beyond the contig length, `start >= end` or an invalid name stops the run with an error that names the line. For another genome, pass a BED for that genome. An empty BED removes and counts nothing.

## Filtering (`<id>.bam`)

```bash
samtools view -L filter.bed -U - -o /dev/null <id>_md.bam    # drop reads overlapping filter.bed
  | samtools view -F 780|1804 -q 20 -                          # flags (1804 with --rm_dups), MAPQ
  | samtools sort -n | samtools fixmate - -                    # clear 0x2 where the mate is gone
  | samtools view -f 2 -                                        # complete proper pairs only
  | samtools sort -o <id>.bam
```

The old script kept the reads that overlap an inclusion BED. `-U` with an exclusion BED drops every read that touches an excluded region. The two results differ only for reads crossing a region border (a few pairs per 100k).

## Output

```
results/
├── fq_qc_raw/                  FastQC of the input FASTQ
├── fastq_trimmed/              <id>_1_trimmed.fastq.gz, <id>_2_trimmed.fastq.gz
├── fq_qc_trimmed/              FastQC of the trimmed FASTQ
├── bam/
│   ├── <id>_md.bam(.bai)       all alignments, duplicates flagged (both modes)
│   ├── <id>_md_metrics.txt     Picard duplication metrics
│   ├── <id>.bam(.bai)          filtered BAM for downstream analysis
│   └── samples.csv             id, bam, bai of the filtered BAMs
├── logs/                       cutadapt log + JSON, bowtie2 log
└── alignment_statistics/alignment_statistics.tsv
pipeline_info/                  timeline, report, trace (in the launch directory)
```

## Statistics

`alignment_statistics.tsv` has one row per sample. The columns are those of the old script, without the contig-based `Mitoch_*` columns, plus one `<name>_reads` / `Ratio_<name>` pair per `--filter_bed` region name, placed after `Ratio_processed`. Counts are reads (R1 and R2 counted separately). Ratios have 4 decimals, or `NA` when the denominator is 0. `bin/alignment_stats.py --help` describes each column.

Reads in `<id>_md.bam` that overlap a `--filter_bed` region are counted first (`<name>_reads`, a control statistic) and then excluded: every other count from `<id>_md.bam` (Mapped, After_rm_duplicates, spike-in `_rd`, NRF/PBC) is computed without them.

| column | definition |
|---|---|
| Total_reads | reads entering cutadapt |
| Trimmed_reads, Ratio_trimmed | reads kept by cutadapt; kept / total |
| R1/R2_affected_ratio | fraction of reads in which the adapter was found and trimmed |
| R1/R2_affected_length | mean adapter bases removed per affected read |
| Mapped, Ratio_mapped | mapped primary alignments in `<id>_md.bam` **outside** the `--filter_bed` regions (duplicates included); / Trimmed_reads |
| After_rm_duplicates, Ratio_duplicates | the same without duplicates; / Mapped |
| Filtered, Ratio_filtered, Ratio_processed | alignments in `<id>.bam`; / After_rm_duplicates; / Mapped |
| `<name>_reads`, `Ratio_<name>` | per `--filter_bed` region name (default `mtDNA`, `rDNA`): mapped primary reads in `<id>_md.bam` (duplicates included) that overlap a region of that name, same overlap rule as `samtools view -L`; ratio = count / Mapped (Mapped excludes all regions). These are the reads the filtering step removes on the region step |
| Spikein/Genomic_rd (+ ratio) | After_rm_duplicates: spike-in contig, rest; ratio = spike-in / genomic |
| Spikein/Genomic_ft (+ ratio) | Filtered: the same split |
| NRF, PBC1, PBC2 | ENCODE library complexity on fragments (read 1 of proper pairs, MAPQ ≥ `--min_mapq`, not overlapping a `--filter_bed` region, not on the spike-in contig, duplicates included), keyed by contig, start, mate start, strand |

Fixes compared with the bash script:

- Total_reads came from the trimmed FASTQ, so Ratio_trimmed was always 1.
- The affected columns compared reads with the mean *trimmed* length.
- Filtered skipped the BED, fixmate and `-f 2` steps.
- NRF/PBC counted single alignments by position only.

Without `--rm_dups`, Filtered can exceed After_rm_duplicates, because duplicates stay in the BAM. Ratio_filtered can then be above 1.

The script writes Picard's `PERCENT_DUPLICATION` next to its own duplicate fraction to the task's stderr, and warns if they differ by more than 0.01.

## Test data

`assets/test/wt_R1.fastq.gz`, `wt_R2.fastq.gz` (about 5 MB each) hold 96,186 read pairs: a random 0.4 % sample (seed 42; the two mates are always kept together) of the raw MNase-seq run
`/mnt/data1/sequencing_raw_data/illumina/kkettner/20210219_kkettner_mnaseq_kk_2021_02_lab3009/L67740_Track-110591_R{1,2}.fastq.gz`
(24.1 M pairs). `-profile test` runs the pipeline on them. Expected results: 97.7 % aligned (Mapped 187,908), duplicate rate 1.0 %, `mtDNA_reads` 698 (`Ratio_mtDNA` 0.0037), `rDNA_reads` 11,453 (`Ratio_rDNA` 0.0610). About 12 % of the mapped reads are removed in the filtering step, about half of them rDNA reads.

## Container and releases

`containers/mnaseq-sc-nf.def` holds every tool, with the same versions as the Lmod modules in `/mnt/data1/tools/26.11`: Java 25.0.5, Picard 3.5.0, FastQC 0.13.0, cutadapt 5.2, pysam 0.24.1, bowtie2 2.5.5, samtools/htslib 1.25 and Python 3.14.10. Build it with `containers/build.sh`, which needs `--fakeroot`.

`./release.sh -m "message" [--minor|--major] [--release]` bumps `manifest.version`, then commits and pushes. With `--release` it also builds `containers/mnaseq-sc-nf_vX.Y.Z.sif`, points `params.container` at it and tags the repo.
