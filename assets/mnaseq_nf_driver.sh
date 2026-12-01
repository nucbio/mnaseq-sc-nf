#!/usr/bin/env bash
# Local test run of nucbio/mnaseq-sc-nf (branch main) with Apptainer
# Needs nextflow (>= 25.10) and apptainer on PATH; all other tools come from the image.
set -euo pipefail

# ---- inputs ---------------------------------------------------------------
FASTQ_DIR="/my_project/dat"   # symlinks named <sample>_R{1,2}.fastq.gz
REF_SEQ="/my_project/S288C_R64-4-1_genome_reference.fa.gz"      # FASTA (.fa / .fa.gz)
BED="/my_project/S288C_R64-4-1_mtDNA_rDNA.bed"                  # regions removed + counted
SIF="/my_project/mnaseq-sc-nf.sif"         # Apptainer image

OUT_DIR="/my_project/results"   # results, work/ and pipeline_info/ (created by the pipeline)

# .nextflow/ (resume cache) and .nextflow.log stay in the directory this script is started from
nextflow run nucbio/mnaseq-sc-nf -r main -latest \
    -profile local,apptainer \
    --fastq_dir        "$FASTQ_DIR" \
    --reference_genome "$REF_SEQ" \
    --filter_bed       "$BED" \
    --container        "$SIF" \
    --outdir           "$OUT_DIR" \
    -resume \
    "$@"
