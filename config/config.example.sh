#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# hsc-malus-multiomics — local configuration template
# Copy to config/config.sh and edit. config.sh is gitignored.
# ---------------------------------------------------------------------------

PROJECT_DIR="${PROJECT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

RAW_DIR="/path/to/raw_fastq"
GENOME_DIR="/path/to/genome"
OUT_DIR="${PROJECT_DIR}/results"

GENOME_FASTA="${GENOME_DIR}/GDDH13_1-1_formatted.fasta"
GENOME_GFF3="${GENOME_DIR}/gene_models_20170612.gff3"
HISAT2_INDEX="${GENOME_DIR}/Malus_domestica_index"

SAMPLE_SHEET="${PROJECT_DIR}/config/samples.tsv"

# Optional combined metabolomics matrix used only for cross-sample PCA.
# Leave empty when unavailable.
GLOBAL_META_MATRIX=""

# Local runs use this value. SLURM jobs automatically use SLURM_CPUS_PER_TASK.
THREADS=16
MEMORY="100G"

# fastp
ADAPTER_R1="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_R2="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
TRIM_FRONT=10
TRIM_TAIL=10
CUT_WINDOW_SIZE=4
CUT_MEAN_QUALITY=25
MIN_READ_LENGTH=50

# featureCounts
# 04_count.sh converts the GFF3 to GTF with gffread, verifies exon-level
# gene_id annotations, and quantifies exons by gene_id.
COUNT_FEATURE="exon"
COUNT_ATTRIBUTE="gene_id"
COUNT_PAIRED_OPTS="-p -B -C"

# Transcriptomics thresholds (consumed by the transcriptomics module when added)
PADJ_CUTOFF=0.05
LOG2FC_CUTOFF=1.0
MIN_COUNT=10
MIN_SAMPLES=3
GO_FDR_CUTOFF=0.05

# Optional SLURM metadata
SLURM_ACCOUNT=""
SLURM_MAIL=""
