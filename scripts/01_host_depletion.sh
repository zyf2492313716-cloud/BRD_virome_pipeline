#!/bin/bash
# 01_host_depletion.sh — Remove bovine host reads using Bowtie2
# Usage: bash scripts/01_host_depletion.sh config/local_config.yaml
set -euo pipefail

CONFIG=$1
source <(grep ':' $CONFIG | sed 's/: /=/g' | sed 's/ //g')

echo "[$(date)] Starting host depletion..."

for SAMPLE in "${SAMPLES[@]}"; do
    FASTQ_DIR="${DATA_DIR}/${SAMPLE}"
    OUTDIR="${OUTPUT_DIR}/host_depleted/${SAMPLE}"
    mkdir -p "$OUTDIR"

    for R1 in "${FASTQ_DIR}"/*_1.fastq.gz; do
        BASENAME=$(basename "$R1" _1.fastq.gz)
        R2="${FASTQ_DIR}/${BASENAME}_2.fastq.gz"

        echo "[$(date)] Processing ${BASENAME}"

        # QC
        fastp \
            -i "$R1" -I "$R2" \
            -o "${OUTDIR}/${BASENAME}_trimmed_1.fastq.gz" \
            -O "${OUTDIR}/${BASENAME}_trimmed_2.fastq.gz" \
            -h "${OUTDIR}/${BASENAME}_fastp.html" \
            --qualified_quality_phred ${FASTP_MIN_QUAL} \
            --length_required ${FASTP_MIN_LENGTH} \
            --thread ${THREADS}

        # Host removal
        bowtie2 \
            -x "${BOWTIE2_INDEX}" \
            -1 "${OUTDIR}/${BASENAME}_trimmed_1.fastq.gz" \
            -2 "${OUTDIR}/${BASENAME}_trimmed_2.fastq.gz" \
            --very-sensitive \
            --un-conc-gz "${OUTDIR}/${BASENAME}_nonhost.fastq.gz" \
            -p ${THREADS} \
            2>"${OUTDIR}/${BASENAME}_bowtie2.log"

        echo "[$(date)] ${BASENAME}: host depletion done"
    done
done

echo "[$(date)] Host depletion complete"
