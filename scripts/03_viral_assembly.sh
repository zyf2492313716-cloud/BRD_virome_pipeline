#!/bin/bash
# 03_viral_assembly.sh — De novo viral assembly + VIBRANT virus identification
# Usage: bash scripts/03_viral_assembly.sh config/local_config.yaml
set -euo pipefail

CONFIG=$1
source <(grep ':' $CONFIG | sed 's/: /=/g' | sed 's/ //g')

echo "[$(date)] Starting viral assembly..."

for SAMPLE in "${SAMPLES[@]}"; do
    IN_DIR="${OUTPUT_DIR}/host_depleted/${SAMPLE}"
    OUT_DIR="${OUTPUT_DIR}/viral_contigs/${SAMPLE}"
    mkdir -p "$OUT_DIR"

    for FASTQ in "${IN_DIR}"/*_nonhost.fastq.1; do
        BASENAME=$(basename "$FASTQ" _nonhost.fastq.1)

        # De novo assembly with metaSPAdes
        echo "[$(date)] Assembling ${BASENAME} with metaSPAdes..."
        metaspades.py \
            -1 "${IN_DIR}/${BASENAME}_nonhost.fastq.1" \
            -2 "${IN_DIR}/${BASENAME}_nonhost.fastq.2" \
            -o "${OUT_DIR}/${BASENAME}_spades" \
            --threads ${THREADS} \
            --memory ${SPADES_MEM_GB}

        # VIBRANT virus identification
        echo "[$(date)] Identifying viral contigs with VIBRANT..."
        vibrant.py \
            -i "${OUT_DIR}/${BASENAME}_spades/contigs.fasta" \
            --virome \
            --threads ${THREADS} \
            -o "${OUT_DIR}/${BASENAME}_vibrant"
    done
done

echo "[$(date)] Viral assembly complete"
