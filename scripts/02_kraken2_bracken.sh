#!/bin/bash
# 02_kraken2_bracken.sh — Taxonomic classification with Kraken2 + Bracken
# Usage: bash scripts/02_kraken2_bracken.sh config/local_config.yaml
set -euo pipefail

CONFIG=$1
source <(grep ':' $CONFIG | sed 's/: /=/g' | sed 's/ //g')

echo "[$(date)] Starting Kraken2 classification..."

for SAMPLE in "${SAMPLES[@]}"; do
    IN_DIR="${OUTPUT_DIR}/host_depleted/${SAMPLE}"
    OUT_DIR="${OUTPUT_DIR}/kraken2/${SAMPLE}"
    mkdir -p "$OUT_DIR"

    # Bacteria classification (PlusPF-16 database)
    for FASTQ in "${IN_DIR}"/*_nonhost.fastq.1; do
        BASENAME=$(basename "$FASTQ" _nonhost.fastq.1)
        kraken2 \
            --db "${KRAKEN2_BACTERIA_DB}" \
            --threads ${THREADS} \
            --report "${OUT_DIR}/${BASENAME}_bacteria.kreport" \
            --output "${OUT_DIR}/${BASENAME}_bacteria.kraken" \
            --paired \
            "${IN_DIR}/${BASENAME}_nonhost.fastq.1" \
            "${IN_DIR}/${BASENAME}_nonhost.fastq.2"

        # Bracken abundance estimation
        bracken \
            -d "${KRAKEN2_BACTERIA_DB}" \
            -i "${OUT_DIR}/${BASENAME}_bacteria.kreport" \
            -o "${OUT_DIR}/${BASENAME}_bacteria.bracken" \
            -r ${BRACKEN_READ_LENGTH} \
            -l S
    done

    # Virus classification (Viral RefSeq database)
    for FASTQ in "${IN_DIR}"/*_nonhost.fastq.1; do
        BASENAME=$(basename "$FASTQ" _nonhost.fastq.1)
        kraken2 \
            --db "${KRAKEN2_VIRUS_DB}" \
            --threads ${THREADS} \
            --report "${OUT_DIR}/${BASENAME}_virus.kreport" \
            --output "${OUT_DIR}/${BASENAME}_virus.kraken" \
            --paired \
            "${IN_DIR}/${BASENAME}_nonhost.fastq.1" \
            "${IN_DIR}/${BASENAME}_nonhost.fastq.2"

        bracken \
            -d "${KRAKEN2_VIRUS_DB}" \
            -i "${OUT_DIR}/${BASENAME}_virus.kreport" \
            -o "${OUT_DIR}/${BASENAME}_virus.bracken" \
            -r ${BRACKEN_READ_LENGTH} \
            -l S
    done
done

echo "[$(date)] Kraken2 + Bracken complete"
