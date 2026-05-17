# BRD Virome & Microbiome Analysis Pipeline

Systematic review and public data re-analysis pipeline for bovine respiratory disease (BRD) metagenomic sequencing data. Corresponds to the paper:

> *基于宏基因组测序的牛呼吸系统疾病呼吸道病毒组与细菌组特征分析：系统综述与公开数据一致性再评估*

## Pipeline Overview

```
raw FASTQ
  │
  ├── 01_host_depletion.sh  (Bowtie2 → ARS-UCD1.3)
  │
  ├── 02_kraken2_bracken.sh  (bacteria + virus classification)
  │
  ├── 03_viral_assembly.sh  (metaSPAdes + VIBRANT)
  │
  ├── 04_differential_abundance.R  (DESeq2 + Maaslin2)
  │
  ├── 05_batch_correction.R  (MMUPHin)
  │
  ├── 06_co_occurrence_network.R  (SparCC + SPIEC-EASI)
  │
  └── 07_meta_analysis.R  (random-effects model + funnel plot)
```

## Datasets

| BioProject | Sample Type | Size | Reference |
|-----------|-------------|------|-----------|
| PRJNA845803 | Nasal swab, feedlot cattle | 116 | Mahony et al., 2023 |
| PRJNAXXXXXX | Nasal swab, feedlot cattle | 760 | (placeholder) |

## Requirements

- **System**: Linux/macOS, ≥32 GB RAM, ≥8 CPU cores
- **Software**: Conda/Mamba, Fastp, Bowtie2, Kraken2, Bracken, metaSPAdes, VIBRANT (Python)
- **R packages**: DESeq2, Maaslin2, MMUPHin, meta, SpiecEasi, tidyverse, ggplot2

## Quick Start

```bash
# 1. Install environment
conda env create -f env/brd_pipeline.yaml
conda activate brd_pipeline

# 2. Configure paths
cp config/pipeline_config.yaml config/local_config.yaml
# Edit local_config.yaml: set DATA_DIR, REF_DIR, THREADS

# 3. Run pipeline (step by step)
bash scripts/01_host_depletion.sh config/local_config.yaml
bash scripts/02_kraken2_bracken.sh config/local_config.yaml
bash scripts/03_viral_assembly.sh config/local_config.yaml
Rscript scripts/04_differential_abundance.R config/local_config.yaml
Rscript scripts/05_batch_correction.R config/local_config.yaml
Rscript scripts/06_co_occurrence_network.R config/local_config.yaml
Rscript scripts/07_meta_analysis.R config/local_config.yaml
```

## Output

```
results/
├── host_depleted/         # Clean non-host reads
├── kraken2/               # Taxonomic classification
├── bracken/               # Abundance re-estimation
├── viral_contigs/         # Assembled viral sequences
├── differential/          # DESeq2 + Maaslin2 results
├── batch_corrected/       # MMUPHin-corrected abundances
├── networks/              # Co-occurrence networks
└── meta_analysis/         # Meta-analysis results
```

## License

MIT
