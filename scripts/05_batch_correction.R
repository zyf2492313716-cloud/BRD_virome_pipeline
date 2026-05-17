#!/usr/bin/env Rscript
# 05_batch_correction.R — MMUPHin batch effect correction
# Usage: Rscript scripts/05_batch_correction.R config/local_config.yaml

args <- commandArgs(trailingOnly = TRUE)
config <- yaml::read_yaml(args[1])

suppressPackageStartupMessages({
  library(tidyverse)
  library(MMUPHin)
  library(phyloseq)
  library(yaml)
})

out_dir <- file.path(config$OUTPUT_DIR, "batch_corrected")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------- Load and combine phyloseq objects ----------
load_phyloseq <- function(sample_name) {
  # Read Kraken2 report
  kreport_file <- list.files(
    file.path(config$OUTPUT_DIR, "kraken2", sample_name),
    pattern = "bacteria.kreport$",
    full.names = TRUE
  )[1]
  
  # Read Bracken abundance
  bracken_file <- str_replace(kreport_file, "kreport", "bracken")
  
  if (!file.exists(bracken_file)) {
    stop("Bracken file not found: ", bracken_file)
  }
  
  # Read metadata
  metadata <- read_csv(
    file.path(config$DATA_DIR, "metadata.csv"),
    show_col_types = FALSE
  ) %>%
    filter(dataset == sample_name) %>%
    column_to_rownames("sample_id")
  
  # Read abundance data
  abundance <- read_tsv(bracken_file, show_col_types = FALSE) %>%
    select(name, taxonomy_level, new_est_species) %>%
    filter(taxonomy_level == "S") %>%
    select(-taxonomy_level) %>%
    column_to_rownames("name") %>%
    as.matrix()
  
  colnames(abundance) <- rownames(metadata)
  
  # Create phyloseq
  OTU <- otu_table(abundance, taxa_are_rows = TRUE)
  META <- sample_data(metadata)
  
  phyloseq(OTU, META)
}

cat("[BRD Pipeline] Loading per-dataset phyloseq objects...\n")
ps_list <- map(config$SAMPLES, load_phyloseq)
names(ps_list) <- config$SAMPLES

# Merge phyloseq objects
ps_merged <- reduce(ps_list, merge_phyloseq)
cat("Merged phyloseq:", nsamples(ps_merged), "samples,",
    ntaxa(ps_merged), "taxa\n")

# ---------- MMUPHin batch correction ----------
cat("[BRD Pipeline] Running MMUPHin batch correction...\n")

# Meta-analysis differential abundance
fit_meta <- lm_meta(
  ps_merged,
  fixed_effect = "BRD_status",
  random_effect = "dataset",
  normalization = "TSS",
  transform = "LOG",
  correction = "BH"
)

# Batch correction via ComBat
abundance_matrix <- as.matrix(otu_table(ps_merged))
batch_vector <- sample_data(ps_merged)$dataset

corrected <- ComBat(
  abundance_matrix,
  batch = batch_vector,
  mod = model.matrix(~BRD_status, data = as(sample_data(ps_merged), "data.frame")),
  par.prior = TRUE,
  prior.plots = FALSE
)

# ---------- Visualization: before vs after ----------
cat("[BRD Pipeline] Generating batch correction plots...\n")

# PCoA before correction
dist_before <- vegdist(t(abundance_matrix), method = "bray")
pcoa_before <- cmdscale(dist_before, k = 2)
var_exp_before <- round(
  eigenvals(cmdscale(dist_before, k = 2, eig = TRUE))[1:2] / 
    sum(eigenvals(cmdscale(dist_before, k = 2, eig = TRUE))) * 100, 1
)

pcoa_before_df <- data.frame(
  PC1 = pcoa_before[, 1],
  PC2 = pcoa_before[, 2],
  Dataset = batch_vector,
  BRD = sample_data(ps_merged)$BRD_status
)

p_before <- ggplot(pcoa_before_df, aes(PC1, PC2, color = Dataset, shape = BRD)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    title = "PCoA (Bray-Curtis) — Before Batch Correction",
    x = paste0("PC1 (", var_exp_before[1], "%)"),
    y = paste0("PC2 (", var_exp_before[2], "%)")
  ) +
  theme_bw() +
  theme(legend.position = "bottom")
ggsave(file.path(out_dir, "pcoa_before_correction.pdf"), p_before, width = 7, height = 6)

# PCoA after correction
dist_after <- vegdist(t(corrected), method = "euclidean")
pcoa_after <- cmdscale(dist_after, k = 2)
var_exp_after <- round(
  eigenvals(cmdscale(dist_after, k = 2, eig = TRUE))[1:2] / 
    sum(eigenvals(cmdscale(dist_after, k = 2, eig = TRUE))) * 100, 1
)

pcoa_after_df <- data.frame(
  PC1 = pcoa_after[, 1],
  PC2 = pcoa_after[, 2],
  Dataset = batch_vector,
  BRD = sample_data(ps_merged)$BRD_status
)

p_after <- ggplot(pcoa_after_df, aes(PC1, PC2, color = Dataset, shape = BRD)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    title = "PCoA — After MMUPHin Batch Correction",
    x = paste0("PC1 (", var_exp_after[1], "%)"),
    y = paste0("PC2 (", var_exp_after[2], "%)")
  ) +
  theme_bw() +
  theme(legend.position = "bottom")
ggsave(file.path(out_dir, "pcoa_after_correction.pdf"), p_after, width = 7, height = 6)

# Save corrected abundance
write_rds(list(
  original = abundance_matrix,
  corrected = corrected,
  batch = batch_vector,
  pcoa_before = pcoa_before_df,
  pcoa_after = pcoa_after_df
), file.path(out_dir, "batch_correction_results.rds"))

cat("[BRD Pipeline] Batch correction complete\n")
