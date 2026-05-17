#!/usr/bin/env Rscript
# 04_differential_abundance.R — DESeq2 + Maaslin2 consensus analysis
# Usage: Rscript scripts/04_differential_abundance.R config/local_config.yaml

args <- commandArgs(trailingOnly = TRUE)
config <- yaml::read_yaml(args[1])

suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(Maaslin2)
  library(phyloseq)
  library(yaml)
})

out_dir <- file.path(config$OUTPUT_DIR, "differential")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------- Helper: read Bracken output ----------
read_bracken <- function(bracken_file) {
  read_tsv(bracken_file, show_col_types = FALSE) %>%
    select(name, taxonomy_level, fraction_total_reads, new_est_species) %>%
    mutate(name = str_replace_all(name, "[^A-Za-z0-9_]", "."))
}

# ---------- Load abundance matrix ----------
load_abundance_matrix <- function(sample_dirs, db_type = "bacteria") {
  files <- list.files(
    file.path(sample_dirs, "kraken2"),
    pattern = paste0(db_type, ".*bracken$"),
    recursive = TRUE,
    full.names = TRUE
  )
  
  abundance_list <- map(files, read_bracken)
  sample_names <- str_extract(basename(files), "^[^_]+")
  
  all_taxa <- reduce(map(abundance_list, ~pull(.x, name)), union)
  
  mat <- map_dfc(abundance_list, function(df) {
    tibble(name = all_taxa) %>%
      left_join(df %>% select(name, new_est_species), by = "name") %>%
      pull(new_est_species) %>%
      replace_na(0)
  }) %>% as.matrix()
  
  rownames(mat) <- all_taxa
  colnames(mat) <- sample_names
  mat
}

# ---------- Load metadata ----------
metadata_file <- file.path(config$DATA_DIR, "metadata.csv")
if (!file.exists(metadata_file)) {
  stop("Metadata file not found: ", metadata_file)
}
metadata <- read_csv(metadata_file, show_col_types = FALSE)

# ---------- DESeq2 ----------
run_deseq2 <- function(counts, meta, condition_col = "BRD_status") {
  dds <- DESeqDataSetFromMatrix(
    countData = round(counts),
    colData = meta,
    design = as.formula(paste("~", condition_col))
  )
  
  # Pre-filter: keep taxa with >10 reads in at least 3 samples
  keep <- rowSums(counts(dds) >= 10) >= 3
  dds <- dds[keep, ]
  
  dds <- DESeq(dds, parallel = TRUE)
  res <- results(dds, alpha = 0.05) %>%
    as.data.frame() %>%
    rownames_to_column("taxon") %>%
    as_tibble()
  
  res
}

# ---------- Maaslin2 ----------
run_maaslin2 <- function(counts, meta, condition_col = "BRD_status") {
  fit <- Maaslin2(
    input_data = counts,
    input_metadata = meta,
    output = file.path(out_dir, "maaslin2_temp"),
    fixed_effects = condition_col,
    normalization = "TSS",
    transform = "LOG",
    correction = "BH",
    standardize = FALSE,
    cores = 4,
    min_prevalence = 0.1
  )
  
  fit$results %>%
    as_tibble() %>%
    filter(metadata == condition_col)
}

# ---------- Consensus ----------
consensus_analysis <- function(deseq2_res, maaslin2_res, alpha = 0.05) {
  deseq2_sig <- deseq2_res %>%
    filter(padj < alpha) %>%
    pull(taxon)
  
  maaslin2_sig <- maaslin2_res %>%
    filter(qval < alpha) %>%
    pull(feature)
  
  consensus <- intersect(deseq2_sig, maaslin2_sig)
  
  list(
    consensus_taxa = consensus,
    deseq2_only = setdiff(deseq2_sig, consensus),
    maaslin2_only = setdiff(maaslin2_sig, consensus),
    all_results = bind_rows(
      deseq2_res %>% mutate(method = "DESeq2"),
      maaslin2_res %>% select(feature, coef, pval, qval) %>%
        rename(taxon = feature, padj = qval) %>%
        mutate(method = "Maaslin2")
    )
  )
}

# ---------- Main ----------
cat("[BRD Pipeline] Loading abundance data...\n")
counts_bacteria <- load_abundance_matrix(config$SAMPLES, "bacteria")
counts_virus <- load_abundance_matrix(config$SAMPLES, "virus")

cat("[BRD Pipeline] Running DESeq2...\n")
deseq2_bac <- run_deseq2(counts_bacteria, metadata)
deseq2_vir <- run_deseq2(counts_virus, metadata)

cat("[BRD Pipeline] Running Maaslin2...\n")
maaslin2_bac <- run_maaslin2(counts_bacteria, metadata)
maaslin2_vir <- run_maaslin2(counts_virus, metadata)

cat("[BRD Pipeline] Computing consensus...\n")
consensus_bac <- consensus_analysis(deseq2_bac, maaslin2_bac)
consensus_vir <- consensus_analysis(deseq2_vir, maaslin2_vir)

# Save results
write_rds(list(
  bacteria = consensus_bac,
  virus = consensus_vir
), file.path(out_dir, "consensus_results.rds"))

write_csv(
  bind_rows(
    consensus_bac$all_results %>% mutate(kingdom = "Bacteria"),
    consensus_vir$all_results %>% mutate(kingdom = "Virus")
  ),
  file.path(out_dir, "differential_abundance_all.csv")
)

cat("[BRD Pipeline] Differential abundance complete\n")
cat("Consensus taxa (bacteria): ", 
    length(consensus_bac$consensus_taxa), "\n")
cat("Consensus taxa (virus): ", 
    length(consensus_vir$consensus_taxa), "\n")
