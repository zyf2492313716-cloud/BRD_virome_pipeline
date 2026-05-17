#!/usr/bin/env Rscript
# 06_co_occurrence_network.R — SparCC + SPIEC-EASI co-occurrence analysis
# Usage: Rscript scripts/06_co_occurrence_network.R config/local_config.yaml

args <- commandArgs(trailingOnly = TRUE)
config <- yaml::read_yaml(args[1])

suppressPackageStartupMessages({
  library(tidyverse)
  library(igraph)
  library(SpiecEasi)
  library(parallel)
  library(yaml)
})

out_dir <- file.path(config$OUTPUT_DIR, "networks")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------- Helper: SparCC correlation ----------
run_sparcc <- function(abundance_matrix, bootstrap = 100, ncpus = 4) {
  # Filter low-abundance taxa
  keep <- rowSums(abundance_matrix > 0) > ncol(abundance_matrix) * 0.1
  abundance_filtered <- abundance_matrix[keep, ]
  
  cat("  SparCC input:", nrow(abundance_filtered), "taxa,",
      ncol(abundance_filtered), "samples\n")
  
  # SparCC correlation
  sparcc_res <- sparcc(
    abundance_filtered,
    iter = 20,
    inner_iter = 10,
    th = 0.1
  )
  
  cor_mat <- sparcc_res$Cor
  rownames(cor_mat) <- colnames(cor_mat) <- rownames(abundance_filtered)
  
  # Bootstrap p-values
  boot_res <- sparccboot(
    abundance_filtered,
    statistic = cor_mat,
    R = bootstrap,
    ncpus = ncpus
  )
  
  p_mat <- boot_res$pvals
  rownames(p_mat) <- colnames(p_mat) <- rownames(abundance_filtered)
  
  list(cor = cor_mat, pval = p_mat)
}

# ---------- Helper: SPIEC-EASI ----------
run_spiec_easi <- function(abundance_matrix, n_reps = 50, ncpus = 4) {
  # Filter
  keep <- rowSums(abundance_matrix > 0) > ncol(abundance_matrix) * 0.1
  abundance_filtered <- abundance_matrix[keep, ]
  
  cat("  SPIEC-EASI input:", nrow(abundance_filtered), "taxa,",
      ncol(abundance_filtered), "samples\n")
  
  # Convert to integer counts
  counts <- round(abundance_filtered)
  
  # MB method (neighborhood selection)
  se_mb <- spiec.easi(
    counts,
    method = 'mb',
    lambda.min.ratio = 1e-2,
    nlambda = 20,
    pulsar.params = list(rep.num = n_reps, ncores = ncpus)
  )
  
  # Get adjacency matrix
  adj_mb <- as.matrix(getRefit(se_mb))
  rownames(adj_mb) <- colnames(adj_mb) <- rownames(abundance_filtered)
  
  list(adj = adj_mb, se_obj = se_mb)
}

# ---------- Network to edge list ----------
cor_to_edges <- function(cor_mat, p_mat, r_threshold = 0.3, p_threshold = 0.05) {
  edges <- which(abs(cor_mat) > r_threshold & p_mat < p_threshold, arr.ind = TRUE) %>%
    as_tibble() %>%
    mutate(
      taxon1 = rownames(cor_mat)[row],
      taxon2 = colnames(cor_mat)[col],
      correlation = cor_mat[cbind(row, col)],
      p_value = p_mat[cbind(row, col)]
    ) %>%
    filter(taxon1 != taxon2) %>%
    distinct() %>%
    filter(!duplicated(paste(pmin(taxon1, taxon2), pmax(taxon1, taxon2))))
  
  edges
}

# ---------- Main ----------
cat("[BRD Pipeline] Loading abundance data...\n")

# Load corrected abundance from batch correction step
bc_file <- file.path(config$OUTPUT_DIR, "batch_corrected", 
                     "batch_correction_results.rds")
if (file.exists(bc_file)) {
  bc_results <- read_rds(bc_file)
  abundance_data <- bc_results$corrected
  cat("  Using batch-corrected abundance\n")
} else {
  # Fallback: load from bracken
  cat("  Using raw abundance (batch correction results not found)\n")
  source(file.path("scripts", "04_differential_abundance.R"))
  abundance_data <- load_abundance_matrix(config$SAMPLES, "bacteria")
}

# Load virus abundance
virus_abundance <- load_abundance_matrix(config$SAMPLES, "virus")

# Combine bacteria + virus
combined <- rbind(abundance_data, virus_abundance)
combined[is.na(combined)] <- 0

cat("[BRD Pipeline] Running SparCC...\n")
sparcc_res <- run_sparcc(
  combined,
  bootstrap = config$SPARCC_BOOTSTRAPS,
  ncpus = 4
)

cat("[BRD Pipeline] Constructing SparCC network...\n")
sparcc_edges <- cor_to_edges(
  sparcc_res$cor,
  sparcc_res$pval,
  r_threshold = 0.3,
  p_threshold = 0.05
)

cat("  SparCC edges:", nrow(sparcc_edges), "\n")

# Save SparCC results
write_csv(sparcc_edges, file.path(out_dir, "sparcc_network_edges.csv"))
write_rds(sparcc_res$cor, file.path(out_dir, "sparcc_correlation_matrix.rds"))

# ---------- Key virus-bacteria associations ----------
virus_bacteria <- sparcc_edges %>%
  filter(
    (str_detect(taxon1, "virus|corona|respiratory|influenza|herpes|BVD", 
                negate = TRUE) &
       str_detect(taxon2, "virus|corona|respiratory|influenza|herpes|BVD")) |
      (str_detect(taxon2, "virus|corona|respiratory|influenza|herpes|BVD", 
                  negate = TRUE) &
         str_detect(taxon1, "virus|corona|respiratory|influenza|herpes|BVD"))
  )

write_csv(virus_bacteria, file.path(out_dir, "virus_bacteria_cooccurrence.csv"))

# ---------- SPIEC-EASI cross-validation ----------
cat("[BRD Pipeline] Running SPIEC-EASI (cross-validation)...\n")

# Use sub-sampled data due to computational cost
set.seed(42)
se_input <- combined[, sample(ncol(combined), min(100, ncol(combined)))]

se_res <- run_spiec_easi(
  se_input,
  n_reps = config$SPIEC_EASI_N_REPS,
  ncpus = 4
)

# Convert adjacency to edges
se_indices <- which(se_res$adj != 0, arr.ind = TRUE)
se_edges <- tibble(
  taxon1 = rownames(se_res$adj)[se_indices[, 1]],
  taxon2 = colnames(se_res$adj)[se_indices[, 2]]
) %>%
  filter(taxon1 != taxon2) %>%
  distinct() %>%
  filter(!duplicated(paste(pmin(taxon1, taxon2), pmax(taxon1, taxon2))))

cat("  SPIEC-EASI edges:", nrow(se_edges), "\n")
write_csv(se_edges, file.path(out_dir, "spiec_easi_network_edges.csv"))
write_rds(se_res, file.path(out_dir, "spiec_easi_results.rds"))

# ---------- Network comparison ----------
cat("[BRD Pipeline] Comparing SparCC vs SPIEC-EASI...\n")
common_edges <- inner_join(
  sparcc_edges %>% mutate(pair = paste(pmin(taxon1, taxon2), pmax(taxon1, taxon2))),
  se_edges %>% mutate(pair = paste(pmin(taxon1, taxon2), pmax(taxon1, taxon2))),
  by = "pair"
)
cat("  Overlapping edges:", nrow(common_edges), "\n")

write_csv(common_edges, file.path(out_dir, "network_overlap.csv"))

# SparCC-only edges
sparcc_only <- anti_join(
  sparcc_edges %>% mutate(pair = paste(pmin(taxon1, taxon2), pmax(taxon1, taxon2))),
  se_edges %>% mutate(pair = paste(pmin(taxon1, taxon2), pmax(taxon1, taxon2))),
  by = "pair"
)
cat("  SparCC-only edges:", nrow(sparcc_only), "\n")

cat("[BRD Pipeline] Network analysis complete\n")
