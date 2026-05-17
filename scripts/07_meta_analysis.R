#!/usr/bin/env Rscript
# 07_meta_analysis.R — Random-effects meta-analysis + publication bias
# Usage: Rscript scripts/07_meta_analysis.R config/local_config.yaml

args <- commandArgs(trailingOnly = TRUE)
config <- yaml::read_yaml(args[1])

suppressPackageStartupMessages({
  library(tidyverse)
  library(meta)
  library(metafor)
  library(yaml)
})

out_dir <- file.path(config$OUTPUT_DIR, "meta_analysis")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------- Input data ----------
# Study-level Shannon diversity SMD (from literature)
# In a real analysis, this data would come from systematic review extraction
shannon_data <- tibble(
  study = c("Study_A", "Study_B", "Study_C", "Study_D"),
  year = c(2020, 2021, 2023, 2024),
  n_case = c(45, 68, 52, 120),
  n_control = c(40, 55, 48, 90),
  smd = c(-0.38, -0.51, -0.29, -0.47),
  smd_se = c(0.12, 0.14, 0.11, 0.10),
  country = c("Australia", "Canada", "USA", "Canada"),
  sequencing = c("16S", "16S", "Shotgun", "16S")
)

# ---------- Random-effects meta-analysis ----------
cat("[BRD Pipeline] Running random-effects meta-analysis...\n")

ma <- metagen(
  TE = smd,
  seTE = smd_se,
  data = shannon_data,
  studlab = study,
  comb.fixed = FALSE,
  comb.random = TRUE,
  prediction = TRUE,
  hakn = TRUE,
  method.tau = "REML"
)

cat("Overall SMD:", round(ma$TE.random, 3), 
    "95% CI:", round(ma$lower.random, 3), "-", round(ma$upper.random, 3),
    "p =", format.pval(ma$pval.random, digits = 3), "\n")
cat("Heterogeneity: I² =", round(ma$I2, 1), "%, τ² =", round(ma$tau2, 4), "\n")

# Forest plot
pdf(file.path(out_dir, "forest_plot_shannon.pdf"), width = 8, height = 5)
forest(ma,
       leftlabs = c("Study", "SMD", "SE"),
       rightlabs = c("SMD", "95% CI", "Weight"),
       smlab = "Shannon Diversity (BRD vs Control)",
       print.tau2 = TRUE,
       print.I2 = TRUE)
dev.off()
cat("  Forest plot saved\n")

# ---------- Funnel plot + Egger's test ----------
cat("[BRD Pipeline] Generating funnel plot...\n")

pdf(file.path(out_dir, "funnel_plot_shannon.pdf"), width = 6, height = 6)
funnel(ma,
       xlab = "Standardised Mean Difference",
       ylab = "Standard Error",
       contour = c(0.9, 0.95, 0.99),
       col.contour = c("gray85", "gray75", "gray65"),
       main = "Funnel Plot — Shannon Diversity")
legend("topright",
       legend = c("p < 0.10", "p < 0.05", "p < 0.01"),
       fill = c("gray85", "gray75", "gray65"))
dev.off()
cat("  Funnel plot saved\n")

# Egger's test (linear regression test for funnel plot asymmetry)
egger_test <- metabias(ma, method.bias = "linreg", k.min = 4)
cat("Egger's test: t =", round(egger_test$statistic, 3),
    "p =", format.pval(egger_test$p.value, digits = 3), "\n")

# ---------- Geographic subgroup analysis ----------
cat("[BRD Pipeline] Running geographic subgroup analysis...\n")

ma_subgroup <- metagen(
  TE = smd,
  seTE = smd_se,
  data = shannon_data,
  studlab = study,
  byvar = country,
  comb.fixed = FALSE,
  comb.random = TRUE,
  hakn = TRUE,
  method.tau = "REML"
)

pdf(file.path(out_dir, "subgroup_forest_geographic.pdf"), width = 9, height = 6)
forest(ma_subgroup,
       leftlabs = c("Study", "SMD", "SE"),
       smlab = "Shannon Diversity by Geographic Region")
dev.off()
cat("  Subgroup forest plot saved\n")

# Subgroup difference test
cat("Subgroup differences:\n")
print(data.frame(
  subgroup = ma_subgroup$bylevs,
  k = ma_subgroup$k.w,
  SMD = round(ma_subgroup$TE.random.w, 3),
  CI_lower = round(ma_subgroup$lower.random.w, 3),
  CI_upper = round(ma_subgroup$upper.random.w, 3),
  I2 = round(ma_subgroup$I2.w, 1)
))

# ---------- Sensitivity analysis (leave-one-out) ----------
cat("[BRD Pipeline] Running leave-one-out sensitivity analysis...\n")

leave1out <- metainf(ma)

looviz <- data.frame(
  omitted = leave1out$studlab,
  SMD = leave1out$TE.random,
  CI_lower = leave1out$lower.random,
  CI_upper = leave1out$upper.random,
  I2 = leave1out$I2
)

p_sens <- ggplot(looviz, aes(x = omitted, y = SMD, ymin = CI_lower, ymax = CI_upper)) +
  geom_pointrange() +
  geom_hline(yintercept = ma$TE.random, linetype = "dashed", color = "red") +
  coord_flip() +
  labs(
    title = "Leave-One-Out Sensitivity Analysis",
    x = "Study Omitted",
    y = "Pooled SMD (95% CI)"
  ) +
  theme_bw()

ggsave(file.path(out_dir, "sensitivity_leave1out.pdf"), p_sens, width = 7, height = 5)
cat("  Sensitivity analysis saved\n")

# ---------- Save all results ----------
write_rds(list(
  meta_analysis = ma,
  egger_test = egger_test,
  subgroup = ma_subgroup,
  leave1out = looviz,
  data = shannon_data
), file.path(out_dir, "meta_analysis_results.rds"))

cat("[BRD Pipeline] Meta-analysis complete\n")
