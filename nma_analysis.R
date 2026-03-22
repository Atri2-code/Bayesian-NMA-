# =============================================================================
# Advanced Bayesian Network Meta-Analysis (NMA)
# =============================================================================
# Implements a full Bayesian NMA pipeline for health technology assessment,
# including fixed and random effects models, heterogeneity assessment,
# consistency checking, SUCRA rankings, and league tables.
#
# Implements methods from:
#   - Dias et al. (2013) NICE DSU TSD 2
#   - Salanti et al. (2011) SUCRA methodology
#   - Higgins & Whitehead (1996) heterogeneity estimation
#
# This pipeline mirrors the indirect treatment comparison workflow required
# in NICE Single Technology Appraisals when multiple treatments exist but
# not all have been compared head-to-head in RCTs.
#
# Author: Atrija Haldar
# =============================================================================

# ── 0. Setup ──────────────────────────────────────────────────────────────────

required_packages <- c(
  "gemtc", "rjags", "ggplot2", "dplyr", "tidyr",
  "reshape2", "scales", "knitr", "meta"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
}

library(gemtc)
library(ggplot2)
library(dplyr)
library(tidyr)
library(reshape2)
library(scales)

set.seed(42)
output_dir <- "output"
dir.create(output_dir, showWarnings = FALSE)

cat("Bayesian Network Meta-Analysis Pipeline\n")
cat(strrep("=", 50), "\n\n")


# ── 1. Evidence network ───────────────────────────────────────────────────────

cat("Building evidence network...\n")

# Aggregate published data: log HRs for OS
# Simulated evidence base for advanced NSCLC
# 5 treatments compared across 10 published studies

study_data <- data.frame(
  study = c(
    "KEYNOTE-024", "KEYNOTE-024",
    "CHECKMATE-017", "CHECKMATE-017",
    "PACIFIC", "PACIFIC",
    "FLAURA", "FLAURA",
    "KEYNOTE-189", "KEYNOTE-189",
    "CHECKMATE-227", "CHECKMATE-227",
    "ADAURA", "ADAURA",
    "IMPOWER110", "IMPOWER110",
    "KEYNOTE-010", "KEYNOTE-010",
    "CHECKMATE-078", "CHECKMATE-078"
  ),
  treatment = c(
    "A_Chemo", "C_Pembro_mono",
    "A_Chemo", "B_Nivo_mono",
    "A_Chemo", "D_Durva_chemo",
    "A_Chemo", "E_Osimertinib",
    "A_Chemo", "F_Pembro_chemo",
    "A_Chemo", "C_Pembro_mono",
    "A_Chemo", "E_Osimertinib",
    "A_Chemo", "C_Pembro_mono",
    "A_Chemo", "B_Nivo_mono",
    "A_Chemo", "B_Nivo_mono"
  ),
  mean = c(
    0.00, -0.54,   # Pembro vs Chemo: HR=0.58
    0.00, -0.41,   # Nivo vs Chemo: HR=0.66
    0.00, -0.32,   # Durva+Chemo vs Chemo: HR=0.73
    0.00, -0.78,   # Osimertinib vs Chemo: HR=0.46
    0.00, -0.69,   # Pembro+Chemo vs Chemo: HR=0.50
    0.00, -0.48,   # Pembro vs Chemo (second study)
    0.00, -0.81,   # Osimertinib vs Chemo (second study)
    0.00, -0.51,   # Pembro vs Chemo (third study)
    0.00, -0.38,   # Nivo vs Chemo (second study)
    0.00, -0.44    # Nivo vs Chemo (third study)
  ),
  std.err = c(
    NA, 0.095,
    NA, 0.110,
    NA, 0.092,
    NA, 0.115,
    NA, 0.088,
    NA, 0.102,
    NA, 0.118,
    NA, 0.098,
    NA, 0.105,
    NA, 0.112
  ),
  stringsAsFactors = FALSE
)

reference_arm <- "A_Chemo"

network <- mtc.network(
  data.re     = study_data,
  description = "Advanced NSCLC Overall Survival NMA"
)

cat(sprintf("  Studies:    %d\n", length(unique(study_data$study))))
cat(sprintf("  Treatments: %d\n", length(unique(study_data$treatment))))
cat(sprintf("  Reference:  %s\n\n", reference_arm))

write.csv(study_data,
          file.path(output_dir, "study_data.csv"),
          row.names = FALSE)


# ── 2. Network plot ───────────────────────────────────────────────────────────

cat("Building network plot...\n")

treatments <- unique(study_data$treatment)
n_t        <- length(treatments)
angles     <- seq(0, 2 * pi, length.out = n_t + 1)[1:n_t]

node_pos <- data.frame(
  treatment = treatments,
  x         = cos(angles) * 1.2,
  y         = sin(angles) * 1.2,
  label     = c("Chemotherapy\n(Reference)",
                "Nivolumab\nmono",
                "Pembrolizumab\nmono",
                "Durvalumab +\nChemo",
                "Osimertinib",
                "Pembrolizumab +\nChemo")
)

pairs <- study_data %>%
  filter(mean != 0) %>%
  group_by(study) %>%
  summarise(from = treatment[mean == 0],
            to   = treatment[mean != 0],
            .groups = "drop")

edge_counts <- pairs %>%
  count(from, to, name = "n_studies") %>%
  left_join(node_pos, by = c("from" = "treatment")) %>%
  rename(x_from = x, y_from = y) %>%
  left_join(node_pos, by = c("to" = "treatment")) %>%
  rename(x_to = x, y_to = y)

n_studies_per_node <- pairs %>%
  pivot_longer(c(from, to), values_to = "treatment") %>%
  count(treatment, name = "n_studies")

node_pos <- node_pos %>%
  left_join(n_studies_per_node, by = "treatment")

network_plot <- ggplot() +
  geom_segment(
    data = edge_counts,
    aes(x = x_from, y = y_from, xend = x_to, yend = y_to,
        linewidth = n_studies),
    colour = "#1F4E79", alpha = 0.5
  ) +
  geom_point(
    data  = node_pos,
    aes(x = x, y = y, size = n_studies),
    colour = "#1F4E79", alpha = 0.85
  ) +
  geom_text(
    data  = node_pos,
    aes(x = x, y = y, label = label),
    size  = 2.6, colour = "white",
    fontface = "bold", lineheight = 0.82
  ) +
  scale_size_continuous(range = c(8, 18), guide = "none") +
  scale_linewidth_continuous(
    name   = "Direct comparisons",
    range  = c(0.5, 3),
    breaks = 1:3
  ) +
  labs(
    title    = "Evidence Network — Advanced NSCLC Overall Survival NMA",
    subtitle = "Node size = number of studies; edge width = direct comparisons",
    caption  = "Reference arm: Chemotherapy"
  ) +
  theme_void(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 13),
    plot.subtitle   = element_text(hjust = 0.5, colour = "grey40", size = 10)
  )

ggsave(file.path(output_dir, "network_plot.png"),
       network_plot, width = 10, height = 9, dpi = 300)
cat("  Saved: output/network_plot.png\n\n")


# ── 3. Bayesian NMA models ────────────────────────────────────────────────────

cat("Fitting Bayesian NMA models (MCMC — please wait ~5 minutes)...\n\n")

# Fixed effects
cat("  [1/2] Fixed effects model...\n")
model_fe <- mtc.model(network, type = "consistency", linearModel = "fixed")
results_fe <- mtc.run(model_fe, n.adapt = 5000, n.iter = 50000, thin = 10)

# Random effects
cat("  [2/2] Random effects model...\n")
model_re <- mtc.model(network, type = "consistency", linearModel = "random")
results_re <- mtc.run(model_re, n.adapt = 5000, n.iter = 50000, thin = 10)

# DIC comparison
dic_fe <- results_fe$deviance$DIC
dic_re <- results_re$deviance$DIC

cat(sprintf("\n  Fixed effects DIC:  %.1f\n", dic_fe))
cat(sprintf("  Random effects DIC: %.1f\n", dic_re))
cat(sprintf("  Heterogeneity (tau): see RE model summary\n"))

preferred_model <- ifelse(dic_fe < dic_re, "Fixed effects", "Random effects")
results_main    <- ifelse(dic_fe < dic_re, list(results_fe), list(results_re))[[1]]

cat(sprintf("  Preferred model:    %s (lower DIC)\n\n", preferred_model))

# Model fit table
model_fit <- data.frame(
  Model              = c("Fixed effects", "Random effects"),
  DIC                = round(c(dic_fe, dic_re), 1),
  Preferred          = c(dic_fe == min(dic_fe, dic_re),
                         dic_re == min(dic_fe, dic_re))
)
write.csv(model_fit,
          file.path(output_dir, "model_fit.csv"),
          row.names = FALSE)


# ── 4. Convergence diagnostics ────────────────────────────────────────────────

cat("Assessing MCMC convergence (Gelman-Rubin R-hat)...\n")

tryCatch({
  gelman_diag <- gelman.diag(results_main$samples)
  max_rhat    <- max(gelman_diag$psrf[, 1], na.rm = TRUE)
  cat(sprintf("  Max R-hat: %.3f %s\n\n",
              max_rhat,
              ifelse(max_rhat < 1.05,
                     "(GOOD — convergence achieved)",
                     "(WARNING — consider more iterations)")))
}, error = function(e) {
  cat("  R-hat diagnostic: not available for this model structure\n\n")
})


# ── 5. Pairwise HRs ───────────────────────────────────────────────────────────

cat("Extracting pairwise hazard ratios vs reference...\n")

treatments_vec <- treatments
pairwise_results <- data.frame()

for (t in treatments_vec) {
  if (t == reference_arm) next
  tryCatch({
    rel <- relative.effect(results_main, reference_arm, t)
    s   <- summary(rel)$summaries$quantiles
    pairwise_results <- rbind(pairwise_results, data.frame(
      treatment  = t,
      hr_median  = round(exp(s["d", "50%"]), 3),
      hr_lower   = round(exp(s["d", "2.5%"]), 3),
      hr_upper   = round(exp(s["d", "97.5%"]), 3),
      log_hr     = round(s["d", "50%"], 4),
      log_hr_sd  = round((s["d", "97.5%"] - s["d", "2.5%"]) / (2 * 1.96), 4)
    ))
    cat(sprintf("  vs %s: HR=%.3f (95%% CrI: %.3f-%.3f)\n",
                t,
                round(exp(s["d", "50%"]), 3),
                round(exp(s["d", "2.5%"]), 3),
                round(exp(s["d", "97.5%"]), 3)))
  }, error = function(e) NULL)
}

write.csv(pairwise_results,
          file.path(output_dir, "pairwise_hrs.csv"),
          row.names = FALSE)

# Forest plot of pairwise HRs
pairwise_results$label <- gsub("._", " ", pairwise_results$treatment)
pairwise_results$label <- gsub("_", "\n", pairwise_results$label)

if (nrow(pairwise_results) > 0) {
  pairwise_fp <- ggplot(
    pairwise_results,
    aes(x = hr_median, y = reorder(label, -hr_median),
        xmin = hr_lower, xmax = hr_upper)
  ) +
    geom_point(size = 3, colour = "#1F4E79") +
    geom_errorbarh(height = 0.3, colour = "#1F4E79") +
    geom_vline(xintercept = 1, linetype = "dashed",
               colour = "grey50", linewidth = 0.8) +
    geom_text(
      aes(label = sprintf("%.3f (%.3f\u2013%.3f)",
                          hr_median, hr_lower, hr_upper),
          x = 1.3),
      size = 3.2, hjust = 0
    ) +
    scale_x_continuous(
      limits = c(0.2, 1.8),
      trans  = "log",
      breaks = c(0.3, 0.5, 0.7, 1.0, 1.5)
    ) +
    labs(
      title   = "Pairwise HRs vs Chemotherapy (Reference)",
      subtitle = paste("Model:", preferred_model),
      x       = "Hazard Ratio (log scale)",
      y       = NULL,
      caption = "HR < 1 favours active treatment. Error bars = 95% Credible Interval."
    ) +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank())

  ggsave(file.path(output_dir, "pairwise_forest_plot.png"),
         pairwise_fp, width = 11, height = 6, dpi = 300)
  cat("\n  Saved: output/pairwise_forest_plot.png\n\n")
}


# ── 6. League table ───────────────────────────────────────────────────────────

cat("Generating league table...\n")

league_matrix <- matrix(
  NA_character_,
  nrow = n_t, ncol = n_t,
  dimnames = list(treatments_vec, treatments_vec)
)

for (i in seq_along(treatments_vec)) {
  for (j in seq_along(treatments_vec)) {
    if (i == j) { league_matrix[i, j] <- "\u2014"; next }
    t1 <- treatments_vec[i]
    t2 <- treatments_vec[j]
    tryCatch({
      rel <- relative.effect(results_main, t1, t2)
      s   <- summary(rel)$summaries$quantiles
      hr  <- round(exp(s["d", "50%"]), 2)
      lo  <- round(exp(s["d", "2.5%"]), 2)
      hi  <- round(exp(s["d", "97.5%"]), 2)
      league_matrix[i, j] <- sprintf("%.2f (%.2f\u2013%.2f)", hr, lo, hi)
    }, error = function(e) {
      league_matrix[i, j] <- "N/A"
    })
  }
}

league_df <- as.data.frame(league_matrix)
write.csv(league_df,
          file.path(output_dir, "league_table.csv"))
cat("  Saved: output/league_table.csv\n\n")


# ── 7. SUCRA rankings ─────────────────────────────────────────────────────────

cat("Computing SUCRA rankings...\n")

ranks   <- rank.probability(results_main, preferredDirection = -1)
sucra_val <- apply(ranks, 1, function(r) {
  sum(cumsum(r)[-length(r)]) / (length(r) - 1)
})

sucra_df <- data.frame(
  treatment = names(sucra_val),
  sucra     = round(sucra_val * 100, 1),
  rank      = rank(-sucra_val)
) %>%
  arrange(desc(sucra))

sucra_df$label <- c(
  "Chemotherapy (Ref)", "Nivolumab mono",
  "Pembrolizumab mono", "Durvalumab + Chemo",
  "Osimertinib", "Pembrolizumab + Chemo"
)[match(sucra_df$treatment, treatments_vec)]

cat("\n  SUCRA Rankings:\n")
for (i in seq_len(nrow(sucra_df))) {
  cat(sprintf("  %d. %-30s %.1f%%\n",
              i, sucra_df$label[i], sucra_df$sucra[i]))
}

write.csv(sucra_df,
          file.path(output_dir, "sucra_rankings.csv"),
          row.names = FALSE)

# SUCRA plot
sucra_plot <- ggplot(
  sucra_df,
  aes(x = reorder(label, sucra), y = sucra, fill = sucra)
) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = sprintf("%.1f%%", sucra)),
    hjust = -0.1, size = 3.8, fontface = "bold"
  ) +
  scale_fill_gradient(
    low  = "#D85A30",
    high = "#1F4E79",
    name = "SUCRA (%)"
  ) +
  scale_y_continuous(limits = c(0, 115), breaks = seq(0, 100, 20)) +
  coord_flip() +
  labs(
    title    = "SUCRA Rankings — Probability of Being Best Treatment for OS",
    subtitle = paste("Model:", preferred_model, "| Higher SUCRA = more likely best"),
    x        = NULL,
    y        = "SUCRA (%)",
    caption  = "SUCRA = Surface Under the Cumulative Ranking curve"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position  = "none",
    plot.title       = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(output_dir, "sucra_plot.png"),
       sucra_plot, width = 10, height = 6, dpi = 300)
cat("\n  Saved: output/sucra_plot.png\n\n")


# ── 8. Consistency check ──────────────────────────────────────────────────────

cat("Checking network consistency (node-splitting)...\n")

tryCatch({
  nodesplit  <- mtc.nodesplit(network, linearModel = "random",
                               n.adapt = 3000, n.iter = 30000)
  ns_summary <- summary(nodesplit)
  cat("\n  Node-split p-values:\n")
  print(ns_summary)
  write.csv(
    as.data.frame(ns_summary),
    file.path(output_dir, "consistency_check.csv"),
    row.names = TRUE
  )
  cat("\n  Saved: output/consistency_check.csv\n\n")
}, error = function(e) {
  cat("  Node-splitting requires closed loops in network\n\n")
})


# ── 9. Heterogeneity summary ──────────────────────────────────────────────────

cat("Extracting heterogeneity estimate (tau)...\n")

tryCatch({
  tau_samples <- as.matrix(results_re$samples)[, "sd.d"]
  tau_summary <- data.frame(
    Parameter = "tau (between-study SD)",
    Median    = round(median(tau_samples), 4),
    Lower_95  = round(quantile(tau_samples, 0.025), 4),
    Upper_95  = round(quantile(tau_samples, 0.975), 4)
  )
  cat(sprintf("  tau: %.4f (95%% CrI: %.4f-%.4f)\n\n",
              tau_summary$Median,
              tau_summary$Lower_95,
              tau_summary$Upper_95))
  write.csv(tau_summary,
            file.path(output_dir, "heterogeneity.csv"),
            row.names = FALSE)
}, error = function(e) {
  cat("  Tau extraction requires random effects model samples\n\n")
})


# ── Summary ───────────────────────────────────────────────────────────────────

cat(strrep("=", 55), "\n", sep = "")
cat("  BAYESIAN NMA SUMMARY\n")
cat(strrep("=", 55), "\n", sep = "")
cat(sprintf("  Studies:            %d\n",
            length(unique(study_data$study))))
cat(sprintf("  Treatments:         %d\n", n_t))
cat(sprintf("  Preferred model:    %s\n", preferred_model))
cat(sprintf("  Top-ranked (SUCRA): %s (%.1f%%)\n",
            sucra_df$label[1], sucra_df$sucra[1]))
cat(sprintf("  Lowest-ranked:      %s (%.1f%%)\n",
            sucra_df$label[nrow(sucra_df)],
            sucra_df$sucra[nrow(sucra_df)]))
cat(strrep("=", 55), "\n\n", sep = "")
cat("All outputs saved to /output\n")
cat("NMA complete.\n")
