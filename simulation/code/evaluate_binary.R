# evaluate_binary.R
# Usage: Rscript code/evaluate_binary.R <n_int> <prev>

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

options(bitmapType = "cairo")

# ── Command line arguments ────────────────────────────────────────────────────
args  <- commandArgs(trailingOnly = TRUE)
n_int <- as.integer(args[1])
prev  <- as.numeric(args[2])

# ── Fixed configuration ───────────────────────────────────────────────────────
n       <- 10000
k       <- 200
h2      <- 0.5
maf_min <- 0.1
maf_max <- 0.5

p_I_grid     <- c(0, 0.1, 0.2, 0.3, 0.4, 0.5)
models       <- c("std_prs_binary", "elastic_net_binary", "random_forest_binary",
                  "xgboost_binary", "interaction_lm_binary")
model_labels <- c("Standard PRS", "Elastic Net", "Random Forest",
                  "XGBoost", "Interaction LM")
metrics      <- c("auroc", "auprc", "brier", "nagelkerke_r2")
metric_labels <- c(
  auroc         = "AUROC",
  auprc         = "AUPRC",
  brier         = "Brier Score",
  nagelkerke_r2 = "Nagelkerke R²"
)

base_tag <- sprintf("n%d_k%d_h2%.1f_nint%d_maf%.2f-%.2f_prev%.2f",
                    n, k, h2, n_int, maf_min, maf_max, prev)
fig_dir  <- file.path("figures", base_tag)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ── Helpers ───────────────────────────────────────────────────────────────────
load_results <- function(model_name, p_I, prev) {
  bin_config_tag <- sprintf("n%d_k%d_h2%.1f_pI%.2f_nint%d_maf%.2f-%.2f_prev%.2f",
                             n, k, h2, p_I, n_int, maf_min, maf_max, prev)
  files <- list.files(file.path("data", bin_config_tag, model_name),
                      pattern = "\\.rds$", full.names = TRUE)

  if (length(files) == 0) {
    warning(sprintf("No files: model=%s  p_I=%.2f  prev=%.2f", model_name, p_I, prev))
    return(data.frame(
      seed = NA, model = model_name, p_I = p_I, prev = prev,
      train_auroc = NA, test_auroc = NA,
      train_auprc = NA, test_auprc = NA,
      train_brier = NA, test_brier = NA,
      train_nagelkerke_r2 = NA, test_nagelkerke_r2 = NA
    ))
  }

  bind_rows(lapply(files, function(f) {
    obj <- readRDS(f)
    data.frame(
      seed                = obj$metadata$seed,
      model               = model_name,
      p_I                 = p_I,
      prev                = prev,
      train_auroc         = obj$metrics$train$auroc,
      test_auroc          = obj$metrics$test$auroc,
      train_auprc         = obj$metrics$train$auprc,
      test_auprc          = obj$metrics$test$auprc,
      train_brier         = obj$metrics$train$brier,
      test_brier          = obj$metrics$test$brier,
      train_nagelkerke_r2 = obj$metrics$train$nagelkerke_r2,
      test_nagelkerke_r2  = obj$metrics$test$nagelkerke_r2
    )
  }))
}

# ── Load all results ──────────────────────────────────────────────────────────
message("Loading results...")
all_results <- do.call(rbind, lapply(p_I_grid, function(p) {
  do.call(rbind, lapply(models, function(m) load_results(m, p, prev)))
})) %>%
  mutate(model = factor(model, levels = models, labels = model_labels))

# ── Plots per p_I ─────────────────────────────────────────────────────────────
for (p in p_I_grid) {

  results <- all_results %>% filter(p_I == p)
  message(sprintf("Generating plots for p_I=%.2f  prev=%.2f ...", p, prev))

  # ── Plot 1: Test metrics boxplot (one panel per metric) ──────────────────
  results_long <- results %>%
    pivot_longer(
      cols         = starts_with("test_"),
      names_to     = "metric",
      names_prefix = "test_",
      values_to    = "value"
    ) %>%
    mutate(metric = factor(metric, levels = metrics,
                           labels = metric_labels[metrics]))

  p1 <- ggplot(results_long, aes(x = model, y = value, fill = model)) +
    geom_boxplot(alpha = 0.7, outlier.shape = 21) +
    geom_jitter(width = 0.1, alpha = 0.3, size = 0.8) +
    facet_wrap(~ metric, scales = "free_y") +
    scale_fill_discrete(guide = "none") +
    labs(title = sprintf("p_I = %.2f  prev = %.2f  n_int = %d", p, prev, n_int),
         x = NULL, y = NULL) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  ggsave(file.path(fig_dir, sprintf("test_metrics_pI%.2f.png", p)),
         p1, width = 10, height = 8, dpi = 300,
         device = "png", type = "cairo")

  # ── Plot 2: Train vs Test per metric ─────────────────────────────────────
  results_long2 <- results %>%
    pivot_longer(
      cols         = c(starts_with("train_"), starts_with("test_")),
      names_to     = c("split", "metric"),
      names_pattern = "^(train|test)_(.+)$",
      values_to    = "value"
    ) %>%
    mutate(
      split  = factor(split, levels = c("train", "test"),
                      labels = c("Train", "Test")),
      metric = factor(metric, levels = metrics,
                      labels = metric_labels[metrics])
    )

  p2 <- ggplot(results_long2, aes(x = model, y = value, fill = split)) +
    geom_boxplot(alpha = 0.7, outlier.shape = 21,
                 position = position_dodge(0.8)) +
    geom_jitter(aes(colour = split),
                position = position_jitterdodge(jitter.width = 0.1,
                                                dodge.width  = 0.8),
                alpha = 0.3, size = 0.8) +
    facet_wrap(~ metric, scales = "free_y") +
    scale_fill_discrete(name = NULL) +
    scale_colour_discrete(name = NULL) +
    labs(title = sprintf("p_I = %.2f  prev = %.2f  n_int = %d", p, prev, n_int),
         x = NULL, y = NULL) +
    theme_bw() +
    theme(axis.text.x   = element_text(angle = 30, hjust = 1),
          legend.position = "bottom")

  ggsave(file.path(fig_dir, sprintf("train_test_metrics_pI%.2f.png", p)),
         p2, width = 10, height = 8, dpi = 300,
         device = "png", type = "cairo")

  # ── Summary table ─────────────────────────────────────────────────────────
  summary_tbl <- results %>%
    group_by(model) %>%
    summarise(
      mean_auroc = round(mean(test_auroc,         na.rm = TRUE), 4),
      sd_auroc   = round(sd(test_auroc,           na.rm = TRUE), 4),
      mean_auprc = round(mean(test_auprc,         na.rm = TRUE), 4),
      sd_auprc   = round(sd(test_auprc,           na.rm = TRUE), 4),
      mean_brier = round(mean(test_brier,         na.rm = TRUE), 4),
      sd_brier   = round(sd(test_brier,           na.rm = TRUE), 4),
      mean_nagr2 = round(mean(test_nagelkerke_r2, na.rm = TRUE), 4),
      sd_nagr2   = round(sd(test_nagelkerke_r2,   na.rm = TRUE), 4),
      .groups    = "drop"
    )

  message(sprintf("\np_I=%.2f  prev=%.2f", p, prev))
  print(summary_tbl)
}

# ── Plot 3: Test metrics across p_I (one panel per metric) ───────────────────
message(sprintf("\nGenerating p_I comparison plot for prev=%.2f ...", prev))

pI_results <- all_results %>%
  pivot_longer(
    cols         = starts_with("test_"),
    names_to     = "metric",
    names_prefix = "test_",
    values_to    = "value"
  ) %>%
  group_by(model, p_I, metric) %>%
  summarise(
    mean_val = mean(value, na.rm = TRUE),
    sd_val   = sd(value,   na.rm = TRUE),
    n_reps   = sum(!is.na(value)),
    .groups  = "drop"
  ) %>%
  mutate(
    se     = sd_val / sqrt(n_reps),
    ci_lo  = mean_val - 1.96 * se,
    ci_hi  = mean_val + 1.96 * se,
    metric = factor(metric, levels = metrics, labels = metric_labels[metrics])
  )

p3 <- ggplot(pI_results,
             aes(x = p_I, y = mean_val, colour = model, group = model)) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi),
                width = 0.008, linewidth = 0.2) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  facet_wrap(~ metric, scales = "free_y") +
  scale_x_continuous(breaks = p_I_grid, expand = expansion(add = 0.03)) +
  scale_colour_brewer(palette = "Set1") +
  labs(title  = sprintf("prev = %.2f  n_int = %d", prev, n_int),
       x      = expression(p[I]),
       y      = NULL,
       colour = "Model") +
  theme_bw() +
  theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "pI_comparison.png"),
       p3, width = 10, height = 8, dpi = 300,
       device = "png", type = "cairo")

message("\nAll figures saved to: ", fig_dir)