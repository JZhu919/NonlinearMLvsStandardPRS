# evaluate.R
# Usage: Rscript code/evaluate.R <n_int>

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

options(bitmapType = "cairo")

# ── Command line arguments ────────────────────────────────────────────────────
args        <- commandArgs(trailingOnly = TRUE)
n_int <- as.integer(args[1])

# ── Fixed configuration ───────────────────────────────────────────────────────
n       <- 10000
k       <- 200
h2      <- 0.5
maf_min <- 0.1
maf_max <- 0.5

p_I_grid     <- c(0, 0.1, 0.2, 0.3, 0.4, 0.5)
models       <- c("std_prs", "elastic_net", "random_forest",
                  "xgboost", "interaction_lm")
model_labels <- c("Standard PRS", "Elastic Net", "Random Forest",
                  "XGBoost", "Interaction LM")
base_tag     <- sprintf("n%d_k%d_h2%.1f_nint%d_maf%.2f-%.2f",
                        n, k, h2, n_int, maf_min, maf_max)
fig_dir      <- file.path("figures", base_tag)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ── Helpers ───────────────────────────────────────────────────────────────────
compute_rsq <- function(y, y_hat) cor(y, y_hat)^2

load_results <- function(model_name, p_I) {
  config_tag <- sprintf("n%d_k%d_h2%.1f_pI%.2f_nint%d_maf%.2f-%.2f",
                        n, k, h2, p_I, n_int, maf_min, maf_max)
  files <- list.files(file.path("data", config_tag, model_name),
                      pattern = "\\.rds$", full.names = TRUE)

  if (length(files) == 0) {
    warning(sprintf("No files: model=%s p_I=%.2f", model_name, p_I))
    return(data.frame(seed = NA, model = model_name, p_I = p_I,
                      train_rsq = NA, test_rsq = NA))
  }

  bind_rows(lapply(files, function(f) {
    obj <- readRDS(f)
    data.frame(
      seed      = obj$metadata$seed,
      model     = model_name,
      p_I       = p_I,
      train_rsq = compute_rsq(obj$data$train$y, obj$data$train$prs),
      test_rsq  = compute_rsq(obj$data$test$y,  obj$data$test$prs)
    )
  }))
}

ref_lines <- function(h2, h2_add) {
  list(
    geom_hline(aes(yintercept = h2,     linetype = "Total heritability"),
               colour = "red", linewidth = 0.7),
    geom_hline(aes(yintercept = h2_add, linetype = "Additive heritability"),
               colour = "red", linewidth = 0.7),
    scale_linetype_manual(
      name   = "",
      values = c("Total heritability"    = "dashed",
                 "Additive heritability" = "dotted")
    )
  )
}

# ── Load all results across all p_I values ────────────────────────────────────
message("Loading results...")
all_results <- do.call(rbind, lapply(p_I_grid, function(p) {
  do.call(rbind, lapply(models, function(m) load_results(m, p)))
})) %>%
  mutate(model = factor(model, levels = models, labels = model_labels))

# ── Boxplots per p_I ──────────────────────────────────────────────────────────
for (p in p_I_grid) {

  h2_add  <- h2 * (1 - p)
  results <- all_results %>% filter(p_I == p)

  message(sprintf("Generating plots for p_I = %.2f ...", p))

  # ── Plot 1: Test R² ────────────────────────────────────────────────────────
  p1 <- ggplot(results, aes(x = model, y = test_rsq, fill = model)) +
    geom_boxplot(alpha = 0.7, outlier.shape = 21) +
    geom_jitter(width = 0.1, alpha = 0.3, size = 0.8) +
    ref_lines(h2, h2_add) +
    scale_fill_discrete(guide = "none") +
    scale_y_continuous(limits = c(0, 1)) +
    labs(title = sprintf("p_I = %.2f, n_int = %d", p, n_int),
         x = NULL, y = expression(R^2)) +
    theme_bw() +
    theme(legend.position = "bottom")

  ggsave(file.path(fig_dir, sprintf("test_rsq_pI%.2f.png", p)),
         p1, width = 6, height = 5, dpi = 300,
         device = "png", type = "cairo")

  # ── Plot 2: Train vs Test R² ───────────────────────────────────────────────
  results_long <- results %>%
    pivot_longer(cols      = c(train_rsq, test_rsq),
                 names_to  = "split",
                 values_to = "rsq") %>%
    mutate(split = factor(split,
                          levels = c("train_rsq", "test_rsq"),
                          labels = c("Train", "Test")))

  p2 <- ggplot(results_long, aes(x = model, y = rsq, fill = split)) +
    geom_boxplot(alpha = 0.7, outlier.shape = 21,
                 position = position_dodge(0.8)) +
    geom_jitter(aes(colour = split),
                position = position_jitterdodge(jitter.width = 0.1,
                                                dodge.width  = 0.8),
                alpha = 0.3, size = 0.8) +
    ref_lines(h2, h2_add) +
    scale_fill_discrete(name = NULL) +
    scale_colour_discrete(name = NULL) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(title = sprintf("p_I = %.2f, n_int = %d", p, n_int),
         x = NULL, y = expression(R^2)) +
    theme_bw() +
    theme(legend.position = "bottom")

  ggsave(file.path(fig_dir, sprintf("train_test_rsq_pI%.2f.png", p)),
         p2, width = 7, height = 5, dpi = 300,
         device = "png", type = "cairo")

  # ── Summary table ──────────────────────────────────────────────────────────
  summary_tbl <- results %>%
    group_by(model) %>%
    summarise(
      mean_train = round(mean(train_rsq, na.rm = TRUE), 4),
      sd_train   = round(sd(train_rsq,   na.rm = TRUE), 4),
      mean_test  = round(mean(test_rsq,  na.rm = TRUE), 4),
      sd_test    = round(sd(test_rsq,    na.rm = TRUE), 4),
      .groups    = "drop"
    )

  message(sprintf("\np_I=%.2f  h2=%.2f  h2*(1-p_I)=%.2f", p, h2, h2_add))
  print(summary_tbl)
}

# ── Plot 3: Test R² across p_I (line plot) ────────────────────────────────────
message("\nGenerating p_I comparison plot...")

pI_results <- all_results %>%
  group_by(model, p_I) %>%
  summarise(
    mean_rsq = mean(test_rsq, na.rm = TRUE),
    sd_rsq   = sd(test_rsq,   na.rm = TRUE),
    n_reps   = sum(!is.na(test_rsq)),
    .groups  = "drop"
  ) %>%
  mutate(
    se    = sd_rsq / sqrt(n_reps),
    ci_lo = mean_rsq - 1.96 * se,
    ci_hi = mean_rsq + 1.96 * se
  )

ref_df <- data.frame(
  p_I    = p_I_grid,
  h2_add = h2 * (1 - p_I_grid),
  h2     = h2
)

p3 <- ggplot(pI_results,
             aes(x = p_I, y = mean_rsq, colour = model, group = model)) +
  geom_line(data = ref_df, aes(x = p_I, y = h2),
            inherit.aes = FALSE, linetype = "dashed",
            colour = "black", linewidth = 0.7) +
  geom_line(data = ref_df, aes(x = p_I, y = h2_add),
            inherit.aes = FALSE, linetype = "dotted",
            colour = "black", linewidth = 0.7) +
  annotate("text", x = max(p_I_grid) - 0.08, y = h2 + 0.02,
           label = "Total heritability", hjust = 0, size = 3.2) +
  annotate("text", x = max(p_I_grid) - 0.08, y = h2 * (1 - max(p_I_grid)) + 0.06,
           label = "Additive heritability", hjust = 0, size = 3.2) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi),
                width = 0.008, linewidth = 0.2) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_x_continuous(breaks = p_I_grid, expand = expansion(add = 0.03)) +
  scale_y_continuous(limits = c(0, NA), breaks = seq(0, 1, 0.1)) +
  scale_colour_brewer(palette = "Set1") +
  labs(title  = sprintf("n_int = %d", n_int),
       x      = expression(p[I]),
       y      = expression(R^2),
       colour = "Model") +
  theme_bw() +
  theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "pI_comparison.png"),
       p3, width = 8, height = 5, dpi = 300,
       device = "png", type = "cairo")

message("\nAll figures saved to: ", fig_dir)