# plot_p3_binary.R
# Usage: Rscript code/plot_p3_binary.R <n> <n_int> <prev>

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

options(bitmapType = "cairo")

args <- commandArgs(trailingOnly = TRUE)
n <- as.integer(args[1])
n_int <- as.integer(args[2])
prev <- as.numeric(args[3])

k <- 200
h2 <- 0.5
maf_min <- 0.1
maf_max <- 0.5
p_I_grid <- c(0, 0.1, 0.2, 0.3, 0.4, 0.5)

models <- c("std_prs_binary", "elastic_net_binary", "random_forest_binary", "xgboost_binary")
model_labels <- c("Standard PRS", "Elastic Net", "Random Forest", "XGBoost")

base_tag <- sprintf("n%d_k%d_h2%.1f_nint%d_maf%.2f-%.2f_prev%.2f", n, k, h2, n_int, maf_min, maf_max, prev)
results_dir <- file.path("results", base_tag)
fig_dir <- file.path("figures", base_tag)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

summary_results <- readRDS(file.path(results_dir, "metrics_binary_summary.rds"))
oracle_summary <- readRDS(file.path(results_dir, "oracle_binary_summary.rds"))

summary_results$model <- factor(summary_results$model, levels = models, labels = model_labels)

metric_info <- list(
  auroc = list(
    mean = "mean_test_auroc",
    ci_lo = "ci95_lo_auroc",
    ci_hi = "ci95_hi_auroc",
    y_label = "AUROC",
    limits = c(0.50, 0.9),
    breaks = seq(0.50, 0.9, 0.1),
    null = 0.5
  ),
  auprc = list(
    mean = "mean_test_auprc",
    ci_lo = "ci95_lo_auprc",
    ci_hi = "ci95_hi_auprc",
    y_label = "AUPRC",
    limits = c(0.1, 0.5),
    breaks = seq(0.1, 0.5, 0.1),
    null = prev
  ),
  brier = list(
    mean = "mean_test_brier",
    ci_lo = "ci95_lo_brier",
    ci_hi = "ci95_hi_brier",
    y_label = "Brier score",
    limits = c(0.06, 0.09),
    breaks = seq(0.06, 0.09, 0.01),
    null = prev * (1 - prev)
  ),
  nagelkerke_r2 = list(
    mean = "mean_test_nagelkerke_r2",
    ci_lo = "ci95_lo_nagelkerke_r2",
    ci_hi = "ci95_hi_nagelkerke_r2",
    y_label = expression("Nagelkerke " * R^2),
    limits = c(0, 0.45),
    breaks = seq(0, 0.45, 0.1),
    null = 0
  )
)

for (metric_name in names(metric_info)) {

  info <- metric_info[[metric_name]]
  oracle_value <- oracle_summary %>% filter(metric == metric_name) %>% pull(mean)

  plot_data <- summary_results %>%
    select(model, p_I, all_of(c(info$mean, info$ci_lo, info$ci_hi))) %>%
    rename(mean = all_of(info$mean), ci_lo = all_of(info$ci_lo), ci_hi = all_of(info$ci_hi))

  ref_lines <- data.frame(
    value = c(info$null, oracle_value),
    type = c("Random Guess", "Oracle")
  )

  p3 <- ggplot(plot_data, aes(x = p_I, y = mean, colour = model, group = model)) +
    geom_hline(data = ref_lines, aes(yintercept = value, linetype = type), colour = "grey", linewidth = 0.7) +
    geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.008, linewidth = 0.3) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    scale_x_continuous(breaks = p_I_grid, limits = range(p_I_grid) + c(-0.02, 0.02), expand = expansion(add = 0.02)) +
    scale_y_continuous(breaks = info$breaks) +
    scale_colour_manual(
      name = NULL,
      values = c(
          "Standard PRS" = "#000000",  # black
          "Elastic Net"  = "#0072B2",  # blue
          "Random Forest"= "#E69F00",  # orange
          "XGBoost"      = "#D55E00"   # vermillion
      )
    ) +
    scale_linetype_manual(name = NULL, values = setNames(c("dotted", "dashed"), c("Random Guess", "Oracle"))) +
    coord_cartesian(ylim = info$limits) +
    labs(x = expression(lambda[I]), y = info$y_label) +
    theme_classic() +
    theme(legend.position = "bottom")

  ggsave(
    file.path(fig_dir, sprintf("lambdaI_comparison_%s.png", metric_name)),
    p3,
    width = 8,
    height = 5,
    dpi = 300,
    device = "png",
    type = "cairo"
  )

  saveRDS(p3, file.path(fig_dir, sprintf("lambdaI_comparison_%s.rds", metric_name)))

  message("Saved: lambdaI_comparison_", metric_name, ".png")
}

message("All p3 figures saved to: ", fig_dir)