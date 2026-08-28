suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

# ── Configuration ─────────────────────────────────────────────────────────────

thresholds  <- c("5e8", "1e5")
metrics     <- c("r2", "auroc", "auprc", "brier")
results_dir <- "results"
figures_dir <- "figures"
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

prs_labels <- c(
  std_prs     = "Standard PRS",
  elastic_net = "Elastic net",
  rf          = "Random forest",
  xgb         = "XGBoost"
)

prs_order <- c("Standard PRS", "Elastic net", "Random forest", "XGBoost")

threshold_labels <- c(
  "5e8" = expression(italic(P) < 5 %*% 10^{-8}),
  "1e5" = expression(italic(P) < 1 %*% 10^{-5})
)

metric_labels <- c(
  r2    = "Nagelkerke R²",
  auroc = "AUROC",
  auprc = "AUPRC",
  brier = "Brier score"
)

# ── Data preparation ──────────────────────────────────────────────────────────

prepare_data <- function(results_df, metric) {
  results_df |>
    filter(split == "test", model == "joint") |>
    transmute(
      prs = factor(
        recode(as.character(prs_tag), !!!prs_labels),
        levels = rev(prs_order)
      ),
      joint_estimate = .data[[metric]],
      joint_lower    = .data[[paste0(metric, "_lower")]],
      joint_upper    = .data[[paste0(metric, "_upper")]],
      delta_estimate = .data[[paste0(metric, "_delta")]],
      delta_lower    = .data[[paste0(metric, "_delta_lower")]],
      delta_upper    = .data[[paste0(metric, "_delta_upper")]]
    )
}

# ── Plotting ──────────────────────────────────────────────────────────────────

plot_joint <- function(data, threshold, metric, show_y = TRUE) {
  ggplot(data, aes(joint_estimate, prs)) +
    geom_errorbar(
      aes(xmin = joint_lower, xmax = joint_upper),
      width = 0.16, linewidth = 0.6, orientation = "y"
    ) +
    geom_point(size = 2.6) +
    labs(
      title = threshold_labels[[threshold]],
      x = NULL,
      y = if (show_y) paste("Joint", metric_labels[[metric]]) else NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.y = if (show_y) element_text() else element_blank(),
      axis.ticks.y = if (show_y) element_line() else element_blank()
    )
}

plot_delta <- function(data, metric, show_y = TRUE) {
  ggplot(data, aes(delta_estimate, prs)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5) +
    geom_errorbar(
      aes(xmin = delta_lower, xmax = delta_upper),
      width = 0.16, linewidth = 0.6, orientation = "y"
    ) +
    geom_point(size = 2.6) +
    labs(
      x = NULL,
      y = if (show_y) paste("Incremental", metric_labels[[metric]]) else NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = if (show_y) element_text() else element_blank(),
      axis.ticks.y = if (show_y) element_line() else element_blank()
    )
}

# ── Generate one 2 × 2 figure per metric ─────────────────────────────────────

for (metric in metrics) {
  plot_data <- lapply(thresholds, function(threshold) {
    input_file <- file.path(results_dir, paste0("metrics_df_", threshold, ".rds"))
    
    if (!file.exists(input_file))
      stop("File not found: ", input_file)
    
    prepare_data(readRDS(input_file), metric)
  })
  names(plot_data) <- thresholds
  
  p_joint_5e8 <- plot_joint(plot_data[["5e8"]], "5e8", metric, show_y = TRUE)
  p_joint_1e5 <- plot_joint(plot_data[["1e5"]], "1e5", metric, show_y = FALSE)
  p_delta_5e8 <- plot_delta(plot_data[["5e8"]], metric, show_y = TRUE)
  p_delta_1e5 <- plot_delta(plot_data[["1e5"]], metric, show_y = FALSE)
  
  combined_plot <-
    (p_joint_5e8 | p_joint_1e5) /
    (p_delta_5e8 | p_delta_1e5) +
    plot_annotation(
      title = NULL,
      tag_levels = NULL
    ) &
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.tag = element_text(face = "bold", size = 13)
    )
  
  output_file <- file.path(
    figures_dir,
    paste0(metric, "_test_2x2.png")
  )
  
  ggsave(
    output_file,
    combined_plot,
    width = 10,
    height = 7.5,
    units = "in",
    dpi = 300,
    bg = "white"
  )
  
  message("Saved: ", output_file)
}
