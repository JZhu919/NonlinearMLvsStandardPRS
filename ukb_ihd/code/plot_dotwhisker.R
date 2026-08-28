suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(forcats)
})

# ── Configuration ─────────────────────────────────────────────────────────────

thresholds <- c("5e8")
splits     <- c("train", "test")

results_dir <- "results"
figures_dir <- "figures"

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

prs_labels <- c(
  std_prs     = "Standard PRS",
  elastic_net = "Elastic net",
  rf          = "Random forest",
  xgb         = "XGBoost"
)

prs_order <- c(
  "Standard PRS",
  "Elastic net",
  "Random forest",
  "XGBoost"
)

metric_labels <- c(
  r2    = "Nagelkerke R²",
  auroc = "AUROC",
  auprc = "AUPRC",
  brier = "Brier score"
)

# ── Data preparation ──────────────────────────────────────────────────────────

prepare_joint_data <- function(results_df, split_name) {
  estimates <- results_df |>
    filter(split == split_name, model == "joint") |>
    mutate(
      prs = recode(as.character(prs_tag), !!!prs_labels),
      prs = factor(prs, levels = rev(prs_order))
    ) |>
    select(prs, r2, auroc, auprc, brier) |>
    pivot_longer(
      cols = -prs,
      names_to = "metric",
      values_to = "estimate"
    )
  
  lower <- results_df |>
    filter(split == split_name, model == "joint") |>
    mutate(
      prs = recode(as.character(prs_tag), !!!prs_labels),
      prs = factor(prs, levels = rev(prs_order))
    ) |>
    select(prs, ends_with("_lower")) |>
    rename_with(
      ~ sub("_lower$", "", .x),
      ends_with("_lower")
    ) |>
    pivot_longer(
      cols = -prs,
      names_to = "metric",
      values_to = "lower"
    )
  
  upper <- results_df |>
    filter(split == split_name, model == "joint") |>
    mutate(
      prs = recode(as.character(prs_tag), !!!prs_labels),
      prs = factor(prs, levels = rev(prs_order))
    ) |>
    select(prs, ends_with("_upper")) |>
    rename_with(
      ~ sub("_upper$", "", .x),
      ends_with("_upper")
    ) |>
    pivot_longer(
      cols = -prs,
      names_to = "metric",
      values_to = "upper"
    )
  
  estimates |>
    left_join(lower, by = c("prs", "metric")) |>
    left_join(upper, by = c("prs", "metric")) |>
    filter(metric %in% c("r2", "auroc", "auprc", "brier")) |>
    mutate(
      metric = factor(
        metric,
        levels = c("r2", "auroc", "auprc", "brier")
      )
    )
}

prepare_delta_data <- function(results_df, split_name) {
  delta_rows <- results_df |>
    filter(split == split_name, model == "joint") |>
    mutate(
      prs = recode(as.character(prs_tag), !!!prs_labels),
      prs = factor(prs, levels = rev(prs_order))
    )
  
  estimates <- delta_rows |>
    select(
      prs,
      r2_delta,
      auroc_delta,
      auprc_delta,
      brier_delta
    ) |>
    rename_with(
      ~ sub("_delta$", "", .x),
      ends_with("_delta")
    ) |>
    pivot_longer(
      cols = -prs,
      names_to = "metric",
      values_to = "estimate"
    )
  
  lower <- delta_rows |>
    select(
      prs,
      r2_delta_lower,
      auroc_delta_lower,
      auprc_delta_lower,
      brier_delta_lower
    ) |>
    rename_with(
      ~ sub("_delta_lower$", "", .x),
      ends_with("_delta_lower")
    ) |>
    pivot_longer(
      cols = -prs,
      names_to = "metric",
      values_to = "lower"
    )
  
  upper <- delta_rows |>
    select(
      prs,
      r2_delta_upper,
      auroc_delta_upper,
      auprc_delta_upper,
      brier_delta_upper
    ) |>
    rename_with(
      ~ sub("_delta_upper$", "", .x),
      ends_with("_delta_upper")
    ) |>
    pivot_longer(
      cols = -prs,
      names_to = "metric",
      values_to = "upper"
    )
  
  estimates |>
    left_join(lower, by = c("prs", "metric")) |>
    left_join(upper, by = c("prs", "metric")) |>
    mutate(
      metric = factor(
        metric,
        levels = c("r2", "auroc", "auprc", "brier")
      )
    )
}

# ── Plotting functions ────────────────────────────────────────────────────────

plot_joint <- function(plot_data, split_name, threshold) {
  ggplot(
    plot_data,
    aes(
      x = estimate,
      y = prs
    )
  ) +
    geom_errorbar(
      aes(
        xmin = lower,
        xmax = upper
      ),
      width = 0.16,
      linewidth = 0.6,
      orientation = "y"
    ) +
    geom_point(size = 2.6) +
    facet_wrap(
      ~ metric,
      scales = "free_x",
      labeller = ggplot2::as_labeller(metric_labels),
      ncol = 2
    ) +
    labs(
      x = "Performance",
      y = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold"),
      legend.position = "none"
    )
}

plot_delta <- function(plot_data, split_name, threshold) {
  ggplot(
    plot_data,
    aes(
      x = estimate,
      y = prs
    )
  ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 0.5
    ) +
    geom_errorbar(
      aes(
        xmin = lower,
        xmax = upper
      ),
      width = 0.16,
      linewidth = 0.6,
      orientation = "y"
    ) +
    geom_point(size = 2.6) +
    facet_wrap(
      ~ metric,
      scales = "free_x",
      labeller = as_labeller(metric_labels),
      ncol = 2
    ) +
    labs(
      x = "Incremental performance",
      y = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold"),
      plot.caption = element_text(hjust = 0),
      legend.position = "none"
    )
}

# ── Generate all plots ────────────────────────────────────────────────────────

for (threshold in thresholds) {
  input_file <- file.path(
    results_dir,
    paste0("metrics_df_", threshold, ".rds")
  )
  
  if (!file.exists(input_file)) {
    warning("File not found; skipping: ", input_file)
    next
  }
  
  results_df <- readRDS(input_file)
  
  for (split_name in splits) {
    joint_data <- prepare_joint_data(
      results_df = results_df,
      split_name = split_name
    )
    
    delta_data <- prepare_delta_data(
      results_df = results_df,
      split_name = split_name
    )
    
    joint_plot <- plot_joint(
      plot_data = joint_data,
      split_name = split_name,
      threshold = threshold
    )
    
    delta_plot <- plot_delta(
      plot_data = delta_data,
      split_name = split_name,
      threshold = threshold
    )
    
    joint_output <- file.path(
      figures_dir,
      paste0(
        "dotwhisker_joint_",
        split_name,
        "_",
        threshold,
        ".png"
      )
    )
    
    delta_output <- file.path(
      figures_dir,
      paste0(
        "dotwhisker_delta_",
        split_name,
        "_",
        threshold,
        ".png"
      )
    )
    
    ggsave(
      filename = joint_output,
      plot = joint_plot,
      width = 9,
      height = 6.5,
      units = "in",
      dpi = 300,
      bg = "white"
    )
    
    ggsave(
      filename = delta_output,
      plot = delta_plot,
      width = 9,
      height = 6.5,
      units = "in",
      dpi = 300,
      bg = "white"
    )
    
    message("Saved: ", joint_output)
    message("Saved: ", delta_output)
  }
}
