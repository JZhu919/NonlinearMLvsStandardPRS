# plot_p3.R
# Usage: Rscript code/plot_p3.R <n> <n_int>

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

options(bitmapType = "cairo")

args <- commandArgs(trailingOnly = TRUE)
n <- as.integer(args[1])
n_int <- as.integer(args[2])

k <- 200
h2 <- 0.5
maf_min <- 0.1
maf_max <- 0.5
p_I_grid <- c(0, 0.1, 0.2, 0.3, 0.4, 0.5)

models <- c("std_prs", "elastic_net", "random_forest", "xgboost")
model_labels <- c("Standard PRS", "Elastic Net", "Random Forest", "XGBoost")

base_tag <- sprintf("n%d_k%d_h2%.1f_nint%d_maf%.2f-%.2f", n, k, h2, n_int, maf_min, maf_max)
results_dir <- file.path("results", base_tag)
fig_dir <- file.path("figures", base_tag)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

summary_results <- readRDS(file.path(results_dir, "metrics_summary.rds"))
summary_results$model <- factor(summary_results$model, levels = models, labels = model_labels)

plot_data <- summary_results %>%
  select(model, p_I, mean_test, ci_lo, ci_hi) %>%
  rename(mean_rsq = mean_test)

ref_data <- data.frame(
  p_I = rep(p_I_grid, 2),
  value = c(rep(h2, length(p_I_grid)), h2 * (1 - p_I_grid)),
  type = rep(
    c("Broad", "Additive"),
    each = length(p_I_grid)
  )
)

p3 <- ggplot(plot_data, aes(x = p_I, y = mean_rsq, colour = model, group = model)) +
  geom_line(data = ref_data, aes(x = p_I, y = value, linetype = type, group = type), inherit.aes = FALSE, colour = "grey", linewidth = 0.7) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.008, linewidth = 0.3) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.8) +
  scale_x_continuous(breaks = p_I_grid, limits = c(-0.02, 0.52), expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = seq(0, 0.5, 0.1)) +
  scale_colour_manual(
    name = NULL,
    values = c(
      "Standard PRS" = "#000000",  # black
      "Elastic Net"  = "#0072B2",  # blue
      "Random Forest"= "#E69F00",  # orange
      "XGBoost"      = "#D55E00"   # vermillion
    )
  ) +
  scale_linetype_manual(name = NULL,values = c("Additive" = "dotted", "Broad" = "dashed"), labels = c(expression(h[SNP]^2), expression(H^2))) +
  coord_cartesian(ylim = c(0, 0.55)) +
  labs(x = expression(lambda[I]), y = expression(R^2)) +
  theme_classic() +
  theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "lambdaI_comparison.png"), p3, width = 8, height = 5, dpi = 300, device = "png", type = "cairo", bg = "white")
saveRDS(p3, file.path(fig_dir, "lambdaI_comparison.rds"))

message("Saved: ", file.path(fig_dir, "lambdaI_comparison.png"))

