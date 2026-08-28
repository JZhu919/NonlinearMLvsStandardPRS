# combine_p3_binary.R

options(bitmapType = "cairo")

library(ggplot2)
library(cowplot)
library(grid)

prev <- 0.1
metrics <- c("auroc", "auprc", "brier", "nagelkerke_r2")

configs <- c(
  "n10000_k200_h20.5_nint2_maf0.10-0.50_prev0.10",
  "n100000_k200_h20.5_nint2_maf0.10-0.50_prev0.10",
  "n10000_k200_h20.5_nint20_maf0.10-0.50_prev0.10",
  "n100000_k200_h20.5_nint20_maf0.10-0.50_prev0.10",
  "n10000_k200_h20.5_nint199_maf0.10-0.50_prev0.10",
  "n100000_k200_h20.5_nint199_maf0.10-0.50_prev0.10"
)

col_labels <- plot_grid(
  ggdraw() + draw_label("n = 10,000", x = 0.6, size = 14),
  ggdraw() + draw_label("n = 100,000", x = 0.6, size = 14),
  ncol = 2
)

row_labels <- plot_grid(
  ggdraw() + draw_label(expression(n[int] == 2), angle = 90, size = 14),
  ggdraw() + draw_label(expression(n[int] == 20), angle = 90, size = 14),
  ggdraw() + draw_label(expression(n[int] == 199), angle = 90, size = 14),
  ncol = 1
)

for (metric in metrics) {

  plots <- lapply(configs, function(x) readRDS(file.path("figures", x, sprintf("lambdaI_comparison_%s.rds", metric))))

  legend <- get_legend(plots[[1]] + theme(legend.position = "bottom"))
  plots <- lapply(plots, function(p) p + theme(legend.position = "none"))

  plot_matrix <- plot_grid(plotlist = plots, ncol = 2, nrow = 3, align = "hv")
  main <- plot_grid(row_labels, plot_matrix, rel_widths = c(0.08, 1))
  main <- plot_grid(col_labels, main, ncol = 1, rel_heights = c(0.05, 1))
  final_plot <- plot_grid(main, legend, ncol = 1, rel_heights = c(1, 0.08))

  output_file <- file.path("figures", sprintf("lambdaI_comparison_binary_%s.png", metric))

  ggsave(output_file, final_plot, width = 12, height = 15, dpi = 300, type = "cairo", bg = "white")
  message("Saved: ", output_file)
}
