# collect_metrics.R
# Usage: Rscript code/collect_metrics.R <n> <n_int>

suppressPackageStartupMessages({
  library(dplyr)
})

# ── Command line arguments ─────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
n <- as.integer(args[1])
n_int <- as.integer(args[2])

# ── Configuration ──────────────────────────────────────────────────────────────
k       <- 200
h2      <- 0.5
maf_min <- 0.1
maf_max <- 0.5

p_I_grid <- c(0, 0.1, 0.2, 0.3, 0.4, 0.5)
models   <- c("std_prs", "elastic_net", "random_forest", "xgboost")

base_tag <- sprintf(
  "n%d_k%d_h2%.1f_nint%d_maf%.2f-%.2f",
  n, k, h2, n_int, maf_min, maf_max
)

results_dir <- file.path("results", base_tag)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

compute_rsq <- function(y, y_hat) {
  cor(y, y_hat)^2
}

all_metrics <- list()

for (p in p_I_grid) {

  config_tag <- sprintf(
    "n%d_k%d_h2%.1f_pI%.2f_nint%d_maf%.2f-%.2f",
    n, k, h2, p, n_int, maf_min, maf_max
  )

  for (model in models) {

    model_dir <- file.path("data", config_tag, model)

    files <- list.files(
      model_dir,
      pattern = "\\.rds$",
      full.names = TRUE
    )

    if (length(files) == 0)
      next

    for (f in files) {

      obj <- readRDS(f)

      all_metrics[[length(all_metrics) + 1]] <-
        data.frame(
          seed      = obj$metadata$seed,
          model     = model,
          p_I       = p,
          train_rsq = compute_rsq(obj$data$train$y,
                                  obj$data$train$prs),
          test_rsq  = compute_rsq(obj$data$test$y,
                                  obj$data$test$prs)
        )
    }
  }
}

metrics <- bind_rows(all_metrics)

summary_metrics <- metrics %>%
  group_by(model, p_I) %>%
  summarise(
    n = n(),
    mean_train = mean(train_rsq, na.rm = TRUE),
    sd_train   = sd(train_rsq,   na.rm = TRUE),
    se_train   = sd_train / sqrt(n),

    mean_test  = mean(test_rsq,  na.rm = TRUE),
    sd_test    = sd(test_rsq,    na.rm = TRUE),
    se_test    = sd_test / sqrt(n),

    ci_lo = mean_test - 1.96 * se_test,
    ci_hi = mean_test + 1.96 * se_test,

    .groups = "drop"
  )

saveRDS(metrics,
        file.path(results_dir, "metrics_raw.rds"))

saveRDS(summary_metrics,
        file.path(results_dir, "metrics_summary.rds"))

write.csv(metrics,
          file.path(results_dir, "metrics_raw.csv"),
          row.names = FALSE)

write.csv(summary_metrics,
          file.path(results_dir, "metrics_summary.csv"),
          row.names = FALSE)

cat("Saved", nrow(metrics), "rows.\n")