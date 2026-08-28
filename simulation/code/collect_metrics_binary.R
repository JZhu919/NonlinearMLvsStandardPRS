# collect_metrics_binary.R
# Usage: Rscript code/collect_metrics_binary.R <n> <n_int> <prev>

suppressPackageStartupMessages({
  library(dplyr)
})


# ── Command line arguments ────────────────────────────────────────────────────

args <- commandArgs(trailingOnly = TRUE)

n     <- as.integer(args[1])
n_int <- as.integer(args[2])
prev  <- as.numeric(args[3])


# ── Configuration ─────────────────────────────────────────────────────────────

k       <- 200
h2      <- 0.5
maf_min <- 0.1
maf_max <- 0.5

p_I_grid <- c(0, 0.1, 0.2, 0.3, 0.4, 0.5)

models <- c(
  "std_prs_binary",
  "elastic_net_binary",
  "random_forest_binary",
  "xgboost_binary"
)


base_tag <- sprintf(
  "n%d_k%d_h2%.1f_nint%d_maf%.2f-%.2f_prev%.2f",
  n, k, h2, n_int, maf_min, maf_max, prev
)


results_dir <- file.path(
  "results",
  base_tag
)

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = TRUE
)



# ── Extract metrics from each seed ──────────────────────────────────────────

all_metrics <- list()


for (p in p_I_grid) {


  config_tag <- sprintf(
    "n%d_k%d_h2%.1f_pI%.2f_nint%d_maf%.2f-%.2f_prev%.2f",
    n, k, h2,
    p,
    n_int,
    maf_min,
    maf_max,
    prev
  )


  for (model in models) {


    model_dir <- file.path(
      "data",
      config_tag,
      model
    )


    files <- list.files(
      model_dir,
      pattern = "\\.rds$",
      full.names = TRUE
    )


    if (length(files) == 0) {
      warning(
        "No files found: ",
        model_dir
      )
      next
    }


    for (f in files) {


      obj <- readRDS(f)


      all_metrics[[length(all_metrics)+1]] <-
        data.frame(

          seed = obj$metadata$seed,

          model = model,

          p_I = p,

          prev = prev,


          train_auroc =
            obj$metrics$train$auroc,

          test_auroc =
            obj$metrics$test$auroc,


          train_auprc =
            obj$metrics$train$auprc,

          test_auprc =
            obj$metrics$test$auprc,


          train_brier =
            obj$metrics$train$brier,

          test_brier =
            obj$metrics$test$brier,


          train_nagelkerke_r2 =
            obj$metrics$train$nagelkerke_r2,

          test_nagelkerke_r2 =
            obj$metrics$test$nagelkerke_r2

        )

    }

  }

}

metrics_raw <- bind_rows(all_metrics)

# ── Summary over seeds ───────────────────────────────────────────────────────

metrics_summary <- metrics_raw %>%
  group_by(model, p_I) %>%
  summarise(

    n = n(),


    mean_train_auroc =
      mean(train_auroc, na.rm = TRUE),

    se_train_auroc =
      sd(train_auroc, na.rm = TRUE) / sqrt(n),


    mean_test_auroc =
      mean(test_auroc, na.rm = TRUE),

    se_test_auroc =
      sd(test_auroc, na.rm = TRUE) / sqrt(n),



    mean_train_auprc =
      mean(train_auprc, na.rm = TRUE),

    se_train_auprc =
      sd(train_auprc, na.rm = TRUE) / sqrt(n),


    mean_test_auprc =
      mean(test_auprc, na.rm = TRUE),

    se_test_auprc =
      sd(test_auprc, na.rm = TRUE) / sqrt(n),



    mean_train_brier =
      mean(train_brier, na.rm = TRUE),

    se_train_brier =
      sd(train_brier, na.rm = TRUE) / sqrt(n),


    mean_test_brier =
      mean(test_brier, na.rm = TRUE),

    se_test_brier =
      sd(test_brier, na.rm = TRUE) / sqrt(n),



    mean_train_nagelkerke_r2 =
      mean(train_nagelkerke_r2, na.rm = TRUE),

    se_train_nagelkerke_r2 =
      sd(train_nagelkerke_r2, na.rm = TRUE) / sqrt(n),


    mean_test_nagelkerke_r2 =
      mean(test_nagelkerke_r2, na.rm = TRUE),

    se_test_nagelkerke_r2 =
      sd(test_nagelkerke_r2, na.rm = TRUE) / sqrt(n),


    .groups = "drop"

  )



# ── Add 95% CI ───────────────────────────────────────────────────────────────

metrics_summary <- metrics_summary %>%
  mutate(

    ci95_lo_auroc =
      mean_test_auroc - 1.96 * se_test_auroc,

    ci95_hi_auroc =
      mean_test_auroc + 1.96 * se_test_auroc,


    ci95_lo_auprc =
      mean_test_auprc - 1.96 * se_test_auprc,

    ci95_hi_auprc =
      mean_test_auprc + 1.96 * se_test_auprc,


    ci95_lo_brier =
      mean_test_brier - 1.96 * se_test_brier,

    ci95_hi_brier =
      mean_test_brier + 1.96 * se_test_brier,


    ci95_lo_nagelkerke_r2 =
      mean_test_nagelkerke_r2 - 1.96 * se_test_nagelkerke_r2,

    ci95_hi_nagelkerke_r2 =
      mean_test_nagelkerke_r2 + 1.96 * se_test_nagelkerke_r2

  )



# ── Save ─────────────────────────────────────────────────────────────────────

saveRDS(
  metrics_raw,
  file.path(results_dir,
            "metrics_binary_raw.rds")
)


saveRDS(
  metrics_summary,
  file.path(results_dir,
            "metrics_binary_summary.rds")
)



write.csv(
  metrics_raw,
  file.path(results_dir,
            "metrics_binary_raw.csv"),
  row.names = FALSE
)


write.csv(
  metrics_summary,
  file.path(results_dir,
            "metrics_binary_summary.csv"),
  row.names = FALSE
)



cat(
  "Saved",
  nrow(metrics_raw),
  "rows\n"
)

cat(
  "Saved",
  results_dir,
  "rows\n"
)