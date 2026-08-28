library(rcompanion)
library(pROC)
library(PRROC)
library(future)
library(future.apply)
library(parallelly)
library(dplyr)
library(tidyr)

# Parallel bootstrap 
n_workers <- max(1L, parallelly::availableCores() - 1L)

future::plan(
  future::multisession,
  workers = n_workers
)

message("Using ", n_workers, " workers for bootstrap")

###
datasets  <- readRDS(file = "data/merged_data.rds")
threshold <- "1e5"
prs_tags  <- c("std_prs", "elastic_net", "rf", "xgb")

# Number of non-parametric bootstrap samples
B <- 500

covars_train <- datasets[[threshold]]$covars_train
covars_test  <- datasets[[threshold]]$covars_test

# ── helpers ────────────────────────────────────────────────────────────────────

fit_models <- function(eval_data) {
  fit_covars <- glm(
    y ~ age + sex + pc1 + pc2 + pc3 + pc4 + pc5 +
      pc6 + pc7 + pc8 + pc9 + pc10,
    family = binomial(), data = eval_data
  )
  
  fit_joint <- glm(
    y ~ prs + age + sex + pc1 + pc2 + pc3 + pc4 + pc5 +
      pc6 + pc7 + pc8 + pc9 + pc10,
    family = binomial(), data = eval_data
  )
  
  list(
    fit_covars = fit_covars,
    fit_joint  = fit_joint,
    p_covars   = predict(fit_covars, type = "response"),
    p_joint    = predict(fit_joint,  type = "response")
  )
}

compute_metrics <- function(eval_data, fitted_models) {
  null_model <- glm(y ~ 1, family = binomial(), data = eval_data)
  
  r2_covars <- nagelkerke(
    fitted_models$fit_covars,
    null = null_model
  )$Pseudo.R.squared.for.model.vs.null[3]
  
  r2_joint <- nagelkerke(
    fitted_models$fit_joint,
    null = null_model
  )$Pseudo.R.squared.for.model.vs.null[3]
  
  auroc_covars <- as.numeric(
    pROC::auc(pROC::roc(eval_data$y, fitted_models$p_covars, quiet = TRUE))
  )
  auroc_joint <- as.numeric(
    pROC::auc(pROC::roc(eval_data$y, fitted_models$p_joint, quiet = TRUE))
  )
  
  auprc_covars <- PRROC::pr.curve(
    scores.class0 = fitted_models$p_covars[eval_data$y == 1],
    scores.class1 = fitted_models$p_covars[eval_data$y == 0],
    curve = FALSE
  )$auc.integral
  
  auprc_joint <- PRROC::pr.curve(
    scores.class0 = fitted_models$p_joint[eval_data$y == 1],
    scores.class1 = fitted_models$p_joint[eval_data$y == 0],
    curve = FALSE
  )$auc.integral
  
  brier_covars <- mean((fitted_models$p_covars - eval_data$y)^2)
  brier_joint  <- mean((fitted_models$p_joint  - eval_data$y)^2)
  
  data.frame(
    model = c("covars", "joint"),
    r2    = c(r2_covars,    r2_joint),
    auroc = c(auroc_covars, auroc_joint),
    auprc = c(auprc_covars, auprc_joint),
    brier = c(brier_covars, brier_joint),
    row.names = NULL
  )
}

# Fit and evaluate on the supplied dataset, as in the original analysis.
fit_and_evaluate <- function(eval_data) {
  fitted <- fit_models(eval_data)
  compute_metrics(eval_data, fitted)
}

bootstrap_metrics <- function(eval_data, B = 2000L, seed = 2026L) {
  set.seed(seed)
  
  n <- nrow(eval_data)
  
  boot_list <- future.apply::future_lapply(
    X = seq_len(B),
    
    FUN = function(b) {
      idx <- sample.int(
        n = n,
        size = n,
        replace = TRUE
      )
      
      boot_data <- eval_data[idx, , drop = FALSE]
      
      tryCatch(
        {
          fitted <- fit_models(boot_data)
          result <- compute_metrics(boot_data, fitted)
          
          # Preserve the bootstrap replicate number
          result$bootstrap_id <- b
          
          result
        },
        error = function(e) {
          NULL
        }
      )
    },
    
    future.seed = TRUE,
    future.packages = c(
      "rcompanion",
      "pROC",
      "PRROC"
    )
  )
  
  # Remove failed bootstrap samples
  boot_list <- Filter(Negate(is.null), boot_list)
  
  if (length(boot_list) < 0.9 * B) {
    warning(
      "Only ",
      length(boot_list),
      " of ",
      B,
      " bootstrap samples were successful."
    )
  }
  
  if (length(boot_list) == 0L) {
    stop("All bootstrap samples failed.")
  }
  
  boot_df <- do.call(rbind, boot_list)
  
  # CIs for the covariate-only and joint models separately
  model_ci <- boot_df |>
    dplyr::group_by(model) |>
    dplyr::summarise(
      r2_lower = quantile(r2, 0.025, na.rm = TRUE),
      r2_upper = quantile(r2, 0.975, na.rm = TRUE),
      
      auroc_lower = quantile(auroc, 0.025, na.rm = TRUE),
      auroc_upper = quantile(auroc, 0.975, na.rm = TRUE),
      
      auprc_lower = quantile(auprc, 0.025, na.rm = TRUE),
      auprc_upper = quantile(auprc, 0.975, na.rm = TRUE),
      
      brier_lower = quantile(brier, 0.025, na.rm = TRUE),
      brier_upper = quantile(brier, 0.975, na.rm = TRUE),
      
      .groups = "drop"
    )
  
  # Put covars and joint estimates from each bootstrap replicate on one row
  boot_wide <- boot_df |>
    dplyr::select(
      bootstrap_id,
      model,
      r2,
      auroc,
      auprc,
      brier
    ) |>
    tidyr::pivot_wider(
      id_cols = bootstrap_id,
      names_from = model,
      values_from = c(r2, auroc, auprc, brier)
    )
  
  # Calculate paired differences within each bootstrap replicate
  delta_boot <- boot_wide |>
    dplyr::mutate(
      r2_delta = r2_joint - r2_covars,
      auroc_delta = auroc_joint - auroc_covars,
      auprc_delta = auprc_joint - auprc_covars,
      
      # Positive means the joint model has a lower, better Brier score
      brier_delta = brier_joint - brier_covars
    )
  
  # Percentile CIs for the paired differences
  delta_ci <- delta_boot |>
    dplyr::summarise(
      r2_delta_lower = quantile(r2_delta, 0.025, na.rm = TRUE),
      r2_delta_upper = quantile(r2_delta, 0.975, na.rm = TRUE),
      
      auroc_delta_lower = quantile(auroc_delta, 0.025, na.rm = TRUE),
      auroc_delta_upper = quantile(auroc_delta, 0.975, na.rm = TRUE),
      
      auprc_delta_lower = quantile(auprc_delta, 0.025, na.rm = TRUE),
      auprc_delta_upper = quantile(auprc_delta, 0.975, na.rm = TRUE),
      
      brier_delta_lower = quantile(brier_delta, 0.025, na.rm = TRUE),
      brier_delta_upper = quantile(brier_delta, 0.975, na.rm = TRUE)
    )
  
  list(
    model_ci = model_ci,
    delta_ci = delta_ci
  )
}

run_split <- function(data, split_name, tag, B) {
  point_estimates <- fit_and_evaluate(data)
  bootstrap_results <- bootstrap_metrics(data, B = B)
  
  # Add separate CIs for the covariate-only and joint models
  result <- dplyr::left_join(
    point_estimates,
    bootstrap_results$model_ci,
    by = "model"
  )
  
  # Point estimates of the paired improvement
  covars_row <- point_estimates |>
    dplyr::filter(model == "covars")
  
  joint_row <- point_estimates |>
    dplyr::filter(model == "joint")
  
  delta_point <- data.frame(
    r2_delta = joint_row$r2 - covars_row$r2,
    auroc_delta = joint_row$auroc - covars_row$auroc,
    auprc_delta = joint_row$auprc - covars_row$auprc,
    brier_delta = joint_row$brier - covars_row$brier
  )
  
  # Add the same delta estimates and CIs to both model rows
  result <- dplyr::bind_cols(
    result,
    delta_point[rep(1, nrow(result)), , drop = FALSE],
    bootstrap_results$delta_ci[rep(1, nrow(result)), , drop = FALSE]
  )
  
  result$split   <- split_name
  result$prs_tag <- tag
  
  result
}

run_tag <- function(tag, B = 2000L) {
  message("Processing: ", tag)
  
  prs        <- readRDS(file.path("prs", paste0(tag, "_", threshold, ".rds")))
  eval_train <- cbind(prs$train, covars_train)
  eval_test  <- cbind(prs$test,  covars_test)
  
  rbind(
    run_split(eval_train, "train", tag, B),
    run_split(eval_test,  "test",  tag, B)
  )
}

# ── main loop ──────────────────────────────────────────────────────────────────

set.seed(20260717)

results_df <- do.call(rbind, lapply(prs_tags, run_tag, B = B))
results_df$prs_tag <- factor(results_df$prs_tag, levels = prs_tags)
results_df$split   <- factor(results_df$split, levels = c("train", "test"))

saveRDS(
  results_df,
  file = paste0("results/metrics_df_", threshold, ".rds")
)
write.csv(
  results_df,
  file = paste0("results/metrics_df_", threshold, ".csv"),
  row.names = FALSE
)

future::plan(future::sequential)