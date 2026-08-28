# elastic_net_binary.R
# Usage: Rscript code/elastic_net_binary.R <seed> <p_I> <n_int> <prev>

suppressPackageStartupMessages({
  library(glmnet)
  library(pROC)
  library(PRROC)
})

# ── HPC config ────────────────────────────────────────────────────────────────
args  <- commandArgs(trailingOnly = TRUE)
seed  <- as.integer(args[1])
p_I   <- as.numeric(args[2])
n_int <- as.integer(args[3])
prev  <- as.numeric(args[4])

set.seed(seed)

# ── Fixed configuration ───────────────────────────────────────────────────────
n       <- 100000
k       <- 200
h2      <- 0.5
maf_min <- 0.1
maf_max <- 0.5

bin_config_tag <- sprintf("n%d_k%d_h2%.1f_pI%.2f_nint%d_maf%.2f-%.2f_prev%.2f",
                           n, k, h2, p_I, n_int, maf_min, maf_max, prev)

data_dir <- file.path("data", bin_config_tag, "sim_binary_data")
out_dir  <- file.path("data", bin_config_tag, "elastic_net_binary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Load simulated binary data ─────────────────────────────────────────────
sim_obj    <- readRDS(file.path(data_dir, paste0("sim_binary_data_", seed, ".rds")))
train_data <- sim_obj$data$train
test_data  <- sim_obj$data$test

# ── 2. Extract X and y ────────────────────────────────────────────────────────
y_train <- train_data$y
y_test  <- test_data$y

X_train <- as.matrix(subset(train_data, select = -y))
X_test  <- as.matrix(subset(test_data,  select = -y))

# ── 3. Hyperparameter tuning ──────────────────────────────────────────────────
# Tune alpha over a grid; for each alpha, cv.glmnet selects optimal lambda
# via 3-fold cross-validation on the training set using binomial deviance

alpha_grid <- seq(0, 1, by = 0.1)

cv_results <- lapply(alpha_grid, function(a) {
  cv_fit <- cv.glmnet(
    x            = X_train,
    y            = y_train,
    alpha        = a,
    nfolds       = 3,
    family       = "binomial",
    type.measure = "deviance"
  )
  list(
    alpha      = a,
    lambda_min = cv_fit$lambda.min,
    lambda_1se = cv_fit$lambda.1se,
    cvm_min    = min(cv_fit$cvm),
    cv_fit     = cv_fit
  )
})

# Select alpha with lowest CV deviance at its optimal lambda
best_idx    <- which.min(sapply(cv_results, \(x) x$cvm_min))
best_alpha  <- cv_results[[best_idx]]$alpha
best_lambda <- cv_results[[best_idx]]$lambda_min
best_cv_fit <- cv_results[[best_idx]]$cv_fit

# ── 4. Predict ────────────────────────────────────────────────────────────────
prs_train <- drop(predict(best_cv_fit, newx = X_train, s = best_lambda, type = "link"))
prs_test  <- drop(predict(best_cv_fit, newx = X_test,  s = best_lambda, type = "link"))

# ── 5. Compute metrics ────────────────────────────────────────────────────────
compute_metrics <- function(y, prs) {

  # Pheno ~ intercept + PRS
  fit  <- glm(y ~ prs, family = binomial)
  prob_cal <- fitted(fit)

  # AUROC
  auroc <- as.numeric(pROC::auc(pROC::roc(y, prs, quiet = TRUE)))

  # AUPRC
  auprc <- PRROC::pr.curve(
    scores.class0 = prs[y == 1],
    scores.class1 = prs[y == 0]
  )$auc.integral

  # Brier score (on recalibrated probabilities)
  brier <- mean((prob_cal - y)^2)

  # Nagelkerke R2
  n       <- length(y)
  ll_null <- logLik(glm(y ~ 1, family = binomial))
  ll_full <- logLik(fit)
  r2_cs   <- 1 - exp((2 / n) * (ll_null - ll_full))
  r2_nag  <- r2_cs / (1 - exp((2 / n) * ll_null))

  list(auroc = auroc, auprc = auprc, brier = brier, nagelkerke_r2 = r2_nag)
}

metrics_train <- compute_metrics(y_train, prs_train)
metrics_test  <- compute_metrics(y_test,  prs_test)

# ── 6. Save ───────────────────────────────────────────────────────────────────
saveRDS(
  list(
    data = list(
      train = data.frame(y = y_train, prs = prs_train),
      test  = data.frame(y = y_test,  prs = prs_test)
    ),
    metrics = list(train = metrics_train, test = metrics_test),
    tuning = list(
      alpha_grid  = alpha_grid,
      best_alpha  = best_alpha,
      best_lambda = best_lambda,
      cv_deviance = sapply(cv_results, \(x) x$cvm_min)
    ),
    coefficients = as.vector(coef(best_cv_fit, s = best_lambda)),
    metadata     = sim_obj$metadata
  ),
  file = file.path(out_dir, paste0("elastic_net_binary_", seed, ".rds"))
)

message(sprintf("\nSaved: seed=%d  p_I=%.2f  n_int=%d  prev=%.2f  best_alpha=%.1f  best_lambda=%.4f",
                seed, p_I, n_int, prev, best_alpha, best_lambda))
message(sprintf("Train — AUROC=%.4f  AUPRC=%.4f  Brier=%.4f  NagelkerkeR2=%.4f",
                metrics_train$auroc, metrics_train$auprc,
                metrics_train$brier, metrics_train$nagelkerke_r2))
message(sprintf("Test  — AUROC=%.4f  AUPRC=%.4f  Brier=%.4f  NagelkerkeR2=%.4f",
                metrics_test$auroc,  metrics_test$auprc,
                metrics_test$brier,  metrics_test$nagelkerke_r2))