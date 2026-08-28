# elastic_net.R
# Usage: Rscript code/elastic_net.R <seed> <p_I> <n_int>

suppressPackageStartupMessages({
  library(glmnet)
})

# ── HPC config ────────────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
seed <- as.integer(args[1])
p_I  <- as.numeric(args[2])
n_int <- as.integer(args[3])

set.seed(seed)

# ── Fixed configuration ───────────────────────────────────────────────────────
n       <- 100000
k       <- 200
h2      <- 0.5
maf_min <- 0.1
maf_max <- 0.5

config_tag <- sprintf("n%d_k%d_h2%.1f_pI%.2f_nint%d_maf%.2f-%.2f",
                      n, k, h2, p_I, n_int, maf_min, maf_max)
data_dir   <- file.path("data", config_tag, "sim_data")
out_dir    <- file.path("data", config_tag, "elastic_net")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Load simulated data ────────────────────────────────────────────────────
sim_obj    <- readRDS(file.path(data_dir, paste0("sim_data_", seed, ".rds")))
train_data <- sim_obj$data$train
test_data  <- sim_obj$data$test

# ── 2. Extract X and y ────────────────────────────────────────────────────────
y_train <- train_data$y
y_test  <- test_data$y

X_train <- as.matrix(subset(train_data, select = -y))
X_test  <- as.matrix(subset(test_data,  select = -y))

# ── 3. Hyperparameter tuning ──────────────────────────────────────────────────
# Tune alpha over a grid; for each alpha, cv.glmnet selects optimal lambda
# via 3-fold cross-validation on the training set

alpha_grid <- seq(0, 1, by = 0.1)

cv_results <- lapply(alpha_grid, function(a) {
  cv_fit <- cv.glmnet(
    x            = X_train,
    y            = y_train,
    alpha        = a,
    nfolds       = 3,
    family       = "gaussian",
    type.measure = "mse"
  )
  list(
    alpha      = a,
    lambda_min = cv_fit$lambda.min,
    lambda_1se = cv_fit$lambda.1se,
    cvm_min    = min(cv_fit$cvm),
    cv_fit     = cv_fit
  )
})

# Select alpha with lowest CV MSE at its optimal lambda
best_idx    <- which.min(sapply(cv_results, \(x) x$cvm_min))
best_alpha  <- cv_results[[best_idx]]$alpha
best_lambda <- cv_results[[best_idx]]$lambda_min
best_cv_fit <- cv_results[[best_idx]]$cv_fit

# ── 4. Predict ────────────────────────────────────────────────────────────────
prs_train <- drop(predict(best_cv_fit, newx = X_train, s = best_lambda))
prs_test  <- drop(predict(best_cv_fit, newx = X_test,  s = best_lambda))

# ── 5. Compute R² ────────────────────────────────────────────────
r2_train <- cor(y_train, prs_train)^2
r2_test  <- cor(y_test,  prs_test)^2

# ── 6. Save ───────────────────────────────────────────────────────────────────
saveRDS(
  list(
    data = list(
      train = data.frame(y = y_train, prs = prs_train),
      test  = data.frame(y = y_test,  prs = prs_test)
    ),
    tuning = list(
      alpha_grid  = alpha_grid,
      best_alpha  = best_alpha,
      best_lambda = best_lambda,
      cv_mse      = sapply(cv_results, \(x) x$cvm_min)
    ),
    coefficients = as.vector(coef(best_cv_fit, s = best_lambda)),
    metadata     = sim_obj$metadata
  ),
  file = file.path(out_dir, paste0("elastic_net_", seed, ".rds"))
)

message(sprintf("\nSaved: seed=%d  p_I=%.2f  n_int=%d  best_alpha=%.1f  best_lambda=%.4f",
                seed, p_I, n_int, best_alpha, best_lambda))
message(sprintf("R2: train=%.4f  test=%.4f", r2_train, r2_test))