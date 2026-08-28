# random_forest.R
# Usage: Rscript code/random_forest.R <seed> <p_I> <n_int>

suppressPackageStartupMessages({
  library(tuneRanger)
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
out_dir    <- file.path("data", config_tag, "random_forest")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message(sprintf("========== Working on seed %d ... ==========", seed))

# ── 1. Load simulated data ────────────────────────────────────────────────────
sim_obj    <- readRDS(file.path(data_dir, paste0("sim_data_", seed, ".rds")))
train_data <- sim_obj$data$train
test_data  <- sim_obj$data$test

# ── 2. Tune hyperparameters ───────────────────────────────────────────────────
# tuneRanger uses OOB error internally so no CV is needed
# makeRegrTask is mlr2 based (used by tuneRanger)
train_task <- makeRegrTask(data = train_data, target = "y")

tuned <- tuneRanger(
  task        = train_task,
  num.trees   = 500,
  measure     = list(rsq),
  num.threads = parallel::detectCores(),
  iters       = 50,
  show.info   = FALSE
)

best_params <- tuned$recommended.pars

# ── 3. Predict on train and test ──────────────────────────────────────────────
pred_train <- predict(tuned$model, newdata = train_data)
pred_test  <- predict(tuned$model, newdata = test_data)

prs_train  <- pred_train$data$response
prs_test   <- pred_test$data$response

# ── 4. Compute test R² ───────────────────────────────────────────────────────
train_rsq <- cor(train_data$y, prs_train)^2
test_rsq  <- cor(test_data$y,  prs_test)^2

# ── 5. Save ───────────────────────────────────────────────────────────────────
saveRDS(
  list(
    data = list(
      train = data.frame(y = train_data$y, prs = prs_train),
      test  = data.frame(y = test_data$y,  prs = prs_test)
    ),
    metadata = sim_obj$metadata
  ),
  file = file.path(out_dir, paste0("random_forest_", seed, ".rds"))
)

message(sprintf("\nSaved: seed=%d  p_I=%.2f  n_int=%d  out_dir=%s", seed, p_I, n_int, out_dir))
message(sprintf(
  "Best hyperparameters: mtry=%d  min.node.size=%d  sample.fraction=%.3f",
  best_params$mtry,
  best_params$min.node.size,
  best_params$sample.fraction
))
message(sprintf("Best OOB R²: %.4f", best_params$rsq))
message(sprintf("Train R²: %.4f  Test R²: %.4f", train_rsq, test_rsq))

