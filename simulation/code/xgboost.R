# xgboost.R
# Usage: Rscript code/xgboost.R <seed> <p_I> <n_int>

suppressPackageStartupMessages({
  library(mlr3)
  library(mlr3learners)
  library(mlr3tuning)
  library(mlr3mbo)
  library(paradox)
  library(xgboost)
  library(data.table)
  library(future)
  library(future.apply)
})

lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("warn")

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
out_dir    <- file.path("data", config_tag, "xgboost")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message(sprintf("========== Working on seed %d ... ==========", seed))

# ── 1. Load simulated data ────────────────────────────────────────────────────
sim_obj    <- readRDS(file.path(data_dir, paste0("sim_data_", seed, ".rds")))
train_data <- as.data.table(sim_obj$data$train)
test_data  <- as.data.table(sim_obj$data$test)

# ── 2. Create regression task ─────────────────────────────────────────────────
# Continuous outcome so TaskRegr instead of TaskClassif
task <- TaskRegr$new(
  id      = "xgb",
  backend = train_data,
  target  = "y"
)

# ── 3. Define XGBoost learner ─────────────────────────────────────────────────
learner <- lrn(
  "regr.xgboost",
  nrounds     = 500,
  nthread     = 12,
  verbose     = 0
)

# ── 4. Define hyperparameter search space ─────────────────────────────────────
search_space <- ps(
  eta              = p_dbl(0.01, 0.3),
  max_depth        = p_int(1, 6),
  subsample        = p_dbl(0.2, 1),
  colsample_bytree = p_dbl(0.2, 1),
  min_child_weight = p_dbl(1, 50)
)

# ── 5. Define resampling ──────────────────────────────────────────────────────
resampling <- rsmp("cv", folds = 3)
resampling$instantiate(task)

plan(multisession, workers = 3)

# ── 6. Define tuning strategy ─────────────────────────────────────────────────
tuner      <- tnr("mbo")
measure    <- msr("regr.rsq")
terminator <- trm("evals", n_evals = 50)

# ── 7. Create AutoTuner ───────────────────────────────────────────────────────
at <- AutoTuner$new(
  learner      = learner,
  resampling   = resampling,
  measure      = measure,
  search_space = search_space,
  terminator   = terminator,
  tuner        = tuner
)

# ── 8. Train tuned model ──────────────────────────────────────────────────────
at$train(task)

# ── 9. Print tuning results ───────────────────────────────────────────────────
tuning_result <- at$tuning_result

# ── 10. Predict on train and test ──────────────────────────────────────────────
pred_train <- at$predict(task)

pred_test <- at$predict_newdata(test_data)

# ── 11. Compute train/test R² ───────────────────────────────────────────────────────
train_rsq  <- cor(train_data$y,  pred_train$response)^2
test_rsq  <- cor(test_data$y,  pred_test$response)^2

# ── 12. Save ──────────────────────────────────────────────────────────────────
saveRDS(
  list(
    data = list(
      train = data.frame(y = train_data$y, prs = pred_train$response),
      test  = data.frame(y = test_data$y,  prs = pred_test$response)
    ),
    metadata = sim_obj$metadata
  ),
  file = file.path(out_dir, paste0("xgboost_", seed, ".rds"))
)

message(sprintf("\nSaved: seed=%d  p_I=%.2f  n_int=%d  out_dir=%s", seed, p_I, n_int, out_dir))
message(sprintf(
  "Best hyperparameters: eta=%.3f  max_depth=%d  subsample=%.3f  colsample_bytree=%.3f  min_child_weight=%.3f",
  tuning_result$eta,
  tuning_result$max_depth,
  tuning_result$subsample,
  tuning_result$colsample_bytree,
  tuning_result$min_child_weight
))
message(sprintf("Best CV R²: %.4f", tuning_result$regr.rsq))
message(sprintf("Train R²: %.4f  Test R²: %.4f", train_rsq, test_rsq))