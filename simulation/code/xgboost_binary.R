# xgboost_binary.R
# Usage: Rscript code/xgboost_binary.R <seed> <p_I> <n_int> <prev>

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
  library(pROC)
  library(PRROC)
})

lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("warn")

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
out_dir  <- file.path("data", bin_config_tag, "xgboost_binary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message(sprintf("========== Working on seed %d ... ==========", seed))

# ── 1. Load simulated binary data ─────────────────────────────────────────────
sim_obj    <- readRDS(file.path(data_dir, paste0("sim_binary_data_", seed, ".rds")))
train_data <- as.data.table(sim_obj$data$train)
test_data  <- as.data.table(sim_obj$data$test)

# ── 2. Convert y to factor for classification ─────────────────────────────────
train_data[, y := factor(y, levels = c(0, 1))]
test_data[,  y := factor(y, levels = c(0, 1))]

# ── 3. Create classification task ─────────────────────────────────────────────
task <- TaskClassif$new(
  id       = "xgb_binary",
  backend  = train_data,
  target   = "y",
  positive = "1"
)

# ── 4. Define XGBoost learner ─────────────────────────────────────────────────
learner <- lrn(
  "classif.xgboost",
  nrounds     = 500,
  nthread     = 12,
  verbose     = 0,
  predict_type = "prob"
)

# ── 5. Define hyperparameter search space ─────────────────────────────────────
search_space <- ps(
  eta              = p_dbl(0.01, 0.3),
  max_depth        = p_int(1, 6),
  subsample        = p_dbl(0.2, 1),
  colsample_bytree = p_dbl(0.2, 1),
  min_child_weight = p_dbl(1, 50)
)

# ── 6. Define resampling ──────────────────────────────────────────────────────
resampling <- rsmp("cv", folds = 3)
resampling$instantiate(task)

plan(multisession, workers = 3)

# ── 7. Define tuning strategy ─────────────────────────────────────────────────
# Minimise logloss — equivalent to maximising log-likelihood and Nagelkerke R²
tuner      <- tnr("mbo")
measure    <- msr("classif.logloss")
terminator <- trm("evals", n_evals = 50)

# ── 8. Create AutoTuner ───────────────────────────────────────────────────────
at <- AutoTuner$new(
  learner      = learner,
  resampling   = resampling,
  measure      = measure,
  search_space = search_space,
  terminator   = terminator,
  tuner        = tuner
)

# ── 9. Train tuned model ──────────────────────────────────────────────────────
at$train(task)

tuning_result <- at$tuning_result

# ── 10. Predict on train and test ─────────────────────────────────────────────
pred_train <- at$predict(task)
pred_test  <- at$predict_newdata(test_data)

prob_train <- pred_train$prob[, 1]
prob_test  <- pred_test$prob[, 1]

y_train <- pred_train$truth
y_test  <- pred_test$truth

tapply(prob_train, y_train, mean)
tapply(prob_test, y_test, mean)

# ── 11. Compute metrics ───────────────────────────────────────────────────────
compute_metrics <- function(y, prs) {
  
  y_fac <- factor(y, levels=c(0,1))
  y_num <- as.numeric(as.character(y))
  
  # Pheno ~ intercept + PRS
  fit  <- glm(y_fac ~ prs, family = binomial)
  print(coef(fit))
  prob_cal <- fitted(fit)

  # Nagelkerke R2
  n       <- length(y_fac)
  ll_null <- logLik(glm(y_fac ~ 1, family = binomial))
  ll_full <- logLik(fit)
  r2_cs   <- 1 - exp((2 / n) * (ll_null - ll_full))
  r2_nag  <- r2_cs / (1 - exp((2 / n) * ll_null))

  # Brier score (on recalibrated probabilities)
  brier <- mean((prob_cal - y_num)^2)

  # AUROC
  auroc <- as.numeric(pROC::auc(pROC::roc(y_fac, prs, quiet = TRUE)))
  
  # AUPRC
  auprc <- PRROC::pr.curve(
    scores.class0 = prs[y == 1],
    scores.class1 = prs[y == 0]
  )$auc.integral
  
  list(auroc = auroc, auprc = auprc, brier = brier, nagelkerke_r2 = r2_nag)
}

metrics_train <- compute_metrics(y_train, prob_train)
metrics_test  <- compute_metrics(y_test,  prob_test)

# ── 12. Save ──────────────────────────────────────────────────────────────────
saveRDS(
  list(
    data = list(
      train = data.frame(y = y_train, prob = prob_train),
      test  = data.frame(y = y_test,  prob = prob_test)
    ),
    metrics = list(train = metrics_train, test = metrics_test),
    tuning = list(
      best_eta              = tuning_result$eta,
      best_max_depth        = tuning_result$max_depth,
      best_subsample        = tuning_result$subsample,
      best_colsample_bytree = tuning_result$colsample_bytree,
      best_min_child_weight = tuning_result$min_child_weight,
      best_cv_logloss       = tuning_result$classif.logloss
    ),
    metadata = sim_obj$metadata
  ),
  file = file.path(out_dir, paste0("xgboost_binary_", seed, ".rds"))
)

message(sprintf("\nSaved: seed=%d  p_I=%.2f  n_int=%d  prev=%.2f  out_dir=%s",
                seed, p_I, n_int, prev, out_dir))
message(sprintf(
  "Best hyperparameters: eta=%.3f  max_depth=%d  subsample=%.3f  colsample_bytree=%.3f  min_child_weight=%.3f",
  tuning_result$eta,
  tuning_result$max_depth,
  tuning_result$subsample,
  tuning_result$colsample_bytree,
  tuning_result$min_child_weight
))
message(sprintf("Best CV logloss: %.4f", tuning_result$classif.logloss))
message(sprintf("Train — AUROC=%.4f  AUPRC=%.4f  Brier=%.4f  NagelkerkeR2=%.4f",
                metrics_train$auroc, metrics_train$auprc,
                metrics_train$brier, metrics_train$nagelkerke_r2))
message(sprintf("Test  — AUROC=%.4f  AUPRC=%.4f  Brier=%.4f  NagelkerkeR2=%.4f",
                metrics_test$auroc,  metrics_test$auprc,
                metrics_test$brier,  metrics_test$nagelkerke_r2))