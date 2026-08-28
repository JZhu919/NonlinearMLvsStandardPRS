# random_forest_binary.R
# Usage: Rscript code/random_forest_binary.R <seed> <p_I> <n_int> <prev>

suppressPackageStartupMessages({
  library(tuneRanger)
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
out_dir  <- file.path("data", bin_config_tag, "random_forest_binary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message(sprintf("========== Working on seed %d ... ==========", seed))

# ── 1. Load simulated binary data ─────────────────────────────────────────────
sim_obj    <- readRDS(file.path(data_dir, paste0("sim_binary_data_", seed, ".rds")))
train_data <- sim_obj$data$train
test_data  <- sim_obj$data$test

# ── 2. Convert y to factor for classification ─────────────────────────────────
train_data$y <- factor(train_data$y, levels = c(0, 1))
test_data$y  <- factor(test_data$y,  levels = c(0, 1))

# ── 3. Tune hyperparameters ───────────────────────────────────────────────────
# tuneRanger uses OOB error internally so no CV is needed
# makeClassifTask is mlr2 based (used by tuneRanger)
train_task <- makeClassifTask(data = train_data, target = "y", positive = "1")

tuned <- tuneRanger(
  task        = train_task,
  num.trees   = 500,
  measure     = list(logloss), # equivalent to maximising Nagelkerke R2
  num.threads = parallel::detectCores(),
  iters       = 50,
  show.info   = FALSE
)

best_params <- tuned$recommended.pars

# ── 4. Predict on train and test ──────────────────────────────────────────────
pred_train <- predict(tuned$model, newdata = train_data)
pred_test  <- predict(tuned$model, newdata = test_data)

prob_train <- pred_train$data$prob.1
prob_test  <- pred_test$data$prob.1

y_train <- as.integer(as.character(train_data$y))
y_test  <- as.integer(as.character(test_data$y))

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

metrics_train <- compute_metrics(y_train, prob_train)
metrics_test  <- compute_metrics(y_test,  prob_test)

# ── 6. Save ───────────────────────────────────────────────────────────────────
saveRDS(
  list(
    data = list(
      train = data.frame(y = y_train, prob = prob_train),
      test  = data.frame(y = y_test,  prob = prob_test)
    ),
    metrics  = list(train = metrics_train, test = metrics_test),
    metadata = sim_obj$metadata
  ),
  file = file.path(out_dir, paste0("random_forest_binary_", seed, ".rds"))
)

message(sprintf("\nSaved: seed=%d  p_I=%.2f  n_int=%d  prev=%.2f  out_dir=%s",
                seed, p_I, n_int, prev, out_dir))
message(sprintf(
  "Best hyperparameters: mtry=%d  min.node.size=%d  sample.fraction=%.3f",
  best_params$mtry,
  best_params$min.node.size,
  best_params$sample.fraction
))
message(sprintf("Best OOB logloss: %.4f", best_params$logloss))
message(sprintf("Train — AUROC=%.4f  AUPRC=%.4f  Brier=%.4f  NagelkerkeR2=%.4f",
                metrics_train$auroc, metrics_train$auprc,
                metrics_train$brier, metrics_train$nagelkerke_r2))
message(sprintf("Test  — AUROC=%.4f  AUPRC=%.4f  Brier=%.4f  NagelkerkeR2=%.4f",
                metrics_test$auroc,  metrics_test$auprc,
                metrics_test$brier,  metrics_test$nagelkerke_r2))