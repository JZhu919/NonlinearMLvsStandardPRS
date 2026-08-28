library(mlr3)
library(mlr3learners)
library(mlr3tuning)
library(mlr3mbo)
library(paradox)
library(xgboost)
library(data.table)
library(future)
library(future.apply)

threshold <- "1e5"
out_dir <- "prs"

# 1. Load data
datasets <- readRDS(file = "data/merged_data.rds")

# X and y for train/test data
X_train <- datasets[[threshold]]$X_train
y_train <- datasets[[threshold]]$y_train

X_test <- datasets[[threshold]]$X_test
y_test <- datasets[[threshold]]$y_test

# data table for xgboost
train_dt <- data.table(
  y = factor(y_train),
  X_train
)

test_dt <- data.table(
  y = factor(y_test),
  X_test
)

train_dt[, y := factor(y, levels = c(0, 1))]
test_dt[,  y := factor(y, levels = c(0, 1))]

# 2. xgboost
task <- TaskClassif$new(
  id       = "xgb_binary",
  backend  = train_dt,
  target   = "y",
  positive = "1"
)

learner <- lrn(
  "classif.xgboost",
  nrounds     = 500,
  nthread     = 12,
  verbose     = 0,
  predict_type = "prob"
)

search_space <- ps(
  eta              = p_dbl(0.01, 0.3),
  max_depth        = p_int(1, 6),
  subsample        = p_dbl(0.2, 1),
  colsample_bytree = p_dbl(0.2, 1),
  min_child_weight = p_dbl(1, 50)
)

resampling <- rsmp("cv", folds = 3)
resampling$instantiate(task)

plan(multisession, workers = 3)

# Minimise logloss
tuner      <- tnr("mbo")
measure    <- msr("classif.logloss")
terminator <- trm("evals", n_evals = 50)

# Tune
at <- AutoTuner$new(
  learner      = learner,
  resampling   = resampling,
  measure      = measure,
  search_space = search_space,
  terminator   = terminator,
  tuner        = tuner
)

at$train(task)

tuning_result <- at$tuning_result

# Predict
pred_train <- at$predict(task)
pred_test  <- at$predict_newdata(test_dt)

prs_train <- pred_train$prob[, 1]
prs_test  <- pred_test$prob[, 1]

# 4. Save PRS
saveRDS(
  list(
    train = data.frame(y = y_train, prs = prs_train),
    test  = data.frame(y = y_test,  prs = prs_test)
  ),
  file = file.path(out_dir, paste0("xgb_", threshold, ".rds"))
)

print(paste("XGBoost PRS saved for threshold:", threshold))
