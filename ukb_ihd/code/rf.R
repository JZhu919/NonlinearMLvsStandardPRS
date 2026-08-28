library(tuneRanger)

threshold <- "1e5"
out_dir <- "prs"

# 1. Load data
datasets <- readRDS(file = "data/merged_data.rds")

# X and y for train/test data
X_train <- datasets[[threshold]]$X_train
y_train <- datasets[[threshold]]$y_train

X_test <- datasets[[threshold]]$X_test
y_test <- datasets[[threshold]]$y_test

# df for random forest
train_df <- data.frame(
  y = factor(y_train),
  X_train
)

test_df <- data.frame(
  y = factor(y_test),
  X_test
)

# 2. Tune hyperparameters 
# tuneRanger uses OOB error internally so no CV is needed
# makeClassifTask is mlr2 based (used by tuneRanger)
train_task <- makeClassifTask(data = train_df, target = "y", positive = "1")

tuned <- tuneRanger(
  task        = train_task,
  num.trees   = 500,
  measure     = list(logloss), # equivalent to maximising Nagelkerke R2
  num.threads = parallel::detectCores(),
  iters       = 50,
  show.info   = FALSE
)

best_params <- tuned$recommended.pars

# 3. Predict
pred_train <- predict(tuned$model, newdata = train_df)
pred_test  <- predict(tuned$model, newdata = test_df)

prs_train <- pred_train$data$prob.1
prs_test  <- pred_test$data$prob.1

# 4. Save PRS
saveRDS(
  list(
    train = data.frame(y = y_train, prs = prs_train),
    test  = data.frame(y = y_test,  prs = prs_test)
  ),
  file = file.path(out_dir, paste0("rf_", threshold, ".rds"))
)

print(paste("Random forest PRS saved for threshold:", threshold))
