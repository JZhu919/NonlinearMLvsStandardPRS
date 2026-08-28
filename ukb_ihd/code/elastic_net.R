library(glmnet)

threshold <- "1e5"
out_dir <- "prs"

# 1. Load data
datasets <- readRDS(file = "data/merged_data.rds")

# X and y for train/test data
X_train <- datasets[[threshold]]$X_train
y_train <- datasets[[threshold]]$y_train

X_test <- datasets[[threshold]]$X_test
y_test <- datasets[[threshold]]$y_test

# 2. Elastic net PRS 
X_train_mat <- as.matrix(X_train)
X_test_mat  <- as.matrix(X_test)

alpha_grid <- seq(0, 1, by = 0.1)

cv_results <- lapply(alpha_grid, function(a) {
  cv_fit <- cv.glmnet(
    x            = X_train_mat,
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

# Predict
prs_train <- drop(predict(best_cv_fit, newx = X_train_mat, s = best_lambda, type = "link"))
prs_test  <- drop(predict(best_cv_fit, newx = X_test_mat,  s = best_lambda, type = "link"))

# 3. Save PRS
saveRDS(
  list(
    train = data.frame(y = y_train, prs = prs_train),
    test  = data.frame(y = y_test,  prs = prs_test)
  ),
  file = file.path(out_dir, paste0("elastic_net_", threshold, ".rds"))
)

print(paste("Elastic net PRS saved for threshold:", threshold))
