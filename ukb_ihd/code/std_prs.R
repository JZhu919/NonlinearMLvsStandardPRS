threshold <- "1e5"
out_dir <- "prs"

# 1. Load data
datasets <- readRDS(file = "data/merged_data.rds")

# X and y for train/test data
X_train <- datasets[[threshold]]$X_train
y_train <- datasets[[threshold]]$y_train

X_test <- datasets[[threshold]]$X_test
y_test <- datasets[[threshold]]$y_test

# 2. Standard PRS (marginal effects via logistic regression)
X_train_mat <- as.matrix(X_train)
X_test_mat  <- as.matrix(X_test)

beta      <- apply(X_train_mat, 2, \(x) coef(glm(y_train ~ x, family = binomial))[2])
prs_train <- drop(X_train_mat %*% beta)
prs_test  <- drop(X_test_mat  %*% beta)

# 3. Save PRS
saveRDS(
  list(
    train = data.frame(y = y_train, prs = prs_train),
    test  = data.frame(y = y_test,  prs = prs_test)
    ),
  file = file.path(out_dir, paste0("std_prs_", threshold, ".rds"))
)

message(paste("\nStandard PRS saved for threshold:", threshold))
