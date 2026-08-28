# std_prs.R
# Usage: Rscript std_prs.R <seed> <p_I> <n_int>

# ── HPC config ────────────────────────────────────────────────────────────────
args        <- commandArgs(trailingOnly = TRUE)
seed        <- as.integer(args[1])
p_I         <- as.numeric(args[2])
n_int <- as.integer(args[3])

set.seed(seed)

# ── Fixed configuration ───────────────────────────────────────────────────────
n         <- 100000
k         <- 200
h2        <- 0.5
maf_min   <- 0.1
maf_max   <- 0.5

config_tag <- sprintf("n%d_k%d_h2%.1f_pI%.2f_nint%d_maf%.2f-%.2f",
                      n, k, h2, p_I, n_int, maf_min, maf_max)
data_dir   <- file.path("data", config_tag, "sim_data")
out_dir    <- file.path("data", config_tag, "std_prs")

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

# ── 3. Calculate PRS (marginal effects) ───────────────────────────────────────
beta      <- apply(X_train, 2, \(x) coef(lm(y_train ~ x))[2])
prs_train <- drop(X_train %*% beta)
prs_test  <- drop(X_test  %*% beta)

# ── 4. Compute R2 ────────────────────────────────────────────────────────────
r2_train <- cor(y_train, prs_train)^2
r2_test  <- cor(y_test,  prs_test)^2

# ── 5. Save ───────────────────────────────────────────────────────────────────
saveRDS(
  list(
    data = list(
      train = data.frame(y = y_train, prs = prs_train),
      test  = data.frame(y = y_test,  prs = prs_test)
    ),
    metadata = sim_obj$metadata
  ),
  file = file.path(out_dir, paste0("std_prs_", seed, ".rds"))
)

message(sprintf("\nSaved: seed=%d  p_I=%.2f  n_int=%d  out_dir=%s", seed, p_I, n_int, out_dir))
message(sprintf("R2: train=%.4f  test=%.4f", r2_train, r2_test))
