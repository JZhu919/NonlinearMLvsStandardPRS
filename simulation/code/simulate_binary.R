# simulate_binary.R
# Usage: Rscript code/simulate_binary.R <seed> <p_I> <n_int> <prevalence>

# ── Command line arguments ────────────────────────────────────────────────────
args        <- commandArgs(trailingOnly = TRUE)
seed        <- as.integer(args[1])
p_I         <- as.numeric(args[2])
n_int       <- as.integer(args[3])
prev        <- as.numeric(args[4])   # target prevalence, e.g. 0.1

# ── Fixed config (must match simulate.R) ─────────────────────────────────────
n       <- 100000
k       <- 200
h2      <- 0.5
maf_min <- 0.1
maf_max <- 0.5

sim_config_tag <- sprintf("n%d_k%d_h2%.1f_pI%.2f_nint%d_maf%.2f-%.2f",
                           n, k, h2, p_I, n_int, maf_min, maf_max)

bin_config_tag <- sprintf("n%d_k%d_h2%.1f_pI%.2f_nint%d_maf%.2f-%.2f_prev%.2f",
                           n, k, h2, p_I, n_int, maf_min, maf_max, prev)

in_dir  <- file.path("data", sim_config_tag, "sim_data")
out_dir <- file.path("data", bin_config_tag, "sim_binary_data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── Load continuous simulation ────────────────────────────────────────────────
sim <- readRDS(file.path(in_dir, paste0("sim_data_", seed, ".rds")))

# ── Compute threshold from liability (based on training data) ─────────────
threshold <- quantile(sim$data$train$y, 1 - prev)

binarise <- function(df, threshold) {
  df$y <- as.integer(df$y >= threshold)
  df
}

train_bin <- binarise(sim$data$train, threshold)
test_bin  <- binarise(sim$data$test,  threshold)

# ── Verify case fractions ─────────────────────────────────────────────────────
message(sprintf(
  "Prevalence check: train=%.4f  test=%.4f  target=%.4f",
  mean(train_bin$y), mean(test_bin$y), prev
))

# ── Save ──────────────────────────────────────────────────────────────────────
saveRDS(
  list(
    data = list(
      train = train_bin,
      test  = test_bin
    ),
    geno  = sim$geno,
    truth = sim$truth,
    metadata = c(sim$metadata, list(prevalence = prev, threshold = threshold))
  ),
  file = file.path(out_dir, paste0("sim_binary_data_", seed, ".rds"))
)

message(sprintf("Saved: seed=%d  prevalence=%.2f  out_dir=%s", seed, prev, out_dir))