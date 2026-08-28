# simulate.R
# Usage: Rscript code/simulate.R <seed> <p_I> <n_int>

suppressPackageStartupMessages({
  library(rsample)
})

# ── Command line arguments ────────────────────────────────────────────────────
args        <- commandArgs(trailingOnly = TRUE)
seed        <- as.integer(args[1])
p_I         <- as.numeric(args[2])
n_int       <- as.integer(args[3])

set.seed(seed)

# ── Fixed simulation configuration ───────────────────────────────────────────
n       <- 100000
k       <- 200
h2      <- 0.5
maf_min <- 0.1
maf_max <- 0.5

config_tag <- sprintf("n%d_k%d_h2%.1f_pI%.2f_nint%d_maf%.2f-%.2f",
                      n, k, h2, p_I, n_int, maf_min, maf_max)
                      
# ── Output directory ──────────────────────────────────────────────────────────
out_dir <- file.path(
  "data", 
  config_tag,
  "sim_data"
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Simulate genotypes ─────────────────────────────────────────────────────
simulate_genotypes <- function(n, k, maf_min, maf_max, seed) {
  set.seed(seed)
  
  mafs  <- runif(k, maf_min, maf_max)
  X_raw <- sapply(mafs, function(p) rbinom(n, 2, p))
  
  # Standardise using true population MAFs (not sample statistics)
  # This avoids data leakage since MAFs are fixed simulation parameters
  # independent of the observed genotype matrix X_raw
  means <- 2 * mafs
  sds   <- sqrt(2 * mafs * (1 - mafs))

  X_std <- scale(X_raw, center = means, scale = sds)
  
  colnames(X_raw) <- colnames(X_std) <- paste0("SNP", seq_len(k))
  
  list(X_raw = X_raw,
       X_std = X_std,
       mafs  = mafs)
}


# ── 2. SNP pair sampling ──────────────────────────────────────────────────────
sample_pairs <- function(k, n_int, seed) {
  set.seed(seed)
  all_pairs           <- which(upper.tri(matrix(0, k, k)), arr.ind = TRUE)
  colnames(all_pairs) <- c("snp1", "snp2")
  all_pairs[sample(nrow(all_pairs), n_int), , drop = FALSE]
}

# ── 3. Generate phenotype ─────────────────────────────────────────────────────
generate_phenotype <- function(X_std, pairs, h2, p_I, seed) {
  set.seed(seed)
  
  n        <- nrow(X_std)
  k        <- ncol(X_std)
  sigma_A2 <- h2 * (1 - p_I)
  sigma_I2 <- h2 * p_I
  sigma_e2 <- 1 - h2
  
  # ── Additive component ────────────────────────────────────────────────────
  beta_A <- rnorm(k)
  y_A    <- as.vector(X_std %*% beta_A)
  y_A    <- y_A / sd(y_A) * sqrt(sigma_A2)
  beta_A <- beta_A * (sqrt(sigma_A2) / sd(y_A))  # back out scaled beta_A

  # ── Interaction component ─────────────────────────────────────────────────
  if (p_I > 0 && nrow(pairs) > 0) {
    Z <- X_std[, pairs[, "snp1"], drop = FALSE] *
         X_std[, pairs[, "snp2"], drop = FALSE]
    
    gamma <- rnorm(ncol(Z))
    y_I   <- as.vector(Z %*% gamma)
    y_I   <- y_I / sd(y_I) * sqrt(sigma_I2)
    gamma <- gamma * (sqrt(sigma_I2) / sd(y_I))  # back out scaled gamma
  } else {
    gamma <- NULL
    y_I   <- rep(0, n)
  }
  
  epsilon <- rnorm(n, 0, sqrt(sigma_e2))
  y       <- y_A + y_I + epsilon
  
  # ── Verify variance decomposition ────────────────────────────────────────
  message(sprintf(
    "Variance check: var(y_A)=%.4f [target=%.4f]  var(y_I)=%.4f [target=%.4f]  cor(y_A,y_I)=%.4f",
    var(y_A), sigma_A2, var(y_I), sigma_I2, cor(y_A, y_I)
  ))
  
  list(y = y,
       y_A = y_A,
       y_I = y_I,
       beta_A = beta_A,
       gamma = gamma,
       pairs = pairs,
       params = list(h2 = h2, p_I = p_I, sigma_A2 = sigma_A2, 
                     sigma_I2 = sigma_I2, sigma_e2 = sigma_e2))
}

# ── 4. Run simulation for this seed ──────────────────────────────────────────
geno  <- simulate_genotypes(n = n, k = k, maf_min = maf_min, maf_max = maf_max, seed = seed)
pairs <- sample_pairs(k = k, n_int = n_int, seed = seed)
pheno <- generate_phenotype(X_std = geno$X_std, pairs = pairs, h2 = h2, p_I = p_I, seed = seed)

# ── 5. Train/test split ───────────────────────────────────────────────────────
full_df   <- as.data.frame(geno$X_raw)
full_df$y <- pheno$y

split      <- rsample::initial_split(full_df, prop = 0.8)
train_data <- training(split)
test_data  <- testing(split)

# ── 6. Save ───────────────────────────────────────────────────────────────────
saveRDS(
  list(
    data = list(
      train = train_data,
      test = test_data
    ),
    geno = list(
      X_raw = geno$X_raw,
      X_std = geno$X_std,
      mafs = geno$mafs
    ),
    truth = list(
      beta_A = pheno$beta_A,
      gamma = pheno$gamma,
      pairs = pheno$pairs,
      y_A = pheno$y_A,
      y_I = pheno$y_I   
    ),
    metadata = list(
      seed = seed,
      n = n,
      k = k,
      h2 = h2,
      p_I = p_I,
      n_int = n_int,  
      maf_min = maf_min,
      maf_max = maf_max,
      sigma_A2 = pheno$params$sigma_A2,
      sigma_I2 = pheno$params$sigma_I2,
      sigma_e2 = pheno$params$sigma_e2
    )
  ),
  file = file.path(out_dir, paste0("sim_data_", seed, ".rds"))
)

message(sprintf("Saved: seed=%d  p_I=%.2f n_int=%d out_dir=%s", seed, p_I, n_int, out_dir))