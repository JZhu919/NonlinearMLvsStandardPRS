# oracle_binary.R
# Usage: Rscript code/oracle_binary.R <n> <n_int> <prev>

suppressPackageStartupMessages({
  library(dplyr)
  library(pROC)
  library(PRROC)
  library(tidyr)
})

args  <- commandArgs(trailingOnly = TRUE)
n     <- as.integer(args[1])
n_int <- as.integer(args[2])
prev  <- as.numeric(args[3])

k <- 200; h2 <- 0.5; maf_min <- 0.1; maf_max <- 0.5
n_rep <- 100

base_tag <- sprintf(
  "n%d_k%d_h2%.1f_nint%d_maf%.2f-%.2f_prev%.2f",
  n, k, h2, n_int, maf_min, maf_max, prev
)

results_dir <- file.path("results", base_tag)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

nagelkerke_r2 <- function(y, p) {
  p <- pmin(pmax(p, 1e-15), 1 - 1e-15)
  p0 <- mean(y)
  ll1 <- sum(y * log(p) + (1 - y) * log(1 - p))
  ll0 <- sum(y * log(p0) + (1 - y) * log(1 - p0))
  (1 - exp(2 * (ll0 - ll1) / length(y))) /
    (1 - exp(2 * ll0 / length(y)))
}

one_rep <- function(seed) {
  set.seed(seed)

  g <- rnorm(n, sd = sqrt(h2))
  e <- rnorm(n, sd = sqrt(1 - h2))
  y <- as.integer(g + e > qnorm(1 - prev))

  p <- pnorm(
    (g - qnorm(1 - prev)) / sqrt(1 - h2)
  )

  data.frame(
    auroc = as.numeric(
      pROC::auc(y, p, quiet = TRUE)
    ),
    auprc = PRROC::pr.curve(
      scores.class0 = p[y == 1],
      scores.class1 = p[y == 0],
      curve = FALSE
    )$auc.integral,
    brier = mean((y - p)^2),
    nagelkerke_r2 = nagelkerke_r2(y, p)
  )
}

oracle_raw <- bind_rows(
  lapply(seq_len(n_rep), one_rep)
)

oracle_summary <- oracle_raw %>%
  summarise(
    across(
      everything(),
      list(
        mean = ~ mean(.x, na.rm = TRUE),
        sd   = ~ sd(.x, na.rm = TRUE)
      )
    )
  ) %>%
  pivot_longer(
    everything(),
    names_to = c("metric", ".value"),
    names_pattern = "(.+)_(mean|sd)"
  ) %>%
  mutate(
    n = n_rep,
    se = sd / sqrt(n),
    ci_lo = mean - 1.96 * se,
    ci_hi = mean + 1.96 * se
  )

saveRDS(
  oracle_raw,
  file.path(results_dir, "oracle_binary_raw.rds")
)

saveRDS(
  oracle_summary,
  file.path(results_dir, "oracle_binary_summary.rds")
)

write.csv(
  oracle_summary,
  file.path(results_dir, "oracle_binary_summary.csv"),
  row.names = FALSE
)

print(
  oracle_summary %>%
    mutate(across(where(is.numeric), \(x) round(x, 4)))
)

message("Saved oracle results to: ", results_dir)