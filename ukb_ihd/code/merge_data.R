library(dplyr)

# Read data
geno_train_5e8 <- read.table("data/geno_train_5e-8.txt",
                   header = TRUE,
                   sep = "\t",
                   check.names = FALSE)

geno_train_1e5 <- read.table("data/geno_train_1e-5.txt",
                           header = TRUE,
                           sep = "\t",
                           check.names = FALSE)

geno_test_5e8 <- read.table("data/geno_test_5e-8.txt",
                           header = TRUE,
                           sep = "\t",
                           check.names = FALSE)

geno_test_1e5 <- read.table("data/geno_test_1e-5.txt",
                           header = TRUE,
                           sep = "\t",
                           check.names = FALSE)

pheno <- read.table("data/ischemia_df.phe",
                    header = TRUE,
                    sep = "\t")

# Merge by FID and IID
pcs <- paste0("pc", 1:10)

train_5e8 <- geno_train_5e8 %>%
  inner_join(
    pheno %>%
      select(FID, IID, ischemia_cc, age, sex, all_of(pcs)),
    by = c("FID", "IID")
  )

train_1e5 <- geno_train_1e5 %>%
  inner_join(
    pheno %>%
      select(FID, IID, ischemia_cc, age, sex, all_of(pcs)),
    by = c("FID", "IID")
  )

test_5e8 <- geno_test_5e8 %>%
  inner_join(
    pheno %>%
      select(FID, IID, ischemia_cc, age, sex, all_of(pcs)),
    by = c("FID", "IID")
  )

test_1e5 <- geno_test_1e5 %>%
  inner_join(
    pheno %>%
      select(FID, IID, ischemia_cc, age, sex, all_of(pcs)),
    by = c("FID", "IID")
  )

# X and y for train/test
X_train_5e8 <- train_5e8 %>%
  select(-FID, -IID, -age, -sex, -ischemia_cc, -all_of(pcs))

y_train_5e8 <- train_5e8$ischemia_cc

X_train_1e5 <- train_1e5 %>%
  select(-FID, -IID, -age, -sex, -ischemia_cc, -all_of(pcs))

y_train_1e5 <- train_1e5$ischemia_cc

X_test_5e8 <- test_5e8 %>%
  select(-FID, -IID, -age, -sex, -ischemia_cc, -all_of(pcs))

y_test_5e8 <- test_5e8$ischemia_cc

X_test_1e5 <- test_1e5 %>%
  select(-FID, -IID, -age, -sex, -ischemia_cc, -all_of(pcs))

y_test_1e5 <- test_1e5$ischemia_cc

# Covariates
covars_train_5e8 <- train_5e8 %>%
  select(age, sex, all_of(pcs))

covars_test_5e8 <- test_5e8 %>%
  select(age, sex, all_of(pcs))

covars_train_1e5 <- train_1e5 %>%
  select(age, sex, all_of(pcs))

covars_test_1e5 <- test_1e5 %>%
  select(age, sex, all_of(pcs))

# Save
datasets <- list(
  "5e8" = list(
    X_train = X_train_5e8,
    y_train = y_train_5e8,
    X_test  = X_test_5e8,
    y_test  = y_test_5e8,
    covars_train = covars_train_5e8,
    covars_test = covars_test_5e8
  ),
  "1e5" = list(
    X_train = X_train_1e5,
    y_train = y_train_1e5,
    X_test  = X_test_1e5,
    y_test  = y_test_1e5,
    covars_train = covars_train_1e5,
    covars_test = covars_test_1e5
  )
)

saveRDS(datasets, file = "data/merged_data.rds")
