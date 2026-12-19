options(warn = 1L)
source("config.R")
source("prediction.R")
set_seed_from_script_id(2)

fold_i <- get_fold_i()

cat("Imputing and fitting\n")

folds <- readRDS(str_c(output_dirs["intermediate_results"], "/folds.rds"))
dat <- readRDS(str_c(output_dirs["processed_data"], "/dat.rds"))

split <- folds[[fold_i]]
donors <- split$donors
train_idx <- match(split$train, donors)

## Scale on assessed training children. Other eligible children can supply baseline data.
family <- readRDS(file.path(output_dirs["processed_data"], "family.rds"))
stopifnot(identical(donors, which(!family %in% family[split$test])),
          identical(split$train, donors[!is.na(dat$CGASx_v11[donors])]))
fold_norm <- get_fold_normalized_data(dat[donors, , drop = FALSE], train_idx)
normalizing_constants <- fold_norm$normalizing_constants

## Held-out families have already been excluded, so there are no
## test rows in the training imputation.
imp_out <- impute_fold_covariates_mice_ignore(dat_all = fold_norm$dat_normalized,
                                             train_idx = train_idx,
                                             test_idx = integer(0),
                                             outcome = "CGASx_v11",
                                             m = 1L,
                                             maxit = 10L,
                                             seed = base_seed + 2000L + fold_i,
                                             method_predictors = "cart")
dat_train_imputed <- imp_out$dat_train_imputed
stopifnot(!anyNA(dat_train_imputed))
stan_seed <- step_seed(base_seed, fold_i, 0L)
fit_full <- get_full_fit(dat_train_imputed, stan_seed)
check_stan_seed(fit_full, stan_seed)

## Step 37 uses all 36 instruments plus sex and familial risk group.
panel <- prediction_data(dat, split, normalizing_constants)
full <- impute_battery(panel$x, panel$test, step_seed(base_seed, fold_i, 37L))

save_stage(list(split = split, impute_pass = "separate", stan_seed = stan_seed,
                dat_train_imputed = dat_train_imputed,
                dat_test_imputed = full$x,
                normalizing_constants = normalizing_constants,
                fit_full = fit_full),
           file.path(output_dirs["intermediate_results"], str_c("dat_fit_list_", fold_i, ".rds")))
