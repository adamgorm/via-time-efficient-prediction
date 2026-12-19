library(tidyverse)
library(brms)
library(projpred)
library(mice)

resolve_private_input_path <- function(envvar, role)
{
    path <- Sys.getenv(envvar, unset = "")
    data_root <- Sys.getenv("VIA_DATA_ROOT", unset = "")

    if (!nzchar(path)) {
        stop("Set ", envvar, " to the protected ", role, " input file.",
             call. = FALSE)
    }

    if (nzchar(data_root) && !grepl("^(/|[A-Za-z]:[/\\\\]|~)", path)) {
        path <- file.path(data_root, path)
    }

    normalizePath(path, mustWork = TRUE)
}

## CV-safe normalization helpers

## Compute means and SDs on the training rows.
## - Applies to all non-factor columns (including outcome if numeric).
## - Any sd that is 0/NA is replaced by 1 to avoid division-by-zero.
compute_normalizing_constants <- function(dat_train)
{
    dat_train <- as_tibble(dat_train)

    dat_train |>
        summarise(across(where(~ !is.factor(.x)),
                         list(mean = ~ mean(.x, na.rm = TRUE),
                              sd = ~ sd(.x, na.rm = TRUE)),
                         .names = "{col}_{fn}")) |>
        mutate(across(ends_with("_mean"),
                      ~ ifelse(is.nan(.x) | is.na(.x), 0, .x)),
               across(ends_with("_sd"),
                      ~ ifelse(is.na(.x) | .x == 0, 1, .x)))
}

## Apply a set of normalizing constants (typically computed on train) to any data set.
normalize_with_constants <- function(dat, normalizing_constants)
{
    dat <- as_tibble(dat)

    dat |>
        mutate(across(where(~ !is.factor(.x)),
                      ~ (.x - normalizing_constants[[paste0(cur_column(), "_mean")]]) /
                          normalizing_constants[[paste0(cur_column(), "_sd")]]))
}

## Apply the training scale to all eligible rows.
get_fold_normalized_data <- function(dat_all, train_idx)
{
    dat_all <- as_tibble(dat_all)

    normalizing_constants <- compute_normalizing_constants(dat_all[train_idx, , drop = FALSE])
    dat_normalized <- normalize_with_constants(dat_all, normalizing_constants)

    return(list(dat_normalized = dat_normalized,
                normalizing_constants = normalizing_constants))
}


## Full reference model fit.
get_full_fit <- function(dat_complete, stan_seed)
{
    brm(CGASx_v11 ~ .,
        dat_complete,
        seed = stan_seed,
        family = "gaussian",
        prior = c(set_prior(R2D2(autoscale = FALSE,
                                 mean = 0.5,
                                 prec_R2 = 2,
                                 cons_D2 = 0.5),
                            class = "b"),
                  set_prior("std_normal()", class = "Intercept"),
                  set_prior("std_normal()", class = "sigma")),
        normalize = FALSE)
}

## Returns vector where first element is elpd estimate and the second is the
## standard error
get_elpd_and_se <- function(fit_projected)
{
    my_loo <- loo(proj_linpred(fit_projected)$lpd)
    elpd_estimate <- my_loo$estimates["elpd_loo", "Estimate"]
    elpd_se <- my_loo$estimates["elpd_loo", "SE"]
    return(c(elpd_estimate = elpd_estimate, elpd_se = elpd_se))
}

choose_test_to_add <- function(fit_full, current_predictors, current_cross_entropy,
                               possible_tests_to_add,
                               possible_test_costs,
                               test_predictors_list)
{
    best_cross_entropy <- Inf
    best_time <- 0
    best_fit_projected <- NULL
    for (i_possible_test in 1:length(possible_tests_to_add)) {
        possible_test <- possible_tests_to_add[i_possible_test]
        possible_predictors <- test_predictors_list[[possible_test]]
        fit_projected <- project(fit_full,
                                 predictor_terms = c(current_predictors, possible_predictors))
        if ((fit_projected$ce - current_cross_entropy) /
            possible_test_costs[i_possible_test] <
            (best_cross_entropy - current_cross_entropy) / best_time) {
            i_test_to_add <- i_possible_test
            best_cross_entropy <- fit_projected$ce
            best_time <- possible_test_costs[i_possible_test]
            best_fit_projected <- fit_projected
        }
    }
    ## Choose the largest reduction in cross-entropy per added minute.
    return(list(test_to_add = possible_tests_to_add[i_test_to_add],
                cross_entropy = best_cross_entropy,
                elpd_and_se = get_elpd_and_se(best_fit_projected),
                remaining_tests = possible_tests_to_add[-i_test_to_add],
                remaining_costs = possible_test_costs[-i_test_to_add]))
}

## CART imputation excludes the outcome and uses only eligible baseline donors.
## Children without follow-up data can be donors but are omitted from the model.
impute_fold_covariates_mice_ignore <- function(dat_all,
                                              train_idx,
                                              test_idx,
                                              outcome = "CGASx_v11",
                                              m = 1,
                                              maxit = 10,
                                              seed = NULL,
                                              method_predictors = "cart")
{
    dat_all <- as_tibble(dat_all) |>
        mutate(.row_id = row_number(),
               .is_test = FALSE)

    dat_all$.is_test[test_idx] <- TRUE

    if (!is.null(seed))
        set.seed(seed)

    meth <- mice::make.method(dat_all)
    pred <- mice::make.predictorMatrix(dat_all)

    ## Exclude the outcome and row identifiers from imputation.
    meth[c(".row_id", ".is_test", outcome)] <- ""

    pred[, c(".row_id", ".is_test", outcome)] <- 0
    pred[c(".row_id", ".is_test", outcome), ] <- 0

    ## Set method for all imputable predictors
    imputable <- names(meth)[meth != ""]
    meth[imputable] <- method_predictors

    where <- is.na(dat_all)
    where[, c(".row_id", ".is_test", outcome)] <- FALSE

    imp <- mice::mice(dat_all,
                      m = m,
                      maxit = maxit,
                      method = meth,
                      predictorMatrix = pred,
                      where = where,
                      ignore = dat_all$.is_test,
                      seed = if (is.null(seed)) sample.int(1e9, 1) else seed,
                      printFlag = FALSE)

    comp <- as_tibble(mice::complete(imp, 1))

    ## Discard rows with missing outcome after covariate imputation
    comp <- comp |>
        filter(!is.na(.data[[outcome]]))

    dat_train_imputed <- comp |>
        filter(.row_id %in% train_idx) |>
        arrange(match(.row_id, train_idx)) |>
        select(-.row_id, -.is_test)

    dat_test_imputed <- comp |>
        filter(.row_id %in% test_idx) |>
        arrange(match(.row_id, test_idx)) |>
        select(-.row_id, -.is_test)

    return(list(dat_train_imputed = dat_train_imputed,
                dat_test_imputed = dat_test_imputed,
                mice_object = imp))
}

do_forward_search <- function(fit_full, MAX_TIME_MINUTES)
{
    ## Start with predictors that have no added testing time.
    current_predictors <- predictors_time_tib |>
        filter(time_minutes == 0) |>
        pull(predictor)

    current_time <- sum(predictors_time_vec[current_predictors])

    possible_tests_tib <- test_costs_tib |>
        filter(!(time_minutes == 0),
               time_minutes + current_time <= MAX_TIME_MINUTES)

    ## Baseline cross entropy.
    test_list <- list()
    elpd_list <- list()
    cross_entropy_vec <- c()
    fit_projected <- project(fit_full, predictor_terms = current_predictors)
    current_cross_entropy <- fit_projected$ce
    test_list <- c(test_list, list(tests[1:2]))
    cross_entropy_vec <- c(cross_entropy_vec, current_cross_entropy)
    elpd_list <- c(elpd_list, list(get_elpd_and_se(fit_projected)))
    time_vec <- 0

    while (current_time < MAX_TIME_MINUTES & nrow(possible_tests_tib) >= 1) {
        message("Forward search time: ", current_time,
                " min; candidate tests: ", nrow(possible_tests_tib))

        test_to_add_out <- choose_test_to_add(fit_full,
                                              current_predictors,
                                              current_cross_entropy,
                                              possible_tests_tib$test,
                                              possible_tests_tib$time_minutes,
                                              test_predictors_list)

        ## Carry the selected test into the next step.
        test_list <- c(test_list, list(test_to_add_out$test_to_add))

        current_predictors <- c(current_predictors,
                                test_predictors_list[[test_to_add_out$test_to_add]])
        current_time <- sum(test_costs[unlist(test_list)])
        current_cross_entropy <- test_to_add_out$cross_entropy

        possible_tests_tib <- possible_tests_tib |>
            filter(test != test_to_add_out$test_to_add,
                   time_minutes + current_time <= MAX_TIME_MINUTES)

        ## Keep a compact path summary.
        cross_entropy_vec <- c(cross_entropy_vec, current_cross_entropy)
        elpd_list <- c(elpd_list, list(test_to_add_out$elpd_and_se))
        time_vec <- c(time_vec, current_time)
    }

    return(list(test_list = test_list,
                time_vec = time_vec,
                cross_entropy_vec = cross_entropy_vec,
                elpd_list = elpd_list))
}
