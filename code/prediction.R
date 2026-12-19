## Event probabilities for a Gaussian outcome, averaged over posterior draws.
gaussian_risk <- function(mu, sigma, cutoff)
{
    stopifnot(is.matrix(mu), nrow(mu) == length(sigma), all(sigma > 0),
              all(is.finite(sigma)), all(is.finite(mu)))
    colMeans(pnorm(sweep(cutoff - mu, 1L, as.numeric(sigma), "/")))
}

## Remove numerical differences between predictions for identical rows.
preserve_ties <- function(p, newdata)
{
    first <- vctrs::vec_match(newdata, newdata)
    stopifnot(all(abs(p - p[first]) <= 1e-12))
    p[first]
}

reference_risk <- function(fit, newdata, cutoff)
{
    stopifnot(setequal(names(fit$data), c("CGASx_v11", names(newdata))))
    for (v in names(newdata)[vapply(newdata, is.factor, logical(1))]) {
        lev <- levels(fit$data[[v]])
        stopifnot(all(as.character(newdata[[v]]) %in% lev))
        newdata[[v]] <- factor(newdata[[v]], levels = lev, ordered = is.ordered(fit$data[[v]]))
    }
    ids <- seq_len(posterior::ndraws(fit))
    sigma <- posterior::as_draws_matrix(fit, variable = "sigma")[ids, "sigma"]
    mu <- brms::posterior_epred(fit, newdata = newdata, draw_ids = ids, sort = FALSE)
    preserve_ties(gaussian_risk(mu, sigma, cutoff), newdata)
}

projected_risk <- function(ref, newdata, cutoff, rng, ndraws)
{
    pj <- projpred::project(ref, predictor_terms = names(newdata),
                            ndraws = ndraws, nclusters = NULL, seed = rng + 1L)
    stopifnot(setequal(projpred::predictor_terms(pj), names(newdata)),
              isTRUE(pj$const_wdraws_prj), length(pj$wdraws_prj) == ndraws,
              all(abs(pj$wdraws_prj * ndraws - 1) < 1e-10))

    ## For Gaussian projections, dis holds the residual SD for each draw.
    mu <- projpred::proj_linpred(pj, newdata = droplevels(newdata),
                                 transform = TRUE, integrated = FALSE)$pred
    preserve_ties(gaussian_risk(mu, pj$dis, cutoff), newdata)
}

## The order of the rows and columns determines the sequence of CART draws.
prediction_data <- function(dat, split, constants)
{
    rows <- c(split$donors, split$test)
    vars <- setdiff(names(dat), "CGASx_v11")
    x <- normalize_with_constants(dat[rows, vars, drop = FALSE], constants)
    list(x = x, test = length(split$donors) + seq_along(split$test))
}

## Step 0 is the reference fit. Each subsequent step reserves
## separate seeds for imputation, projection and BART.
step_seed <- function(seed, fold, step)
    seed * 10000L + fold * 1000L + step * 10L

check_stan_seed <- function(fit_full, stan_seed)
{
    chain_seeds <- as.integer(rstan::get_seeds(fit_full$fit))
    stopifnot(length(chain_seeds) == 4L, all(chain_seeds == stan_seed))
}

impute_battery <- function(x, test, rng)
{
    stopifnot(!"CGASx_v11" %in% names(x), length(test) > 0L,
              identical(test, tail(seq_len(nrow(x)), length(test))))
    held_out <- x[test, , drop = FALSE]
    missing <- !complete.cases(held_out)
    if (any(missing)) {
        donors <- x[-test, , drop = FALSE]
        targets <- names(x)[colSums(is.na(x)) > 0L]
        stopifnot(all(colSums(!is.na(donors)) >= 2L))
        for (v in targets)
            stopifnot(var(as.numeric(donors[[v]]), na.rm = TRUE) >= 1e-4)
        ## Disable global screening so held-out observations cannot
        ## influence which predictors are removed at initialization.
        imp <- mice::mice(as.data.frame(x), method = "cart", m = 1L, maxit = 10L,
                          ignore = seq_len(nrow(x)) %in% test, seed = rng,
                          remove.constant = FALSE, remove.collinear = FALSE,
                          printFlag = FALSE)
        stopifnot(identical(unname(which(imp$ignore)), test), all(imp$method %in% c("", "cart")))
        completed <- mice::complete(imp, 1L)[test, , drop = FALSE]
        stopifnot(!anyNA(completed))
        for (v in names(x)) {
            observed <- !is.na(held_out[[v]])
            stopifnot(all(completed[[v]][observed] == held_out[[v]][observed]))
        }
        held_out <- completed
    }
    list(x = held_out, missing = missing)
}

load_fold <- function(seed, fold)
{
    root <- file.path("output", paste0("v", output_version_nr), paste0("s", seed))
    inter <- file.path(root, "intermediate_results")
    proc <- file.path(root, "processed_data")
    dat <- readRDS(file.path(proc, "dat.rds"))
    meta <- readRDS(file.path(proc, "predictors_time_tib.rds"))
    family <- readRDS(file.path(proc, "family.rds"))
    fold_rows <- readRDS(file.path(inter, "folds.rds"))[[fold]]
    donors <- fold_rows$donors
    fit <- readRDS(file.path(inter, paste0("dat_fit_list_", fold, ".rds")))
    stan_seed <- step_seed(as.integer(seed), as.integer(fold), 0L)
    check_stan_seed(fit$fit_full, stan_seed)
    search <- readRDS(file.path(inter, paste0("forward_search_fold_", fold, ".rds")))
    stopifnot(identical(fit$impute_pass, "separate"), identical(search$impute_pass, fit$impute_pass),
              identical(fit$split, fold_rows), identical(search$split, fold_rows),
              identical(donors, which(!family %in% family[fold_rows$test])),
              identical(fold_rows$train, donors[!is.na(dat$CGASx_v11[donors])]))

    frame <- fit$fit_full$data
    training <- fit$dat_train_imputed
    stopifnot(nrow(frame) == nrow(training), setequal(names(frame), names(training)),
              !anyNA(frame), nrow(training) == length(fold_rows$train),
              nrow(fit$dat_test_imputed) == length(fold_rows$test),
              !anyNA(fit$dat_test_imputed))
    for (v in names(training)) {
        if (is.factor(training[[v]]))
            stopifnot(identical(as.character(frame[[v]]), as.character(training[[v]])))
        else
            stopifnot(all(frame[[v]] == training[[v]]))
    }

    ## Each step adds one instrument after sex and familial risk group.
    by_test <- split(meta$predictor, meta$test)
    sets <- lapply(seq_along(search$test_list), function(i) {
        tests <- unlist(search$test_list[seq_len(i)], use.names = FALSE)
        unlist(by_test[tests], use.names = FALSE)
    })
    additions <- unlist(search$test_list, use.names = FALSE)
    costs <- meta$time_minutes[match(additions, meta$test)]
    stopifnot(setequal(tail(sets, 1)[[1]], meta$predictor),
              setequal(search$test_list[[1]], c("sex", "Risk_status")),
              all(lengths(search$test_list[-1]) == 1L), !anyDuplicated(additions),
              length(search$time_vec) == length(sets), all(diff(search$time_vec) > 0),
              all(abs(cumsum(costs)[-1] - search$time_vec) < 1e-8))

    nc <- fit$normalizing_constants
    cutoff <- (60 - nc$CGASx_v11_mean) / nc$CGASx_v11_sd
    panel <- prediction_data(dat, fold_rows, nc)
    stopifnot(identical(names(panel$x), meta$predictor),
              identical(names(fit$dat_test_imputed), meta$predictor))
    for (v in meta$predictor) {
        raw <- panel$x[[v]][panel$test]
        observed <- !is.na(raw)
        stopifnot(all(raw[observed] == fit$dat_test_imputed[[v]][observed]))
    }
    list(seed = seed, fold = fold, fit = fit$fit_full, training = training,
         test = fold_rows$test, test_local = panel$test, impute_pass = fit$impute_pass,
         labels = as.integer(dat$CGASx_v11[fold_rows$test] <= 60), cutoff = as.numeric(cutoff),
         sets = sets, times = as.numeric(search$time_vec), z = panel$x,
         full = fit$dat_test_imputed)
}

## Impute in the original column order and predict in search order.
inputs_for_step <- function(d, j)
{
    rng <- step_seed(d$seed, d$fold, j)
    vars <- d$sets[[j]]
    x <- d$z[, names(d$z) %in% vars, drop = FALSE]
    if (j == length(d$sets)) {
        missing <- !complete.cases(x[d$test_local, , drop = FALSE])
        out <- list(x = d$full, missing = missing)
    } else {
        out <- impute_battery(x, d$test_local, rng)
    }
    out$x <- out$x[, vars, drop = FALSE]
    out$rng <- rng
    out
}

prediction_rows <- function(d, p)
{
    stopifnot(length(p) == length(d$test), all(is.finite(p)), all(p >= 0 & p <= 1))
    tibble(id = as.integer(d$test), y = d$labels, p_hat = as.numeric(p))
}

prediction_pack <- function(d, pred_by_step)
{
    list(seed = d$seed, fold = d$fold, impute_pass = d$impute_pass,
         outcome_var = "CGASx_v11", cutoff_value = 60,
         cutoff_norm = d$cutoff, selected_by_step = d$sets,
         path = tibble(fold = d$fold, step_id = seq_along(d$sets), cum_cost = d$times),
         pred_by_step = pred_by_step)
}
