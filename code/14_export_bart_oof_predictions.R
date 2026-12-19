## Out-of-fold BART probabilities along the projection search path.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 2L) Sys.setenv(SEED = args[2L])
source("config.R")
source("prediction.R")

folds <- if (length(args) && args[1] != "all") as.integer(args[1]) else seq_len(n_folds)
stopifnot(all(folds %in% seq_len(n_folds)))
inter_dir <- output_dirs[["intermediate_results"]]
oof_dir <- file.path(inter_dir, "oof_predictions_bart_path")
dir.create(oof_dir, showWarnings = FALSE)

bart_risk <- function(training, newdata, cutoff, rng)
{
    train <- training[, names(newdata), drop = FALSE]
    x_train <- model.matrix(~ . - 1, data = train)
    lev <- lapply(train[vapply(train, is.factor, logical(1))], levels)
    x_test <- model.matrix(~ . - 1, data = newdata,
                           contrasts.arg = attr(x_train, "contrasts"), xlev = lev)
    stopifnot(identical(colnames(x_train), colnames(x_test)))
    keep <- apply(x_train, 2, sd) > 0

    set.seed(rng + 3L)
    post <- BART::wbart(
        x.train = x_train[, keep, drop = FALSE],
        x.test = x_test[, keep, drop = FALSE],
        y.train = as.numeric(training$CGASx_v11),
        ntree = 200L, nskip = 100L, ndpost = 1000L, keepevery = 1L,
        printevery = 2000L, nkeeptrain = 0L, nkeeptreedraws = 0L
    )

    ## Remove burn-in from sigma, as BART already does for yhat.test.
    stopifnot(length(post$sigma) %in% c(1000L, 1100L))
    p <- gaussian_risk(post$yhat.test, tail(as.numeric(post$sigma), 1000L), cutoff)
    preserve_ties(p, newdata)
}

export_one_fold <- function(fold_i)
{
    d <- load_fold(base_seed, fold_i)
    held_out <- readRDS(file.path(inter_dir, paste0("held_out_fold_", fold_i, ".rds")))
    inputs <- held_out$inputs
    stopifnot(identical(held_out$impute_pass, d$impute_pass), identical(held_out$id, d$test),
              identical(lapply(inputs, function(z) names(z$x)), d$sets))
    pred_by_step <- lapply(inputs, function(z) {
        p_hat <- bart_risk(d$training, z$x, d$cutoff, z$rng)
        prediction_rows(d, p_hat)
    })
    names(pred_by_step) <- as.character(seq_along(inputs))
    out_pack <- prediction_pack(d, pred_by_step)
    out_pack$bart <- list(package = "BART", ntree = 200L, ndpost = 1000L, nskip = 100L)
    saveRDS(out_pack, file.path(oof_dir, paste0("oof_pred_pack_bart_fold_", fold_i, ".rds")))
}

for (fold_i in folds)
    export_one_fold(fold_i)
