## Out-of-fold probabilities for the reference model and each projection.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 2L) Sys.setenv(SEED = args[2L])
source("config.R")
source("prediction.R")

folds <- if (length(args) && args[1] != "all") as.integer(args[1]) else seq_len(n_folds)
stopifnot(all(folds %in% seq_len(n_folds)))
inter_dir <- output_dirs[["intermediate_results"]]
oof_dir <- file.path(inter_dir, "oof_predictions")
dir.create(oof_dir, showWarnings = FALSE)

ndraws <- 400L

export_one_fold <- function(fold_i)
{
    d <- load_fold(base_seed, fold_i)
    ref <- projpred::get_refmodel(d$fit)
    p_hat_ref <- reference_risk(d$fit, d$full, d$cutoff)
    J <- length(d$sets)
    pred_by_step <- inputs <- vector("list", J)
    names(pred_by_step) <- as.character(seq_len(J))

    for (i in seq_len(J)) {
        inputs[[i]] <- inputs_for_step(d, i)
        p_hat <- projected_risk(ref, inputs[[i]]$x, d$cutoff, inputs[[i]]$rng, ndraws)
        pred_by_step[[i]] <- prediction_rows(d, p_hat)
    }

    out_pack <- prediction_pack(d, pred_by_step)
    out_pack$pred_reference <- prediction_rows(d, p_hat_ref)
    out_pack$reference_draws <- posterior::ndraws(d$fit)
    out_pack$projection_draws <- ndraws
    out_pack$missing_by_step <- lapply(inputs, "[[", "missing")

    ## Reuse the same held-out measurements for BART.
    saveRDS(list(id = d$test, impute_pass = d$impute_pass, inputs = inputs),
            file.path(inter_dir, paste0("held_out_fold_", fold_i, ".rds")))
    saveRDS(out_pack, file.path(oof_dir, paste0("oof_pred_pack_fold_", fold_i, ".rds")))
}

for (fold_i in folds)
    export_one_fold(fold_i)
