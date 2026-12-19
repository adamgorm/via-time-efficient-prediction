## Pool fold-level projection and full-reference predictions within each seed.
source("config.R")
source("auc.R")

process_seed <- function(seed, inter, results, budget_arg) {
    paths <- file.path(inter, "oof_predictions", str_c("oof_pred_pack_fold_", seq_len(n_folds), ".rds"))
    packs <- lapply(paths, readRDS)
    budgets <- parse_budget_grid(budget_arg, packs)
    curve <- pooled_curve(seed, packs, budgets)
    save_auc(curve, results, "pooled_oof_auc_curve")

    ref_pooled <- bind_rows(lapply(packs, "[[", "pred_reference"))
    stopifnot(!anyDuplicated(ref_pooled$id))
    ref_tbl <- tibble(
        seed = seed,
        auc_oof_reference = auc_from_ranks(ref_pooled$y, ref_pooled$p_hat),
        n = nrow(ref_pooled),
        n_pos = sum(ref_pooled$y == 1L),
        n_neg = sum(ref_pooled$y == 0L)
    )
    save_auc(ref_tbl, results, "pooled_oof_auc_reference")
}

pool_seeds(process_seed, "pooled_oof_auc_status.csv")
