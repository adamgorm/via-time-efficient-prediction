## Pool fold-level BART predictions within each seed.
source("config.R")
source("auc.R")

process_seed <- function(seed, inter, results, budget_arg) {
    paths <- file.path(inter, "oof_predictions_bart_path",
                       str_c("oof_pred_pack_bart_fold_", seq_len(n_folds), ".rds"))
    packs <- lapply(paths, readRDS)
    budgets <- parse_budget_grid(budget_arg, packs)
    curve <- pooled_curve(seed, packs, budgets)
    save_auc(curve, results, "pooled_oof_auc_curve_bart")
}

pool_seeds(process_seed, "pooled_oof_auc_curve_bart_status.csv")
