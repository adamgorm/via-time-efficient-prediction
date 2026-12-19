## Combine per-seed BART AUC curves into the version-level BART file.

source("config.R")
source("auc.R")

combine_auc("pooled_oof_auc_curve_bart_status.csv", "pooled_oof_auc_curve_bart.csv")
