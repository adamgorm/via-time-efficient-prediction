## Combine per-seed projection AUC outputs into version-level files.

source("config.R")
source("auc.R")

combine_auc("pooled_oof_auc_status.csv",
            c("pooled_oof_auc_curve.csv", "pooled_oof_auc_reference.csv"))
