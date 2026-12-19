## Summarize pooled OOF AUC at 45, 90, and the full reference.

source("config.R")

library(dplyr)
library(stringr)
library(readr)
library(tidyr)

v_dir <- file.path("output", str_c("v", output_version_nr))
table_dir <- file.path(v_dir, "tables")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

budgets_nominal <- c(45, 90)

curve_combined_path <- file.path(v_dir, "combined_pooled_oof_auc_curve.csv")
ref_combined_path <- file.path(v_dir, "combined_pooled_oof_auc_reference.csv")

fmt_med_iqr <- function(x, digits = 3) {
    x <- x[is.finite(x)]
    if (length(x) == 0) return(NA_character_)

    q <- stats::quantile(x, probs = c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
    q_fmt <- formatC(q, format = "f", digits = digits)

    q_fmt <- str_replace(q_fmt, "^-", "\u2212")
    str_c(q_fmt[[2]], " (", q_fmt[[1]], ", ", q_fmt[[3]], ")")
}

curve_raw <- read_csv(curve_combined_path, show_col_types = FALSE)
ref_raw <- read_csv(ref_combined_path, show_col_types = FALSE)

curve <- curve_raw |>
    mutate(
        seed = as.integer(seed),
        time = as.numeric(budget),
        auc_oof = as.numeric(auc_oof)
    )

ref <- ref_raw |>
    mutate(
        seed = as.integer(seed),
        auc_oof_reference = as.numeric(auc_oof_reference)
    ) |>
    select(seed, auc_oof_reference)

message("Rows in pooled curve: ", nrow(curve))
message("Distinct seeds in curve: ", dplyr::n_distinct(curve$seed))
message("Rows in pooled reference: ", nrow(ref))
message("Distinct seeds in reference: ", dplyr::n_distinct(ref$seed))

cost_cols <- str_c("chosen_cost_f", seq_len(n_folds))
stopifnot(!anyDuplicated(ref$seed), !anyDuplicated(curve[c("seed", "time")]),
          setequal(curve$seed, ref$seed), all(is.finite(ref$auc_oof_reference)),
          all(is.finite(curve$auc_oof)), all(is.finite(curve$time)),
          all(is.finite(as.matrix(curve[cost_cols]))))

## Select the 45- and 90-minute results for each seed.
per_seed_budget <- curve |>
    filter(time %in% budgets_nominal) |>
    select(seed, budget_nominal = time, auc_oof, all_of(cost_cols)) |>
    left_join(ref, by = "seed") |>
    mutate(
        delta_vs_ref = auc_oof - auc_oof_reference,
        effective_cost = rowMeans(across(all_of(cost_cols)))
    )

stopifnot(nrow(per_seed_budget) == nrow(ref) * length(budgets_nominal))

## Summarize table across seeds as median (IQR).
summ_budget <- per_seed_budget |>
    group_by(budget_nominal) |>
    summarise(
        seeds_n = dplyr::n_distinct(seed),
        cost_med_iqr = fmt_med_iqr(effective_cost, digits = 1),
        auc_med_iqr = fmt_med_iqr(auc_oof, digits = 3),
        delta_med_iqr = fmt_med_iqr(delta_vs_ref, digits = 3),
        .groups = "drop"
    ) |>
    mutate(
        model_or_budget = str_c(budget_nominal, "-min budget")
    ) |>
    arrange(budget_nominal)

summ_ref <- tibble(
    model_or_budget = "Full reference model",
    seeds_n = dplyr::n_distinct(ref$seed),
    cost_med_iqr = as.character(MAX_TIME_MINUTES),
    auc_med_iqr = fmt_med_iqr(ref$auc_oof_reference, digits = 3),
    delta_med_iqr = NA_character_
)

table_out <- bind_rows(summ_budget, summ_ref) |>
    transmute(
        model_or_budget = model_or_budget,
        seeds = seeds_n,
        effective_cost_min_med_iqr = cost_med_iqr,
        auc_med_iqr = auc_med_iqr,
        delta_auc_vs_ref_med_iqr = delta_med_iqr
    )

out_table_csv <- file.path(table_dir, "auc_table_budgets_45_90_pooled_oof.csv")
write_csv(table_out, out_table_csv)
message("Saved: ", out_table_csv)

## Paired gain from 45 to 90 minutes within seed.
message("------------------------------------------------------------")
message("Computing paired gain 90 - 45 within seed...")

gain_45_90_seed <- per_seed_budget |>
    filter(budget_nominal %in% c(45, 90)) |>
    select(seed, budget_nominal, auc_oof, effective_cost) |>
    tidyr::pivot_wider(
        names_from = budget_nominal,
        values_from = c(auc_oof, effective_cost),
        names_prefix = "b"
    ) |>
    mutate(
        gain_auc_90_minus_45 = auc_oof_b90 - auc_oof_b45,
        gain_cost_90_minus_45 = effective_cost_b90 - effective_cost_b45
    )

gain_45_90_summ <- tibble(
    contrast = "90 min \u2212 45 min",
    seeds = dplyr::n_distinct(gain_45_90_seed$seed),
    gain_auc_med_iqr = fmt_med_iqr(gain_45_90_seed$gain_auc_90_minus_45, digits = 3),
    gain_cost_min_med_iqr = fmt_med_iqr(gain_45_90_seed$gain_cost_90_minus_45, digits = 1)
)

out_gain_csv <- file.path(table_dir, "auc_gain_90_minus_45_pooled_oof.csv")
write_csv(gain_45_90_summ, out_gain_csv)
message("Saved: ", out_gain_csv)

message("------------------------------------------------------------")
message("Done. Preview table:")
print(table_out)

message("Preview gain:")
print(gain_45_90_summ)
