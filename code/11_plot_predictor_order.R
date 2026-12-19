## Plot predictor inclusion time across seed-fold runs.

## From code/, redraw only the two plots from a completed study report:
## Rscript 11_plot_predictor_order.R --from-summary SUMMARY.csv NEW_FIGURE_DIR
source("reporting.R")
source("predictor_order_plot.R")
args <- commandArgs(trailingOnly = TRUE)
if (sys.nframe() == 0L && length(args)) {
    if (length(args) != 3L || args[1] != "--from-summary")
        stop("Expected --from-summary SUMMARY.csv NEW_FIGURE_DIR")
    if (file.exists(args[3])) stop("Choose a new directory for the figures.")
    timing <- read.csv(args[2], stringsAsFactors = FALSE)
    stopifnot(nrow(timing) == 38L, all(timing$n == 1000L),
              all(c("sex", "Risk_status") %in% timing$variable))
    save_predictor_order(timing, args[3])
    quit(save = "no")
}

library(tidyverse)
source("config.R")
out_dir <- file.path("output", str_c("v", output_version_nr))
fig_dir <- file.path(out_dir, "figures")

var_add_tib <- read_searches(function(fs, seed, fold, inter) {
    n <- lengths(fs$test_list)
    tibble(seed = seed, fold = fold,
           step = rep(seq_along(n), n),
           variable = unlist(fs$test_list, use.names = FALSE),
           time_when_added = rep(as.numeric(fs$time_vec), n))
}) |>
    arrange(seed, fold, variable, step)

## Inclusion summaries by variable.
var_summary_tib <- var_add_tib |>
    group_by(variable) |>
    summarize(
        q25 = quantile(time_when_added, probs = 0.25, na.rm = TRUE),
        q50 = quantile(time_when_added, probs = 0.50, na.rm = TRUE),
        q75 = quantile(time_when_added, probs = 0.75, na.rm = TRUE),

        p_le_45 = mean(time_when_added <= 45, na.rm = TRUE),
        p_le_90 = mean(time_when_added <= 90, na.rm = TRUE),

        n = sum(!is.na(time_when_added)),
        .groups = "drop"
    ) |>
    mutate(
        p_le_45_pct = as.integer(round(100 * p_le_45)),
        p_le_90_pct = as.integer(round(100 * p_le_90)),

        p_le_45_pct = pmin(pmax(p_le_45_pct, 0L), 100L),
        p_le_90_pct = pmin(pmax(p_le_90_pct, 0L), 100L),

        ## Keep the legacy CSV field. The plots use unrounded proportions.
        incl_label = sprintf("%3d%% / %3d%%", p_le_45_pct, p_le_90_pct)
    ) |>
    arrange(q50)

write_csv(var_summary_tib, file.path(out_dir, "variable_time_when_added_summary.csv"))

save_predictor_order(var_summary_tib, fig_dir)
