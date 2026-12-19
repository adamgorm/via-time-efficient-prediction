## Prepare pairwise inclusion summaries used by 20_pairwise_exclusion_figure.R.

source("config.R")
source("reporting.R")

BUDGETS_MINUTES <- c(45L, 90L)

## Keep pairs available for script 20's own display thresholding.
MIN_PAIRWISE_FREQ <- 0.10

V_DIR <- file.path("output", paste0("v", output_version_nr))
QC_TABLE_DIR <- file.path(V_DIR, "qc", "tables")

dir.create(QC_TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

pairwise_from_inclusion <- function(inc_df)
{
    tests <- colnames(inc_df)
    m <- length(tests)

    p <- colMeans(as.matrix(inc_df))
    out <- vector("list", length = m * (m - 1L) / 2L)
    k <- 0L

    for (i in seq_len(m - 1L)) {
        for (j in (i + 1L):m) {
            xi <- inc_df[[i]]
            xj <- inc_df[[j]]
            pij <- mean(xi == 1L & xj == 1L)
            k <- k + 1L
            out[[k]] <- tibble(
                test_i = tests[[i]],
                test_j = tests[[j]],
                p_i = p[[i]],
                p_j = p[[j]],
                p_ij = pij
            )
        }
    }

    bind_rows(out)
}

included_tests <- function(fs, seed, fold, inter)
{
    pack <- readRDS(file.path(inter, "oof_predictions", paste0("oof_pred_pack_fold_", fold, ".rds")))
    cost <- as.numeric(pack$path$cum_cost)
    stopifnot(identical(pack$impute_pass, fs$impute_pass),
              pack$seed == seed, pack$fold == fold,
              identical(cost, as.numeric(fs$time_vec)))
    map_dfr(BUDGETS_MINUTES, function(budget) {
        step_i <- findInterval(budget, cost)
        tibble(seed = seed, fold = fold, budget = budget, step_id = step_i,
               realized_cum_cost = cost[step_i],
               test = unlist(fs$test_list[seq_len(step_i)], use.names = FALSE))
    })
}

seeds <- sort(scan("seeds.txt", integer(), quiet = TRUE))
inc_long <- read_searches(included_tests, seeds)

## Check the denominators, inclusion frequencies and exact sets reported in 11 and 12.
times <- read_csv(file.path(V_DIR, "variable_time_when_added_summary.csv"), show_col_types = FALSE)
n_runs <- length(seeds) * n_folds
stopifnot(nrow(times) == 38L, !anyDuplicated(times$variable), all(times$n == n_runs))
for (b in BUDGETS_MINUTES) {
    counts <- table(factor(inc_long$test[inc_long$budget == b], levels = times$variable))
    stopifnot(all(abs(as.numeric(counts) / n_runs - times[[paste0("p_le_", b)]]) < 1e-12))
}
candidate <- read_csv(file.path(V_DIR, "representative_sets", "candidate_set_per_seed_fold_budget_45.csv"),
                      show_col_types = FALSE)
sets <- filter(inc_long, budget == 45) |>
    group_by(seed, fold) |>
    summarize(signature = paste(sort(test), collapse = " | "), .groups = "drop")
stopifnot(nrow(candidate) == n_runs, nrow(sets) == n_runs,
          nrow(anti_join(sets, candidate, by = c("seed", "fold", "signature"))) == 0L)

pairwise_all <- list()
k_pair <- 0L

for (b in BUDGETS_MINUTES) {
    sub <- inc_long %>%
        filter(budget == b) %>%
        distinct(seed, fold, test) %>%
        mutate(included = 1L)

    wide <- sub %>%
        tidyr::pivot_wider(names_from = test, values_from = included,
                           values_fill = 0L)

    test_cols <- setdiff(names(wide), c("seed", "fold"))
    inc_mat <- as.matrix(wide[, test_cols, drop = FALSE])
    keep <- colMeans(inc_mat) >= MIN_PAIRWISE_FREQ
    inc_mat <- inc_mat[, keep, drop = FALSE]

    k_pair <- k_pair + 1L
    pairwise_all[[k_pair]] <- pairwise_from_inclusion(as.data.frame(inc_mat)) %>%
        mutate(budget = b)
}

if (length(pairwise_all) == 0L) {
    stop("No pairwise co-inclusion rows were computed.", call. = FALSE)
}

pairwise_tbl <- bind_rows(pairwise_all)

for (nm in c("p_i", "p_j", "p_ij")) {
    if (any(!is.finite(pairwise_tbl[[nm]]) |
            pairwise_tbl[[nm]] < -1e-8 |
            pairwise_tbl[[nm]] > 1 + 1e-8,
            na.rm = TRUE)) {
        stop("Invalid probability values in ", nm, ".", call. = FALSE)
    }
}
if (any(pairwise_tbl$p_ij - pmin(pairwise_tbl$p_i, pairwise_tbl$p_j) > 1e-8,
        na.rm = TRUE)) {
    stop("Observed co-inclusion exceeds individual inclusion probability.",
         call. = FALSE)
}

inc_out <- file.path(QC_TABLE_DIR, "qc_included_tests_long.csv")
pairwise_out <- file.path(QC_TABLE_DIR, "qc_pairwise_co_inclusion_all.csv")

readr::write_csv(
    inc_long %>%
        mutate(test_display = publication_test_label(test)),
    inc_out
)

readr::write_csv(
    pairwise_tbl %>%
        mutate(
            test_i_display = publication_test_label(test_i),
            test_j_display = publication_test_label(test_j)
        ),
    pairwise_out
)

message("Wrote: ", inc_out)
message("Wrote: ", pairwise_out)
