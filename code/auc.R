## The average rank gives half credit to tied case-control pairs.
auc_from_ranks <- function(y, score) {
    stopifnot(length(y) == length(score), all(y %in% 0:1), all(is.finite(score)))
    n_pos <- sum(y == 1L)
    n_neg <- sum(y == 0L)
    stopifnot(n_pos > 0L, n_neg > 0L)
    r <- rank(score, ties.method = "average")
    (sum(r[y == 1L]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

parse_budget_grid <- function(budget_arg, packs) {
    if (is.na(budget_arg) || budget_arg == "") {
        costs <- unlist(lapply(packs, function(p) p$path$cum_cost), use.names = FALSE)
        return(sort(unique(c(0, 45, 50, 75, 90, 100, MAX_TIME_MINUTES, costs))))
    }
    if (budget_arg == "grid_minute") return(0:MAX_TIME_MINUTES)
    budgets <- as.numeric(strsplit(budget_arg, ",", fixed = TRUE)[[1]])
    stopifnot(length(budgets) > 0L, all(is.finite(budgets)), all(budgets >= 0))
    sort(unique(budgets))
}

## Select a step within each fold before pooling children across folds.
pooled_curve <- function(seed, packs, budgets) {
    cost <- lapply(packs, function(p) p$path$cum_cost)
    stopifnot(all(vapply(packs, function(p) p$cutoff_value == 60, logical(1))))

    rows <- lapply(budgets, function(b) {
        chosen_step <- vapply(cost, function(cc) findInterval(b, cc), integer(1))
        stopifnot(all(chosen_step > 0L))
        chosen_cost <- vapply(seq_along(cost), function(i) cost[[i]][chosen_step[i]], numeric(1))
        pooled <- bind_rows(lapply(seq_along(packs), function(i) {
            packs[[i]]$pred_by_step[[chosen_step[i]]]
        }))
        stopifnot(!anyDuplicated(pooled$id))

        tibble(
            seed = seed,
            budget = as.numeric(b),
            auc_oof = auc_from_ranks(pooled$y, pooled$p_hat),
            n = nrow(pooled),
            n_pos = sum(pooled$y == 1L),
            n_neg = sum(pooled$y == 0L),
            chosen_step_f1 = chosen_step[1], chosen_cost_f1 = chosen_cost[1],
            chosen_step_f2 = chosen_step[2], chosen_cost_f2 = chosen_cost[2],
            chosen_step_f3 = chosen_step[3], chosen_cost_f3 = chosen_cost[3],
            chosen_step_f4 = chosen_step[4], chosen_cost_f4 = chosen_cost[4],
            chosen_step_f5 = chosen_step[5], chosen_cost_f5 = chosen_cost[5]
        )
    })
    bind_rows(rows)
}

save_auc <- function(data, dir, name) {
    write_csv(data, file.path(dir, paste0(name, ".csv")))
    saveRDS(data, file.path(dir, paste0(name, ".rds")), compress = "xz")
}

pool_seeds <- function(process_seed, status_file) {
    args <- commandArgs(trailingOnly = TRUE)
    seeds <- scan("seeds.txt", integer(), quiet = TRUE)
    if (length(args) >= 2L && args[2L] != "all") {
        seed <- as.integer(args[2L])
        stopifnot(seed %in% seeds)
        seeds <- seed
    }

    base <- file.path("output", paste0("v", output_version_nr))
    status <- lapply(sort(seeds), function(seed) {
        here <- file.path(base, paste0("s", seed))
        tryCatch({
            process_seed(seed, file.path(here, "intermediate_results"),
                         file.path(here, "results"), args[1L])
            tibble(seed = seed, ok = TRUE, reason = "ok")
        }, error = function(e) tibble(seed = seed, ok = FALSE, reason = conditionMessage(e)))
    })
    status <- bind_rows(status)
    path <- file.path(base, status_file)
    write_csv(status, path)
    if (!all(status$ok)) stop("Incomplete out-of-fold predictions. See ", path)
}

## Combine the per-seed curves or reference estimates in seed directory order.
combine_auc <- function(status_file, files)
{
    root <- file.path("output", paste0("v", output_version_nr))
    status <- read_csv(file.path(root, status_file), show_col_types = FALSE)
    expected <- scan("seeds.txt", integer(), quiet = TRUE)
    dirs <- list.dirs(root, recursive = FALSE, full.names = FALSE)
    dirs <- sort(grep("^s[0-9]+$", dirs, value = TRUE))
    stopifnot(all(status$ok), length(expected) > 0L, !anyDuplicated(expected),
              !anyDuplicated(status$seed), setequal(status$seed, expected),
              setequal(dirs, paste0("s", expected)))
    for (file in files) {
        combined <- map_dfr(dirs, function(dir) {
            rows <- read_csv(file.path(root, dir, "results", file), show_col_types = FALSE)
            stopifnot(nrow(rows) > 0L, all(paste0("s", rows$seed) == dir))
            rows
        })
        write_csv(combined, file.path(root, paste0("combined_", file)))
    }
}
