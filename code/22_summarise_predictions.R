## Subgroup discrimination, paired contrasts and calibration by repetition.
source("config.R")
source("auc.R")

risk_group <- function(x) {
    z <- tolower(trimws(as.character(x)))
    k <- suppressWarnings(as.numeric(z))
    out <- rep(NA_character_, length(z))
    out[k %in% c(0, 3) | grepl("pbc|control|kontrol|population", z)] <- "PBC"
    out[k %in% 2 | grepl("bp|bipolar", z)] <- "FHR-BP"
    out[k %in% 1 | grepl("sz|schizo", z)] <- "FHR-SZ"
    out
}

fit_warnings <- function(path) {
    lines <- readLines(path, warn = FALSE)
    stopifnot(length(lines) > 0L)
    found <- function(pattern) any(grepl(pattern, lines, ignore.case = TRUE, useBytes = TRUE))
    c(divergence = found("divergent transitions? after warmup"),
      low_tail_ess = found("Tail Effective Samples Size|Tail Effective Sample Size|Tail ESS"),
      other = found(paste0("largest R-?hat|exceeded the maximum treedepth|low Bayesian|",
                           "Bayesian Fraction of Missing Information was low|bfmi-low|",
                           "Bulk Effective Samples? Size|Bulk ESS")))
}

read_fold <- function(run, seed, f, fold, outcome) {
    here <- file.path(run, paste0("s", seed), "intermediate_results")
    main <- readRDS(file.path(here, "oof_predictions", paste0("oof_pred_pack_fold_", f, ".rds")))
    bart <- readRDS(file.path(here, "oof_predictions_bart_path",
                             paste0("oof_pred_pack_bart_fold_", f, ".rds")))
    cost <- main$path$cum_cost
    id <- fold$test
    stopifnot(identical(main$path, bart$path), identical(main$selected_by_step, bart$selected_by_step),
              identical(main$cutoff_norm, bart$cutoff_norm), is.finite(main$cutoff_norm),
              isTRUE(main$projection_draws == 400L), isTRUE(main$reference_draws == 4000L),
              length(cost) == 37L, cost[1] == 0, all(diff(cost) > 0), tail(cost, 1) == MAX_TIME_MINUTES,
              length(main$missing_by_step) == length(cost), !anyNA(unlist(main$missing_by_step)),
              all(lengths(main$missing_by_step) == length(id)))
    for (pack in list(main, bart))
        stopifnot(identical(pack$impute_pass, "separate"), pack$seed == seed, pack$fold == f,
                  identical(pack$outcome_var, "CGASx_v11"), pack$cutoff_value == 60,
                  length(pack$pred_by_step) == length(cost))
    for (x in c(list(main$pred_reference), main$pred_by_step, bart$pred_by_step))
        stopifnot(identical(x$id, id), identical(x$y, outcome[id]), length(x$p_hat) == length(id),
                  all(is.finite(x$p_hat)), all(x$p_hat >= 0 & x$p_hat <= 1))

    # The cluster recorded fitting and search in one log per fold.
    logs <- file.path(run, "logs", "model_search", paste0("seed_", seed))
    flags <- fit_warnings(file.path(logs, paste0("03_fit_reference_fold_", f, ".log"))) |
             fit_warnings(file.path(logs, paste0("04_forward_search_fold_", f, ".log")))
    missing <- main$missing_by_step
    list(cost = cost, id = id, ref = main$pred_reference$p_hat, impute_pass = main$impute_pass,
         ref_draws = main$reference_draws, proj_draws = main$projection_draws,
         main = lapply(main$pred_by_step, "[[", "p_hat"),
         bart = lapply(bart$pred_by_step, "[[", "p_hat"), missing = missing, flags = flags)
}

risk_at_budgets <- function(packs, budgets, field) {
    parts <- lapply(packs, function(p) {
        j <- findInterval(budgets, p$cost)
        do.call(cbind, p[[field]][j])
    })
    do.call(rbind, parts)
}

calibration <- function(seed, model, y, p, missing) {
    # Joint logistic recalibration and the distinct intercept with slope fixed at 1.
    bounded <- pmin(pmax(p, 1e-6), 1 - 1e-6)
    lp <- qlogis(bounded)
    fit <- glm(y ~ lp, family = binomial())
    fixed <- glm(y ~ 1 + offset(lp), family = binomial())
    stopifnot(fit$converged, fixed$converged, all(is.finite(c(coef(fit), coef(fixed)))))
    data.frame(seed, model, n = length(y), n_missing = sum(missing),
               n_p_zero = sum(p == 0), n_p_one = sum(p == 1),
               n_conflicting_boundary = sum((p == 0 & y == 1) | (p == 1 & y == 0)),
               n_logit_clipped = sum(p != bounded), any_logit_clipped = as.integer(any(p != bounded)),
               brier = mean((y - p)^2), mean_predicted = mean(p), event_rate = mean(y),
               intercept = coef(fit)[[1]], slope = coef(fit)[[2]],
               calibration_in_the_large = coef(fixed)[[1]])
}

# Sensitivity to pooling scores from different fitted folds. Keep only
# case-control pairs scored under the same fit and weight by the pair count.
within_fold <- function(y, scores, fold) {
    groups <- split(seq_along(y), fold)
    weights <- vapply(groups, function(k) sum(y[k] == 1) * sum(y[k] == 0), numeric(1))
    take <- which(weights > 0)
    stopifnot(length(take) > 0L)
    apply(scores, 2, function(p) {
        a <- vapply(groups[take], function(k) auc_from_ranks(y[k], p[k]), numeric(1))
        weighted.mean(a, weights[take])
    })
}

summarise_repetition <- function(run, seed, y_all, group) {
    dir <- file.path(run, paste0("s", seed))
    raw_y <- readRDS(file.path(dir, "processed_data", "dat.rds"))$CGASx_v11
    family <- readRDS(file.path(dir, "processed_data", "family.rds"))
    folds <- readRDS(file.path(dir, "intermediate_results", "folds.rds"))
    stopifnot(identical(y_all, as.integer(raw_y <= 60)))
    packs <- lapply(seq_along(folds), function(f)
        read_fold(run, seed, f, folds[[f]], y_all))
    pool <- function(field) unlist(lapply(packs, "[[", field), use.names = FALSE)
    id <- pool("id")
    stopifnot(identical(sort(as.integer(id)), which(!is.na(y_all))))
    y <- y_all[id]
    ref <- pool("ref")
    ref_auc <- auc_from_ranks(y, ref)
    budgets <- c(0, 45, 90, 362)
    main <- risk_at_budgets(packs, budgets, "main")
    bart <- risk_at_budgets(packs, budgets, "bart")
    risk <- cbind(proj45 = main[, 2], proj90 = main[, 3], reference = ref)
    fold_id <- rep(seq_along(packs), lengths(lapply(packs, "[[", "id")))
    cal <- lapply(seq_len(ncol(risk)), function(j) {
        missing <- unlist(lapply(packs, function(p) {
            step <- if (j == 3L) length(p$cost) else findInterval(c(45, 90)[j], p$cost)
            p$missing[[step]]
        }), use.names = FALSE)
        calibration(seed, colnames(risk)[j], y, risk[, j], missing)
    })

    subgroup_auc <- lapply(c("all", "FHR-SZ", "FHR-BP", "PBC"), function(g) {
        keep <- g == "all" | group[id] == g
        a <- apply(risk[keep, , drop = FALSE], 2, function(p) auc_from_ranks(y[keep], p))
        data.frame(seed, group = g, n = sum(keep), n_pos = sum(y[keep]),
                   reference = a[[3]], proj45 = a[[1]], proj90 = a[[2]],
                   proj45_minus_reference = a[[1]] - a[[3]],
                   proj90_minus_reference = a[[2]] - a[[3]],
                   proj90_minus_proj45 = a[[2]] - a[[1]])
    })
    checkpoints <- lapply(seq_along(budgets), function(j) {
        a <- auc_from_ranks(y, main[, j])
        z <- auc_from_ranks(y, bart[, j])
        data.frame(seed, budget = budgets[j], projection = a, bart = z, bart_minus_projection = z - a)
    })
    within <- lapply(seq_along(budgets), function(j) {
        a <- within_fold(y, cbind(ref, main[, j], bart[, j]), fold_id)
        data.frame(seed, budget = budgets[j], reference = a[[1]], projection = a[[2]], bart = a[[3]],
                   projection_minus_reference = a[[2]] - a[[1]],
                   bart_minus_projection = a[[3]] - a[[2]])
    })
    within <- do.call(rbind, within)
    flags <- colSums(do.call(rbind, lapply(packs, "[[", "flags")))
    nr <- pool("ref_draws")
    np <- pool("proj_draws")
    fold_qc <- do.call(rbind, lapply(seq_along(folds), function(f) {
        z <- folds[[f]]
        n_relative <- sum(is.na(raw_y) & family %in% family[z$test])
        stopifnot(!any(family[z$donors] %in% family[z$test]) &&
                  identical(z$donors, which(!(family %in% family[z$test]))) &&
                  identical(z$train, which(!is.na(raw_y) & !(family %in% family[z$test]))))
        data.frame(seed, fold = f, test_n = length(z$test), train_n = length(z$train),
                   test_families = length(unique(family[z$test])), donors_n = length(z$donors),
                   auxiliary_relatives_excluded = n_relative, impute_pass = packs[[f]]$impute_pass,
                   as.list(packs[[f]]$flags))
    }))
    list(qc_per_fold = fold_qc, auc = do.call(rbind, subgroup_auc), calibration = do.call(rbind, cal),
         bart = do.call(rbind, checkpoints), within_fold = within,
         qc = data.frame(seed, folds = length(folds),
                         within_gain90_minus_45 = within$projection[3] - within$projection[2],
                         reference_draws_min = min(nr), reference_draws_max = max(nr),
                         projection_draws_min = min(np), projection_draws_max = max(np),
                         all_400 = all(np == 400L),
                         reference_auc_cdf = ref_auc,
                         test_n_min = min(lengths(lapply(folds, "[[", "test"))),
                         test_n_max = max(lengths(lapply(folds, "[[", "test"))),
                         families_tested = length(unique(family[id])),
                         auxiliary_relatives_excluded = sum(vapply(folds, function(z)
                             length(family) - length(z$donors) - length(z$test), integer(1))),
                         divergence_folds = flags[[1]], low_tail_ess_folds = flags[[2]],
                         other_warning_folds = flags[[3]], flagged = any(flags > 0)))
}

reference_tables <- function(auc) {
    groups <- c("FHR-SZ", "FHR-BP", "PBC")
    x <- auc[auc$group %in% groups, ]
    x <- x[order(x$seed, match(x$group, groups)), ]
    stopifnot(all(table(x$seed, factor(x$group, levels = groups)) == 1L))
    per_seed <- with(x, data.frame(seed, group, n, n_pos, n_neg = n - n_pos,
                                   event_rate = n_pos / n, auc_reference = reference))
    fmt <- function(v, digits) {
        q <- formatC(quantile(v, c(.25, .5, .75), names = FALSE), format = "f", digits = digits)
        paste0(q[2], " (", q[1], "-", q[3], ")")
    }
    summary <- lapply(groups, function(g) {
        d <- per_seed[per_seed$group == g, ]
        q <- quantile(d$auc_reference, c(.25, .5, .75), names = FALSE)
        data.frame(group = g, seeds = nrow(d), n_med_iqr = fmt(d$n, 0),
                   n_pos_med_iqr = fmt(d$n_pos, 0), n_neg_med_iqr = fmt(d$n_neg, 0),
                   event_rate_med_iqr = fmt(d$event_rate, 3),
                   auc_med_iqr = fmt(d$auc_reference, 3), auc_median = q[2],
                   auc_q25 = q[1], auc_q75 = q[3])
    })
    list(per_seed = per_seed, summary = do.call(rbind, summary),
         status = data.frame(seed = unique(per_seed$seed), ok = TRUE, reason = "ok"))
}

quantiles <- function(x, by, clean) {
    cols <- setdiff(names(x), c("seed", by))
    rows <- lapply(split(x, x[[by]]), function(d) {
        one <- function(z, analysis) {
            q <- vapply(z[cols], quantile, numeric(3), probs = c(.25, .5, .75), names = FALSE)
            data.frame(analysis, z[1, by, drop = FALSE], seeds = nrow(z), metric = cols,
                       q25 = q[1, ], median = q[2, ], q75 = q[3, ], row.names = NULL)
        }
        sub <- d[d$seed %in% clean, , drop = FALSE]
        rbind(one(d, "all"), if (nrow(sub)) one(sub, "without_flagged_repetitions"))
    })
    do.call(rbind, rows)
}

run <- file.path("output", paste0("v", output_version_nr))
seeds <- scan("seeds.txt", integer(), quiet = TRUE)
dat <- readRDS(file.path(run, paste0("s", seeds[1]), "processed_data", "dat.rds"))
y <- as.integer(dat$CGASx_v11 <= 60)
group <- risk_group(dat$HRS_spss)
stopifnot(!anyNA(group[!is.na(y)]))
results <- lapply(seeds, function(seed) summarise_repetition(run, seed, y, group))
combine <- function(name) do.call(rbind, lapply(results, "[[", name))
qc <- combine("qc")
clean <- qc$seed[!qc$flagged]
dir.create(file.path(run, "tables"), showWarnings = FALSE)
outputs <- list(qc_per_seed = qc, qc_per_fold = combine("qc_per_fold"))
by <- c(auc = "group", calibration = "model", bart = "budget", within_fold = "budget")
for (name in names(by)) {
    x <- combine(name)
    outputs[[paste0(name, "_per_seed")]] <- x
    outputs[[paste0(name, "_summary")]] <- quantiles(x, by[[name]], clean)
}
reference <- reference_tables(outputs$auc_per_seed)
for (name in names(reference)) {
    filename <- paste0("reference_model_auc_by_group_", name, ".csv")
    write.csv(reference[[name]], file.path(run, "tables", filename), row.names = FALSE)
}
for (name in names(outputs)) {
    write.csv(outputs[[name]], file.path(run, "tables", paste0("restricted_", name, ".csv")),
              row.names = FALSE)
}
