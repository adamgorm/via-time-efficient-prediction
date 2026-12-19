## Build OOF calibration summaries and figures from projection prediction packs.
## Uses the 45- and 90-minute projected models plus the full reference model.

source("config.R")
source("reporting.R")

library(tidyverse)
library(scales)
library(stringr)

## Plot sizing and labels.
pub_scale <- 1.40
x_label_every <- 2L        ## 2 => label every 0.2; 1 => label every 0.1 (will overlap at big fonts)

base_size <- round(12 * pub_scale)

guide_col <- "grey75"      ## quiet 45-degree reference
anno_col  <- "grey15"      ## bin-count text (dark)
anno_underlay_col <- scales::alpha("white", 0.92)

axis_lwd  <- 0.25 * pub_scale
guide_lwd <- 0.25 * pub_scale

point_size_facet <- 1.7 * pub_scale
line_width_facet <- 0.60 * pub_scale
count_label_size_side3 <- 3.0 * pub_scale

strip_text_size <- base_size
axis_title_size <- base_size
axis_text_size  <- base_size - 1

## Reserve two staggered rows below the x-axis for bin counts.
count_band <- 0.22
count_y_top <- -0.075
count_y_bottom <- -0.155

coord_pad_top <- 0.02
coord_xlim <- c(0, 1)
coord_ylim <- c(-count_band, 1 + coord_pad_top)

## Remove internal whitespace at plot borders
no_expand <- ggplot2::expansion(mult = c(0, 0), add = c(0, 0))

## X-axis ticks (dense), labels (sparse)
x_breaks <- seq(0, 1, by = 0.1)
x_lab_fun <- function(x) {
    is_int <- abs(x - round(x)) < 1e-9
    ifelse(
        is_int,
        as.character(as.integer(round(x))),
        formatC(x, format = "f", digits = 1)
    )
}
x_lab_fun_sparse <- function(x) {
    k <- round(x * 10)  ## tenths as integers 0..10
    keep <- abs(x * 10 - k) < 1e-9 & (k %% x_label_every == 0)
    ifelse(keep, x_lab_fun(x), "")
}

## Keep y ticks sparse (avoid clutter)
y_breaks <- c(0, 0.5, 1)
y_labels <- scales::label_number(accuracy = 0.1, trim = TRUE)

theme_set(
    theme_classic(base_size = base_size) +
        theme(
            panel.grid = element_blank(),
            panel.border = element_blank(),

            axis.line = element_line(linewidth = axis_lwd, colour = "black"),
            axis.ticks = element_line(linewidth = axis_lwd, colour = "black"),
            axis.ticks.length = unit(2.2 * pub_scale, "pt"),

            axis.title = element_text(size = axis_title_size),
            axis.text  = element_text(size = axis_text_size),

            strip.background = element_blank(),
            strip.text = element_text(size = strip_text_size, face = "plain"),

            legend.position = "none",

            plot.margin = margin(
                t = 8 * pub_scale,
                r = 10 * pub_scale,
                b = 12 * pub_scale,
                l = 12 * pub_scale
            )
        )
)

v_dir <- file.path("output", str_c("v", output_version_nr))
plot_dir <- file.path(v_dir, "figures")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

combined_intermediate_dir <- file.path(v_dir, "intermediate_results")
dir.create(combined_intermediate_dir, recursive = TRUE, showWarnings = FALSE)

budgets_minutes <- c(45, 90)
budgets_tag <- str_c(budgets_minutes, collapse = "_")
model_levels <- c("Full reference", str_c("Projected ", budgets_minutes, " min"))
bin_breaks <- seq(0, 1, by = 0.1)

oof_rds_path <- file.path(
    combined_intermediate_dir,
    str_c("oof_calibration_full_and_proj_time_budget_", budgets_tag, "_all_seeds.rds")
)
oof_csv_path <- file.path(
    v_dir,
    str_c("oof_calibration_full_and_proj_time_budget_", budgets_tag, "_all_seeds.csv")
)
sel_csv_path <- file.path(v_dir, str_c("proj_time_budget_", budgets_tag, "_selected_models.csv"))

metrics_csv_path <- file.path(v_dir, str_c("calibration_metrics_full_and_proj_time_budget_", budgets_tag, ".csv"))
realized_time_csv_path <- file.path(v_dir, str_c("proj_time_budget_", budgets_tag, "_realized_time_summary.csv"))

make_calibration_bins_seed_weighted <- function(df,
                                               breaks = bin_breaks,
                                               model_levels) {
    prob_bin_levels <- levels(
        cut(
            seq(0, 1, length.out = 1001),
            breaks = breaks,
            include.lowest = TRUE
        )
    )

    df1 <- df %>%
        mutate(
            model = as.character(model),
            prob_bin = cut(
                predicted_prob,
                breaks = breaks,
                include.lowest = TRUE
            ),
            prob_bin = factor(prob_bin, levels = prob_bin_levels)
        )

    seed_levels <- sort(unique(df1$seed))

    seed_bin <- df1 %>%
        group_by(seed, model, prob_bin) %>%
        summarise(
            n_seed = n(),
            k_seed = sum(actual),
            avg_pred_prob_seed = mean(predicted_prob),
            .groups = "drop"
        )

    template <- tidyr::expand_grid(
        seed = seed_levels,
        model = model_levels,
        prob_bin = factor(prob_bin_levels, levels = prob_bin_levels)
    )

    seed_bin_full <- template %>%
        left_join(seed_bin, by = c("seed", "model", "prob_bin")) %>%
        mutate(
            n_seed = replace_na(n_seed, 0L),
            k_seed = replace_na(k_seed, 0L),
            avg_pred_prob_seed = if_else(n_seed > 0, avg_pred_prob_seed, NA_real_)
        )

    bin_mids_all <- breaks[-length(breaks)] + diff(breaks) / 2

    calib <- seed_bin_full %>%
        group_by(model, prob_bin) %>%
        summarise(
            count = sum(n_seed),
            k = sum(k_seed),
            avg_pred_prob = if_else(
                count > 0,
                sum(if_else(n_seed > 0, avg_pred_prob_seed, 0) * n_seed, na.rm = TRUE) / count,
                NA_real_
            ),
            observed_freq = if_else(count > 0, k / count, NA_real_),
            median_n = as.integer(round(median(n_seed))),
            .groups = "drop"
        ) %>%
        filter(count > 0) %>%
        mutate(
            model = factor(model, levels = model_levels),
            prob_bin = factor(prob_bin, levels = prob_bin_levels),

            ## bin index 1..10 in order of factor levels
            bin_id = as.integer(prob_bin),
            bin_mid = bin_mids_all[pmin(pmax(bin_id, 1L), length(bin_mids_all))],

            ## stagger rows
            label_y = if_else(bin_id %% 2L == 1L, count_y_top, count_y_bottom),

            label_n = if_else(is.na(median_n) | median_n <= 0, NA_character_, as.character(median_n))
        ) %>%
        group_by(model) %>%
        arrange(avg_pred_prob, .by_group = TRUE) %>%
        ungroup()

    calib
}

add_bin_count_band_labels <- function(size_text) {
    list(
        ## Underlay (halo)
        geom_text(
            aes(x = bin_mid, y = label_y, label = label_n),
            inherit.aes = FALSE,
            colour = anno_underlay_col,
            size = size_text + (0.70 * pub_scale),
            fontface = "bold",
            lineheight = 0.9,
            na.rm = TRUE
        ),
        ## Foreground
        geom_text(
            aes(x = bin_mid, y = label_y, label = label_n),
            inherit.aes = FALSE,
            colour = anno_col,
            size = size_text,
            fontface = "bold",
            lineheight = 0.9,
            na.rm = TRUE
        )
    )
}

calc_calibration_metrics <- function(df) {
    eps_prob <- 1e-6
    p <- pmin(pmax(df$predicted_prob, eps_prob), 1 - eps_prob)
    lp <- qlogis(p)

    fit <- suppressWarnings(glm(actual ~ lp, data = df, family = binomial()))
    co <- coef(summary(fit))

    intercept <- unname(co["(Intercept)", "Estimate"])
    slope <- unname(co["lp", "Estimate"])

    brier <- mean((df$predicted_prob - df$actual)^2)

    tmp <- df %>%
        mutate(
            prob_bin = cut(
                predicted_prob,
                breaks = bin_breaks,
                include.lowest = TRUE
            )
        ) %>%
        group_by(prob_bin) %>%
        summarise(
            n = n(),
            avg_p = mean(predicted_prob),
            obs_y = mean(actual),
            .groups = "drop"
        )

    ece <- with(tmp, sum(n * abs(obs_y - avg_p)) / sum(n))

    tibble(
        n = nrow(df),
        observed_rate = mean(df$actual),
        mean_pred = mean(df$predicted_prob),
        brier = brier,
        ece = ece,
        calib_intercept = intercept,
        calib_slope = slope
    )
}

## Collect the full reference and the last projection within each budget.
read_calibration_fold <- function(seed, fold) {
    here <- file.path(v_dir, str_c("s", seed), "intermediate_results")
    fs <- readRDS(file.path(here, str_c("forward_search_fold_", fold, ".rds")))
    pack <- readRDS(file.path(here, "oof_predictions", str_c("oof_pred_pack_fold_", fold, ".rds")))
    times <- as.numeric(fs$time_vec)
    steps <- findInterval(budgets_minutes, times)
    stopifnot(all(steps > 0L), all(times == pack$path$cum_cost))

    rows <- function(data, label, step = NA_integer_) {
        stopifnot(identical(data$id, pack$pred_reference$id),
                  identical(data$y, pack$pred_reference$y), all(is.finite(data$p_hat)))
        tibble(seed = seed, fold = fold, model = label,
               predicted_prob = as.numeric(data$p_hat), actual = as.numeric(data$y),
               selected_time = times[step], selected_step = step, id = as.integer(data$id))
    }

    predictions <- list(rows(pack$pred_reference, model_levels[1]))
    selected <- vector("list", length(steps))
    for (j in seq_along(steps)) {
        i <- steps[j]
        predictions[[j + 1L]] <- rows(pack$pred_by_step[[i]], model_levels[j + 1L], i)
        tests <- unlist(fs$test_list[seq_len(i)], use.names = FALSE)
        predictors <- pack$selected_by_step[[i]]
        selected[[j]] <- tibble(seed = seed, fold = fold, budget_minutes = budgets_minutes[j],
                                selected_step = i, selected_time = times[i],
                                n_tests = length(tests), n_predictors = length(predictors),
                                tests = str_c(tests, collapse = ","),
                                predictors = str_c(predictors, collapse = ","))
    }
    list(predictions = bind_rows(predictions), selected = bind_rows(selected))
}

seeds <- sort(scan("seeds.txt", integer(), quiet = TRUE))
folds <- expand.grid(fold = seq_len(n_folds), seed = seeds)
results <- Map(read_calibration_fold, folds$seed, folds$fold)
oof_all <- bind_rows(lapply(results, "[[", "predictions")) %>%
    mutate(model = factor(model, levels = model_levels))
selected <- bind_rows(lapply(results, "[[", "selected"))
realized_time_summary <- selected %>%
    group_by(budget_minutes) %>%
    summarise(n_models = n(), median_selected_time = median(selected_time),
              q25 = quantile(selected_time, 0.25), q75 = quantile(selected_time, 0.75),
              min_selected_time = min(selected_time), max_selected_time = max(selected_time),
              .groups = "drop")

saveRDS(oof_all, oof_rds_path)
write_csv(oof_all, oof_csv_path)
write_csv(selected, sel_csv_path)
write_csv(realized_time_summary, realized_time_csv_path)
calib_all <- make_calibration_bins_seed_weighted(oof_all, breaks = bin_breaks,
                                                 model_levels = model_levels)
write_csv(calib_all, file.path(v_dir, "calibration_bins.csv"))

calib_side3 <- calib_all %>%
    filter(model %in% c("Full reference", "Projected 45 min", "Projected 90 min")) %>%
    mutate(
        panel_title = case_when(
            model == "Full reference" ~ "Full reference model",
            model == "Projected 45 min" ~ "45 min tests",
            model == "Projected 90 min" ~ "90 min tests",
            TRUE ~ as.character(model)
        ),
        panel_title = factor(
            panel_title,
            levels = c("Full reference model", "45 min tests", "90 min tests")
        )
    )

p_side_by_side_3 <- ggplot(calib_side3, aes(x = avg_pred_prob, y = observed_freq)) +
    geom_abline(
        slope = 1,
        intercept = 0,
        colour = guide_col,
        linewidth = guide_lwd
    ) +
    geom_line(
        linewidth = line_width_facet,
        colour = "black",
        aes(group = 1)
    ) +
    geom_point(
        size = point_size_facet,
        colour = "black"
    ) +
    add_bin_count_band_labels(count_label_size_side3) +
    coord_fixed(xlim = coord_xlim, ylim = coord_ylim) +
    scale_x_continuous(
        breaks = x_breaks,
        labels = x_lab_fun_sparse,
        expand = no_expand
    ) +
    scale_y_continuous(
        breaks = y_breaks,
        labels = y_labels,
        expand = no_expand
    ) +
    labs(
        x = "Predicted P(CGAS \u2264 60)",
        y = "Observed P(CGAS \u2264 60)"
    ) +
    facet_wrap(~ panel_title, ncol = 3) +
    theme(
        panel.spacing.x = unit(1.6 * pub_scale, "lines")
    )

out_side3 <- file.path(plot_dir, "post_prob_calibration_oof_side_by_side_full_45_90")
save_figure(out_side3, p_side_by_side_3, 12.4, 4.7, family = "Liberation Sans")

metrics_tbl <- oof_all %>%
    mutate(model = as.character(model)) %>%
    group_by(model) %>%
    group_modify(~ calc_calibration_metrics(.x)) %>%
    ungroup() %>%
    mutate(model = factor(model, levels = model_levels)) %>%
    arrange(model)

write_csv(metrics_tbl, metrics_csv_path)
