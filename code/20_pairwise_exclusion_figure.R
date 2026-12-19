## Pairwise expected-vs-observed co-inclusion figure for the 45-minute budget.
## Pairs are filtered by individual inclusion, expected joint frequency, and
## an expected-minus-observed gap threshold.

source("config.R")

budget_minutes <- 45

min_inclusion_freq <- 0.10
min_expected_joint_freq <- 0.03
min_gap_freq <- 0.03

top_k_pairs <- 12

fig_width <- 7.8
fig_height <- 6.8

base_font <- 14
axis_title_size <- 14
axis_text_size <- 12
y_text_size <- 11

source("reporting.R")

v_dir <- file.path("output", paste0("v", output_version_nr))
qc_dir <- file.path(v_dir, "qc")
qc_tab_dir <- file.path(qc_dir, "tables")
qc_fig_dir <- file.path(qc_dir, "figures")

dir.create(qc_tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_fig_dir, recursive = TRUE, showWarnings = FALSE)

pairs_path <- file.path(qc_tab_dir, "qc_pairwise_co_inclusion_all.csv")
inc_long_path <- file.path(qc_tab_dir, "qc_included_tests_long.csv")

if (!file.exists(pairs_path)) {
    stop("Missing file: ", pairs_path, "\nRun: Rscript --vanilla 19_prepare_pairwise_exclusion_inputs.R")
}
if (!file.exists(inc_long_path)) {
    stop("Missing file: ", inc_long_path, "\nRun: Rscript --vanilla 19_prepare_pairwise_exclusion_inputs.R")
}

out_path <- file.path(qc_fig_dir, "supp_exclusion_expected_vs_observed_45")
out_csv <- file.path(qc_tab_dir, "supp_exclusion_expected_vs_observed_45_pairs.csv")
status_path <- file.path(qc_tab_dir, "qc_exclusion_plot_status.csv")
plot_status <- function(drawn) {
    write_csv(tibble(budget = budget_minutes, n_runs = N_runs_45, plot_generated = drawn,
                     reason = if (drawn) "ok" else "no eligible pairs"), status_path)
}

## Compute N_runs at 45 minutes.
inc_long <- readr::read_csv(inc_long_path, show_col_types = FALSE)

N_runs_45 <- inc_long |>
    filter(budget == budget_minutes) |>
    distinct(seed, fold) |>
    nrow()

if (N_runs_45 <= 0) {
    stop("Could not determine N_runs for budget 45 from qc_included_tests_long.csv.")
}

## Read 45-minute pairs and compute expected/observed gaps.
pairs_45 <- readr::read_csv(pairs_path, show_col_types = FALSE) |>
    filter(budget == budget_minutes) |>
    mutate(
        ## Standardize pair identity
        test_a_raw = pmin(test_i, test_j),
        test_b_raw = pmax(test_i, test_j),

        ## Align probabilities with standardized ordering
        p_a = ifelse(test_i == test_a_raw, p_i, p_j),
        p_b = ifelse(test_i == test_a_raw, p_j, p_i),

        p_obs = p_ij,
        p_exp = p_a * p_b,
        gap = p_exp - p_obs,

        test_a = publication_test_label(test_a_raw),
        test_b = publication_test_label(test_b_raw),

        pair_lbl = paste0(test_a, " & ", test_b)
    ) |>
    filter(
        is.finite(p_a),
        is.finite(p_b),
        is.finite(p_obs),
        is.finite(p_exp)
    )

if (nrow(pairs_45) == 0) {
    stop("No rows found for budget 45 in qc_pairwise_co_inclusion_all.csv.")
}

## Apply inclusion rules and rank by gap.
sel <- pairs_45 |>
    filter(
        p_a >= min_inclusion_freq,
        p_b >= min_inclusion_freq,
        p_exp >= min_expected_joint_freq,
        gap >= min_gap_freq
    ) |>
    arrange(desc(gap))

if (nrow(sel) == 0) {
    files <- c(out_csv, paste0(out_path, c(".png", ".pdf")))
    unlink(files)
    stopifnot(!any(file.exists(files)))
    plot_status(FALSE)
    message("No pairs met the inclusion criteria at 45 minutes.")
    quit(save = "no", status = 0)
}

plot_dat <- sel |>
    slice_head(n = top_k_pairs) |>
    mutate(pair_lbl = factor(pair_lbl, levels = rev(pair_lbl)))

## Export selected pairs table.
readr::write_csv(
    plot_dat |>
        select(
            test_a_raw,
            test_b_raw,
            test_a,
            test_b,
            p_a,
            p_b,
            p_obs,
            p_exp,
            gap
        ),
    out_csv
)
message("Wrote: ", out_csv)

## Plot selected 45-minute pairs.
x_max <- max(c(plot_dat$p_obs, plot_dat$p_exp), na.rm = TRUE)
x_max <- min(1.0, ceiling(x_max / 0.05) * 0.05 + 0.05)

p <- ggplot(plot_dat, aes(y = pair_lbl)) +
    geom_segment(
        aes(x = p_exp, xend = p_obs, yend = pair_lbl),
        linewidth = 0.7
    ) +
    geom_point(
        aes(x = p_exp, shape = "Expected"),
        size = 3.1,
        stroke = 1.1
    ) +
    geom_point(
        aes(x = p_obs, shape = "Observed"),
        size = 3.1
    ) +
    scale_shape_manual(
        name = NULL,
        breaks = c("Observed", "Expected"),
        values = c(Observed = 16, Expected = 1)
    ) +
    scale_x_continuous(
        limits = c(0, x_max),
        breaks = seq(0, 1, by = 0.1),
        labels = function(x) sprintf("%d%%", round(100 * x)),
        expand = expansion(mult = c(0, 0.02), add = c(0, 0))
    ) +
    scale_y_discrete(
        labels = function(x) stringr::str_wrap(x, width = 38)
    ) +
    labs(
        x = "Co-selected runs (%)",
        y = NULL
    ) +
    theme_classic(base_size = base_font) +
    theme(
        axis.title.x = element_text(size = axis_title_size, margin = margin(t = 8)),
        axis.text.x = element_text(size = axis_text_size),
        axis.text.y = element_text(size = y_text_size),
        axis.ticks.length = unit(3, "pt"),
        legend.position = "inside",
        legend.position.inside = c(0.78, 0.93),
        legend.justification = c(0, 1),
        legend.background = element_rect(fill = "white", color = NA),
        legend.key = element_blank(),
        legend.margin = margin(2, 4, 2, 4),
        legend.text = element_text(size = 10),
        legend.spacing.y = unit(0, "pt"),
        plot.margin = margin(14, 14, 14, 14)
    )

save_figure(out_path, p, fig_width, fig_height, family = "Liberation Sans")

plot_status(TRUE)
