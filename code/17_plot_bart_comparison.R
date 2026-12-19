## eFigure 4. Paired AUC differences between BART and the linear projection
## for the same selected instruments at each time budget.

source("config.R")

library(tidyverse)
library(scales)

v_dir <- str_c("output/v", output_version_nr)
plot_dir <- file.path(v_dir, "figures")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

fig_width <- 7.6
fig_height <- 4.6

x_axis_label <- "Testing time budget [min]"

base_size_pt <- 18

theme_set(
    theme_classic(base_size = base_size_pt) +
        theme(
            axis.text = element_text(size = 16),
            axis.title = element_text(size = 18),

            axis.title.y = element_text(margin = margin(r = 10)),
            axis.title.x = element_text(margin = margin(t = 10)),

            axis.line = element_line(linewidth = 0.40),
            axis.ticks = element_line(linewidth = 0.40),
            axis.ticks.length = grid::unit(4, "pt"),

            plot.margin = margin(t = 8, r = 12, b = 10, l = 12),

            plot.background = element_rect(fill = "white", colour = NA),
            panel.background = element_rect(fill = "white", colour = NA)
        )
)

source("reporting.R")

ours_path <- file.path(v_dir, "combined_pooled_oof_auc_curve.csv")
bart_path <- file.path(v_dir, "combined_pooled_oof_auc_curve_bart.csv")

if (!file.exists(ours_path)) stop("Missing: ", ours_path, "\nRun 08 first.")
if (!file.exists(bart_path)) stop("Missing: ", bart_path, "\nRun 16 first.")

ours_raw <- read_csv(ours_path, show_col_types = FALSE)
bart_raw <- read_csv(bart_path, show_col_types = FALSE)

ours <- ours_raw |>
    transmute(
        seed = as.integer(seed),
        time = as.numeric(budget),
        auc = as.numeric(auc_oof)
    ) |>
    arrange(seed, time)

bart <- bart_raw |>
    transmute(
        seed = as.integer(seed),
        time = as.numeric(budget),
        auc = as.numeric(auc_oof)
    ) |>
    arrange(seed, time)

## Both scoring methods are evaluated on the same fold-specific steps.
keys <- c("seed", "time")
stopifnot(!anyNA(ours), !anyNA(bart), !anyDuplicated(ours[keys]),
          identical(ours$seed, bart$seed), identical(ours$time, bart$time))

message("Rows ours: ", nrow(ours), " | seeds: ", n_distinct(ours$seed))
message("Rows bart: ", nrow(bart), " | seeds: ", n_distinct(bart$seed))

## Paired AUC differences at each observed budget
paired <- ours |>
    transmute(seed, time, delta = bart$auc - auc)

## Common grid across seeds
time_grid <- sort(unique(paired$time))

grid_dat <- paired |>
    group_by(seed) |>
    group_modify(function(df, key) {
        idx <- findInterval(time_grid, df$time)
        if (any(idx == 0L)) stop("Missing initial step in a paired curve")
        tibble(time = time_grid, delta = df$delta[idx])
    }) |>
    ungroup()

## Summaries across seeds at each grid time
summ <- grid_dat |>
    group_by(time) |>
    summarise(
        delta_med = median(delta, na.rm = TRUE),
        delta_q25 = quantile(delta, probs = 0.25, na.rm = TRUE, names = FALSE),
        delta_q75 = quantile(delta, probs = 0.75, na.rm = TRUE, names = FALSE),
        n_nonmissing = sum(!is.na(delta)),
        .groups = "drop"
    )

message(
    "Min/median/max contributing seeds over grid: ",
    min(summ$n_nonmissing), " / ",
    median(summ$n_nonmissing), " / ",
    max(summ$n_nonmissing)
)

## Use the same steps for the median and both quartiles.
stopifnot(nrow(summ) >= 2L, all(diff(summ$time) > 0), summ$time[1L] == 0)
i <- seq_len(nrow(summ) - 1L)
step_summ <- summ[c(rbind(i, i), nrow(summ)), ]
step_summ$time <- c(summ$time[1L], rep(summ$time[-1L], each = 2L))

## Axes and reference lines
x_limits     <- c(0, 380)
x_axis_ticks <- c(0, 45, 90, 200, 300, 362)

x_scale <- scale_x_continuous(
    breaks = x_axis_ticks,
    limits = x_limits,
    minor_breaks = NULL,
    expand = expansion(mult = c(0, 0))
)

max_abs <- max(abs(c(summ$delta_q25, summ$delta_q75, summ$delta_med, 0)), na.rm = TRUE)
max_abs <- if (max_abs > 0) max_abs * 1.03 else 0.001
y_limits <- c(-max_abs, max_abs)
y_breaks <- pretty(y_limits, n = 7)
y_breaks <- y_breaks[abs(y_breaks) <= max_abs]

## Resolve every distinct tick, including steps below one thousandth.
tick_digits <- max(3L, -floor(log10(signif(min(diff(y_breaks)), 8))))

y_scale <- scale_y_continuous(
    limits = y_limits,
    breaks = y_breaks,
    labels = scales::number_format(accuracy = 10^(-tick_digits), decimal.mark = ".")
)

budget_vlines_layer <- geom_vline(
    xintercept = c(45, 90, 362),
    colour = "grey85",
    linewidth = 0.35
)

## Styling constants
lw_med <- 1.05
lw_0 <- 0.45

ribbon_fill <- "grey70"
ribbon_alpha <- 0.60

## AUC difference at the same budget, including the final projection at 362 min.
p <- ggplot(step_summ, aes(x = time)) +
    budget_vlines_layer +
    geom_ribbon(
        aes(ymin = delta_q25, ymax = delta_q75),
        fill = ribbon_fill,
        alpha = ribbon_alpha,
        colour = NA
    ) +
    geom_hline(yintercept = 0, linewidth = lw_0, colour = "grey50") +
    geom_path(
        aes(y = delta_med),
        linewidth = lw_med,
        colour = "black",
        lineend = "round"
    ) +
    x_scale +
    y_scale +
    labs(
        x = x_axis_label,
        y = "AUC difference\n(BART minus projection)"
    )

out_path <- file.path(plot_dir, "13_bart_minus_ours_forward_path")
save_figure(out_path, p, fig_width, fig_height)
