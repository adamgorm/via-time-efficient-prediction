## Figure 1 and the paired AUC difference relative to the full reference.

source("config.R")

library(tidyverse)
library(scales)
library(patchwork)

v_dir <- str_c("output/v", output_version_nr)
plot_dir <- file.path(v_dir, "figures")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

fig_width <- 10.5
fig_height <- 4.8

fig_width_single <- 6.8
fig_height_single <- 4.8

x_axis_label <- "Testing time budget [min]"

## Theme: minimal, but readable in print after downscaling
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

            plot.caption = element_text(
                size = 16,
                hjust = 0.5,
                margin = margin(t = 8)
            ),

            ## Slightly larger left margin so "Ref" can sit left of y-axis safely
            plot.margin = margin(t = 8, r = 12, b = 8, l = 16),

            plot.background = element_rect(fill = "white", colour = NA),
            panel.background = element_rect(fill = "white", colour = NA),

            legend.position = "none"
        )
)

source("reporting.R")

## Load pooled OOF AUC data (across seeds)
curve_combined_path <- file.path(v_dir, "combined_pooled_oof_auc_curve.csv")
ref_combined_path <- file.path(v_dir, "combined_pooled_oof_auc_reference.csv")

curve_raw <- read_csv(curve_combined_path, show_col_types = FALSE)
ref_raw <- read_csv(ref_combined_path, show_col_types = FALSE)

## Harmonize column names:
##   curve: seed, budget, auc_oof
##   ref:   seed, auc_oof_reference
curve <- curve_raw |>
    mutate(
        seed = as.integer(seed),
        time = as.numeric(budget),
        auc = as.numeric(auc_oof)
    ) |>
    select(seed, time, auc)

ref <- ref_raw |>
    mutate(
        seed = as.integer(seed),
        auc_reference_model = as.numeric(auc_oof_reference)
    ) |>
    select(seed, auc_reference_model)

stopifnot(!anyNA(curve), !anyNA(ref), !anyDuplicated(ref$seed),
          !anyDuplicated(curve[c("seed", "time")]), setequal(curve$seed, ref$seed))

## Reference AUC level for left-panel hline (median across seeds)
ref_auc_med <- median(ref$auc_reference_model)
message("Reference AUC (median across seeds): ", signif(ref_auc_med, 4))

message("Rows in pooled curve data: ", nrow(curve))
message("Distinct seeds in curve data: ", dplyr::n_distinct(curve$seed))
message("Rows in pooled reference data: ", nrow(ref))
message("Distinct seeds in reference data: ", dplyr::n_distinct(ref$seed))

dat <- curve |>
    inner_join(ref, by = "seed") |>
    arrange(seed, time)

## Common grid = union of observed time points
time_grid <- dat |>
    distinct(time) |>
    arrange(time) |>
    pull(time)

message("Grid size (unique pooled budget points): ", length(time_grid))

## Put each seed step function onto the common grid
step_on_grid <- dat |>
    group_by(seed) |>
    group_modify(function(df, key) {
        df <- df |>
            arrange(time)

        idx <- findInterval(time_grid, df$time)
        if (any(idx == 0L)) stop("Missing initial step in a projection curve")
        auc_at <- df$auc[idx]
        ref_auc <- df$auc_reference_model[1]

        tibble(
            time = time_grid,
            auc = auc_at,
            auc_diff = auc_at - ref_auc
        )
    }) |>
    ungroup()

## Summaries across seeds at each grid time
summ <- step_on_grid |>
    group_by(time) |>
    summarise(
        auc_med = median(auc, na.rm = TRUE),
        auc_q25 = quantile(auc, probs = 0.25, na.rm = TRUE, names = FALSE),
        auc_q75 = quantile(auc, probs = 0.75, na.rm = TRUE, names = FALSE),

        diff_med = median(auc_diff, na.rm = TRUE),
        diff_q25 = quantile(auc_diff, probs = 0.25, na.rm = TRUE, names = FALSE),
        diff_q75 = quantile(auc_diff, probs = 0.75, na.rm = TRUE, names = FALSE),

        n_nonmissing = sum(!is.na(auc)),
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

## Include the zero-minute distribution and leave room for the Ref label.
y_left_lower <- floor(20 * min(0.70, summ$auc_q25, ref_auc_med)) / 20
y_left_upper <- ceiling(20 * max(0.85, summ$auc_q75, ref_auc_med)) / 20
y_breaks_left <- seq(y_left_lower, y_left_upper, by = 0.05)
y_breaks_left <- y_breaks_left[abs(y_breaks_left - ref_auc_med) >
                              0.075 * (y_left_upper - y_left_lower)]

## Tiny pad so boundary ticks do not get dropped.
eps <- 1e-4
y_scale_left <- scale_y_continuous(
    breaks = y_breaks_left,
    limits = c(y_left_lower - eps, y_left_upper + eps),
    labels = scales::number_format(accuracy = 0.01)
)

## Right y-axis centered at 0
max_abs <- max(abs(c(summ$diff_q25, summ$diff_q75, summ$diff_med, 0)), na.rm = TRUE)
max_abs <- if (max_abs > 0) max_abs * 1.03 else 0.01
right_limits <- c(-max_abs, max_abs)
right_breaks <- pretty(right_limits, n = 5)
right_breaks <- right_breaks[abs(right_breaks) <= max_abs]
right_digits <- max(2L, -floor(log10(signif(min(diff(right_breaks)), 8))))

y_scale_right <- scale_y_continuous(
    limits = right_limits,
    breaks = right_breaks,
    labels = scales::number_format(accuracy = 10^(-right_digits), decimal.mark = ".")
)

budget_vlines_layer <- geom_vline(
    xintercept = c(45, 90),
    colour = "grey85",
    linewidth = 0.35
)

## Styling constants
col_med <- "black"
col_0   <- "grey70"

lw_med <- 1.25
lw_0   <- 0.45

ribbon_fill  <- "grey70"
ribbon_alpha <- 0.60

## Left-panel reference hline + "Ref" label LEFT of y-axis (aligned on line)
ref_hline_layer <- geom_hline(
    yintercept = ref_auc_med,
    linewidth = lw_0,
    colour = col_0
)

ref_label_df <- tibble(
    x = x_limits[1],   ## y-axis location
    y = ref_auc_med,
    label = "Ref"
)

ref_hline_label_layer <- geom_text(
    data = ref_label_df,
    mapping = aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 1.15,      ## push LEFT of the y-axis into the margin
    vjust = 0.50,      ## centered ON the hline
    size = 4.5,
    colour = col_0
)

## Left panel: absolute AUC
p_left <- ggplot(step_summ, aes(x = time)) +
    budget_vlines_layer +
    geom_ribbon(
        aes(ymin = auc_q25, ymax = auc_q75),
        fill = ribbon_fill,
        alpha = ribbon_alpha,
        colour = NA
    ) +
    ref_hline_layer +
    ref_hline_label_layer +
    geom_path(
        aes(y = auc_med),
        linewidth = lw_med,
        colour = col_med
    ) +
    x_scale +
    y_scale_left +
    coord_cartesian(clip = "off") +
    labs(
        x = NULL,
        y = "AUC"
    )

## Right panel: AUC difference to reference
p_right <- ggplot(step_summ, aes(x = time)) +
    budget_vlines_layer +
    geom_hline(yintercept = 0, linewidth = lw_0, colour = col_0) +
    geom_ribbon(
        aes(ymin = diff_q25, ymax = diff_q75),
        fill = ribbon_fill,
        alpha = ribbon_alpha,
        colour = NA
    ) +
    geom_path(
        aes(y = diff_med),
        linewidth = lw_med,
        colour = col_med
    ) +
    x_scale +
    y_scale_right +
    labs(
        x = NULL,
        y = "\u0394 AUC vs ref"
    )

## Combine + save
p_two_panel <- p_left + p_right +
    plot_layout(nrow = 1) +
    plot_annotation(
        caption = x_axis_label,
        theme = theme(
            plot.caption = element_text(
                size = 16,
                hjust = 0.5,
                margin = margin(t = 8)
            )
        )
    )

out_path <- file.path(plot_dir, "auc_two_panel_step_median_iqr_tufte_pooled_oof")
save_figure(out_path, p_two_panel, fig_width, fig_height)

p_single <- p_left +
    labs(x = x_axis_label) +
    theme(
        axis.title.x = element_text(margin = margin(t = 10, b = 4)),
        plot.margin = margin(t = 8, r = 12, b = 18, l = 16)
    )

out_path_single <- file.path(plot_dir, "figure1_single_panel_auc_step_median_iqr_pooled_oof")
save_figure(out_path_single, p_single, fig_width_single, fig_height_single)
