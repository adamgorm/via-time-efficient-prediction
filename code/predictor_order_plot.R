## Figure 2 and eFigure 1. Draw the plot and its two columns on the same
## row coordinates, using the unrounded selection frequencies from the CSV.
save_predictor_order <- function(dat, fig_dir) {
    if (!capabilities("cairo")) stop("Cairo graphics are required for PDF and SVG export.")
    required <- c("variable", "q25", "q50", "q75", "p_le_45", "p_le_90", "n")
    stopifnot(all(required %in% names(dat)), nrow(dat) == 38L,
              all(is.finite(as.matrix(dat[required[-1]]))),
              !anyNA(dat$variable), !anyDuplicated(dat$variable),
              all(nzchar(dat$variable)), length(unique(dat$n)) == 1L,
              all(0 <= dat$q25 & dat$q25 <= dat$q50 & dat$q50 <= dat$q75),
              all(dat$q75 <= 362), all(0 <= dat$p_le_45 & dat$p_le_45 <= dat$p_le_90),
              all(dat$p_le_90 <= 1))
    n <- dat$n[1]
    stopifnot(n > 0, n == round(n))

    ## Recover the integer numerators, allowing only CSV floating-point error.
    counts <- function(p) {
        k <- round(n * p)
        stopifnot(all(abs(n * p - k) < 1e-7))
        k
    }
    dat <- dat[order(dat$q50), ]
    dat$label <- publication_test_label(dat$variable)
    dat$n45 <- counts(dat$p_le_45)
    dat$n90 <- counts(dat$p_le_90)
    stopifnot(!anyDuplicated(dat$label))
    main <- dat[dat$q25 <= 90, ]
    stopifnot(nrow(main) > 0L)
    if (!dir.exists(fig_dir)) stopifnot(dir.create(fig_dir, recursive = TRUE))

    export <- function(rows, tag, height) {
        path <- file.path(fig_dir, paste0("variable_time_when_added_iqr_", tag))
        render <- function(device, ext, ...) {
            device(paste0(path, ext), width = 9.6, height = height, ...)
            on.exit(grDevices::dev.off())
            draw_predictor_order(rows, tag == "MAIN_q25le90")
        }
        render(grDevices::cairo_pdf, ".pdf")
        render(grDevices::svg, ".svg", bg = "white")
        render(ragg::agg_png, ".png", units = "in", res = 600, bg = "white")
    }
    export(main, "MAIN_q25le90", max(3.9, 2.1 + 0.21 * nrow(main)))
    export(dat, "SUPP_full", 2.3 + 0.25 * nrow(dat))
}

draw_predictor_order <- function(dat, main) {
    ## Use points from the top left so labels, lines and dots align in all formats.
    grid::grid.newpage()
    size <- grDevices::dev.size("in") * 72
    width <- size[1]
    height <- size[2]
    grid::pushViewport(grid::viewport(xscale = c(0, width), yscale = c(height, 0),
        gp = grid::gpar(fontfamily = "Liberation Sans", fontsize = 14)))
    on.exit(grid::popViewport())

    text_at <- function(x, y, label, size = 14, align = "centre", bold = FALSE,
                        colour = "grey10") {
        grid::grid.text(label, x, y, just = c(align, "centre"), default.units = "native",
            gp = grid::gpar(fontsize = size, col = colour, fontface = if (bold) 2 else 1))
    }
    lines_at <- function(x, y, xend, yend, colour = "grey25", lwd = 1.55) {
        grid::grid.segments(x, y, xend, yend, default.units = "native",
            gp = grid::gpar(col = colour, lwd = lwd, lineend = "butt"))
    }

    ## Keep room for long test names and a fixed width for the frequency columns.
    name_width <- max(grid::convertWidth(grid::stringWidth(dat$label), "bigpts", TRUE))
    left <- max(if (main) 248 else 281, name_width + 19)
    right <- width - 160
    top <- 10
    bottom <- height - 79
    first <- top + max(31, (bottom - top) * 0.10 / 1.12)
    last <- bottom - max(10, (bottom - top) * 0.02 / 1.12)
    y <- seq(first, last, length.out = nrow(dat))

    ## Leave the original gap between the last time tick and the counts.
    if (main) {
        limit <- max(150, ceiling(max(dat$q75) * 1.05 / 50) * 50)
        ticks <- c(0, 45, 90, seq(150, limit, 50))
        guides <- c(45, 90)
        span <- (limit + 80) * 1.01
    } else {
        ticks <- c(0, 45, 90, 150, 250, 362)
        guides <- c(45, 90, 362)
        span <- (362 * 1.02 + 175) * 1.01
    }
    x <- function(minutes) left + minutes * (right - left) / span
    lines_at(x(guides), top, x(guides), bottom, "grey65", 1.42)
    lines_at(left, top, left, bottom)
    lines_at(left, bottom, right, bottom)
    lines_at(x(ticks), bottom, x(ticks), bottom + 4.5)
    text_at(x(ticks), bottom + 14, ticks, 15)
    text_at((left + right) / 2, height - 40, "Cumulative testing time when test added [min]", 16)

    text_at(left - 11, y, dat$label, align = "right")
    lines_at(x(dat$q25), y, x(dat$q75), y, "grey35", 2.7)
    grid::grid.circle(x(dat$q50), y, r = grid::unit(3.55, "bigpts"),
        default.units = "native", gp = grid::gpar(col = NA, fill = "grey10"))

    n <- dat$n[1]
    column <- function(cx, minutes, k) {
        text_at(cx, first - 16, paste0("≤", minutes, " min"), 13.4, bold = TRUE, colour = "grey25")
        text_at(cx + 12, y, k, align = "right", bold = TRUE)
    }
    text_at(width - 94, first - 32, paste("No. out of", n, "folds"), 13.4,
            bold = TRUE, colour = "grey25")
    column(width - 154, 45, dat$n45)
    column(width - 54, 90, dat$n90)
    text_at((left + right) / 2, height - 17,
            "The right columns show how often each measure was included within each time budget.",
            12, colour = "grey20")
}
