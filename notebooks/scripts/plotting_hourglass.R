# Plot definitions only. Source plotting_helper.R and plotting_result_io.R first.

# Observed profiles -----------------------------------------------------------

plot_marker_profile <- function(
    marker,
    lineage = "Ray",
    highlight = col_highlight
) {
    d <- marker$data
    cell_type <- if (lineage == "Ray") "Ray Precursor" else "Fusiform Early Precursor"
    marker_color <- color_palette[[cell_type]]
    ggplot(d, aes(i, mean, group = 1)) +
        annotate(
            "rect",
            xmin = min(marker$middle) - 0.5,
            xmax = max(marker$middle) + 0.5,
            ymin = -Inf,
            ymax = Inf,
            fill = highlight
        ) +
        geom_vline(xintercept = d$i, colour = col_grid, linewidth = 0.3) +
        geom_line(colour = marker_color, linewidth = 0.75) +
        geom_point(colour = marker_color, size = 1.7, stroke = 0) +
        scale_x_continuous(
            breaks = d$i,
            labels = d$x,
            limits = c(0.5, nrow(d) + 0.5),
            expand = c(0, 0)
        ) +
        theme_panel3cm("none") +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
        labs(x = paste(lineage, "pseudotime bins"), y = "Mean log2(CPM)")
}

plot_aligned_similarity <- function(
    paths,
    middle,
    n_bins,
    bin_labels = sprintf("Ray-%02d", seq_len(n_bins)),
    x_label = "Ray pseudotime bin",
    highlight = col_highlight
) {
    d <- do.call(rbind, paths)
    d$metric <- factor(d$metric, levels = names(metric_colors))
    ggplot(d, aes(L1_i, similarity, colour = metric, group = metric)) +
        annotate(
            "rect",
            xmin = min(middle) - 0.5,
            xmax = max(middle) + 0.5,
            ymin = -Inf,
            ymax = Inf,
            fill = highlight
        ) +
        geom_vline(xintercept = seq_len(n_bins), colour = col_grid, linewidth = 0.3) +
        # Preserve path order and all correspondences, including repeated query bins.
        geom_path(linewidth = 0.75) +
        geom_point(size = 1.7, stroke = 0) +
        scale_colour_manual(values = metric_colors, labels = metric_labels, name = NULL) +
        scale_x_continuous(
            breaks = seq_len(n_bins),
            labels = bin_labels,
            limits = c(0.5, n_bins + 0.5),
            expand = c(0, 0)
        ) +
        theme_panel3cm("none") +
        theme(
            axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
            legend.position = if (length(paths) == 1L) "none" else "right"
        ) +
        labs(x = x_label, y = "Transcriptomic similarity")
}

# Ptr n1 experimental layouts -------------------------------------------------

plot_dtw_path <- function(
    similarity,
    aligned,
    metric,
    x_label = "Fusiform reference bin",
    y_label = "Ray query bin",
    low_color = "#F2F2F2",
    tile_border = NA_character_,
    tile_linewidth = 0.15
) {
    # About 1.5x the visible overlay in the supplied 4 PM PPT, not 1.5x
    # the old ggplot parameters. Keep this calibration local to the DTW plot.
    dtw_linewidth <- 0.50
    dtw_pointsize <- 1.10
    # The caller transposes calculate_similarity(pb_L1, pb_L2).
    similarity <- as.matrix(similarity)
    a <- aligned
    stopifnot(max(a$L1_i) <= nrow(similarity), max(a$L2_i) <= ncol(similarity))
    if (any(abs(similarity[cbind(a$L1_i, a$L2_i)] - a$similarity) > 1e-6)) {
        stop("DTW path/matrix mismatch; check matrix orientation")
    }
    d <- expand.grid(
        L1_i = seq_len(nrow(similarity)),
        L2_i = seq_len(ncol(similarity))
    )
    d$similarity <- similarity[cbind(d$L1_i, d$L2_i)]
    xlab <- colnames(similarity)
    ylab <- rownames(similarity)
    if (is.null(xlab)) {
        xlab <- sprintf("FuIP-%02d", seq_len(ncol(similarity)))
    }
    if (is.null(ylab)) {
        ylab <- sprintf("Ray-%02d", seq_len(nrow(similarity)))
    }
    ggplot(d, aes(L2_i, L1_i, fill = similarity)) +
        geom_tile(colour = tile_border, linewidth = tile_linewidth) +
        geom_path(
            data = a,
            aes(L2_i, L1_i),
            inherit.aes = FALSE,
            colour = metric_colors[[metric]],
            linewidth = dtw_linewidth
        ) +
        geom_point(
            data = a,
            aes(L2_i, L1_i),
            inherit.aes = FALSE,
            colour = metric_colors[[metric]],
            size = dtw_pointsize,
            stroke = 0
        ) +
        scale_x_continuous(
            breaks = seq_len(ncol(similarity)),
            labels = xlab,
            limits = c(0.5, ncol(similarity) + 0.5),
            expand = c(0, 0)
        ) +
        scale_y_reverse(
            breaks = seq_len(nrow(similarity)),
            labels = ylab,
            limits = c(nrow(similarity) + 0.5, 0.5),
            expand = c(0, 0)
        ) +
        scale_fill_gradient(low = low_color, high = "black") +
        theme_panel3cm("none") +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
        labs(x = x_label, y = y_label, fill = "Similarity")
}

plot_umap <- function(
    d,
    late = NULL,
    na_color = "#E4E4E4",
    early = "#1C3144",
    middle = NULL
) {
    if (!all(c("x", "y", "cell_label", "pseudotime") %in% names(d))) {
        stop("Invalid umap_data")
    }
    if (is.null(late)) {
        labels <- unique(na.omit(as.character(d$cell_label)))
        if (length(setdiff(labels, names(color_palette)))) {
            stop("Unknown cell label in UMAP")
        }
        p <- ggplot(d, aes(x, y, colour = cell_label)) +
            geom_point(size = 0.25, stroke = 0) +
            scale_colour_manual(values = color_palette, na.value = na_color)
    } else {
        if (!any(is.finite(d$pseudotime))) {
            stop("No inferred pseudotime values")
        }
        d <- d[order(d$pseudotime, na.last = FALSE), , drop = FALSE]
        p <- ggplot(d, aes(x, y, colour = pseudotime)) +
            geom_point(size = 0.25, stroke = 0)
        if (is.null(middle)) {
            p <- p + scale_colour_gradient(
                low = early,
                high = late,
                na.value = na_color
            )
        } else {
            p <- p + scale_colour_gradientn(
                colours = c(early, middle, late),
                values = c(0, 0.5, 1),
                na.value = na_color
            )
        }
    }
    p +
        coord_fixed() +
        theme_void() +
        theme_transparent() +
        theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))
}

plot_bin_composition <- function(comp, states, lineage, reverse_stack = FALSE) {
    d <- as.data.frame(comp)
    if (!all(c("bin", "Freq", "cell_type") %in% names(d))) {
        stop("Expected bin, Freq, cell_type in composition")
    }
    if (any(!is.finite(d$Freq)) || any(d$Freq < 0)) {
        stop("Invalid cell counts")
    }
    if (any(!as.character(d$cell_type[d$Freq > 0]) %in% states)) {
        stop("Unexpected positive-count cell type in ", lineage)
    }
    d <- d[as.character(d$cell_type) %in% states, , drop = FALSE]
    d$bin <- factor(d$bin, levels = sort(unique(as.integer(as.character(d$bin)))))
    if (anyNA(d$bin)) {
        stop("Expected integer bin numbers")
    }
    d$cell_type <- factor(d$cell_type, levels = states)
    ggplot(d, aes(bin, Freq, fill = cell_type)) +
        geom_col(position = position_fill(reverse = reverse_stack), width = 0.92) +
        scale_fill_manual(values = color_palette, drop = FALSE) +
        scale_x_discrete(drop = FALSE, expand = expansion(add = 0.5)) +
        scale_y_continuous(
            labels = scales::label_percent(),
            breaks = seq(0, 1, 0.25),
            expand = c(0, 0)
        ) +
        theme_panel3cm("none") +
        theme(legend.position = "none") +
        labs(x = NULL, y = "Cell composition", title = lineage)
}

# Per-sample statistical plots ------------------------------------------------

stage_long <- function(d) {
    stages <- c("Early", "Middle", "Late")
    data.frame(
        stage = factor(rep(stages, each = nrow(d)), levels = stages),
        similarity = c(d$early, d$middle, d$late)
    )
}

plot_stage_summary <- function(
    observed,
    draws,
    metric,
    type,
    level = 0.90,
    center = mean,
    na.rm = FALSE
) {
    stopifnot(nrow(observed) == 1L, level > 0, level < 1)
    # Calibrated to the stage plots as placed in Figures_20261201_4PM.pptx.
    # Target approximately 1.5x their visible line width and dot diameter.
    # Keep these local: other plot types have different reference sizes.
    stage_linewidth <- 0.28
    stage_pointsize <- 1.2
    d <- stage_long(draws)
    q <- c((1 - level) / 2, (1 + level) / 2)
    s <- do.call(
        rbind,
        lapply(
            split(d$similarity, d$stage),
            function(v) {
                # Inter-species bootstrap summaries omit missing values per stage,
                # as in the original Inter-species-hourglass.Rmd.
                if (na.rm) {
                    v <- v[!is.na(v)]
                    if (!length(v)) {
                        stop("No saved bootstrap values for a developmental stage")
                    }
                }
                data.frame(
                    mean = center(v),
                    low = unname(quantile(v, q[1])),
                    high = unname(quantile(v, q[2]))
                )
            }
        )
    )
    s$stage <- seq_len(nrow(s))
    o <- stage_long(observed)
    o$i <- seq_len(nrow(o))
    draw_col <- if (type == "permutation") col_permutation else col_bootstrap
    ggplot(s, aes(stage, mean)) +
        geom_ribbon(aes(ymin = low, ymax = high), fill = col_grid, colour = NA) +
        geom_line(colour = draw_col, linewidth = stage_linewidth) +
        geom_point(colour = draw_col, size = stage_pointsize, stroke = 0) +
        geom_line(
            data = o,
            aes(i, similarity),
            inherit.aes = FALSE,
            colour = metric_colors[[metric]],
            linewidth = stage_linewidth
        ) +
        geom_point(
            data = o,
            aes(i, similarity),
            inherit.aes = FALSE,
            colour = metric_colors[[metric]],
            size = stage_pointsize,
            stroke = 0
        ) +
        scale_x_continuous(breaks = 1:3, labels = c("Early", "Middle", "Late")) +
        theme_panel3cm("major") +
        # Space outside the fixed 3-cm panel for the long vertical title and
        # the end labels. Do not shrink the panel or the label text to fit.
        theme(plot.margin = margin(14, 12, 10, 4, unit = "pt")) +
        labs(x = "Developmental stage", y = "Mean transcriptomic similarity")
}

plot_h_distribution <- function(draws, observed_H, metric, type, limits, bins = 50) {
    fill <- if (type == "permutation") col_permutation else col_bootstrap
    ggplot(draws, aes(H)) +
        geom_histogram(bins = bins, boundary = 0, fill = fill, colour = NA) +
        geom_vline(
            xintercept = observed_H,
            colour = metric_colors[[metric]],
            linewidth = lw_line
        ) +
        coord_cartesian(xlim = limits, expand = FALSE) +
        scale_x_continuous(breaks = scales::breaks_pretty(n = 4)) +
        theme_panel3cm("major") +
        # Endpoint tick labels extend beyond the panel when expansion is zero.
        theme(plot.margin = margin(4, 12, 4, 4, unit = "pt")) +
        labs(x = "Hourglass score (H)", y = "Replicates")
}

plot_h_interval <- function(observed_H, interval, metric, limits) {
    d <- data.frame(
        observed_H = observed_H,
        lower = interval[1],
        upper = interval[2],
        y = 1
    )
    ggplot(d, aes(observed_H, y)) +
        geom_segment(
            aes(x = lower, xend = upper, yend = y),
            colour = col_bootstrap,
            linewidth = lw_line,
            lineend = "round"
        ) +
        geom_point(colour = metric_colors[[metric]], size = sz_point) +
        coord_cartesian(xlim = limits, ylim = c(0.6, 1.4), expand = FALSE) +
        scale_x_continuous(breaks = scales::breaks_pretty(n = 4)) +
        theme_panel3cm("major") +
        theme(
            axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),
            panel.grid.major.y = element_blank(),
            axis.title.y = element_blank(),
            plot.margin = margin(4, 12, 4, 4, unit = "pt")
        ) +
        labs(x = "Hourglass score (H)", y = NULL)
}

# Pooled species-level panels -------------------------------------------------

pooled_theme <- function() {
    theme_classic(base_size = 6) +
        theme_transparent() +
        theme(
            axis.text = element_text(colour = "black", size = 5.5),
            axis.title = element_blank(),
            axis.ticks.length = grid::unit(0.65, "mm"),
            axis.line = element_line(linewidth = 0.25),
            axis.ticks = element_line(linewidth = 0.25),
            # Reserve room for the endpoint tick label, not just its tick mark.
            plot.margin = margin(1.5, 6, 1.5, 1.5),
            panel.grid.major.x = element_blank(),
            panel.grid.minor = element_blank()
        )
}

pooled_h_scale <- function(limits) {
    step <- max(0.1, ceiling(diff(limits) / 7 * 10) / 10)
    breaks <- seq(
        ceiling((limits[1] - 1e-8) / step) * step,
        limits[2] + 1e-8,
        by = step
    )
    # seq() can put 0.3 just above the upper limit, causing scale censoring.
    # Keep the exact endpoints and round only the display tick positions.
    breaks <- sort(unique(c(limits, round(breaks, digits = 10))))
    breaks <- breaks[breaks >= limits[1] & breaks <= limits[2]]
    scale_x_continuous(
        limits = limits,
        breaks = breaks,
        labels = scales::label_number(accuracy = 0.1),
        expand = c(0, 0)
    )
}

pooled_metric_scale <- function(lev) {
    scale_y_continuous(
        breaks = 1:2,
        labels = metric_labels[lev],
        limits = c(0.5, 2.5),
        expand = c(0, 0)
    )
}

plot_pooled_permutation <- function(draws, summary, limits) {
    # KDE of existing species-mean null draws; no replicate pairing or sampling.
    lev <- c("pearson", "spearman")
    density_data <- do.call(
        rbind,
        lapply(
            lev,
            function(m) {
                v <- draws$H[draws$metric == m]
                if (length(v) < 2L || length(unique(v)) < 2L) {
                    stop("Need non-degenerate saved permutation distribution for ", m)
                }
                fit <- stats::density(v, from = limits[1], to = limits[2], n = 512)
                data.frame(
                    H = fit$x,
                    y = fit$y / max(fit$y) * 0.65,
                    row = match(m, lev),
                    metric = m
                )
            }
        )
    )
    summary$row <- match(summary$metric, lev)
    summary$p_annotation <- sprintf("P = %.3g", summary$p_value)
    ggplot(density_data, aes(H, group = metric)) +
        geom_ribbon(
            aes(ymin = row - 0.35, ymax = row - 0.35 + y),
            fill = col_permutation
        ) +
        geom_segment(
            data = summary,
            aes(
                x = observed_mean_H,
                xend = observed_mean_H,
                y = row - 0.39,
                yend = row + 0.39,
                colour = metric
            ),
            inherit.aes = FALSE,
            linewidth = lw_line
        ) +
        geom_text(
            data = summary,
            aes(
                x = limits[2] - 0.02 * diff(limits),
                y = row + 0.10,
                label = p_annotation
            ),
            inherit.aes = FALSE,
            hjust = 1,
            size = 2,
            colour = "black"
        ) +
        scale_colour_manual(values = metric_colors, guide = "none") +
        pooled_h_scale(limits) +
        pooled_metric_scale(lev) +
        pooled_theme()
}

plot_pooled_bootstrap <- function(summary, limits) {
    lev <- c("pearson", "spearman")
    summary$row <- match(summary$metric, lev)
    ggplot(summary, aes(observed_mean_H, row)) +
        geom_segment(
            aes(x = lower, xend = upper, yend = row),
            colour = col_bootstrap,
            linewidth = 1.5,
            lineend = "round"
        ) +
        geom_point(aes(colour = metric), size = sz_point) +
        scale_colour_manual(values = metric_colors, guide = "none") +
        pooled_h_scale(limits) +
        pooled_metric_scale(lev) +
        pooled_theme()
}
