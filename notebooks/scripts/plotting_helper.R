library(ggplot2)
library(patchwork)

source("notebooks/scripts/plotting_io.R")

# Shared manuscript palette.
color_palette <- c(
    "Fiber" = "#FF0000",
    "Vessel" = "#1F77B4",
    "Fusiform Early Precursor" = "#61C9A8",
    "Fusiform Organizer" = "#6362A7",
    "Ray Organizer" = "#E28413",
    "Ray Precursor" = "#F3EC5B",
    "Fusiform Intermediate Precursor" = "#7A4A33",
    "Ray" = "#FF8F8F",
    "Tracheid" = "#55A3FF"
)
fusiform_lineage <- c(
    "Fusiform Organizer",
    "Fusiform Early Precursor",
    "Fusiform Intermediate Precursor",
    "Vessel",
    "Fiber",
    "Tracheid"
)
ray_lineage <- c("Ray Organizer", "Ray Precursor", "Ray")
metric_colors <- c(spearman = "#00E8FC", pearson = "#A5D8FF")
metric_labels <- c(spearman = "Spearman", pearson = "Pearson")
col_highlight <- "#FCFAD6"
col_grid <- "#E4E4E4"
col_permutation <- "#8E9B90"
col_bootstrap <- "#388697"
lw_line <- 0.5 * 1.5
sz_point <- 1.5 * 1.5

ptr_samples <- c("ptr_tenx_batch1", "ptr_tenx_batch2", paste0("ptr_tenx_tsv", 1:5))
sample_names <- c(
    setNames(paste0("Ptr", 1:7), ptr_samples),
    egr_nextseq_batch1 = "Egr1",
    egr_nextseq_batch2 = "Egr2",
    egr_tenx_batch1 = "Egr3",
    lch_tenx_batch1 = "Lch1"
)

name_mapping_ptr_only <- function(name) {
    unname(setNames(as.character(1:7), ptr_samples)[name])
}

name_mapping <- function(name) {
    ans <- unname(sample_names[name])
    ans[is.na(ans)] <- name[is.na(ans)]
    ans
}

# Plot themes -----------------------------------------------------------------

theme_transparent <- function() {
    theme(
        plot.background = element_rect(fill = NA, colour = NA),
        panel.background = element_rect(fill = NA, colour = NA),
        legend.background = element_rect(fill = NA, colour = NA),
        legend.box.background = element_rect(fill = NA, colour = NA),
        legend.key = element_rect(fill = NA, colour = NA)
    )
}

theme_panel3cm <- function(grid = c("vertical", "major", "none")) {
    grid <- match.arg(grid)
    major_x <- if (grid == "none") element_blank() else {
        element_line(colour = col_grid, linewidth = 0.3)
    }
    major_y <- if (grid == "major") {
        element_line(colour = col_grid, linewidth = 0.3)
    } else {
        element_blank()
    }
    theme_bw(base_size = 8) +
        theme_transparent() +
        theme(
            panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4),
            panel.grid.major.x = major_x,
            panel.grid.major.y = major_y,
            panel.grid.minor = element_blank(),
            axis.text = element_text(colour = "black", size = 7),
            axis.title = element_text(size = 8),
            axis.ticks = element_line(colour = "black", linewidth = 0.3),
            axis.ticks.length = grid::unit(1.1, "mm"),
            plot.margin = margin(3, 3, 3, 3),
            legend.key.size = grid::unit(3, "mm"),
            legend.text = element_text(size = 7)
        )
}

# SVG export ------------------------------------------------------------------

open_svg <- function(filename, width, height) {
    if (requireNamespace("svglite", quietly = TRUE)) {
        svglite::svglite(filename, width = width, height = height, bg = "transparent")
    } else {
        grDevices::svg(filename, width = width, height = height, bg = "transparent")
    }
}

# Width and height are INCHES, as in the original helper.
save_svg <- function(filename, p, width, height) {
    assert_plot_output(filename)
    make_plot_dir(dirname(filename))
    open_svg(filename, width, height)
    on.exit(grDevices::dev.off(), add = TRUE)
    if (inherits(p, c("grob", "gtable", "gTree"))) {
        grid::grid.draw(p)
    } else {
        print(p)
    }
    invisible(filename)
}

save_svg_cm <- function(filename, p, width, height) {
    save_svg(filename, p, width / 2.54, height / 2.54)
}

# Set the actual data panel (not the entire SVG) dimensions in centimeters.
# This supports one panel or a vertically stacked, single-column facet.
fix_square <- function(p, size, include_strips = FALSE, height = size) {
    g <- ggplotGrob(p + theme_transparent())
    panel <- g$layout[grepl("^panel($|-)", g$layout$name), , drop = FALSE]
    if (
        !nrow(panel) || length(unique(panel$l)) != 1L ||
        any(panel$l != panel$r) || any(panel$t != panel$b)
    ) {
        stop("fix_square expects one panel or vertically stacked panels")
    }
    # The inter-species composition mockup includes the left facet strips
    # in the requested width, but leaves the numeric y-axis outside it.
    panel_col <- unique(panel$l)
    side_cols <- integer()
    if (include_strips) {
        left <- g$layout$l[grepl("^strip-l", g$layout$name)]
        right <- g$layout$r[grepl("^strip-r", g$layout$name)]
        side_cols <- setdiff(
            seq.int(min(c(panel_col, left)), max(c(panel_col, right))),
            panel_col
        )
    }
    side_width <- if (length(side_cols)) {
        grid::convertWidth(sum(g$widths[side_cols]), "cm", valueOnly = TRUE)
    } else {
        0
    }
    if (side_width >= size) {
        stop("Facet strips and spacing exceed requested panel width")
    }
    g$widths[panel_col] <- grid::unit(size - side_width, "cm")
    panel_rows <- sort(unique(panel$t))
    top <- min(panel_rows)
    if (include_strips) {
        strip_rows <- g$layout$t[grepl("^strip-t", g$layout$name)]
        if (length(strip_rows)) {
            top <- min(c(top, strip_rows))
        }
    }
    other_rows <- setdiff(seq.int(top, max(panel_rows)), panel_rows)
    fixed <- if (length(other_rows)) {
        grid::convertHeight(sum(g$heights[other_rows]), "cm", valueOnly = TRUE)
    } else {
        0
    }
    if (fixed >= height) {
        stop("Facet strips and spacing exceed requested panel height")
    }
    g$heights[panel_rows] <- grid::unit(
        rep((height - fixed) / length(panel_rows), length(panel_rows)),
        "cm"
    )
    g$respect <- FALSE
    g
}

save_panel_svg <- function(
    filename,
    p,
    size = 3,
    include_strips = FALSE,
    height = size
) {
    assert_plot_output(filename)
    tmp <- tempfile(fileext = ".svg")
    open_svg(tmp, 6, 6)
    on.exit(unlink(tmp), add = TRUE)
    dims <- tryCatch(
        {
            g <- fix_square(p, size, include_strips = include_strips, height = height)
            c(
                grid::convertWidth(sum(g$widths), "inches", valueOnly = TRUE),
                grid::convertHeight(sum(g$heights), "inches", valueOnly = TRUE)
            )
        },
        finally = grDevices::dev.off()
    )
    if (any(!is.finite(dims)) || any(dims < c(size, height) / 2.54 - 1e-6)) {
        stop("Panel measurement failed")
    }
    save_svg(filename, g, dims[1], dims[2])
}

# Stack the bootstrap histogram and its interval without stretching either
# panel. The gtables provide a shared x position and have no patchwork-level
# background. Only the outer SVG canvas grows to accommodate axes and margins.
save_bootstrap_pair_svg <- function(
    filename,
    histogram,
    interval,
    panel_size = 3,
    interval_height = 0.8
) {
    assert_plot_output(filename)
    stopifnot(
        is.finite(panel_size),
        panel_size > 0,
        is.finite(interval_height),
        interval_height > 0
    )
    tmp <- tempfile(fileext = ".svg")
    open_svg(tmp, 6, 6)
    on.exit(unlink(tmp), add = TRUE)
    dims <- tryCatch(
        {
            top <- fix_square(
                histogram + theme(
                    axis.text.x = element_blank(),
                    axis.ticks.x = element_blank(),
                    axis.title.x = element_blank()
                ),
                panel_size
            )
            bottom <- fix_square(interval, panel_size)
            top_panel <- top$layout[top$layout$name == "panel", , drop = FALSE]
            bottom_panel <- bottom$layout[bottom$layout$name == "panel", , drop = FALSE]
            if (
                nrow(top_panel) != 1L || nrow(bottom_panel) != 1L ||
                length(top$widths) != length(bottom$widths) ||
                top_panel$l != bottom_panel$l || top_panel$r != bottom_panel$r
            ) {
                stop("Bootstrap pair requires two single panels with matching columns")
            }
            bottom$heights[bottom_panel$t] <- grid::unit(interval_height, "cm")
            # Column-wise maximum widths align both panels, including the wider
            # histogram y axis; the common data-panel width remains panel_size.
            g <- rbind(top, bottom, size = "max")
            panels <- g$layout[g$layout$name == "panel", , drop = FALSE]
            panels <- panels[order(panels$t), , drop = FALSE]
            widths <- grid::convertWidth(g$widths[panels$l], "cm", valueOnly = TRUE)
            heights <- grid::convertHeight(g$heights[panels$t], "cm", valueOnly = TRUE)
            if (
                nrow(panels) != 2L || any(abs(widths - panel_size) > 1e-6) ||
                any(abs(heights - c(panel_size, interval_height)) > 1e-6)
            ) {
                stop("Bootstrap pair panel dimensions changed during assembly")
            }
            c(
                grid::convertWidth(sum(g$widths), "inches", valueOnly = TRUE),
                grid::convertHeight(sum(g$heights), "inches", valueOnly = TRUE)
            )
        },
        finally = grDevices::dev.off()
    )
    if (any(!is.finite(dims)) || any(dims <= 0)) {
        stop("Bootstrap pair measurement failed")
    }
    save_svg(filename, g, dims[1], dims[2])
    invisible(g)
}

shared_h_limits <- function(values) {
    if (!length(values) || any(!is.finite(values))) {
        stop("Non-finite or missing H values")
    }
    c(
        min(-0.3, floor((min(values) + 1e-10) * 10) / 10),
        max(0.3, ceiling((max(values) - 1e-10) * 10) / 10)
    )
}
