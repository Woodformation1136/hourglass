# Render only explicitly allowed plotting notebooks, to the plotting tree.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript render_plotting.R NOTEBOOK OUTPUT_DIR PARAMS_JSON")
}
source("notebooks/scripts/plotting_io.R")

allowed <- c(
    "notebooks/Plotting.Rmd",
    "notebooks/Plotting/prepare_observed_plotting.Rmd",
    "notebooks/Plotting/plotting_Intra-species-hourglass.Rmd",
    "notebooks/Plotting/plotting_Species-hourglass.Rmd",
    "notebooks/Plotting/prepare_inter_species_plotting.Rmd",
    "notebooks/Plotting/plotting_Inter-species-hourglass.Rmd",
    "notebooks/Plotting/plotting_Pooled-hourglass.Rmd",
    "notebooks/Plotting/plotting_UMAP_dec7.Rmd"
)
if (!args[1] %in% allowed) {
    stop("Only plotting notebooks may be rendered by this driver")
}
params <- jsonlite::fromJSON(args[3], simplifyVector = TRUE)
if (!is.list(params) || (length(params) && is.null(names(params)))) {
    stop("Expected named JSON parameters")
}
make_plot_dir(args[2])
out <- normalizePath(args[2], mustWork = TRUE)

# A user-provided parameter cannot override the guarded output directory.
if (args[1] == "notebooks/Plotting.Rmd") {
    if (basename(out) != "Ptr_marker_gene") {
        stop("Expected marker output directory to end in Ptr_marker_gene")
    }
    params$output_dir <- dirname(out)
} else {
    params$path_output <- out
}
intermediates <- file.path(out, "rmd_intermediate")
make_plot_dir(intermediates)
assert_plot_output(file.path(out, "plotting.html"))
rmarkdown::render(
    input = args[1],
    output_dir = out,
    output_file = "plotting.html",
    intermediates_dir = intermediates,
    knit_root_dir = getwd(),
    clean = TRUE,
    envir = new.env(parent = globalenv()),
    params = params
)
