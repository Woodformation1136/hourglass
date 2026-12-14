# Run from the project root: Rscript notebooks/Plotting/inspect_plot_inputs.R
# Base R only. Print CSV headers and replicate labels, never modify files.
base <- "outputs/Hourglass/Intra-species-hourglass/ptr_tenx_batch1/spearman"
paths <- c(
    file.path(base, "ptr_tenx_batch1-spearman-key_data.csv"),
    file.path(base, "ptr_tenx_batch1-spearman-key_summary.csv"),
    "outputs/Hourglass-intra/Intra-species-hourglass/summary.csv",
    "outputs/Hourglass-intra/Intra-species-hourglass/joint_null.csv",
    "outputs/Hourglass-Qi/summary.csv",
    "outputs/Hourglass-Qi/joint_null.csv",
    "outputs/Hourglass-intra/Intra-species-hourglass/species_metric_effects.csv",
    "outputs/Hourglass-Qi/qi_metric_effects.csv"
)
for (path in paths) {
    cat("\n", path, "\n", sep = "")
    if (!file.exists(path)) {
        cat("  MISSING\n")
        next
    }
    x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
    cat("  Rows: ", nrow(x), "\n", sep = "")
    cat("  Headers: ", paste(names(x), collapse = ", "), "\n", sep = "")
    for (
        column in intersect(
            c(
                "analysis_id",
                "condition",
                "species",
                "metric",
                "comparison",
                "data_type",
                "ci_scope"
            ),
            names(x)
        )
    ) {
        values <- unique(x[[column]])
        cat(
            "  ",
            column,
            ": ",
            paste(head(values, 12), collapse = ", "),
            if (length(values) > 12) " ..." else "",
            "\n",
            sep = ""
        )
    }
    print(head(x, 3))
}
