# Recheck the existing observed-only caches against the original key_data CSVs.
# Run from the project root. No Seurat preprocessing, DTW, permutation,
# bootstrapping, pooling, or modification of the existing cache is performed.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
    stop(
        paste(
            "Usage: Rscript validate_plotting_observed.R SAMPLE CACHE",
            "KEY_SPEARMAN KEY_PEARSON OUTPUT_CSV"
        )
    )
}

source("notebooks/scripts/plotting_io.R")
source("notebooks/scripts/plotting_result_io.R")

sample_id <- args[1]
cache <- read_plot_cache(args[2], sample_id)
key_paths <- c(spearman = args[3], pearson = args[4])
output <- args[5]
tolerance <- cache$params$observed_tolerance
stopifnot(length(tolerance) == 1L, is.finite(tolerance), tolerance >= 0)

# Compare the exact version-2 cache fields with the original CSV fields.
# A malformed or missing CSV is an error, not an unverified fallback.
validate_metric <- function(metric, path) {
    observed <- validate_score_table(
        need_object(cache$alignments[[metric]], "scores_observed")
    )
    stopifnot(nrow(observed) == 1L)
    saved <- read_sample_scores(
        path = path,
        sample_id = sample_id,
        metric = metric,
        kinds = "observed"
    )$observed
    fields <- c("H", "early", "middle", "late")
    reconstructed <- unlist(observed[fields], use.names = FALSE)
    reference <- unlist(saved[fields], use.names = FALSE)
    status <- if (all(abs(reconstructed - reference) <= tolerance)) {
        "matched"
    } else {
        "mismatch"
    }
    detail <- if (status == "matched") {
        "H and all three stage means match"
    } else {
        "At least one observed field differs from the original saved result"
    }

    if (status != "matched") {
        warning(sample_id, "/", metric, ": ", status, "; ", detail)
    }

    data.frame(
        sample = sample_id,
        metric = metric,
        field = fields,
        reconstructed = reconstructed,
        saved = reference,
        difference = reconstructed - reference,
        tolerance = tolerance,
        status = status,
        detail = detail,
        source = path,
        stringsAsFactors = FALSE
    )
}

report <- do.call(
    rbind,
    lapply(
        names(key_paths),
        function(metric) {
            validate_metric(metric, key_paths[[metric]])
        }
    )
)
write_plot_csv(report, output)
print(report)
