# Recheck the existing observed-only caches against the original key_data CSVs.
# Run from the project root. No Seurat preprocessing, DTW, permutation,
# bootstrapping, pooling, or modification of the existing cache is performed.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) {
  stop(paste(
    "Usage: Rscript validate_plotting_observed.R SAMPLE CACHE",
    "KEY_SPEARMAN KEY_PEARSON SCORE_PARAMS_JSON OUTPUT_CSV"
  ))
}

source("notebooks/scripts/plotting_io.R")
source("notebooks/scripts/plotting_result_io.R")

sample_id <- args[1]
cache <- read_plot_cache(args[2], sample_id)
key_paths <- c(spearman = args[3], pearson = args[4])
params <- jsonlite::fromJSON(args[5], simplifyVector = TRUE)
output <- args[6]
columns <- params$score_columns
if (is.null(columns)) {
  columns <- list(kind = "data_type")
}
labels <- params$score_labels
if (is.null(labels)) {
  labels <- list()
}
comparison <- params$comparison
if (is.null(comparison)) {
  comparison <- "FuIP-Ray"
}
tolerance <- cache$params$observed_tolerance
if (is.null(tolerance)) {
  tolerance <- 1e-6
}
stopifnot(length(tolerance) == 1L, is.finite(tolerance), tolerance >= 0)

# Four fields are compared, not only H. Missing or malformed source data is
# recorded as unverified; disagreement is recorded as mismatch. The validation
# does not gate figure production, but neither status is a scientific pass.
validate_metric <- function(metric, path) {
  observed <- score_table(
    need_object(cache$alignments[[metric]], "scores_observed"),
    comparison = comparison
  )
  stopifnot(nrow(observed) == 1L)
  fields <- c("H", "early", "middle", "late")
  reconstructed <- unlist(observed[fields], use.names = FALSE)
  saved <- tryCatch(
    read_sample_scores(
      path = path,
      kinds = "observed",
      comparison = comparison,
      require_stages = TRUE,
      columns = columns,
      labels = labels
    )$observed,
    error = function(e) e
  )

  if (inherits(saved, "error")) {
    reference <- rep(NA_real_, length(fields))
    status <- "unverified"
    detail <- conditionMessage(saved)
  } else {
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
  lapply(names(key_paths), function(metric) {
    validate_metric(metric, key_paths[[metric]])
  })
)
write_plot_csv(report, output)
print(report)
