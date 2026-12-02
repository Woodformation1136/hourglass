# Read-only adapters for the saved CSVs and plotting-only observed cache.
# Never load the main-analysis .rdata: those files contain functions only.

read_plot_cache <- function(path, sample_id) {
  if (!file.exists(path) || dir.exists(path)) {
    stop("Missing observed plotting cache: ", path)
  }
  x <- readRDS(path)
  if (!identical(x$params$sample_id, sample_id)) {
    stop("Sample mismatch in observed cache: ", path)
  }
  if (!identical(x$cache_version, 2L)) {
    stop("Rebuild the observed cache with prepare_observed_plotting.Rmd")
  }
  x
}

need_object <- function(x, name) {
  if (is.null(x[[name]])) {
    stop("Missing plotting object: ", name)
  }
  x[[name]]
}

get_aligned_path <- function(x, metric) {
  a <- need_object(x, "aligned_L1")$path
  required <- c("L1_i", "L2_i", "similarity")
  if (!is.data.frame(a) || !all(required %in% names(a))) {
    stop("Expected aligned_L1$path with L1_i, L2_i, similarity")
  }
  if (any(!is.finite(a$L1_i)) || any(!is.finite(a$L2_i)) ||
      any(!is.finite(a$similarity)) ||
      any(a$L1_i < 1 | a$L1_i != floor(a$L1_i)) ||
      any(a$L2_i < 1 | a$L2_i != floor(a$L2_i)) ||
      any(diff(a$L1_i) < 0) || any(diff(a$L2_i) < 0)) {
    stop("Invalid DTW path for ", metric)
  }
  a$metric <- metric
  a
}

get_stage_bins <- function(x, n_bins) {
  m <- need_object(x, "modules")
  stages <- c("early", "middle", "late")
  if (!all(stages %in% names(m))) {
    stop("Missing stage modules")
  }
  m <- lapply(m[stages], as.integer)
  if (any(lengths(m) == 0L) ||
      !identical(unlist(m, use.names = FALSE), seq_len(n_bins))) {
    stop("Stage modules must partition query bins in developmental order")
  }
  m
}

# Column aliases are intentionally explicit; do not select an arbitrary column
# if several match. Set an override to the exact header in that situation.
normalize_header <- function(x) {
  gsub("[^a-z0-9]", "", tolower(x))
}

resolve_column <- function(x, aliases, field, override = NULL,
                           required = TRUE) {
  if (!is.null(override)) {
    found <- intersect(names(x), override)
  } else {
    found <- names(x)[normalize_header(names(x)) %in%
                        normalize_header(aliases)]
  }
  if (!length(found) && !required && is.null(override)) {
    return(NULL)
  }
  if (length(found) != 1L) {
    stop(
      "Expected one column for '", field, "'; matched: ",
      paste(found, collapse = ", "),
      ". Available columns: ", paste(names(x), collapse = ", "),
      ". Set an explicit column mapping if necessary."
    )
  }
  found
}

get_column <- function(x, aliases, field, mapping = list(),
                       required = TRUE, numeric = FALSE) {
  col <- resolve_column(x, aliases, field, mapping[[field]], required)
  if (is.null(col)) {
    return(NULL)
  }
  y <- x[[col]]
  if (numeric && (!is.numeric(y) || any(!is.finite(y)))) {
    stop("Non-finite or non-numeric values in column: ", col)
  }
  y
}

select_comparison <- function(x, comparison = "FuIP-Ray") {
  if ("comparison" %in% names(x)) {
    x <- x[!is.na(x$comparison) & x$comparison == comparison, , drop = FALSE]
  }
  if (!nrow(x)) {
    stop("No rows for comparison: ", comparison)
  }
  x
}

score_aliases <- list(
  H = c("H", "hourglass_score"),
  early = c("E", "early", "mean_E", "mean_early", "early_mean"),
  middle = c("M", "middle", "mean_M", "mean_middle", "middle_mean"),
  late = c("L", "late", "mean_L", "mean_late", "late_mean")
)

score_table <- function(x, comparison = "FuIP-Ray", require_stages = TRUE,
                        columns = list()) {
  if (is.matrix(x)) {
    x <- as.data.frame(x)
  }
  if (!is.data.frame(x)) {
    stop("Expected a data.frame/matrix of saved scores")
  }
  x <- select_comparison(x, comparison)
  fields <- if (require_stages) names(score_aliases) else "H"
  out <- as.data.frame(lapply(fields, function(field) {
    get_column(x, score_aliases[[field]], field, columns, numeric = TRUE)
  }))
  names(out) <- fields
  if (require_stages) {
    expected <- pmin(out$middle - out$early, out$middle - out$late)
    if (any(abs(out$H - expected) > 1e-6)) {
      stop("Saved H is inconsistent with the supplied stage means")
    }
  }
  out
}

# The source notebook uses permutation = "Observed". Other row-label formats
# are not known until the actual key_data.csv is inspected. Recognize explicit
# words (including numbered labels), or supply an exact label-to-kind mapping.
classify_replicates <- function(values, labels = list()) {
  raw <- trimws(as.character(values))
  v <- tolower(raw)
  kind <- rep(NA_character_, length(v))
  kind[!is.na(v) & v %in% c("observed", "obs")] <- "observed"
  kind[!is.na(v) & grepl("^(permutation|permuted|perm|null)([ _.-]*[0-9]+)?$", v)] <-
    "permutation"
  kind[!is.na(v) & grepl("^(bootstrap|bootstrapped|boot|sampling)([ _.-]*[0-9]+)?$", v)] <-
    "bootstrap"
  for (group in names(labels)) {
    if (!group %in% c("observed", "permutation", "bootstrap")) {
      stop("Unknown replicate type in label mapping: ", group)
    }
    kind[!is.na(raw) & raw %in% as.character(labels[[group]])] <- group
  }
  kind
}

get_replicate_type <- function(x, columns, required = TRUE) {
  if (!is.null(columns$kind)) {
    return(get_column(x, character(), "kind", columns, required = required))
  }
  # Prefer a dedicated type field over a column that might hold replicate IDs.
  type <- get_column(
    x,
    c("type", "kind", "resampling", "replicate_type", "resample_type",
      "test_type", "draw_type", "resample_kind"),
    "kind",
    required = FALSE
  )
  if (!is.null(type)) {
    return(type)
  }
  get_column(x, c("permutation", "method"), "kind", required = required)
}

read_sample_scores <- function(path, kinds = c("observed", "permutation", "bootstrap"),
                               comparison = "FuIP-Ray", require_stages = TRUE,
                               columns = list(), labels = list()) {
  x <- select_comparison(read_required_csv(path), comparison)
  type <- get_replicate_type(x, columns)
  kind <- classify_replicates(type, labels)
  if (anyNA(kind) && any(kinds != "observed")) {
    stop(
      "Unrecognized replicate labels in ", path, ": ",
      paste(head(unique(type[is.na(kind)]), 15), collapse = ", "),
      ". Configure score_columns$kind and/or score_labels."
    )
  }
  result <- setNames(lapply(kinds, function(k) {
    selected <- x[!is.na(kind) & kind == k, , drop = FALSE]
    if (!nrow(selected)) {
      stop("No saved ", k, " rows in ", path)
    }
    score_table(selected, comparison, require_stages, columns)
  }), kinds)
  if ("observed" %in% kinds && nrow(result$observed) != 1L) {
    stop("Expected exactly one observed row in ", path)
  }
  result
}

# A pre-separated file can be used when key_data contains no type column or
# when bootstrap results were exported separately. It must contain ONLY that
# kind of replicate; if a recognizable type column exists, verify it.
read_separate_scores <- function(path, kind, comparison, require_stages,
                                 columns = list(), labels = list()) {
  x <- select_comparison(read_required_csv(path), comparison)
  type <- get_replicate_type(x, columns, required = FALSE)
  if (!is.null(type)) {
    groups <- classify_replicates(type, labels)
    if (anyNA(groups) || any(groups != kind)) {
      stop("File contains unverified or mixed replicate types: ", path)
    }
  }
  result <- score_table(x, comparison, require_stages, columns)
  if (kind == "observed" && nrow(result) != 1L) {
    stop("Expected exactly one observed row in ", path)
  }
  result
}

get_marker_data <- function(x, lineage = c("Ray", "Fusiform")) {
  lineage <- match.arg(lineage)
  obj <- if (lineage == "Ray") "data_plot" else "data_plot_fu"
  mod <- if (lineage == "Ray") "modules" else "modules_fu"
  d <- need_object(x, obj)
  if (!all(c("bin", "mean", "count") %in% names(d))) {
    stop("Expected bin, mean, count in ", obj)
  }
  if (any(!is.finite(d$mean)) || any(!is.finite(d$count))) {
    stop("Invalid marker profile: ", obj)
  }
  d$i <- as.integer(sub("^.*-", "", as.character(d$bin)))
  if (anyNA(d$i) || !identical(sort(d$i), seq_len(nrow(d)))) {
    stop("Invalid marker bins: ", obj)
  }
  d <- d[order(d$i), , drop = FALSE]
  d$x <- sprintf("%s (n = %s)", d$bin, d$count)
  m <- need_object(x, mod)$middle
  if (!length(m) || anyNA(m) || any(!m %in% d$i) ||
      !identical(sort(as.integer(m)), seq.int(min(m), max(m)))) {
    stop("Invalid middle stage: ", mod)
  }
  list(data = d, middle = as.integer(m))
}

# Compare observed-only reconstruction with saved observed H. H is not enough
# to prove equality of every bin/DTW path; save the comparison as an audit.
check_observed_score <- function(path, observed, metric, columns = list(),
                                 labels = list(), tolerance = 1e-6,
                                 mismatch = c("error", "warn")) {
  mismatch <- match.arg(mismatch)
  saved <- tryCatch(
    read_sample_scores(
      path, kinds = "observed", require_stages = FALSE,
      columns = columns, labels = labels
    )$observed,
    error = function(e) e
  )
  if (inherits(saved, "error")) {
    warning("Could not verify reconstructed ", metric, ": ",
            conditionMessage(saved))
    return(data.frame(
      metric = metric, source = path, reconstructed_H = observed$H,
      saved_H = NA_real_, difference = NA_real_, status = "unverified",
      detail = conditionMessage(saved)
    ))
  }
  # Compare all available stage means too, if the key_data has them.
  saved_full <- tryCatch(
    read_sample_scores(
      path, kinds = "observed", require_stages = TRUE,
      columns = columns, labels = labels
    )$observed,
    error = function(e) NULL
  )
  fields <- if (is.null(saved_full)) "H" else names(saved_full)
  reference <- if (is.null(saved_full)) saved else saved_full
  delta <- unlist(observed[fields] - reference[fields], use.names = FALSE)
  ok <- all(abs(delta) <= tolerance)
  if (!ok) {
    msg <- paste0("Reconstructed ", metric, " differs from saved observed score: ",
                  paste(fields, signif(delta, 6), collapse = "; "))
    if (mismatch == "error") {
      stop(msg)
    }
    warning(msg)
  }
  data.frame(
    metric = metric, source = path, reconstructed_H = observed$H,
    saved_H = saved$H, difference = observed$H - saved$H,
    status = if (ok) "matched" else "mismatch",
    detail = paste(fields, collapse = ", ")
  )
}

# Species-level summary and joint-null inputs are already pooled by the main
# workflow. No sampling, re-pooling or P-value calculation is done here.
read_pooled_results <- function(path_summary, path_null, qi = FALSE,
                                summary_columns = list(), null_columns = list(),
                                ci_level = 0.90) {
  if (any(grepl("protoplasting[-_](excluded|regressed)",
                c(path_summary, path_null), ignore.case = TRUE))) {
    stop("Only unfiltered all-gene results are permitted for this figure")
  }
  s <- select_comparison(read_required_csv(path_summary))
  d <- select_comparison(read_required_csv(path_null))
  get <- function(x, aliases, field, mapping, required = TRUE, numeric = FALSE) {
    get_column(x, aliases, field, mapping, required, numeric)
  }
  keep_metrics <- function(x, mapping) {
    metric <- tolower(trimws(get(x, c("metric", "similarity_metric"),
                                "metric", mapping)))
    x$plot_metric <- metric
    x[metric %in% c("spearman", "pearson"), , drop = FALSE]
  }
  s <- keep_metrics(s, summary_columns)
  d <- keep_metrics(d, null_columns)
  if (!nrow(s) || !nrow(d)) {
    stop("No saved Pearson/Spearman rows in the pooled input files")
  }
  species <- function(x, mapping) {
    raw <- get(x, c("species", "species_id", "taxon"), "species", mapping,
               required = !qi)
    if (qi) {
      if (!is.null(raw) && length(unique(raw)) != 1L) {
        stop("Qi input has multiple species/dataset labels; select its pooled rows")
      }
      return(rep("Qi", nrow(x)))
    }
    lookup <- c(ptr = "Ptr", egr = "Egr", lch = "Lch")
    unname(lookup[tolower(trimws(raw))])
  }
  n <- get(s, c("n", "n_samples", "n_individuals", "n_bioreps", "n_reps",
                "n_bio", "n_sample", "n_ind", "n_individual"),
           "n", summary_columns, required = FALSE, numeric = TRUE)
  level <- get(s, c("ci_level", "confidence_level", "bootstrap_ci_level"),
               "ci_level", summary_columns, required = FALSE, numeric = TRUE)
  if (is.null(level)) {
    message("No confidence-level column in ", path_summary,
            "; assuming the requested saved 90% percentile interval.")
    level <- rep(ci_level, nrow(s))
  }
  summary <- data.frame(
    dataset = "all_genes",
    species = species(s, summary_columns),
    metric = s$plot_metric,
    n = if (is.null(n)) NA_real_ else n,
    observed_mean_H = get(s, c("observed_mean_H", "mean_H_observed", "H_obs_mean",
                               "observed_H_mean", "H_observed_mean", "H_obs",
                               "H_observed", "obs_mean_H", "mean_H", "H_mean",
                               "Hbar_obs", "obs_H", "observed_H", "Hbar_observed"),
                          "observed_mean_H", summary_columns, numeric = TRUE),
    p_value = get(s, c("p_value", "p_perm", "p_permutation", "permutation_p",
                       "p_empirical", "p_emp", "p_joint", "p_value_joint", "p",
                       "p_perm_joint", "p_joint_perm", "p_perm_one_sided"),
                  "p_value", summary_columns, numeric = TRUE),
    lower = get(s, c("lower", "ci_lower", "ci_low", "boot_lower", "boot_low",
                     "bootstrap_lower", "bootstrap_ci_lower", "boot_ci_low",
                     "boot_ci_lower", "ci_05", "q05", "H_ci_low", "H_ci_lower",
                     "boot_q05", "boot_p05", "boot_lo", "CI90_lower", "CI90_low",
                     "boot_ci_lo", "boot_lower_90", "boot_lo_90", "bootstrap_ci_lo"),
                "lower", summary_columns, numeric = TRUE),
    upper = get(s, c("upper", "ci_upper", "ci_high", "boot_upper", "boot_high",
                     "bootstrap_upper", "bootstrap_ci_upper", "boot_ci_high",
                     "boot_ci_upper", "ci_95", "q95", "H_ci_high", "H_ci_upper",
                     "boot_q95", "boot_p95", "boot_hi", "CI90_upper", "CI90_high",
                     "boot_ci_hi", "boot_upper_90", "boot_hi_90", "bootstrap_ci_hi"),
                "upper", summary_columns, numeric = TRUE),
    ci_level = level,
    summary_source = path_summary,
    null_source = path_null
  )
  # joint_null is the exported permutation null; if a type column is present,
  # select only recognizable permutation rows rather than merging with bootstrap.
  type <- get(d, c("type", "kind", "resampling", "replicate_type"),
              "kind", null_columns, required = FALSE)
  if (!is.null(type)) {
    k <- classify_replicates(type)
    if (anyNA(k)) {
      stop("Unrecognized replicate types in ", path_null)
    }
    d <- d[k == "permutation", , drop = FALSE]
  }
  rep_id <- get(d, c("replicate", "replicate_id", "rep", "iteration", "draw",
                     "permutation_id", "perm_id", "iter", "b", "joint_id"),
                "replicate", null_columns, required = FALSE)
  draws <- data.frame(
    dataset = "all_genes",
    species = species(d, null_columns),
    metric = d$plot_metric,
    H = get(d, c("H", "mean_H", "H_mean", "joint_H", "H_joint", "null_H",
                 "H_null", "mean_H_null", "joint_mean_H", "H_bar", "H_perm_mean",
                 "mean_H_perm", "H_perm", "Hbar_null", "Hbar", "Hbar_perm"), "H", null_columns, numeric = TRUE)
  )
  if (!is.null(rep_id)) {
    draws$replicate <- rep_id
    if (anyNA(rep_id) || anyDuplicated(draws[c("species", "metric", "replicate")])) {
      stop("Replicate identifiers are not unique in ", path_null)
    }
  }
  # Ignore other taxa in the intra-species file, not unexpected rows within
  # Ptr/Egr/Lch or Qi. The notebook validates the complete requested grid.
  list(
    summary = summary[!is.na(summary$species), , drop = FALSE],
    draws = draws[!is.na(draws$species), , drop = FALSE]
  )
}

# Reuse the imported UMAP; preserve NA pseudotime for cells outside trajectories.
get_umap_data <- function(x) {
  if (!is.null(x$umap_data)) {
    return(x$umap_data)
  }
  obj <- need_object(x, "seurat_obj")
  emb <- Seurat::Embeddings(obj, reduction = "umap")
  meta <- obj[[]]
  if (!all(rownames(emb) %in% rownames(meta))) {
    stop("UMAP and metadata barcodes do not match")
  }
  meta <- meta[rownames(emb), , drop = FALSE]
  if (!"cell_label" %in% names(meta)) {
    stop("Missing cell_label metadata")
  }
  pt <- need_object(x, "pseudotime")
  if (is.null(rownames(pt)) ||
      !all(rownames(pt) %in% rownames(emb)) ||
      anyDuplicated(rownames(pt))) {
    stop("Pseudotime requires unique barcode row names matching UMAP")
  }
  pt_all <- rowMeans(pt, na.rm = TRUE)
  pt_all[!is.finite(pt_all)] <- NA_real_
  data.frame(
    x = emb[, 1],
    y = emb[, 2],
    cell_label = meta$cell_label,
    pseudotime = unname(pt_all[rownames(emb)]),
    row.names = rownames(emb)
  )
}
