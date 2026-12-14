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
    if (
        any(!is.finite(a$L1_i)) || any(!is.finite(a$L2_i)) ||
        any(!is.finite(a$similarity)) ||
        any(a$L1_i < 1 | a$L1_i != floor(a$L1_i)) ||
        any(a$L2_i < 1 | a$L2_i != floor(a$L2_i)) ||
        any(diff(a$L1_i) < 0) || any(diff(a$L2_i) < 0)
    ) {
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
    if (
        any(lengths(m) == 0L) ||
        !identical(unlist(m, use.names = FALSE), seq_len(n_bins))
    ) {
        stop("Stage modules must partition query bins in developmental order")
    }
    m
}

# The source analysis exports Early, Middle, Late and H. The plotting cache
# (version 2) stores the same values under H, early, middle and late.
# These are two explicitly defined formats, not interchangeable CSV headers.
validate_score_table <- function(x) {
    fields <- c("H", "early", "middle", "late")
    if (!is.data.frame(x) || !all(fields %in% names(x)) || !nrow(x)) {
        stop("Expected a plotting score table with H, early, middle and late")
    }
    x <- x[, fields, drop = FALSE]
    valid <- vapply(x, function(v) is.numeric(v) && all(is.finite(v)), logical(1))
    if (!all(valid)) {
        stop("Invalid score columns: ", paste(fields[!valid], collapse = ", "))
    }
    expected <- pmin(x$middle - x$early, x$middle - x$late)
    if (any(abs(x$H - expected) > 1e-8)) {
        stop("H differs from min(Middle - Early, Middle - Late)")
    }
    x
}

score_table <- function(x) {
    fields <- c("H", "Early", "Middle", "Late")
    if (!is.data.frame(x) || !all(fields %in% names(x))) {
        stop("Expected H, Early, Middle and Late from hourglass_score() or key_data.csv")
    }
    out <- x[, fields, drop = FALSE]
    names(out) <- c("H", "early", "middle", "late")
    validate_score_table(out)
}

read_sample_scores <- function(
    path,
    sample_id,
    metric,
    kinds = c("observed", "permutation", "bootstrap")
) {
    x <- read_required_csv(
        path,
        c(
            "sample_id",
            "individual_id",
            "condition",
            "metric",
            "comparison",
            "data_type",
            "replicate_id",
            "seed",
            "Early",
            "Middle",
            "Late",
            "H",
            "n_permutation",
            "n_bootstrap_requested",
            "n_bootstrap_valid",
            "n_bootstrap_failed"
        )
    )
    types <- c("observed", "permutation", "bootstrap")
    if (
        !length(kinds) || anyNA(kinds) || !all(kinds %in% types) ||
        anyDuplicated(kinds)
    ) {
        stop("Invalid requested data_type")
    }
    if (
        !nrow(x) || !all(x$sample_id %in% sample_id) ||
        !all(x$individual_id %in% sample_id) || !all(x$metric %in% metric) ||
        !all(x$condition %in% "control") ||
        !all(x$comparison %in% "FuIP-Ray")
    ) {
        stop("Unexpected sample, metric, condition or comparison in ", path)
    }
    if (
        !all(x$data_type %in% types) || anyNA(x$replicate_id) ||
        anyDuplicated(x$replicate_id)
    ) {
        stop("Invalid data_type or replicate_id in ", path)
    }
    count <- function(column) {
        v <- unique(x[[column]])
        if (
            length(v) != 1L || !is.numeric(v) || !is.finite(v) ||
            v < 0 || v != floor(v) || v > .Machine$integer.max
        ) {
            stop("Invalid ", column, " in ", path)
        }
        as.integer(v)
    }
    result <- setNames(
        lapply(
            kinds,
            function(kind) {
                d <- x[x$data_type == kind, , drop = FALSE]
                if (!nrow(d)) {
                    stop("No saved ", kind, " rows in ", path)
                }
                if (kind == "observed") {
                    if (nrow(d) != 1L || d$replicate_id != "Observed" || !is.na(d$seed)) {
                        stop("Invalid observed row in ", path)
                    }
                } else if (kind == "permutation") {
                    n <- count("n_permutation")
                    if (
                        !setequal(d$replicate_id, paste0("Permutation-", seq_len(n))) ||
                        nrow(d) != n
                    ) {
                        stop("Incomplete permutation iterations in ", path)
                    }
                } else {
                    n <- count("n_bootstrap_valid")
                    if (
                        nrow(d) != n ||
                        count("n_bootstrap_requested") != n + count("n_bootstrap_failed") ||
                        !all(d$replicate_id == paste0("Bootstrap-", d$seed))
                    ) {
                        stop("Invalid saved bootstrap counts or IDs in ", path)
                    }
                }
                score_table(d)
            }
        ),
        kinds
    )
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
    if (
        !length(m) || anyNA(m) || any(!m %in% d$i) ||
        !identical(sort(as.integer(m)), seq.int(min(m), max(m)))
    ) {
        stop("Invalid middle stage: ", mod)
    }
    list(data = d, middle = as.integer(m))
}

# Compare the reconstructed scores with the exact observed row in key_data.csv.
check_observed_score <- function(
    path,
    observed,
    sample_id,
    metric,
    tolerance = 1e-6,
    mismatch = c("error", "warn")
) {
    mismatch <- match.arg(mismatch)
    observed <- validate_score_table(observed)
    saved <- read_sample_scores(
        path = path,
        sample_id = sample_id,
        metric = metric,
        kinds = "observed"
    )$observed
    stopifnot(nrow(observed) == 1L)
    fields <- names(saved)
    delta <- unlist(observed[fields] - saved[fields], use.names = FALSE)
    ok <- all(abs(delta) <= tolerance)
    if (!ok) {
        msg <- paste0(
            "Reconstructed ",
            metric,
            " differs from saved observed scores: ",
            paste(fields, signif(delta, 6), collapse = "; ")
        )
        if (mismatch == "error") {
            stop(msg)
        }
        warning(msg)
    }
    data.frame(
        metric = metric,
        source = path,
        reconstructed_H = observed$H,
        saved_H = saved$H,
        difference = observed$H - saved$H,
        status = if (ok) "matched" else "mismatch",
        detail = paste(fields, collapse = ", ")
    )
}

# Read the three tables written by Intra-species-summary.Rmd or
# Qi-hourglass-summary.Rmd. The metric-effects table contains the original
# descriptive bootstrap intervals; summary.csv does not contain them.
read_pooled_results <- function(
    path_summary,
    path_null,
    path_effects,
    qi = FALSE,
    analysis_id = "Intra-species-hourglass"
) {
    if (
        !analysis_id %in% c(
            "Intra-species-hourglass",
            "Intra-species-hourglass_protoplasting-excluded"
        )
    ) {
        stop("Unexpected analysis_id: ", analysis_id)
    }
    if (qi && analysis_id != "Intra-species-hourglass") {
        stop("No protoplasting-excluded Qi summary is defined in Hourglass.smk")
    }
    key_fields <- c("analysis_id", "condition", "species", "metric", "comparison")
    comparison <- "FuIP-Ray"
    species <- c("ptr", "egr", "lch")
    expected_samples <- list(
        ptr = c("ptr_tenx_batch1", "ptr_tenx_batch2", paste0("ptr_tenx_tsv", 1:5)),
        egr = c("egr_tenx_batch1", "egr_nextseq_batch1", "egr_nextseq_batch2"),
        lch = "lch_tenx_batch1"
    )
    if (qi) {
        key_fields <- c(key_fields, "dataset")
        analysis_id <- "Intra-species-hourglass_Qi"
        comparison <- "Fusiform-Ray"
        species <- "ptr"
        expected_samples <- list(
            ptr = c("ptr_bmkgene_1-7", "ptr_bmkgene_3-7", "ptr_bmkgene_4-7")
        )
    }
    summary_fields <- c(
        key_fields,
        "n_samples",
        "samples",
        "mean_H",
        "p_joint",
        "p_adjusted",
        "n_joint_permutation",
        "n_null_ge_observed",
        "null_mean_H"
    )
    s <- read_required_csv(path_summary, summary_fields)
    d <- read_required_csv(path_null, c(key_fields, "iteration", "mean_H_null"))
    e <- read_required_csv(
        path_effects,
        c(summary_fields, "ci_lower", "ci_upper", "ci_scope")
    )

    # Restrict to the exact analysis and labels in the producing notebooks.
    # Only Jensen-Shannon is deliberately omitted from the requested panels.
    metrics <- c("spearman", "pearson")
    select_metrics <- function(x, path) {
        if (
            !nrow(x) || !all(x$analysis_id %in% analysis_id) ||
            !all(x$condition %in% "control") || !all(x$species %in% species) ||
            !all(x$comparison %in% comparison) ||
            !all(x$metric %in% c(metrics, "Jensen-Shannon")) ||
            (qi && !all(x$dataset %in% "ptr_bmkgene"))
        ) {
            stop("Unexpected analysis metadata in ", path)
        }
        x[x$metric %in% metrics, , drop = FALSE]
    }
    s <- select_metrics(s, path_summary)
    d <- select_metrics(d, path_null)
    e <- select_metrics(e, path_effects)
    key <- function(x) paste(x$species, x$metric, sep = "/")
    expected <- expand.grid(species = species, metric = metrics)
    if (
        anyDuplicated(key(s)) || anyDuplicated(key(e)) ||
        !setequal(key(s), key(expected)) || !setequal(key(e), key(expected)) ||
        !setequal(key(d), key(expected))
    ) {
        stop("Incomplete or duplicated species/metric results")
    }
    e <- e[match(key(s), key(e)), , drop = FALSE]
    # Both tables contain the same original permutation summary. Compare all
    # columns used by this reader before accepting the saved interval bounds.
    if (
        !isTRUE(
            all.equal(
                s[, summary_fields],
                e[, summary_fields],
                tolerance = 1e-10,
                check.attributes = FALSE
            )
        )
    ) {
        stop("Saved metric effects do not match summary.csv: ", path_effects)
    }
    for (i in seq_len(nrow(s))) {
        label <- key(s)[i]
        ids <- strsplit(s$samples[i], ";", fixed = TRUE)[[1]]
        wanted <- expected_samples[[s$species[i]]]
        if (
            is.na(s$n_samples[i]) || s$n_samples[i] != length(wanted) ||
            length(ids) != length(wanted) || !setequal(ids, wanted)
        ) {
            stop("Unexpected sample membership for ", label)
        }
        z <- d[key(d) == label, , drop = FALSE]
        n <- s$n_joint_permutation[i]
        if (
            !is.numeric(n) || !is.finite(n) || n < 2 || n != floor(n) ||
            nrow(z) != n || anyDuplicated(z$iteration) ||
            !setequal(z$iteration, seq_len(n)) ||
            !is.numeric(z$mean_H_null) || any(!is.finite(z$mean_H_null))
        ) {
            stop("Invalid joint permutation iterations for ", label)
        }
        if (
            !is.finite(s$mean_H[i]) || !is.finite(s$null_mean_H[i]) ||
            abs(mean(z$mean_H_null) - s$null_mean_H[i]) > 1e-10
        ) {
            stop("Saved joint null differs from summary.csv for ", label)
        }
    }
    for (column in c("mean_H", "p_joint", "p_adjusted")) {
        if (!is.numeric(s[[column]]) || any(!is.finite(s[[column]]))) {
            stop("Invalid ", column, " in ", path_summary)
        }
    }
    if (
        any(s$p_joint < 0 | s$p_joint > 1) ||
        any(s$p_adjusted < 0 | s$p_adjusted > 1)
    ) {
        stop("Invalid saved P values in ", path_summary)
    }
    scope <- ifelse(s$n_samples == 1L, "within_sample_only", "hierarchical")
    if (
        anyNA(e$ci_scope) || any(e$ci_scope != scope) ||
        !is.numeric(e$ci_lower) || !is.numeric(e$ci_upper) ||
        any(!is.finite(e$ci_lower)) || any(!is.finite(e$ci_upper)) ||
        any(e$ci_lower > e$ci_upper)
    ) {
        stop("Missing or invalid saved bootstrap intervals in ", path_effects)
    }

    # Display labels only. Do not rename or reinterpret input CSV columns.
    species_label <- c(ptr = "Ptr", egr = "Egr", lch = "Lch")
    if (qi) {
        species_label <- c(ptr = "Qi")
    }
    dataset <- if (analysis_id == "Intra-species-hourglass_protoplasting-excluded") {
        "protoplasting_excluded"
    } else {
        "all_genes"
    }
    list(
        summary = data.frame(
            dataset = dataset,
            analysis_id = s$analysis_id,
            condition = s$condition,
            species = unname(species_label[s$species]),
            comparison = s$comparison,
            metric = s$metric,
            n = s$n_samples,
            samples = s$samples,
            observed_mean_H = s$mean_H,
            p_value = s$p_joint,
            p_adjusted = s$p_adjusted,
            lower = e$ci_lower,
            upper = e$ci_upper,
            ci_scope = e$ci_scope,
            ci_level = 0.90,
            summary_source = path_summary,
            null_source = path_null,
            interval_source = path_effects
        ),
        draws = data.frame(
            dataset = dataset,
            species = unname(species_label[d$species]),
            metric = d$metric,
            H = d$mean_H_null,
            replicate = d$iteration
        )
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
    if (
        is.null(rownames(pt)) ||
        !all(rownames(pt) %in% rownames(emb)) ||
        anyDuplicated(rownames(pt))
    ) {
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
