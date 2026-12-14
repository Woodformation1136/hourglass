# Inter-species visualization: exact saved tables, not the intra-species schema.

inter_states <- c(
    "Fusiform Organizer",
    "Fusiform Early Precursor",
    "Fusiform Intermediate Precursor",
    "Fiber"
)
inter_highlight <- "#E7F7F2"

inter_key_path <- function(sample1, sample2, metric, suffix = "key_data.csv") {
    file.path(
        "outputs/Hourglass/Inter-species-hourglass",
        sample1,
        sample2,
        metric,
        paste(sample1, sample2, metric, suffix, sep = "-")
    )
}

# Inter-species-hourglass.Rmd exports one pair and one metric per key_data.
read_inter_scores <- function(path, sample1, sample2, metric) {
    fields <- c(
        "sample_id",
        "sample_id_1",
        "sample_id_2",
        "species_1",
        "species_2",
        "individual_id_1",
        "individual_id_2",
        "condition_1",
        "condition_2",
        "metric",
        "comparison",
        "data_type",
        "replicate_id",
        "seed",
        "Early",
        "Middle",
        "Late",
        "H",
        "n_orthogroups",
        "n_bins",
        "n_permutation",
        "n_bootstrap_requested",
        "n_bootstrap_valid",
        "n_bootstrap_failed",
        "bootstrap_iteration"
    )
    x <- read_required_csv(path, fields)
    metadata <- c(
        sample_id = paste(sample1, sample2, sep = "__vs__"),
        sample_id_1 = sample1,
        sample_id_2 = sample2,
        individual_id_1 = sample1,
        individual_id_2 = sample2,
        species_1 = sub("_.*$", "", sample1),
        species_2 = sub("_.*$", "", sample2),
        condition_1 = "control",
        condition_2 = "control",
        metric = metric,
        comparison = "Fiber-Fiber"
    )
    for (nm in names(metadata)) {
        if (!nrow(x) || !all(x[[nm]] %in% metadata[[nm]])) {
            stop("Unexpected ", nm, " in ", path)
        }
    }
    kinds <- c("observed", "permutation", "bootstrap")
    stopifnot(
        all(x$data_type %in% kinds),
        !anyNA(x$replicate_id),
        !anyDuplicated(x$replicate_id)
    )
    count <- function(nm) {
        v <- unique(x[[nm]])
        stopifnot(length(v) == 1L, is.finite(v), v == floor(v), v >= 0)
        as.integer(v)
    }
    o <- x[x$data_type == "observed", , drop = FALSE]
    p <- x[x$data_type == "permutation", , drop = FALSE]
    b <- x[x$data_type == "bootstrap", , drop = FALSE]
    stopifnot(
        nrow(o) == 1L,
        o$replicate_id == "Observed",
        is.na(o$seed),
        count("n_bins") == 10L,
        count("n_orthogroups") >= 2L,
        nrow(p) == count("n_permutation"),
        setequal(p$replicate_id, paste0("Permutation-", seq_len(nrow(p)))),
        nrow(b) == count("n_bootstrap_valid"),
        count("n_bootstrap_requested") == nrow(b) + count("n_bootstrap_failed"),
        all(b$replicate_id == paste0("Bootstrap-", b$bootstrap_iteration))
    )
    # The original bootstrap counts a run as successful when it returns ok = TRUE.
    # A successful run can still have an undefined stage mean and H.
    # Preserve the available stage means for the original per-stage summaries.
    bootstrap <- b[, c("H", "Early", "Middle", "Late"), drop = FALSE]
    names(bootstrap) <- c("H", "early", "middle", "late")
    if (
        !nrow(bootstrap) ||
        !all(vapply(bootstrap, is.numeric, logical(1))) ||
        any(vapply(bootstrap, function(v) any(is.infinite(v)), logical(1)))
    ) {
        stop("Invalid saved bootstrap score columns in ", path)
    }
    complete_stages <- complete.cases(bootstrap[, c("early", "middle", "late")])
    if (any(is.finite(bootstrap$H) != complete_stages)) {
        stop("Saved bootstrap H is inconsistent with stage availability in ", path)
    }
    if (any(complete_stages)) {
        validate_score_table(bootstrap[complete_stages, , drop = FALSE])
    }
    if (any(!complete_stages)) {
        warning(
            sum(!complete_stages),
            " / ",
            nrow(bootstrap),
            " saved bootstrap replicates have undefined H in ",
            path,
            "; retain available stage means, use only finite H for H summaries.",
            call. = FALSE
        )
    }
    list(
        observed = score_table(o),
        permutation = score_table(p),
        bootstrap = bootstrap,
        n_orthogroups = count("n_orthogroups")
    )
}

# Use the exact ordered orth_expression table saved by the original run.
# It contains cluster_id, ptr, egr, lch and tar (the four focal species).
inter_orthogroup_matrix <- function(pb, orth, species) {
    ids <- orth[[species]]
    stopifnot(
        !anyNA(ids),
        !anyDuplicated(ids),
        all(ids %in% rownames(pb)),
        !anyNA(orth$cluster_id),
        !anyDuplicated(orth$cluster_id)
    )
    out <- pb[ids, , drop = FALSE]
    rownames(out) <- orth$cluster_id
    out
}

read_inter_pooled_results <- function(analysis_id) {
    if (
        !analysis_id %in% c(
            "Inter-species-hourglass",
            "Inter-species-hourglass_protoplasting-excluded"
        )
    ) {
        stop("Unexpected analysis_id: ", analysis_id)
    }
    root <- file.path("outputs/Hourglass-inter", analysis_id)
    path_summary <- file.path(root, "summary.csv")
    path_null <- file.path(root, "joint_null.csv")
    path_effects <- file.path(root, "inter_pair_metric_effects.csv")
    key_fields <- c(
        "analysis_id",
        "species_pair",
        "species_1",
        "species_2",
        "metric",
        "comparison",
        "condition_1",
        "condition_2",
        "permuted_side"
    )
    summary_fields <- c(
        key_fields,
        "n_pairs",
        "pairs",
        "n_individuals_1",
        "n_individuals_2",
        "synchronization_verified",
        "mean_H",
        "p_group",
        "p_joint",
        "p_adjusted",
        "n_joint_permutation",
        "n_null_ge_observed",
        "null_mean_H"
    )
    s <- read_required_csv(path_summary, summary_fields)
    d <- read_required_csv(path_null, c(key_fields, "iteration", "mean_H_null"))
    e <- read_required_csv(path_effects, c(summary_fields, "ci_lower", "ci_upper", "ci_scope"))
    pairs <- c("lch__vs__ptr", "lch__vs__egr")
    metrics <- c("spearman", "pearson")
    select_metrics <- function(x, path) {
        if (
            !nrow(x) || !all(x$analysis_id %in% analysis_id) ||
            !all(x$species_pair %in% pairs) || !all(x$species_1 %in% "lch") ||
            !all(x$species_2 %in% c("ptr", "egr")) ||
            !all(x$species_pair == paste(x$species_1, x$species_2, sep = "__vs__")) ||
            !all(x$comparison %in% "Fiber-Fiber") ||
            !all(x$condition_1 %in% "control") || !all(x$condition_2 %in% "control") ||
            !all(x$permuted_side %in% "both") ||
            !all(x$metric %in% c(metrics, "Jensen-Shannon"))
        ) {
            stop("Unexpected inter-species analysis metadata in ", path)
        }
        x[x$metric %in% metrics, , drop = FALSE]
    }
    s <- select_metrics(s, path_summary)
    d <- select_metrics(d, path_null)
    e <- select_metrics(e, path_effects)
    key <- function(x) paste(x$species_pair, x$metric, sep = "/")
    expected <- expand.grid(species_pair = pairs, metric = metrics)
    stopifnot(
        !anyDuplicated(key(s)),
        !anyDuplicated(key(e)),
        setequal(key(s), key(expected)),
        setequal(key(e), key(expected)),
        setequal(key(d), key(expected))
    )
    e <- e[match(key(s), key(e)), , drop = FALSE]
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
        stop("Saved inter_pair_metric_effects.csv does not match summary.csv: ", root)
    }
    samples <- list(
        ptr = ptr_samples,
        egr = c("egr_nextseq_batch1", "egr_nextseq_batch2", "egr_tenx_batch1")
    )
    for (i in seq_len(nrow(s))) {
        ids <- paste("lch_tenx_batch1", samples[[s$species_2[i]]], sep = "__vs__")
        saved_ids <- strsplit(s$pairs[i], ";", fixed = TRUE)[[1]]
        z <- d[key(d) == key(s)[i], , drop = FALSE]
        n <- s$n_joint_permutation[i]
        stopifnot(
            s$n_pairs[i] == length(ids),
            length(saved_ids) == length(ids),
            setequal(saved_ids, ids),
            s$n_individuals_1[i] == 1L,
            s$n_individuals_2[i] == length(ids),
            s$synchronization_verified[i],
            is.finite(n),
            n >= 2,
            n == floor(n),
            nrow(z) == n,
            !anyDuplicated(z$iteration),
            setequal(z$iteration, seq_len(n)),
            is.numeric(z$mean_H_null),
            all(is.finite(z$mean_H_null)),
            abs(mean(z$mean_H_null) - s$null_mean_H[i]) <= 1e-10
        )
    }
    stopifnot(
        all(is.finite(s$mean_H)),
        all(is.finite(s$p_joint)),
        all(s$p_group == s$p_joint),
        all(s$p_joint >= 0 & s$p_joint <= 1),
        all(is.finite(s$p_adjusted)),
        all(s$p_adjusted >= 0 & s$p_adjusted <= 1),
        all(e$ci_scope == "sample2_and_both_cell_bootstrap_single_sample1"),
        all(is.finite(e$ci_lower)),
        all(is.finite(e$ci_upper)),
        all(e$ci_lower <= e$ci_upper)
    )
    labels <- c(lch__vs__ptr = "Lch-Ptr", lch__vs__egr = "Lch-Egr")
    dataset <- if (analysis_id == "Inter-species-hourglass") {
        "all_genes"
    } else {
        "protoplasting_excluded"
    }
    list(
        summary = data.frame(
            dataset = dataset,
            analysis_id = s$analysis_id,
            condition = paste(s$condition_1, s$condition_2, sep = "__vs__"),
            species = unname(labels[s$species_pair]),
            comparison = s$comparison,
            metric = s$metric,
            n = s$n_pairs,
            samples = s$pairs,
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
            species = unname(labels[d$species_pair]),
            metric = d$metric,
            H = d$mean_H_null,
            replicate = d$iteration
        )
    )
}
