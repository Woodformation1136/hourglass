# Cell-label annotation evidence: cluster correlations and marker expression.
# Raw counts only. No integration, reclustering, label transfer, DE, or LCM analysis.
# Matrix + ggplot2 are required; Seurat is used only to read 10x H5 inputs.

vl_labels <- c(
    "Ray Organizer",
    "Ray Precursor",
    "Ray",
    "Fusiform Organizer",
    "Fusiform Early Precursor",
    "Fusiform Intermediate Precursor",
    "Tracheid",
    "Fiber",
    "Vessel"
)

# 1. Input and identifier utilities ---------------------------------------------

vl_empty <- function(x) is.na(x) | !nzchar(trimws(as.character(x)))
vl_tokens <- function(x) {
    if (!length(x) || vl_empty(x[1L])) return(character())
    unique(trimws(strsplit(as.character(x[1L]), ";", fixed = TRUE)[[1L]]))
}
vl_bool <- function(x) {
    z <- tolower(trimws(as.character(x)))
    out <- rep(NA, length(z))
    out[z %in% c("true", "t", "1", "yes")] <- TRUE
    out[z %in% c("false", "f", "0", "no")] <- FALSE
    out
}
vl_bind <- function(xs) {
    xs <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L, xs)
    if (!length(xs)) return(data.frame())
    cols <- unique(unlist(lapply(xs, names), use.names = FALSE))
    xs <- lapply(
        xs,
        function(x) {
            for (k in setdiff(cols, names(x))) x[[k]] <- NA
            x[cols]
        }
    )
    rownames_out <- do.call(rbind, xs)
    rownames(rownames_out) <- NULL
    rownames_out
}
vl_csv <- function(path) read.csv(
    path,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    na.strings = c("", "NA"),
    fileEncoding = "UTF-8-BOM"
)
vl_write <- function(x, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(x, path, row.names = FALSE, na = "")
}
vl_require <- function(x, needed, what) {
    missing <- setdiff(needed, names(x))
    if (length(missing)) stop(what, " lacks columns: ", paste(missing, collapse = ", "))
}
vl_path <- function(path, root) {
    if (!length(path) || vl_empty(path[1L])) return("")
    path <- path.expand(as.character(path[1L]))
    if (!grepl("^(/|[A-Za-z]:[/\\\\])", path)) path <- file.path(root, path)
    normalizePath(path, mustWork = FALSE)
}
vl_key <- function(x) {
    # Formatting keys only. Never claim annotation-version or sequence equivalence.
    x <- trimws(as.character(x))
    x <- sub("\\.v[0-9]+(\\.[0-9]+)*$", "", x)
    at <- !is.na(x) & grepl("^AT[1-5CM]G[0-9]{5}(\\.[0-9]+)?$", toupper(x))
    x[at] <- sub("\\.[0-9]+$", "", toupper(x[at]))
    # Protein/transcript suffixes are collapsed only for these documented namespaces.
    pt <- !is.na(x) & grepl("^(Potri\\.([0-9]{3}G[0-9]+|T[0-9]+)|Eucgr\\.[A-Za-z][0-9]+)\\.[0-9]+(\\.p)?$", x)
    x[pt] <- sub("\\.[0-9]+(\\.p)?$", "", x[pt])
    x
}
vl_infer_species <- function(x) {
    out <- rep(NA_character_, length(x))
    out[grepl("^Potri\\.", x)] <- "PoT"
    out[grepl("^Eucgr\\.", x)] <- "EuG"
    out[grepl("^Lchi", x)] <- "LiC"
    out[grepl("^evm", x)] <- "TrA"
    out[grepl("^Cula", x)] <- "Cula"
    out[grepl("^AT[1-5CM]G[0-9]+", toupper(x))] <- "Arabidopsis"
    out
}

vl_orthology <- function(cfg, panel) {
    d <- vl_csv(cfg$path_orthogroup)
    vl_require(d, c("cluster_id", "species_name", "gene_name"), "Orthogroup table")
    d <- d[!vl_empty(d$cluster_id) & !vl_empty(d$gene_name) & !vl_empty(d$species_name), , drop = FALSE]
    main <- unique(
        data.frame(
            group = paste0("main:", d$cluster_id),
            species = d$species_name,
            gene = d$gene_name,
            key = vl_key(d$gene_name),
            stringsAsFactors = FALSE
        )
    )
    main <- main[!duplicated(main[c("group", "species", "key")]), , drop = FALSE]
    # Supplemental OrthoFinder text: exact token matching, only relevant source groups.
    extra <- list()
    if (nzchar(cfg$path_shuai_orthogroups) && file.exists(cfg$path_shuai_orthogroups)) {
        wanted <- unique(vl_key(panel$published_gene_id))
        wanted <- wanted[!vl_empty(wanted) & !wanted %in% main$key]
        if (length(wanted)) {
            lines <- readLines(cfg$path_shuai_orthogroups, warn = FALSE)
            for (s in wanted) {
                hits <- grep(s, lines, fixed = TRUE)
                for (i in hits) {
                    tok <- strsplit(trimws(lines[i]), "[[:space:]]+")[[1L]]
                    if (length(tok) < 2L || !s %in% vl_key(tok[-1L])) next
                    genes <- tok[-1L]
                    extra[[length(extra) + 1L]] <- data.frame(
                        group = paste0("shuai:", sub(":$", "", tok[1L])),
                        species = vl_infer_species(genes),
                        gene = genes,
                        key = vl_key(genes),
                        stringsAsFactors = FALSE
                    )
                }
            }
        }
    }
    s <- vl_bind(extra)
    if (nrow(s)) s <- unique(s[!is.na(s$species), , drop = FALSE])
    list(main = main, supplemental = s)
}
vl_overrides <- function(cfg) {
    if (!nzchar(cfg$path_mapping_overrides) || !file.exists(cfg$path_mapping_overrides)) return(data.frame())
    x <- vl_csv(cfg$path_mapping_overrides)
    vl_require(x, c("record_id", "reference_gene", "reference_species", "verified", "mapping_evidence"), "Mapping overrides")
    yes <- vl_bool(x$verified)
    x <- x[!is.na(yes) & yes, , drop = FALSE]
    if (anyDuplicated(x$record_id)) stop("Only one approved reference-gene override per marker is supported.")
    if (nrow(x) && any(vl_empty(x$reference_gene) | vl_empty(x$reference_species) | vl_empty(x$mapping_evidence)))
    stop("Approved mappings require reference_gene, reference_species, and mapping_evidence.")
    x
}
vl_project_marker <- function(row, query_species, orth, overrides) {
    rid <- as.character(row$record_id)
    source <- as.character(row$published_gene_id)
    assurance <- "locus_name_match_not_sequence_verified"
    forced_species <- NA_character_
    reason <- "Source identifier matched literally or after documented suffix removal."
    ov <- if (nrow(overrides)) overrides[overrides$record_id == rid, , drop = FALSE] else data.frame()
    if (nrow(ov)) {
        source <- ov$reference_gene[1L]; forced_species <- ov$reference_species[1L]
        assurance <- "user_approved_reference_mapping"; reason <- ov$mapping_evidence[1L]
    }
    empty <- function(status, detail = reason) data.frame(
        record_id = rid,
        species = query_species,
        source_gene_used = source,
        source_species = forced_species,
        query_gene = NA_character_,
        orthogroup = NA_character_,
        relation = NA_character_,
        n_source_members = NA_integer_,
        n_query_members = 0L,
        pinned = FALSE,
        mapping_status = status,
        mapping_assurance = assurance,
        mapping_evidence = detail,
        stringsAsFactors = FALSE
    )
    if (!length(source) || vl_empty(source)) return(empty("source_id_unresolved"))
    if (!nrow(ov) && grepl("^POPTR[-_]", source))
    return(empty("legacy_id_requires_approved_mapping", "POPTR-to-Potri formatting alone does not verify a gene-model correspondence."))
    key <- vl_key(source)
    src <- orth$main[orth$main$key == key, , drop = FALSE]
    database <- orth$main
    if (!nrow(src) && nrow(orth$supplemental)) {
        src <- orth$supplemental[orth$supplemental$key == key, , drop = FALSE]
        database <- orth$supplemental
    }
    if (!is.na(forced_species)) src <- src[src$species == forced_species, , drop = FALSE]
    source_species <- if (nrow(src)) unique(src$species) else if (!is.na(forced_species)) forced_species else vl_infer_species(source)
    if (length(source_species) != 1L) return(empty("ambiguous_source_species"))
    # In the source species, inspect the SOURCE gene, not every same-species paralog.
    if (!is.na(source_species) && source_species == query_species) {
        gr <- if (nrow(src)) paste(unique(src$group), collapse = ";") else NA_character_
        return(
            data.frame(
                record_id = rid,
                species = query_species,
                source_gene_used = source,
                source_species = source_species,
                query_gene = source,
                orthogroup = gr,
                relation = "source_gene",
                n_source_members = 1L,
                n_query_members = 1L,
                pinned = TRUE,
                mapping_status = "projected",
                mapping_assurance = assurance,
                mapping_evidence = reason,
                stringsAsFactors = FALSE
            )
        )
    }
    if (!nrow(src)) return(empty("source_not_in_orthogroups", "No source-gene entry found; provide an approved sequence/reference mapping. Not an expression result."))
    groups <- unique(src$group)
    if (length(groups) != 1L) return(empty("ambiguous_source_orthogroup"))
    members <- database[database$group == groups & database$species == query_species, , drop = FALSE]
    members <- members[!duplicated(members$key), , drop = FALSE]
    if (!nrow(members)) return(empty("no_query_member_in_orthogroup"))
    nsrc <- length(unique(database$key[database$group == groups & database$species == source_species]))
    data.frame(
        record_id = rid,
        species = query_species,
        source_gene_used = source,
        source_species = source_species,
        query_gene = members$gene,
        orthogroup = groups,
        relation = "orthogroup_member",
        n_source_members = nsrc,
        n_query_members = nrow(members),
        pinned = FALSE,
        mapping_status = "projected",
        mapping_assurance = "orthogroup_members_not_proven_one_to_one",
        mapping_evidence = reason,
        stringsAsFactors = FALSE
    )
}
vl_match_features <- function(mapping, features, sample_id) {
    keys <- vl_key(features)
    mapping$sample_id <- sample_id
    mapping$feature <- NA_character_; mapping$feature_key <- NA_character_
    mapping$feature_match <- NA_character_
    for (i in seq_len(nrow(mapping))) {
        if (mapping$mapping_status[i] != "projected") next
        q <- mapping$query_gene[i]
        hit <- which(features == q)
        method <- "exact_feature_name"
        if (!length(hit)) { hit <- which(keys == vl_key(q)); method <- "suffix_normalized_locus_match" }
        if (length(hit) == 1L) {
            mapping$feature[i] <- features[hit]; mapping$feature_key[i] <- keys[hit]
            mapping$feature_match[i] <- method; mapping$mapping_status[i] <- "mapped_feature"
        } else {
            mapping$mapping_status[i] <- if (!length(hit)) "feature_absent_from_matrix" else "ambiguous_feature_names"
        }
    }
    mapping
}
vl_load_counts <- function(row) {
    if (nzchar(row$counts_rds)) {
        x <- readRDS(row$counts_rds)
        if (is.list(x) && !inherits(x, "Matrix") && !is.null(x$counts)) x <- x$counts
        if (inherits(x, "Seurat")) x <- SeuratObject::GetAssayData(x, assay = "RNA", slot = "counts")
    } else {
        path <- row$path_10x
        if (!grepl("\\.h5$", path, ignore.case = TRUE)) path <- file.path(path, "outs/filtered_feature_bc_matrix.h5")
        if (!requireNamespace("Seurat", quietly = TRUE)) stop("Seurat is required to read 10x H5 files.")
        x <- Seurat::Read10X_h5(path, use.names = TRUE, unique.features = TRUE)
        if (is.list(x)) {
            if (!"Gene Expression" %in% names(x)) stop("H5 has multiple matrices but no 'Gene Expression' entry.")
            x <- x[["Gene Expression"]]
        }
    }
    if (!is.matrix(x) && !inherits(x, "Matrix")) stop("Input must contain a raw genes-by-cells count matrix.")
    if (!inherits(x, "Matrix")) x <- Matrix::Matrix(x, sparse = TRUE)
    x <- methods::as(methods::as(x, "generalMatrix"), "CsparseMatrix")
    if (!inherits(x, "dgCMatrix")) x <- methods::as(x, "dMatrix")
    if (is.null(rownames(x)) || is.null(colnames(x)) || anyDuplicated(rownames(x)) || anyDuplicated(colnames(x)))
    stop("Counts require unique, nonempty gene and cell names.")
    if (any(vl_empty(rownames(x))) || any(vl_empty(colnames(x)))) stop("Empty count dimension names.")
    if (any(!is.finite(x@x)) || any(x@x < 0) || any(abs(x@x - round(x@x)) > 1e-6))
    stop("Nonnegative integer raw counts are required, not normalized/integrated expression.")
    x
}
vl_prepare_cells <- function(counts, path) {
    m <- vl_csv(path); vl_require(m, c("Barcode", "cell_label"), "Cell-label CSV")
    if (any(vl_empty(m$Barcode)) || anyDuplicated(m$Barcode)) stop("Cell-label CSV has missing or duplicate Barcode values.")
    at <- match(colnames(counts), m$Barcode)
    labels <- as.character(m$cell_label[at])
    labels[vl_empty(labels) | labels == "NA"] <- "Unassigned"
    pass <- if ("transfer_pass" %in% names(m)) vl_bool(m$transfer_pass[at]) else rep(NA, ncol(counts))
    lib <- as.numeric(Matrix::colSums(counts))
    nf <- as.numeric(Matrix::colSums(counts > 0))
    list(
        labels = labels,
        pass = pass,
        library_size = lib,
        n_features = nf,
        matched = !is.na(at),
        has_pass = "transfer_pass" %in% names(m),
        valid = lib > 0,
        n_label_rows_without_counts = sum(!m$Barcode %in% colnames(counts))
    )
}

# 2. Configuration, sample manifest, and marker panels --------------------------

vl_config <- function(params, root = getwd()) {
    defaults <- list(
        path_sample_info = "test/Hourglass/Validate_cell_labels/sample_info.csv",
        path_orthogroup = "outputs/ortholog_info.csv",
        path_shuai_orthogroups = "references/Shuai_orthogroups/Orthogroups.txt",
        path_mapping_overrides = "test/marker_mapping_overrides.csv",
        path_known_markers = "test/marker_panel_expanded.csv",
        path_consensus_dir = "test/Hourglass/Consensus_cell_labelling_ptr",
        path_output = "test-Hourglass/Validate_cell_labels",
        reference_sample = "ptr_tenx_batch1",
        similarity_plot_scope = "reference",
        correlation_method = "pearson",
        orthogroup_scale_factor = 1000,
        marker_scale_factor = 10000,
        min_cells = 20L,
        similarity_min_cells = 1L,
        min_orthogroups = 3L,
        keep_only_transfer_pass = FALSE,
        genes_per_page = 20L,
        samples_per_page = 4L,
        dot_min_size = 0.6,
        dot_low_colour = "grey90",
        dot_max_size = 7,
        dpi = 180L,
        make_plots = TRUE,
        make_dotplots = FALSE,
        make_sample_heatmaps = TRUE,
        summary_pseudocount = 0.1,
        summary_min_labels = 2L,
        summary_rows_per_page = 24L,
        summary_colour_limit = 2,
        summary_species_order = c("PoT", "EuG", "LiC", "TrA")
    )
    cfg <- utils::modifyList(defaults, params)
    cfg$root <- normalizePath(root, mustWork = TRUE)
    for (nm in grep("^path_", names(defaults), value = TRUE)) {
        cfg[[nm]] <- vl_path(cfg[[nm]], cfg$root)
    }
    for (
        nm in c(
            "orthogroup_scale_factor",
            "marker_scale_factor",
            "min_cells",
            "similarity_min_cells",
            "min_orthogroups",
            "genes_per_page",
            "samples_per_page",
            "dot_min_size",
            "dot_max_size",
            "dpi",
            "summary_pseudocount",
            "summary_min_labels",
            "summary_rows_per_page",
            "summary_colour_limit"
        )
    ) {
        if (length(cfg[[nm]]) != 1L || !is.finite(cfg[[nm]]) || cfg[[nm]] <= 0) {
            stop("Expected a positive number for ", nm)
        }
    }
    for (
        nm in c(
            "min_cells",
            "similarity_min_cells",
            "min_orthogroups",
            "genes_per_page",
            "samples_per_page",
            "dpi",
            "summary_min_labels",
            "summary_rows_per_page"
        )
    ) {
        if (cfg[[nm]] != as.integer(cfg[[nm]])) stop(nm, " must be an integer.")
    }
    if (cfg$min_orthogroups < 3L) stop("min_orthogroups must be at least 3.")
    if (cfg$dot_min_size >= cfg$dot_max_size) stop("dot_min_size must be smaller than dot_max_size.")
    if (!cfg$similarity_plot_scope %in% c("reference", "all")) stop("Invalid similarity_plot_scope.")
    if (!cfg$correlation_method %in% c("pearson", "spearman")) stop("Invalid correlation_method.")
    if (length(cfg$dot_low_colour) != 1L || is.na(cfg$dot_low_colour)) {
        stop("dot_low_colour must be one colour name or hex code.")
    }
    tryCatch(
        grDevices::col2rgb(cfg$dot_low_colour),
        error = function(e) stop("Invalid dot_low_colour: ", cfg$dot_low_colour)
    )
    if (cfg$summary_min_labels < 2L) stop("summary_min_labels must be at least 2.")
    for (nm in c("make_plots", "make_dotplots", "make_sample_heatmaps")) {
        if (!is.logical(cfg[[nm]]) || length(cfg[[nm]]) != 1L || is.na(cfg[[nm]])) {
            stop(nm, " must be TRUE or FALSE.")
        }
    }
    if (
        !is.logical(cfg$keep_only_transfer_pass) || length(cfg$keep_only_transfer_pass) != 1L ||
        is.na(cfg$keep_only_transfer_pass)
    ) {
        stop("keep_only_transfer_pass must be TRUE or FALSE.")
    }
    dir.create(cfg$path_output, recursive = TRUE, showWarnings = FALSE)
    cfg
}

vl_manifest <- function(cfg) {
    x <- vl_csv(cfg$path_sample_info)
    vl_require(x, c("sample_id", "path_cell_label"), "Sample manifest")
    if (!nrow(x) || any(vl_empty(x$sample_id)) || anyDuplicated(x$sample_id)) {
        stop("The manifest needs unique, nonempty sample_id values.")
    }
    if (!"species_code" %in% names(x)) x$species_code <- NA_character_
    species <- c(ptr = "PoT", egr = "EuG", lch = "LiC", tar = "TrA")
    missing <- vl_empty(x$species_code)
    x$species_code[missing] <- unname(species[sub("_.*$", "", x$sample_id[missing])])
    if (any(vl_empty(x$species_code))) stop("Provide species_code for unrecognized sample IDs.")
    if (!"bio_id" %in% names(x)) x$bio_id <- NA_character_
    for (nm in c("path_cell_label", "path_10x", "counts_rds")) {
        if (!nm %in% names(x)) x[[nm]] <- ""
        x[[nm]] <- vapply(x[[nm]], vl_path, "", root = cfg$root)
    }
    if (any(vl_empty(x$path_10x) & vl_empty(x$counts_rds))) {
        stop("Each sample needs path_10x or counts_rds.")
    }
    if (!cfg$reference_sample %in% x$sample_id) stop("reference_sample is absent from the manifest.")
    x
}

vl_read_panels <- function(cfg) {
    published <- vl_csv(cfg$path_known_markers)
    vl_require(
        published,
        c(
            "record_id",
            "published_gene_id",
            "marker",
            "study",
            "published_cell_type_or_state"
        ),
        "Published-marker panel"
    )
    if (any(vl_empty(published$record_id)) || anyDuplicated(published$record_id)) {
        stop("Published record_id values must be nonempty and unique.")
    }
    published$panel_origin <- "published"
    published$plot_set <- published$record_id
    published$plot_title <- paste(published$record_id, published$marker, sep = " | ")
    published$plot_subtitle <- paste(
        published$published_cell_type_or_state,
        published$study,
        sep = " | "
    )

    candidates <- list()
    paths <- file.path(cfg$path_consensus_dir, paste0(setdiff(vl_labels, "Tracheid"), ".csv"))
    if (any(!file.exists(paths))) {
        stop("Missing candidate CSV(s): ", paste(paths[!file.exists(paths)], collapse = ", "))
    }
    for (path in paths) {
        x <- vl_csv(path)
        vl_require(x, c("gene", "cluster"), paste("Candidate file", basename(path)))
        if (!nrow(x)) next
        if (any(vl_empty(x$gene)) || any(vl_empty(x$cluster))) stop("Empty candidate gene/cluster in ", path)
        expected <- sub("\\.csv$", "", basename(path))
        if (any(x$cluster != expected)) stop("Candidate cluster does not match its filename: ", path)
        x$source_file <- path
        x$gene_key <- vl_key(x$gene)
        # Transcript-level functional annotation can duplicate the same marker locus.
        key <- paste(x$cluster, x$gene_key, sep = "::")
        x$n_annotation_rows <- as.integer(table(key)[key])
        x <- x[!duplicated(key), , drop = FALSE]
        candidates[[length(candidates) + 1L]] <- x
    }
    candidates <- vl_bind(candidates)
    derived <- data.frame()
    if (nrow(candidates)) {
        candidates$record_id <- sprintf("CONS_%04d", seq_len(nrow(candidates)))
        # No selection on expression, all_comparators, or keep_after_review.
        # All supplied candidates are displayed; their original review fields are exported.
        derived <- data.frame(
            record_id = candidates$record_id,
            published_gene_id = candidates$gene,
            marker = candidates$gene_key,
            study = "Consensus_cell_labelling_ptr.Rmd",
            published_cell_type_or_state = candidates$cluster,
            panel_origin = "consensus",
            plot_set = paste0("CONS_", gsub("[^A-Za-z0-9]+", "_", candidates$cluster)),
            plot_title = paste("Populus candidates:", candidates$cluster),
            plot_subtitle = "Candidate-discovery label; internal consistency, not independent annotation",
            source_file = candidates$source_file,
            stringsAsFactors = FALSE
        )
    }
    panel <- vl_bind(list(published, derived))
    if (anyDuplicated(panel$record_id)) stop("Conflicting published and consensus record IDs.")
    panel$panel_order <- seq_len(nrow(panel))
    list(panel = panel, candidates = candidates, candidate_files = paths)
}

# 3. Sample-level orthogroup and marker profiles -------------------------------

vl_group_means <- function(x, labels, weights = NULL) {
    levels <- vl_labels[vl_labels %in% labels]
    n <- as.integer(table(factor(labels, levels = levels)))
    design <- Matrix::sparseMatrix(
        i = seq_along(labels),
        j = match(labels, levels),
        x = 1,
        dims = c(length(labels), length(levels))
    )
    if (!is.null(weights)) x <- x %*% Matrix::Diagonal(x = weights)
    ans <- as.matrix(x %*% design)
    ans <- sweep(ans, 2, n, "/")
    colnames(ans) <- levels
    list(mean = ans, n = stats::setNames(n, levels))
}

vl_orthogroup_profiles <- function(counts, cell_indices, cells, row, orth, cfg) {
    d <- orth$main[orth$main$species == row$species_code, , drop = FALSE]
    if (!nrow(d)) stop("No main orthogroup members for ", row$species_code)
    if (anyDuplicated(d$key)) {
        stop("A canonical gene belongs to multiple main orthogroups in ", row$species_code)
    }
    keys <- vl_key(rownames(counts))
    if (anyDuplicated(keys)) {
        stop(
            "Multiple count rows collapse to one gene locus in ",
            row$sample_id,
            "; provide gene-level counts or an explicit gene-model mapping."
        )
    }
    groups <- unique(d$group)
    pos <- match(d$key, keys)
    present <- !is.na(pos)
    n_annotated <- as.integer(table(factor(d$group, levels = groups)))
    n_present <- as.integer(table(factor(d$group[present], levels = groups)))
    coverage <- data.frame(
        sample_id = row$sample_id,
        species = row$species_code,
        orthogroup = groups,
        n_annotated = n_annotated,
        n_present = n_present,
        complete = n_present == n_annotated,
        stringsAsFactors = FALSE
    )
    assignment <- Matrix::sparseMatrix(
        i = match(d$group[present], groups),
        j = pos[present],
        x = 1,
        dims = c(length(groups), nrow(counts)),
        dimnames = list(groups, rownames(counts))
    )
    summed <- assignment %*% counts[, cell_indices, drop = FALSE]
    totals <- as.numeric(Matrix::colSums(summed))
    valid <- totals > 0
    if (!any(valid)) stop("No mapped orthogroup counts in retained cells of ", row$sample_id)
    # Paper's order: sum members -> cell-level total-orthogroup normalization -> cluster mean.
    averaged <- vl_group_means(
        summed[, valid, drop = FALSE],
        cells$labels[cell_indices[valid]],
        cfg$orthogroup_scale_factor / totals[valid]
    )
    rownames(averaged$mean) <- groups
    list(
        mean = averaged$mean,
        n = averaged$n,
        complete_groups = groups[coverage$complete],
        coverage = coverage,
        n_zero_orthogroup_cells = sum(!valid),
        sample_id = row$sample_id,
        species = row$species_code
    )
}

vl_marker_expression <- function(counts, cell_indices, cells, mapping, row, cfg) {
    features <- unique(mapping$feature[mapping$mapping_status == "mapped_feature"])
    if (!length(features)) return(data.frame())
    raw <- counts[features, cell_indices, drop = FALSE]
    labels <- cells$labels[cell_indices]
    average <- vl_group_means(raw, labels, cfg$marker_scale_factor / cells$library_size[cell_indices])
    detection <- vl_group_means(raw > 0, labels)
    n <- unname(average$n)
    data.frame(
        sample_id = row$sample_id,
        species = row$species_code,
        feature = rep(features, ncol(average$mean)),
        feature_key = rep(vl_key(features), ncol(average$mean)),
        cell_label = rep(colnames(average$mean), each = length(features)),
        n_cells = rep(n, each = length(features)),
        n_expressing = as.integer(round(as.vector(sweep(detection$mean, 2, n, "*")))),
        pct_expressing = as.vector(detection$mean) * 100,
        mean_normalized_expression = as.vector(average$mean),
        log1p_mean_expression = log1p(as.vector(average$mean)),
        stringsAsFactors = FALSE
    )
}

vl_analyse_sample <- function(row, orth, overrides, panel, cfg) {
    counts <- vl_load_counts(row)
    cells <- vl_prepare_cells(counts, row$path_cell_label)
    selected <- cells$valid & cells$labels %in% vl_labels
    if (cfg$keep_only_transfer_pass) {
        if (!cells$has_pass) stop("transfer_pass is required but absent in ", row$path_cell_label)
        selected <- selected & cells$pass %in% TRUE
    }
    ci <- which(selected)
    if (!length(ci)) stop("No retained annotated cells in ", row$sample_id)
    n <- as.integer(table(factor(cells$labels[ci], levels = vl_labels)))
    coverage <- data.frame(
        sample_id = row$sample_id,
        species = row$species_code,
        bio_id = row$bio_id,
        cell_label = vl_labels,
        n_cells = n,
        below_min_cells = n < cfg$min_cells,
        stringsAsFactors = FALSE
    )
    projected <- vl_bind(
        lapply(
            seq_len(nrow(panel)),
            function(i) {
                vl_project_marker(panel[i, , drop = FALSE], row$species_code, orth, overrides)
            }
        )
    )
    mapped <- vl_match_features(projected, rownames(counts), row$sample_id)
    expression <- vl_marker_expression(counts, ci, cells, mapped, row, cfg)
    profile <- vl_orthogroup_profiles(counts, ci, cells, row, orth, cfg)
    qc <- data.frame(
        sample_id = row$sample_id,
        species = row$species_code,
        input_cells = ncol(counts),
        matched_barcodes = sum(cells$matched),
        retained_cells = length(ci),
        excluded_cells = ncol(counts) - length(ci),
        zero_library_cells = sum(!cells$valid),
        zero_orthogroup_cells_retained = profile$n_zero_orthogroup_cells,
        transfer_flag_available = cells$has_pass,
        retained_transfer_fail = sum(cells$pass[ci] %in% FALSE),
        retained_transfer_unknown = sum(is.na(cells$pass[ci])),
        marker_features = length(unique(mapped$feature[mapped$mapping_status == "mapped_feature"])),
        stringsAsFactors = FALSE
    )
    list(qc = qc, counts = coverage, mapping = mapped, expression = expression, profile = profile)
}

# 4. Pairwise cluster correlations ---------------------------------------------

vl_pair_correlations <- function(a, b, cfg) {
    ids <- intersect(a$complete_groups, b$complete_groups)
    xa <- a$mean[ids, , drop = FALSE]
    xb <- b$mean[ids, , drop = FALSE]
    grid <- expand.grid(
        label_a = colnames(xa),
        label_b = colnames(xb),
        stringsAsFactors = FALSE
    )
    grid$sample_a <- a$sample_id
    grid$sample_b <- b$sample_id
    grid$species_a <- a$species
    grid$species_b <- b$species
    grid$feature_set <- "all_orthogroups"
    grid$n_orthogroups <- length(ids)
    grid$n_cells_a <- as.integer(a$n[grid$label_a])
    grid$n_cells_b <- as.integer(b$n[grid$label_b])
    grid$low_cell_count <- pmin(grid$n_cells_a, grid$n_cells_b) < cfg$min_cells
    grid$correlation <- NA_real_
    grid$status <- "ok"
    grid$method <- cfg$correlation_method
    for (i in seq_len(nrow(grid))) {
        if (min(grid$n_cells_a[i], grid$n_cells_b[i]) < cfg$similarity_min_cells) {
            grid$status[i] <- "too_few_cells"
        } else if (length(ids) < cfg$min_orthogroups) {
            grid$status[i] <- "too_few_orthogroups"
        } else {
            x <- xa[, grid$label_a[i]]
            y <- xb[, grid$label_b[i]]
            if (stats::sd(x) == 0 || stats::sd(y) == 0) {
                grid$status[i] <- "constant_profile"
            } else {
                grid$correlation[i] <- stats::cor(x, y, method = cfg$correlation_method)
            }
        }
    }
    grid$reciprocal_best <- FALSE
    for (i in which(is.finite(grid$correlation))) {
        r <- grid$correlation[i]
        row_max <- max(grid$correlation[grid$label_a == grid$label_a[i]], na.rm = TRUE)
        col_max <- max(grid$correlation[grid$label_b == grid$label_b[i]], na.rm = TRUE)
        grid$reciprocal_best[i] <- abs(r - row_max) < 1e-10 && abs(r - col_max) < 1e-10
    }
    grid
}

vl_all_correlations <- function(profiles, cfg) {
    ans <- list()
    for (i in seq_along(profiles)) {
        for (j in seq.int(i, length(profiles))) {
            ans[[length(ans) + 1L]] <- vl_pair_correlations(profiles[[i]], profiles[[j]], cfg)
        }
    }
    vl_bind(ans)
}

vl_safe_name <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)

vl_save_plot <- function(plot, stem, width, height, cfg) {
    dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
    ggplot2::ggsave(
        paste0(stem, ".png"),
        plot,
        width = width,
        height = height,
        units = "in",
        dpi = cfg$dpi,
        limitsize = FALSE,
        bg = "white"
    )
    # SVG keeps text and small marker dots editable for manuscript figures.
    grDevices::svg(paste0(stem, ".svg"), width = width, height = height)
    tryCatch(print(plot), finally = grDevices::dev.off())
    normalizePath(paste0(stem, ".png"), mustWork = TRUE)
}

vl_plot_similarity <- function(result) {
    cfg <- result$config
    d <- result$pairwise_similarity
    d <- d[d$feature_set == "all_orthogroups", , drop = FALSE]
    if (!nrow(d)) return(data.frame())
    pairs <- unique(d[c("sample_a", "sample_b")])
    if (cfg$similarity_plot_scope == "reference") {
        pairs <- pairs[pairs$sample_a == cfg$reference_sample | pairs$sample_b == cfg$reference_sample, , drop = FALSE]
    }
    figures <- list()
    for (k in seq_len(nrow(pairs))) {
        z <- d[d$sample_a == pairs$sample_a[k] & d$sample_b == pairs$sample_b[k], , drop = FALSE]
        # In reference figures the reference always occupies the columns.
        if (cfg$similarity_plot_scope == "reference" && z$sample_a[1L] != cfg$reference_sample) {
            for (suffix in c("sample", "species", "label", "n_cells")) {
                first <- paste0(suffix, "_a"); second <- paste0(suffix, "_b")
                tmp <- z[[first]]; z[[first]] <- z[[second]]; z[[second]] <- tmp
            }
        }
        a <- z$sample_a[1L]; b <- z$sample_b[1L]
        x_levels <- vl_labels[vl_labels %in% z$label_a]
        y_levels <- vl_labels[vl_labels %in% z$label_b]
        z$label_a <- factor(z$label_a, levels = x_levels)
        z$label_b <- factor(z$label_b, levels = rev(y_levels))
        z$value_label <- ifelse(is.na(z$correlation), "NA", sprintf("%.2f", z$correlation))
        z$value_label <- paste0(z$value_label, ifelse(z$low_cell_count, "*", ""))
        z$text_colour <- ifelse(
            is.finite(z$correlation) & abs(z$correlation) >= 0.75,
            "white",
            "grey15"
        )
        n_all <- unique(z$n_orthogroups[z$feature_set == "all_orthogroups"])[1L]
        facets <- c(all_orthogroups = paste0("All shared orthogroups (n = ", n_all, ")"))
        caption_detail <- "Mean normalized orthogroup expression across cells; no integration or log transform."
        z$panel <- factor(facets[z$feature_set], levels = unname(facets))
        p <- ggplot2::ggplot(z, ggplot2::aes(label_a, label_b, fill = correlation)) +
            ggplot2::geom_tile(colour = "white", linewidth = 0.25) +
            ggplot2::geom_tile(
                data = z[z$reciprocal_best, , drop = FALSE],
                width = 1,
                height = 1,
                fill = NA,
                colour = "#D89C00",
                linewidth = 1.1
            ) +
            ggplot2::geom_text(ggplot2::aes(label = value_label, colour = text_colour), size = 3) +
            ggplot2::scale_colour_identity() +
            ggplot2::facet_wrap(~ panel, nrow = 1) +
            ggplot2::scale_fill_gradient2(
                low = "#2166AC",
                mid = "#FFFFFF",
                high = "#B2182B",
                midpoint = 0,
                limits = c(-1, 1),
                na.value = "grey80"
            ) +
            ggplot2::labs(
                title = paste(b, "vs", a),
                subtitle = paste0(
                    tools::toTitleCase(cfg$correlation_method),
                    " correlation of mean normalized orthogroup expression"
                ),
                x = a,
                y = b,
                fill = "Correlation",
                caption = paste0(
                    "Yellow borders: reciprocal maxima (ties retained). * Either group has < ",
                    cfg$min_cells,
                    " cells. Grey/NA: unavailable correlation.\n",
                    caption_detail
                )
            ) +
            ggplot2::theme_minimal(base_size = 11) +
            ggplot2::theme(
                panel.grid = ggplot2::element_blank(),
                axis.text.x = ggplot2::element_text(angle = 55, hjust = 1),
                legend.position = "bottom",
                plot.caption = ggplot2::element_text(hjust = 0)
            )
        file <- vl_save_plot(
            p,
            file.path(
                cfg$path_output,
                "plots_similarity",
                paste0(vl_safe_name(b), "_vs_", vl_safe_name(a))
            ),
            width = 9,
            height = max(6.5, 3.5 + length(y_levels) * 0.36),
            cfg
        )
        figures[[length(figures) + 1L]] <- data.frame(section = "similarity", plot_set = paste(a, b, sep = "::"), file = file)
    }
    vl_bind(figures)
}
# 5. Published-marker and Populus-candidate figures ------------------------------

vl_plot_markers <- function(result) {
    cfg <- result$config
    expression <- result$marker_expression
    mapped <- result$marker_mapping
    panel <- result$marker_panel
    if (!nrow(expression)) return(data.frame())
    mapped <- mapped[mapped$mapping_status == "mapped_feature", , drop = FALSE]
    figures <- list()
    for (set in unique(panel$plot_set)) {
        meta <- panel[panel$plot_set == set, , drop = FALSE]
        m <- mapped[mapped$record_id %in% meta$record_id, , drop = FALSE]
        if (!nrow(m)) next
        m$source_order <- match(m$record_id, panel$record_id)
        m <- m[order(m$source_order, m$query_gene), , drop = FALSE]
        # Keep one displayed measurement even when several source candidates map to it.
        membership <- unique(m[c("sample_id", "feature")])
        z <- merge(expression, membership, by = c("sample_id", "feature"), sort = FALSE)
        if (!nrow(z)) next
        z <- z[z$cell_label %in% vl_labels, , drop = FALSE]
        pct_lim <- max(c(0, z$pct_expressing), na.rm = TRUE)
        exp_lim <- max(c(0, z$log1p_mean_expression), na.rm = TRUE)
        if (pct_lim == 0) pct_lim <- 1
        if (exp_lim == 0) exp_lim <- 1
        origin <- meta$panel_origin[1L]
        for (species in unique(result$sample_info$species_code)) {
            dd <- z[z$species == species, , drop = FALSE]
            if (!nrow(dd)) next
            mm <- m[m$species == species, , drop = FALSE]
            genes <- unique(mm$feature_key)
            genes <- genes[!is.na(genes) & genes %in% dd$feature_key]
            samples <- result$sample_info$sample_id[
                result$sample_info$species_code == species & result$sample_info$sample_id %in% dd$sample_id
            ]
            gene_pages <- split(genes, ceiling(seq_along(genes) / cfg$genes_per_page))
            sample_pages <- split(samples, ceiling(seq_along(samples) / cfg$samples_per_page))
            y_levels <- vl_labels[vl_labels %in% dd$cell_label]
            for (gp in seq_along(gene_pages)) {
                for (sp in seq_along(sample_pages)) {
                    g <- gene_pages[[gp]]; s <- sample_pages[[sp]]
                    page <- dd[dd$feature_key %in% g & dd$sample_id %in% s, , drop = FALSE]
                    if (!nrow(page)) next
                    page$feature_key <- factor(page$feature_key, levels = g)
                    page$cell_label <- factor(page$cell_label, levels = rev(y_levels))
                    page$sample_id <- factor(page$sample_id, levels = s)
                    page$coverage <- factor(
                        ifelse(page$n_cells < cfg$min_cells, "Below cell-count threshold", "Adequate cell count"),
                        levels = c("Adequate cell count", "Below cell-count threshold")
                    )
                    subtitle <- paste(strwrap(meta$plot_subtitle[1L], width = 110), collapse = "\n")
                    caption <- paste0(
                        "Gene page ",
                        gp,
                        "/",
                        length(gene_pages),
                        "; sample page ",
                        sp,
                        "/",
                        length(sample_pages),
                        ". All mapped genes are displayed; no selection by annotation agreement.\n",
                        "Retained annotated populations only. Visible minimum dot size (including measured 0%); blank = unobserved/unmapped.\n",
                        "Shared scales across species/pages of this panel. Open circles: n < ",
                        cfg$min_cells,
                        "."
                    )
                    p <- ggplot2::ggplot(
                        page,
                        ggplot2::aes(
                            feature_key,
                            cell_label,
                            size = pct_expressing,
                            colour = log1p_mean_expression,
                            shape = coverage
                        )
                    ) +
                        ggplot2::geom_point(stroke = 0.5) +
                        ggplot2::facet_grid(~ sample_id, scales = "free_x", space = "free_x") +
                        ggplot2::scale_y_discrete(drop = FALSE) +
                        ggplot2::scale_size_continuous(
                            range = c(cfg$dot_min_size, cfg$dot_max_size),
                            limits = c(0, pct_lim),
                            labels = function(x) paste0(signif(x, 2), "%")
                        ) +
                        ggplot2::scale_colour_gradient(low = cfg$dot_low_colour, high = "#08519c", limits = c(0, exp_lim)) +
                        ggplot2::scale_shape_manual(values = c(16, 1), drop = FALSE) +
                        ggplot2::labs(
                            title = paste(meta$plot_title[1L], species, sep = " | "),
                            subtitle = subtitle,
                            x = NULL,
                            y = NULL,
                            size = "Cells expressing",
                            shape = "Cell coverage",
                            colour = "log1p(mean normalized\nexpression)",
                            caption = caption
                        ) +
                        ggplot2::guides(
                            shape = ggplot2::guide_legend(override.aes = list(size = 2.5, colour = "grey35"))
                        ) +
                        ggplot2::theme_classic(base_size = 11) +
                        ggplot2::theme(
                            axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
                            strip.background = ggplot2::element_blank(),
                            strip.text = ggplot2::element_text(face = "bold", size = 9),
                            legend.position = "bottom",
                            legend.box = "vertical",
                            plot.caption = ggplot2::element_text(hjust = 0, size = 9),
                            plot.margin = ggplot2::margin(8, 18, 8, 8)
                        )
                    file <- vl_save_plot(
                        p,
                        file.path(
                            cfg$path_output,
                            paste0("plots_", origin),
                            sprintf("%s_%s_g%02d_s%02d", vl_safe_name(set), species, gp, sp)
                        ),
                        width = max(9, 3.3 + length(g) * length(s) * 0.30 + length(s) * 0.25),
                        height = max(7.5, 4.3 + length(y_levels) * 0.34),
                        cfg = cfg
                    )
                    figures[[length(figures) + 1L]] <- data.frame(
                        section = origin,
                        plot_set = set,
                        species = species,
                        gene_page = gp,
                        sample_page = sp,
                        file = file,
                        stringsAsFactors = FALSE
                    )
                }
            }
        }
    }
    vl_bind(figures)
}

# 6. Compact expression-enrichment summaries -----------------------------------
# No expected-label filtering, winner selection, DE, or annotation accuracy score.

vl_group_apply <- function(x, by, fun) {
    if (!nrow(x)) return(data.frame())
    if (anyNA(x[by])) stop("Missing grouping key in compact-summary input: ", paste(by, collapse = ", "))
    group <- do.call(interaction, c(x[by], list(drop = TRUE, lex.order = TRUE, sep = "\034")))
    vl_bind(lapply(split(seq_len(nrow(x)), group), function(i) fun(x[i, , drop = FALSE])))
}
vl_mean_finite <- function(x) {
    x <- x[is.finite(x)]
    if (length(x)) mean(x) else NA_real_
}
vl_range_text <- function(lo, hi) {
    ifelse(lo == hi, as.character(lo), paste0(lo, "-", hi))
}

vl_summary_rows <- function(result) {
    p <- result$marker_panel
    pub <- p[p$panel_origin == "published", , drop = FALSE]
    rows <- data.frame(
        row_id = pub$record_id,
        panel_origin = rep("published", nrow(pub)),
        identity = pub$published_cell_type_or_state,
        marker = pub$marker,
        study = pub$study,
        n_source_records = rep(1L, nrow(pub)),
        stringsAsFactors = FALSE
    )
    rows$identity[vl_empty(rows$identity)] <- "Published identity not specified"
    # Preserve each source's state description, rather than imposing a Tung label.
    rows <- rows[order(match(rows$identity, unique(rows$identity)), seq_len(nrow(rows))), , drop = FALSE]
    labels <- setdiff(vl_labels, "Tracheid")
    cc <- result$consensus_candidates
    con <- data.frame(
        row_id = paste0("CONS_", gsub("[^A-Za-z0-9]+", "_", labels)),
        panel_origin = "consensus",
        identity = labels,
        marker = paste(labels, "candidate set"),
        study = "Consensus_cell_labelling_ptr.Rmd",
        n_source_records = vapply(
            labels,
            function(lab) {
                if (!nrow(cc)) 0L else as.integer(sum(cc$cluster == lab))
            },
            integer(1)
        ),
        stringsAsFactors = FALSE
    )
    rows <- vl_bind(list(rows, con))
    rows$row_order <- seq_len(nrow(rows))
    rows
}

vl_summary_membership <- function(result) {
    m <- result$marker_mapping
    if (!nrow(m)) return(data.frame())
    m <- m[m$mapping_status == "mapped_feature", , drop = FALSE]
    if (!nrow(m)) return(data.frame())
    p <- result$marker_panel
    ix <- match(m$record_id, p$record_id)
    m$row_id <- ifelse(p$panel_origin[ix] == "published", m$record_id, p$plot_set[ix])
    # A family gets one vote; orphan/ambiguous source loci remain explicit gene units.
    m$family_key <- ifelse(
        !vl_empty(m$orthogroup) & !grepl(";", m$orthogroup, fixed = TRUE),
        as.character(m$orthogroup),
        paste0("gene:", m$species, ":", m$feature_key)
    )
    m <- m[c("row_id", "sample_id", "species", "feature_key", "family_key")]
    # One query measurement must never receive several votes within the same row.
    m <- vl_group_apply(
        m,
        c("row_id", "sample_id", "species", "feature_key"),
        function(d) {
            families <- unique(d$family_key)
            main <- families[grepl("^main:", families)]
            d <- d[1L, , drop = FALSE]
            d$family_key <- if (length(main) == 1L) main else if (length(families) == 1L) families else {
                paste0("gene:", d$species, ":", d$feature_key)
            }
            d
        }
    )
    m
}

vl_enrichment <- function(expression, cfg) {
    if (!nrow(expression)) return(data.frame())
    vl_require(
        expression,
        c(
            "profile_id",
            "species",
            "feature_key",
            "cell_label",
            "n_cells",
            "n_expressing",
            "mean_normalized_expression"
        ),
        "Marker summaries"
    )
    vl_group_apply(
        expression,
        c("profile_id", "species", "feature_key"),
        function(d) {
            if (anyDuplicated(d$cell_label)) stop("Repeated gene/label measurement in one expression profile.")
            eligible <- d$cell_label %in% vl_labels & d$n_cells >= cfg$min_cells &
                is.finite(d$mean_normalized_expression)
            n_labels <- sum(eligible)
            baseline <- if (n_labels) mean(d$mean_normalized_expression[eligible]) else NA_real_
            detected <- n_labels > 0L && any(d$n_expressing[eligible] > 0)
            d$n_compared_labels <- n_labels
            d$reference_mean_expression <- baseline
            d$detected_any_eligible_label <- detected
            d$enrichment <- NA_real_
            if (n_labels >= cfg$summary_min_labels) {
                d$enrichment[eligible] <- log2(
                    (d$mean_normalized_expression[eligible] + cfg$summary_pseudocount) /
                    (baseline + cfg$summary_pseudocount)
                )
            }
            d$enrichment_status <- ifelse(
                !eligible,
                "label_undersampled",
                ifelse(
                    n_labels < cfg$summary_min_labels,
                    "too_few_eligible_labels",
                    ifelse(detected, "available", "not_detected_in_eligible_labels")
                )
            )
            # Measured all-zero genes have E = 0 and remain neutral contributors to sets.
            # Entirely undetected rows are grey in plots, not called positive or negative.
            d
        }
    )
}

vl_profile_scores <- function(gene_enrichment, membership, coverage, rows, cfg) {
    grid <- merge(
        rows[c("row_id", "panel_origin", "identity", "row_order")],
        coverage,
        by = NULL,
        sort = FALSE
    )
    if (!nrow(grid)) return(list(scores = grid, families = data.frame()))
    mapped_counts <- data.frame()
    family <- data.frame()
    if (nrow(membership)) {
        mapped_counts <- vl_group_apply(
            membership,
            c("row_id", "profile_id", "species"),
            function(d) {
                data.frame(
                    d[1L, c("row_id", "profile_id", "species"), drop = FALSE],
                    n_genes_mapped = length(unique(d$feature_key)),
                    n_families_mapped = length(unique(d$family_key))
                )
            }
        )
    }
    if (nrow(membership) && nrow(gene_enrichment)) {
        x <- merge(
            gene_enrichment,
            membership,
            by = c("profile_id", "species", "feature_key"),
            sort = FALSE
        )
        family <- vl_group_apply(
            x,
            c("row_id", "profile_id", "species", "cell_label", "family_key"),
            function(d) {
                d <- d[!duplicated(d$feature_key), , drop = FALSE]
                ok <- is.finite(d$enrichment)
                data.frame(
                    d[1L, c("row_id", "profile_id", "species", "cell_label", "family_key"), drop = FALSE],
                    family_enrichment = vl_mean_finite(d$enrichment),
                    n_genes_evaluable = sum(ok),
                    n_genes_detected = sum(ok & d$detected_any_eligible_label),
                    n_genes_detected_here = sum(ok & d$n_expressing > 0),
                    mean_detection_pct = vl_mean_finite(d$pct_expressing[ok])
                )
            }
        )
    }
    scores <- vl_group_apply(
        family,
        c("row_id", "profile_id", "species", "cell_label"),
        function(d) {
            data.frame(
                d[1L, c("row_id", "profile_id", "species", "cell_label"), drop = FALSE],
                score = vl_mean_finite(d$family_enrichment),
                n_families_evaluable = sum(is.finite(d$family_enrichment)),
                n_families_detected = sum(d$n_genes_detected > 0),
                n_genes_evaluable = sum(d$n_genes_evaluable),
                n_genes_detected = sum(d$n_genes_detected),
                n_genes_detected_here = sum(d$n_genes_detected_here),
                mean_detection_pct = vl_mean_finite(d$mean_detection_pct)
            )
        }
    )
    if (nrow(mapped_counts)) grid <- merge(grid, mapped_counts, by = c("row_id", "profile_id", "species"), all.x = TRUE, sort = FALSE)
    if (nrow(scores)) grid <- merge(grid, scores, by = c("row_id", "profile_id", "species", "cell_label"), all.x = TRUE, sort = FALSE)
    for (
        nm in c(
            "n_genes_mapped",
            "n_families_mapped",
            "n_genes_evaluable",
            "n_families_evaluable",
            "n_genes_detected",
            "n_families_detected",
            "n_genes_detected_here"
        )
    ) {
        if (!nm %in% names(grid)) grid[[nm]] <- 0L
        grid[[nm]][is.na(grid[[nm]])] <- 0L
    }
    for (nm in c("score", "mean_detection_pct")) if (!nm %in% names(grid)) grid[[nm]] <- NA_real_
    grid$status <- ifelse(
        grid$n_cells == 0L,
        "label_not_sampled",
        ifelse(
            grid$n_cells < cfg$min_cells,
            "label_undersampled",
            ifelse(
                grid$n_genes_mapped == 0L,
                "no_mapped_feature",
                ifelse(
                    !is.finite(grid$score),
                    "too_few_eligible_labels",
                    ifelse(grid$n_genes_detected == 0L, "not_detected_in_eligible_labels", "available")
                )
            )
        )
    )
    grid$display_score <- ifelse(grid$status == "available", grid$score, NA_real_)
    grid <- grid[order(grid$row_order, grid$profile_id, match(grid$cell_label, vl_labels)), , drop = FALSE]
    list(scores = grid, families = family)
}

vl_summary_units <- function(manifest) {
    has_bio <- !vl_empty(manifest$bio_id)
    unit <- ifelse(has_bio, paste0("bio:", manifest$bio_id), paste0("sample:", manifest$sample_id))
    data.frame(
        sample_id = manifest$sample_id,
        species = manifest$species_code,
        profile_id = paste(manifest$species_code, unit, sep = "::"),
        profile_label = ifelse(has_bio, manifest$bio_id, manifest$sample_id),
        unit_kind = ifelse(has_bio, "biological_id", "sample"),
        stringsAsFactors = FALSE
    )
}

vl_pool_libraries <- function(expression, coverage, membership, units) {
    # Only explicitly shared bio_id values combine libraries. No replicate IDs are guessed.
    cov <- merge(
        coverage,
        units[c("sample_id", "species", "profile_id")],
        by = c("sample_id", "species"),
        sort = FALSE
    )
    cov <- vl_group_apply(
        cov,
        c("profile_id", "species", "cell_label"),
        function(d) {
            data.frame(
                d[1L, c("profile_id", "species", "cell_label"), drop = FALSE],
                n_cells = sum(d$n_cells),
                n_libraries = nrow(d)
            )
        }
    )
    e <- expression
    if (nrow(e)) {
        e <- merge(e, units[c("sample_id", "species", "profile_id")], by = c("sample_id", "species"), sort = FALSE)
        e <- vl_group_apply(
            e,
            c("profile_id", "species", "feature_key", "cell_label"),
            function(d) {
                n <- sum(d$n_cells)
                mu <- sum(d$mean_normalized_expression * d$n_cells) / n
                data.frame(
                    d[1L, c("profile_id", "species", "feature_key", "cell_label"), drop = FALSE],
                    n_cells = n,
                    n_expressing = sum(d$n_expressing),
                    pct_expressing = 100 * sum(d$n_expressing) / n,
                    mean_normalized_expression = mu,
                    log1p_mean_expression = log1p(mu),
                    n_libraries_with_feature = nrow(d)
                )
            }
        )
    }
    m <- membership
    if (nrow(m)) {
        m <- merge(m, units[c("sample_id", "species", "profile_id")], by = c("sample_id", "species"), sort = FALSE)
        m <- unique(m[c("row_id", "profile_id", "species", "feature_key", "family_key")])
    }
    list(expression = e, coverage = cov, membership = m)
}

vl_species_scores <- function(scores, cfg) {
    vl_group_apply(
        scores,
        c("row_id", "panel_origin", "identity", "row_order", "species", "cell_label"),
        function(d) {
            ok <- is.finite(d$score)
            detected <- ok & d$n_genes_detected > 0
            value <- if (any(ok)) stats::median(d$score[ok]) else NA_real_
            # Measured but entirely silent sample profiles contribute neutral 0 to the median.
            # Only an entirely undetected row across all evaluable profiles is grey.
            status <- if (!any(d$n_cells > 0)) "label_not_sampled" else if (!any(d$n_cells >= cfg$min_cells)) {
                "label_undersampled"
            } else if (!any(d$n_genes_mapped > 0)) "no_mapped_feature" else if (!any(ok)) {
                "too_few_eligible_labels"
            } else if (!any(detected)) "not_detected_in_eligible_labels" else "available"
            data.frame(
                d[1L, c("row_id", "panel_origin", "identity", "row_order", "species", "cell_label"), drop = FALSE],
                score = value,
                display_score = if (status == "available") value else NA_real_,
                status = status,
                n_profiles_total = nrow(d),
                n_profiles_with_label = sum(d$n_cells > 0),
                n_profiles_adequate = sum(d$n_cells >= cfg$min_cells),
                n_profiles_evaluable = sum(ok),
                n_profiles_detected = sum(detected),
                n_genes_mapped_min = min(d$n_genes_mapped),
                n_genes_mapped_max = max(d$n_genes_mapped),
                n_families_mapped_min = min(d$n_families_mapped),
                n_families_mapped_max = max(d$n_families_mapped),
                n_cells_min = min(d$n_cells),
                n_cells_max = max(d$n_cells),
                score_min = if (any(ok)) min(d$score[ok]) else NA_real_,
                score_max = if (any(ok)) max(d$score[ok]) else NA_real_,
                profile_ids_evaluable = paste(d$profile_id[ok], collapse = ";"),
                stringsAsFactors = FALSE
            )
        }
    )
}

vl_compact_summaries <- function(result) {
    cfg <- result$config
    rows <- vl_summary_rows(result)
    members <- vl_summary_membership(result)
    cov <- result$cell_counts[c("sample_id", "species", "cell_label", "n_cells")]
    e <- result$marker_expression
    if (nrow(e)) e$profile_id <- e$sample_id
    m <- members
    if (nrow(m)) m$profile_id <- m$sample_id
    sample_cov <- cov
    sample_cov$profile_id <- sample_cov$sample_id
    gene <- vl_enrichment(e, cfg)
    by_sample <- vl_profile_scores(gene, m, sample_cov, rows, cfg)

    units <- vl_summary_units(result$sample_info)
    pooled <- vl_pool_libraries(result$marker_expression, cov, members, units)
    unit_gene <- vl_enrichment(pooled$expression, cfg)
    by_unit <- vl_profile_scores(unit_gene, pooled$membership, pooled$coverage, rows, cfg)
    species <- vl_species_scores(by_unit$scores, cfg)

    # Coverage and source-row dependencies remain explicit, not counted as votes.
    combinations <- expand.grid(
        row_id = rows$row_id,
        species = unique(result$sample_info$species_code),
        stringsAsFactors = FALSE
    )
    present <- vl_group_apply(
        members,
        c("row_id", "species"),
        function(d) {
            genes <- sort(unique(d$feature_key))
            data.frame(
                d[1L, c("row_id", "species"), drop = FALSE],
                n_genes_mapped = length(genes),
                n_families_mapped = length(unique(d$family_key)),
                query_genes = paste(genes, collapse = ";"),
                stringsAsFactors = FALSE
            )
        }
    )
    if (nrow(present)) combinations <- merge(combinations, present, by = c("row_id", "species"), all.x = TRUE, sort = FALSE)
    for (nm in c("n_genes_mapped", "n_families_mapped")) {
        if (!nm %in% names(combinations)) combinations[[nm]] <- 0L
        combinations[[nm]][is.na(combinations[[nm]])] <- 0L
    }
    if (!"query_genes" %in% names(combinations)) combinations$query_genes <- ""
    combinations$query_genes[is.na(combinations$query_genes)] <- ""
    combinations$same_query_genes_as <- ""
    for (i in seq_len(nrow(combinations))) {
        if (!nzchar(combinations$query_genes[i])) next
        same <- combinations$species == combinations$species[i] &
            combinations$query_genes == combinations$query_genes[i] & combinations$row_id != combinations$row_id[i]
        combinations$same_query_genes_as[i] <- paste(combinations$row_id[same], collapse = ";")
    }
    combinations <- merge(rows, combinations, by = "row_id", all.y = TRUE, sort = FALSE)
    shared <- data.frame()
    if (nrow(members)) shared <- vl_group_apply(
        unique(members[c("row_id", "species", "feature_key")]),
        c("species", "feature_key"),
        function(d) {
            data.frame(
                species = d$species[1L],
                feature_key = d$feature_key[1L],
                n_rows = length(unique(d$row_id)),
                row_ids = paste(unique(d$row_id), collapse = ";")
            )
        }
    )
    if (nrow(shared)) shared <- shared[shared$n_rows > 1L, , drop = FALSE]
    result$summary_rows <- rows
    result$summary_units <- units
    result$marker_enrichment_by_sample <- gene
    result$marker_enrichment_by_unit <- unit_gene
    result$marker_family_scores <- by_unit$families
    result$marker_summary_coverage <- combinations
    result$shared_marker_features <- shared
    for (origin in c("published", "consensus")) {
        result[[paste0(origin, "_summary_by_sample")]] <- by_sample$scores[by_sample$scores$panel_origin == origin, , drop = FALSE]
        result[[paste0(origin, "_summary_by_unit")]] <- by_unit$scores[by_unit$scores$panel_origin == origin, , drop = FALSE]
        result[[paste0(origin, "_summary_by_species")]] <- species[species$panel_origin == origin, , drop = FALSE]
    }
    result
}

# 7. Reviewer-facing heatmaps and compact sample-level supplementary figures ----
# Square heatmap tiles; compact labels (gene name/ID and reported cell type).

# Attach display metadata only; no changes to expression summaries.
vl_summary_plot_metadata <- function(rows, result) {
    p <- result$marker_panel
    m <- result$marker_mapping
    ix <- match(rows$row_id, p$record_id)
    rows$display_gene <- as.character(rows$marker)
    rows$evidence <- as.character(p$evidence[ix])

    for (i in which(rows$panel_origin == "published")) {
        gene <- rows$display_gene[i]
        if (!vl_empty(gene) && !startsWith(tolower(trimws(gene)), "unnamed")) next

        mm <- m[m$record_id == rows$row_id[i], , drop = FALSE]
        # Prefer the exact resolved source locus, including approved overrides.
        source <- unique(vl_key(mm$source_gene_used))
        source <- source[!vl_empty(source)]
        if (!length(source)) {
            source <- vl_key(p$published_gene_id[ix[i]])
            source <- source[!vl_empty(source)]
        }
        potri <- source[grepl("^Potri\\.", source)]
        # If the source is from another species, use its Populus counterpart
        # only when the mapping is unique among successfully mapped genes.
        if (!length(potri)) {
            potri <- unique(
                vl_key(
                    mm$query_gene[
                        mm$species == "PoT" & mm$mapping_status == "mapped_feature"
                    ]
                )
            )
            potri <- potri[!vl_empty(potri) & grepl("^Potri\\.", potri)]
        }
        rows$display_gene[i] <- if (length(potri) == 1L) potri else if (length(source)) {
            source[1L]
        } else "Gene ID unavailable"
    }
    rows
}

vl_summary_row_labels <- function(rows, show_record_id = FALSE) {
    wrap <- function(x, width = 46L) {
        if (vl_empty(x)) return("")
        paste(strwrap(x, width = width), collapse = "\n")
    }
    vapply(
        seq_len(nrow(rows)),
        function(i) {
            if (rows$panel_origin[i] == "consensus") return(rows$identity[i])
            first <- if (show_record_id) {
                paste(rows$row_id[i], rows$display_gene[i], sep = " | ")
            } else rows$display_gene[i]
            # Keep the published biological expectation, without forcing a fine Tung label.
            parts <- c(first, wrap(rows$identity[i]))
            paste(parts[nzchar(parts)], collapse = "\n")
        },
        character(1)
    )
}

# Use one symmetric colour range per species and marker panel, across all pages.
# The configured summary_colour_limit remains an upper cap, not a fixed range.
vl_summary_colour_bound <- function(x, cap) {
    x <- abs(x[is.finite(x)])
    if (!length(x)) return(min(1, cap))
    q <- as.numeric(stats::quantile(x, 0.95, names = FALSE))
    min(cap, max(0.5, ceiling(q * 2) / 2))
}

vl_plot_summary_panel <- function(
    d,
    rows,
    cov,
    cfg,
    title,
    subtitle,
    stem,
    facets,
    sample_level = FALSE,
    colour_limits
) {
    if (!requireNamespace("patchwork", quietly = TRUE)) {
        stop("The species-specific heatmaps require patchwork.")
    }
    row_ids <- rows$row_id
    d <- d[d$row_id %in% row_ids, , drop = FALSE]
    if (!nrow(d)) return(NULL)

    # Exclude cell types absent from the entire displayed facet.
    present <- unique(d[d$n_cells_for_plot > 0, c("facet_id", "cell_label")])
    d <- merge(d, present, by = c("facet_id", "cell_label"), sort = FALSE)
    if (!nrow(d)) return(NULL)

    count_column <- "No. of mapped genes"
    gap_column <- "__ray_fusiform_gap__"
    ray_labels <- c("Ray Organizer", "Ray Precursor", "Ray")
    fusiform_labels <- setdiff(vl_labels, ray_labels)
    x_levels <- c(ray_labels, gap_column, fusiform_labels, count_column)
    d$row_id <- factor(d$row_id, levels = rev(row_ids))
    cov <- cov[cov$row_id %in% row_ids & cov$facet_id %in% facets, , drop = FALSE]
    cov$row_id <- factor(cov$row_id, levels = rev(row_ids))
    cov$cell_label <- count_column
    labels <- stats::setNames(vl_summary_row_labels(rows, show_record_id = FALSE), row_ids)

    plots <- vector("list", length(facets))
    widths <- numeric(length(facets))
    for (i in seq_along(facets)) {
        facet <- facets[i]
        limit <- unname(colour_limits[facet])
        stopifnot(length(limit) == 1L, is.finite(limit), limit > 0)
        z <- d[d$facet_id == facet, , drop = FALSE]
        cc <- cov[cov$facet_id == facet, , drop = FALSE]
        observed <- unique(as.character(z$cell_label))
        keep_gap <- any(ray_labels %in% observed) && any(fusiform_labels %in% observed)
        x <- x_levels[x_levels %in% c(
            observed,
            count_column,
            if (keep_gap) gap_column
        )]
        x_labels <- stats::setNames(ifelse(x == gap_column, "", x), x)
        widths[i] <- length(x)
        z$plot_value <- pmax(-limit, pmin(limit, z$display_score))
        z$coverage_mark <- if (sample_level) rep("", nrow(z)) else ifelse(
            is.finite(z$display_score) & z$n_profiles_evaluable < z$n_profiles_total,
            paste0(z$n_profiles_evaluable, "/", z$n_profiles_total),
            ""
        )
        z$text_colour <- ifelse(
            is.finite(z$plot_value) & abs(z$plot_value) >= 0.75 * limit,
            "white",
            "grey25"
        )

        p <- ggplot2::ggplot(z, ggplot2::aes(cell_label, row_id, fill = plot_value)) +
            ggplot2::geom_tile(colour = "white", linewidth = 0.2, width = 1, height = 1) +
            # ggplot2::geom_text(ggplot2::aes(label = coverage_mark, colour = text_colour), size = 2.1) +
            # ggplot2::scale_colour_identity() +
            ggplot2::geom_text(
                data = cc,
                ggplot2::aes(cell_label, row_id, label = count_label),
                inherit.aes = FALSE,
                size = 2.35,
                colour = "grey25"
            ) +
            ggplot2::scale_x_discrete(
                limits = x,
                labels = x_labels,
                drop = FALSE,
                expand = ggplot2::expansion(add = 0.5)
            ) +
            ggplot2::scale_y_discrete(
                limits = rev(row_ids),
                labels = labels,
                drop = FALSE,
                expand = ggplot2::expansion(add = 0.5)
            ) +
            ggplot2::coord_fixed(ratio = 1) +
            ggplot2::scale_fill_gradient2(
                low = "#2166AC",
                mid = "#FFFFFF",
                high = "#B2182B",
                midpoint = 0,
                limits = c(-limit, limit),
                na.value = "#D1E8D4",
                breaks = c(-limit, 0, limit),
                oob = scales::squish
            ) +
            ggplot2::guides(
                fill = ggplot2::guide_colourbar(
                    title.position = "top",
                    title.hjust = 0.5,
                    barwidth = grid::unit(1.2, "in"),
                    barheight = grid::unit(0.12, "in")
                )
            ) +
            ggplot2::labs(title = facet, x = NULL, y = NULL, fill = "log2 ratio") +
            ggplot2::theme_minimal(base_size = 10) +
            ggplot2::theme(
                panel.grid = ggplot2::element_blank(),
                axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = 8),
                axis.text.y = if (i == 1L) ggplot2::element_text(size = 8, lineheight = 0.95) else ggplot2::element_blank(),
                plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 10),
                legend.position = "bottom",
                legend.title = ggplot2::element_text(size = 9),
                legend.text = ggplot2::element_text(size = 8),
                plot.margin = ggplot2::margin(8, 6, 8, 6)
            )
        plots[[i]] <- p
    }

    caption <- paste0(
        if (sample_level) "Expression relative to the mean across adequately sampled cell types in each sample.\n" else
        "Median log2 expression ratios across samples; each gene is compared with its mean across cell types in the same sample.\n",
        if (all(rows$panel_origin == "consensus"))
        "Ratios are averaged within orthogroups and then across orthogroups.\n" else "",
        "Grey = unavailable or entirely undetected; cell types with fewer than ",
        cfg$min_cells,
        " cells are not scored.\n",
        if (!sample_level) "Numbers inside colored cells: samples included / total samples.\n" else "",
        if (sample_level) "Color scale shared with the corresponding species summary.\n" else
        "Color scales differ by species; compare colors within a species only.\n",
        "Ranges are held constant across marker pages; extreme values are capped for display."
    )
    p <- patchwork::wrap_plots(
        plots,
        nrow = 1L,
        widths = widths,
        guides = if (sample_level) "collect" else "keep"
    ) +
        patchwork::plot_annotation(
            title = title,
            subtitle = subtitle,
            caption = caption,
            theme = ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0, size = 8))
        )
    if (sample_level) p <- p & ggplot2::theme(legend.position = "bottom")
    max_lines <- max(lengths(strsplit(unname(labels), "\n", fixed = TRUE)))
    # Size the output around a common square tile, plus space for labels,
    # separate legends, margins and captions. Discrete axis ranges are exactly
    # the number of levels, so patchwork's relative widths match panel widths.
    tile_inches <- max(0.38, max_lines * 8 * 0.95 / 72 + 0.06)
    height <- nrow(rows) * tile_inches + 3.8
    width <- sum(widths) * tile_inches + 3.5 + 0.25 * length(facets)
    vl_save_plot(p, stem, width = width, height = height, cfg = cfg)
}

vl_plot_compact <- function(result) {
    cfg <- result$config
    rows <- vl_summary_plot_metadata(result$summary_rows, result)
    species <- unique(result$sample_info$species_code)
    species <- c(intersect(cfg$summary_species_order, species), setdiff(species, cfg$summary_species_order))
    figs <- list()
    for (origin in c("published", "consensus")) {
        meta <- rows[rows$panel_origin == origin, , drop = FALSE]
        if (!nrow(meta)) next
        # Display the published rows in the order of the input marker CSV.
        if (origin == "published") {
            meta <- meta[order(match(meta$row_id, result$marker_panel$record_id)), , drop = FALSE]
        }
        pages <- split(seq_len(nrow(meta)), ceiling(seq_len(nrow(meta)) / cfg$summary_rows_per_page))
        d <- result[[paste0(origin, "_summary_by_species")]]
        # Calculate limits before pagination, using only finite displayed scores.
        species_limits <- stats::setNames(
            vapply(
                species,
                function(sp) {
                    vl_summary_colour_bound(d$display_score[d$species == sp], cfg$summary_colour_limit)
                },
                numeric(1)
            ),
            species
        )
        # Count unique measured genes across samples, rather than the number of
        # orthogroups or a range of sample-specific counts. Keep detailed coverage in CSVs.
        cov <- result$marker_summary_coverage
        cov <- cov[cov$row_id %in% meta$row_id,
            c("row_id", "species", "n_genes_mapped"), drop = FALSE]
        cov$count_label <- as.character(cov$n_genes_mapped)

        # Libraries sharing an explicit bio_id have already been combined.
        unit_counts <- vapply(
            species,
            function(sp) length(
                unique(
                    result$summary_units$profile_id[
                        result$summary_units$species == sp]
                )
            ),
            integer(1)
        )
        species_names <- c(
            PoT = "Populus",
            EuG = "Eucalyptus",
            LiC = "Liriodendron",
            TrA = "Trochodendron"
        )
        display_names <- unname(species_names[species])
        display_names[is.na(display_names)] <- species[is.na(display_names)]
        facet_labels <- stats::setNames(
            paste0(
                display_names,
                " (",
                unit_counts,
                ifelse(unit_counts == 1L, " sample)", " samples)")
            ),
            species
        )
        d$facet_id <- unname(facet_labels[d$species])
        d$n_cells_for_plot <- d$n_cells_max
        cov$facet_id <- unname(facet_labels[cov$species])
        title <- if (origin == "published") "Expression of published markers" else "Expression of Populus-derived markers"
        subtitle <- if (origin == "published") {
            "Marker names and reported cell types are shown on the left."
        } else "Markers are grouped by the Populus cell labels used to identify them."
        for (pg in seq_along(pages)) {
            file <- vl_plot_summary_panel(
                d,
                meta[pages[[pg]], , drop = FALSE],
                cov,
                cfg,
                paste0(title, " | page ", pg, "/", length(pages)),
                subtitle,
                file.path(cfg$path_output, "plots_summary", sprintf("%s_species_p%02d", origin, pg)),
                facets = unname(facet_labels),
                colour_limits = stats::setNames(unname(species_limits[species]), unname(facet_labels))
            )
            if (!is.null(file)) figs[[length(figs) + 1L]] <- data.frame(
                section = paste0(origin, "_summary"),
                plot_set = origin,
                page = pg,
                file = file
            )
        }
        if (!cfg$make_sample_heatmaps) next
        d <- result[[paste0(origin, "_summary_by_sample")]]
        d$n_cells_for_plot <- d$n_cells
        d$facet_id <- d$sample_id
        for (sp in species) {
            sids <- result$sample_info$sample_id[result$sample_info$species_code == sp]
            sample_pages <- split(sids, ceiling(seq_along(sids) / cfg$samples_per_page))
            for (spg in seq_along(sample_pages)) {
                ss <- sample_pages[[spg]]
                z <- d[d$sample_id %in% ss, , drop = FALSE]
                cc <- unique(z[c("row_id", "facet_id", "n_genes_mapped")])
                cc$count_label <- as.character(cc$n_genes_mapped)
                for (pg in seq_along(pages)) {
                    file <- vl_plot_summary_panel(
                        z,
                        meta[pages[[pg]], , drop = FALSE],
                        cc,
                        cfg,
                        paste0(title, " | ", sp, " | marker page ", pg, "/", length(pages)),
                        subtitle,
                        file.path(
                            cfg$path_output,
                            "plots_summary_samples",
                            sprintf("%s_%s_p%02d_s%02d", origin, sp, pg, spg)
                        ),
                        ss,
                        sample_level = TRUE,
                        colour_limits = stats::setNames(rep(unname(species_limits[sp]), length(ss)), ss)
                    )
                    if (!is.null(file)) figs[[length(figs) + 1L]] <- data.frame(
                        section = paste0(origin, "_samples"),
                        plot_set = origin,
                        species = sp,
                        page = pg,
                        sample_page = spg,
                        file = file
                    )
                }
            }
        }
    }
    vl_bind(figs)
}


# 8. Run, save compact summaries, and refresh without loading count matrices -----

vl_make_plots <- function(result) {
    if (!isTRUE(result$config$make_plots)) return(data.frame())
    plots <- list(vl_plot_similarity(result), vl_plot_compact(result))
    if (isTRUE(result$config$make_dotplots)) plots[[length(plots) + 1L]] <- vl_plot_markers(result)
    vl_bind(plots)
}

vl_export_summaries <- function(result) {
    tables <- c(
        "summary_rows",
        "summary_units",
        "marker_enrichment_by_sample",
        "marker_enrichment_by_unit",
        "marker_family_scores",
        "marker_summary_coverage",
        "shared_marker_features",
        "published_summary_by_sample",
        "published_summary_by_unit",
        "published_summary_by_species",
        "consensus_summary_by_sample",
        "consensus_summary_by_unit",
        "consensus_summary_by_species"
    )
    for (nm in tables) vl_write(result[[nm]], file.path(result$config$path_output, paste0(nm, ".csv")))
    invisible(result)
}

vl_write_figure_gallery <- function(result) {
    # A small linked gallery, not embedded hundreds of times in the main report.
    d <- result$plots
    if (!nrow(d)) return(invisible(NULL))
    esc <- function(x) {
        x <- gsub("&", "&amp;", x, fixed = TRUE)
        x <- gsub("<", "&lt;", x, fixed = TRUE)
        gsub('"', "&quot;", x, fixed = TRUE)
    }
    rel <- substring(d$file, nchar(normalizePath(result$config$path_output, mustWork = TRUE)) + 2L)
    links <- vapply(
        seq_len(nrow(d)),
        function(i) {
            paste0('<li>', esc(d$section[i]), ': <a href="', esc(rel[i]), '">', esc(basename(rel[i])), '</a></li>')
        },
        character(1)
    )
    writeLines(
        c(
            '<!doctype html><meta charset="utf-8"><title>Annotation evidence figures</title>',
            '<h1>Annotation evidence figure index</h1>',
            '<p>Compact species summaries are in the main report. Sample heatmaps and optional dotplots remain available here.</p>',
            '<ul>',
            links,
            '</ul>'
        ),
        file.path(result$config$path_output, "figure_index.html")
    )
}

vl_run <- function(params, root = getwd()) {
    for (package in c("Matrix", "ggplot2")) {
        if (!requireNamespace(package, quietly = TRUE)) stop("Required package is unavailable: ", package)
    }
    cfg <- vl_config(params, root)
    manifest <- vl_manifest(cfg)
    panels <- vl_read_panels(cfg)
    orth <- vl_orthology(cfg, panels$panel)
    overrides <- vl_overrides(cfg)
    profiles <- list()
    statistics <- list()
    for (i in seq_len(nrow(manifest))) {
        row <- manifest[i, , drop = FALSE]
        message("Processing ", i, "/", nrow(manifest), ": ", row$sample_id)
        z <- vl_analyse_sample(row, orth, overrides, panels$panel, cfg)
        profiles[[row$sample_id]] <- z$profile
        z$profile <- NULL
        statistics[[row$sample_id]] <- z
        invisible(gc())
    }
    result <- list(
        schema_version = "cluster-marker-review-4",
        config = cfg,
        sample_info = manifest,
        marker_panel = panels$panel,
        consensus_candidates = panels$candidates,
        orthogroup_coverage = vl_bind(lapply(profiles, `[[`, "coverage")),
        orthogroup_profiles = profiles,
        input_qc = vl_bind(lapply(statistics, `[[`, "qc")),
        cell_counts = vl_bind(lapply(statistics, `[[`, "counts")),
        marker_mapping = vl_bind(lapply(statistics, `[[`, "mapping")),
        marker_expression = vl_bind(lapply(statistics, `[[`, "expression"))
    )
    result$pairwise_similarity <- vl_all_correlations(profiles, cfg)
    result <- vl_compact_summaries(result)
    for (
        nm in c(
            "sample_info",
            "marker_panel",
            "consensus_candidates",
            "input_qc",
            "cell_counts",
            "orthogroup_coverage",
            "marker_mapping",
            "marker_expression",
            "pairwise_similarity"
        )
    ) {
        vl_write(result[[nm]], file.path(cfg$path_output, paste0(nm, ".csv")))
    }
    vl_export_summaries(result)
    for (sid in names(profiles)) {
        x <- profiles[[sid]]$mean
        vl_write(
            data.frame(orthogroup = rownames(x), x, check.names = FALSE),
            file.path(cfg$path_output, "cluster_means", paste0(sid, ".csv"))
        )
    }
    inputs <- unique(
        c(
            cfg$path_known_markers,
            cfg$path_orthogroup,
            cfg$path_shuai_orthogroups,
            cfg$path_mapping_overrides,
            cfg$path_sample_info,
            panels$candidate_files,
            manifest$path_cell_label
        )
    )
    inputs <- inputs[nzchar(inputs) & file.exists(inputs)]
    result$input_checksums <- data.frame(path = inputs, md5 = unname(tools::md5sum(inputs)))
    vl_write(result$input_checksums, file.path(cfg$path_output, "input_checksums.csv"))
    result$plots <- data.frame()
    saveRDS(result, file.path(cfg$path_output, "validation_summary.rds"))
    result$plots <- vl_make_plots(result)
    vl_write(result$plots, file.path(cfg$path_output, "plot_index.csv"))
    vl_write_figure_gallery(result)
    saveRDS(result, file.path(cfg$path_output, "validation_summary.rds"))
    writeLines(capture.output(utils::sessionInfo()), file.path(cfg$path_output, "sessionInfo.txt"))
    result
}

vl_replot_saved <- function(
    summary_file,
    params = list(),
    root = NULL,
    dot_min_size = NULL,
    dot_low_colour = NULL,
    make_dotplots = NULL,
    make_sample_heatmaps = NULL
) {
    result <- readRDS(summary_file)
    if (
        length(result$schema_version) != 1L ||
        !result$schema_version %in% c("cluster-marker-review-3", "cluster-marker-review-4")
    ) {
        stop("Saved data lack full orthogroup profiles. Run vl_run() once with this workflow.")
    }
    old <- result$config
    if (is.null(root)) root <- old$root
    edits <- list(
        dot_min_size = dot_min_size,
        dot_low_colour = dot_low_colour,
        make_dotplots = make_dotplots,
        make_sample_heatmaps = make_sample_heatmaps
    )
    edits <- edits[!vapply(edits, is.null, logical(1))]
    requested <- utils::modifyList(
        list(
            dot_min_size = 0.6,
            dot_low_colour = "grey90",
            make_plots = TRUE,
            make_dotplots = FALSE,
            make_sample_heatmaps = TRUE,
            summary_colour_limit = 2
        ),
        params
    )
    requested <- utils::modifyList(requested, edits)
    for (nm in c("marker_scale_factor", "orthogroup_scale_factor", "keep_only_transfer_pass")) {
        if (!is.null(requested[[nm]]) && !isTRUE(all.equal(requested[[nm]], old[[nm]]))) {
            stop(nm, " changed: use reuse_results = FALSE to recalculate expression.")
        }
    }
    # Migration only: remove obsolete options/metadata from pre-compact saved objects.
    old$include_single_copy <- NULL
    old$single_copy_species <- NULL
    old$reuse_results <- NULL
    result$orthogroup_copy_counts <- NULL
    cfg <- vl_config(utils::modifyList(old, requested), root)
    result$config <- cfg

    # Refuse stale marker/label results when small input files have changed.
    hashes <- result$input_checksums
    hash_path <- file.path(old$path_output, "input_checksums.csv")
    if (is.null(hashes) && file.exists(hash_path)) hashes <- vl_csv(hash_path)
    if (!is.null(hashes) && nrow(hashes)) {
        keep <- file.exists(hashes$path) & hashes$path != old$path_sample_info
        if (any(keep)) {
            current_md5 <- unname(tools::md5sum(hashes$path[keep]))
            if (any(current_md5 != hashes$md5[keep])) {
                stop("Marker, mapping, or label input changed: use reuse_results = FALSE.")
            }
        }
    }
    for (
        nm in c(
            "path_known_markers",
            "path_orthogroup",
            "path_shuai_orthogroups",
            "path_mapping_overrides",
            "path_consensus_dir"
        )
    ) {
        if (!identical(cfg[[nm]], vl_path(old[[nm]], root))) {
            stop(nm, " changed: use reuse_results = FALSE.")
        }
    }
    # When metadata are available, allow explicit bio_id updates without changing cells.
    if (nzchar(cfg$path_sample_info) && file.exists(cfg$path_sample_info)) {
        current <- vl_manifest(cfg)
        if (!setequal(current$sample_id, result$sample_info$sample_id)) {
            stop("Sample membership changed: run the full analysis.")
        }
        at <- match(result$sample_info$sample_id, current$sample_id)
        if (!all(current$species_code[at] == result$sample_info$species_code)) {
            stop("Sample species changed: run the full analysis.")
        }
        for (nm in c("path_cell_label", "path_10x", "counts_rds")) {
            if (!identical(as.character(current[[nm]][at]), as.character(result$sample_info[[nm]]))) {
                stop(nm, " changed in the manifest: run the full analysis.")
            }
        }
        result$sample_info$bio_id <- current$bio_id[at]
    }
    # Protect the exact previous numerical results, including removed sensitivity rows.
    backup <- paste0(sub("\\.rds$", "", summary_file), "_before_compact_summary.rds")
    if (!file.exists(backup) && !file.copy(summary_file, backup)) stop("Could not archive the previous RDS.")
    result$schema_version <- "cluster-marker-review-4"
    result$pairwise_similarity <- vl_all_correlations(result$orthogroup_profiles, cfg)
    result <- vl_compact_summaries(result)
    vl_write(result$pairwise_similarity, file.path(cfg$path_output, "pairwise_similarity.csv"))
    vl_write(result$sample_info, file.path(cfg$path_output, "sample_info.csv"))
    result$cell_counts$bio_id <- result$sample_info$bio_id[match(
        result$cell_counts$sample_id,
        result$sample_info$sample_id
    )]
    vl_write(result$cell_counts, file.path(cfg$path_output, "cell_counts.csv"))
    vl_export_summaries(result)
    # Save first: an interrupted plot/render must not require reading the counts again.
    result$plots <- data.frame()
    saveRDS(result, file.path(cfg$path_output, "validation_summary.rds"))
    result$plots <- vl_make_plots(result)
    vl_write(result$plots, file.path(cfg$path_output, "plot_index.csv"))
    vl_write_figure_gallery(result)
    saveRDS(result, file.path(cfg$path_output, "validation_summary.rds"))
    result
}
