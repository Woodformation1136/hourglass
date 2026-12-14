# Guard every plotting write; main-analysis files are read-only inputs.
canonical_path <- function(path) {
    path <- path.expand(path)
    if (file.exists(path) || dir.exists(path)) {
        return(normalizePath(path, mustWork = TRUE))
    }
    link <- Sys.readlink(path)
    if (!is.na(link) && nzchar(link)) {
        stop("Refusing unresolved symlink: ", path)
    }
    parent <- dirname(path)
    if (identical(parent, path)) {
        stop("Cannot resolve output: ", path)
    }
    leaf <- basename(path)
    p <- canonical_path(parent)
    if (leaf == "..") {
        return(dirname(p))
    }
    if (leaf == ".") {
        return(p)
    }
    file.path(p, leaf)
}

assert_plot_output <- function(path) {
    roots <- c(
        file.path(normalizePath("."), "outputs", "Plotting"),
        file.path(normalizePath("."), "test-Hourglass", "Plotting")
    )
    # Do not accept a plotting root redirected through a symlink.
    roots <- roots[vapply(
        roots,
        function(x) {
            identical(canonical_path(x), x)
        },
        logical(1)
    )]
    actual <- canonical_path(path)
    if (!any(actual == roots | startsWith(actual, paste0(roots, "/")))) {
        stop("Refusing to write outside the plotting directories: ", path)
    }
    invisible(actual)
}

make_plot_dir <- function(path) {
    assert_plot_output(path)
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    invisible(path)
}

write_plot_csv <- function(x, file) {
    assert_plot_output(file)
    make_plot_dir(dirname(file))
    write.csv(x, file, row.names = FALSE)
}

write_plot_rds <- function(x, file) {
    assert_plot_output(file)
    make_plot_dir(dirname(file))
    saveRDS(x, file)
}

read_required_csv <- function(path, columns = character()) {
    if (!file.exists(path) || dir.exists(path)) {
        stop("Missing read-only input: ", path)
    }
    x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
    missing <- setdiff(columns, names(x))
    if (length(missing)) {
        stop(path, " is missing columns: ", paste(missing, collapse = ", "))
    }
    if (anyDuplicated(names(x))) {
        stop("Duplicated CSV headers: ", path)
    }
    x
}
