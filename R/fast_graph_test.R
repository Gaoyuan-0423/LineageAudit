#' Test gene-wise Moran autocorrelation on a Monocle3 cell graph
#'
#' Inference uses Monocle3's analytic randomisation variance and normal
#' approximation. Cells without outgoing neighbours contribute to expression
#' moments. The graph statistic uses the effective number of nonempty rows.
#' The statistical kernel requires audited functions in monocle3 1.4.27 and
#' spdep 1.4-2. Unknown constructors run upstream, without session reuse.
#' @param cds Monocle3 cell_data_set with dgCMatrix counts, stored size factors
#'   and unique gene and cell IDs.
#' @param neighbor_graph "knn" or "principal_graph" on the UMAP embedding.
#'   Principal mode requires a graph learned with monocle3::learn_graph().
#' @param cores Number of fork workers for statistics. Use 1 on Windows.
#' @param k Requested number of neighbours. The audited KNN path can also
#'   return one neighbour per cell, a case where upstream matrix slicing
#'   may fail. As upstream, tied positions can result in self edges.
#' @param alternative "greater", "less", or "two.sided".
#' @param expression_family "uninormal" and "binomialff" use raw values.
#'   Other families use log10(count / size_factor + 0.1).
#' @param nn_control Monocle3 nearest-neighbour controls. The default list
#'   uses the installed Monocle3 defaults.
#' @param cache "auto" reuses audited nn2 graphs and reproducible single-thread
#'   approximate searches. "reuse" or TRUE retains the first realized graph
#'   with matching indices, UMAP, principal structure and controls.
#'   "none" or FALSE bypasses the session cache without replacing it.
#'   Changes to the global R seed alone do not invalidate a stored graph.
#' @param graph Optional object from [prepare_fast_graph()]. It supplies its
#'   own construction parameters and bypasses the session cache.
#' @param listw External spdep spatial weights with matching region IDs. The
#'   caller is responsible for their provenance and applicability to the data.
#' @param diagnostics Logical. Include null expectation EI, variance VI and
#'   kurtosis K in the fixed-listw output.
#' @param audit_mode Compatibility check mode for optional Monocle3/spdep
#'   dependencies: \code{"warn"} (default) warns when installed versions or
#'   function bodies differ from the audited release pair (monocle3 1.4.27,
#'   spdep 1.4-2) and proceeds; \code{"strict"} aborts unless exact audited
#'   versions and function hashes match. Defaults to
#'   \code{getOption("LineageAudit.audit_mode", "warn")}.
#' @return A data frame in input gene order with status, p_value,
#'   morans_test_statistic (Z), morans_I, gene metadata and q_value.
#'   BH applies to OK rows. Failed rows have q_value of 1. Negative
#'   variances can produce OK rows with non-finite probabilities.
#'   Conflicting metadata names receive a unique .metadata suffix.
#' @seealso [fast_graph_cache_info()], [fast_graph_diagnostics()]
#' @examples
#' if (requireNamespace("monocle3", quietly = TRUE) &&
#'     requireNamespace("spdep", quietly = TRUE) &&
#'     utils::packageVersion("monocle3") == "1.4.27" &&
#'     utils::packageVersion("spdep") == "1.4-2" &&
#'     utils::packageVersion("RANN") == "2.6.3") {
#' suppressPackageStartupMessages(library(monocle3))
#' x <- Matrix::Matrix(matrix(c(1, 3, 2, 1, 4, 3, 3, 1, 2, 2, 1, 4), 2L,
#'     dimnames = list(c("g1", "g2"), paste0("c", 1:6))), sparse = TRUE)
#' cds <- monocle3::new_cell_data_set(methods::as(x, "dgCMatrix"),
#'     gene_metadata = data.frame(gene_short_name = rownames(x), row.names = rownames(x)))
#' SingleCellExperiment::reducedDim(cds, "UMAP") <- cbind(1:6, (1:6)^2)
#' graph <- prepare_fast_graph(cds, k = 3L, nn_control = list(method = "nn2"))
#' fast_graph_test(cds, graph = graph)
#' }
#' @export
fast_graph_test <- function(cds, neighbor_graph = c("knn", "principal_graph"),
                            cores = 1L, k = 25L, alternative = "greater",
                            expression_family = "quasipoisson", nn_control = list(),
                            cache = "auto", graph = NULL,
                            audit_mode = getOption("LineageAudit.audit_mode", "warn")) {
    expr <- validate_cds(cds)
    cores <- validate_cores(cores)
    alternative <- match.arg(alternative, c("greater", "less", "two.sided"))
    mode <- resolve_audit_mode(audit_mode)
    require_statistical_kernel(mode)
    if (is.null(graph)) {
        neighbor_graph <- match.arg(neighbor_graph)
        k <- positive_integer(k, "k")
        validate_embedding(cds, neighbor_graph)
        prepared <- get_graph(cds, neighbor_graph, k, nn_control, cache, audit_mode = mode)
    } else {
        if (!missing(k) || !missing(nn_control) || !missing(neighbor_graph) || !missing(cache)) {
            stop("graph supplies its own controls. Omit k, nn_control, neighbor_graph and cache.",
                 call. = FALSE)
        }
        prepared <- check_explicit_graph(cds, graph, audit_mode = mode)
    }
    moran_rows(cds, expr, prepared, cores, alternative, expression_family, FALSE, audit_mode = mode)
}

#' @rdname fast_graph_test
#' @export
fast_graph_test_listw <- function(cds, listw, cores = 1L, alternative = "greater",
                                  expression_family = "quasipoisson", diagnostics = FALSE,
                                  audit_mode = getOption("LineageAudit.audit_mode", "warn")) {
    expr <- validate_cds(cds)
    cores <- validate_cores(cores)
    alternative <- match.arg(alternative, c("greater", "less", "two.sided"))
    if (!is.logical(diagnostics) || length(diagnostics) != 1L || is.na(diagnostics)) {
        stop("diagnostics must be TRUE or FALSE.", call. = FALSE)
    }
    mode <- resolve_audit_mode(audit_mode)
    require_statistical_kernel(mode)
    prepared <- prepare_graph(listw, colnames(expr))
    prepared$backend <- "external_listw"
    prepared$action <- "external"
    moran_rows(cds, expr, prepared, cores, alternative, expression_family, diagnostics, audit_mode = mode)
}

validate_embedding <- function(cds, neighbor_graph) {
    if (!"UMAP" %in% SingleCellExperiment::reducedDimNames(cds)) {
        stop("The CDS needs a UMAP embedding from monocle3::reduce_dimension().", call. = FALSE)
    }
    if (neighbor_graph == "principal_graph" &&
        is.null(monocle3::principal_graph(cds)[["UMAP"]])) {
        stop("The CDS needs a UMAP principal graph from monocle3::learn_graph().", call. = FALSE)
    }
    umap <- SingleCellExperiment::reducedDim(cds, "UMAP")
    if (!ncol(umap) || nrow(umap) != ncol(cds) || any(!is.finite(umap))) {
        stop("UMAP must have finite coordinates for every cell.", call. = FALSE)
    }
}

positive_integer <- function(x, label) {
    if (length(x) != 1L || !is.numeric(x) || !is.finite(x) || x < 1 ||
        x > .Machine$integer.max || x != floor(x)) {
        stop(label, " must be a positive integer.", call. = FALSE)
    }
    as.integer(x)
}

validate_cores <- function(cores) {
    cores <- positive_integer(cores, "cores")
    if (.Platform$OS.type == "windows" && cores > 1L) {
        stop("Parallel workers use fork. Set cores = 1 on Windows.", call. = FALSE)
    }
    cores
}

validate_cds <- function(cds) {
    if (!methods::is(cds, "cell_data_set")) {
        stop("cds must be a Monocle3 cell_data_set.", call. = FALSE)
    }
    expr <- SingleCellExperiment::counts(cds)
    if (!methods::is(expr, "dgCMatrix")) {
        stop("LineageAudit requires dgCMatrix counts.", call. = FALSE)
    }
    if (!nrow(expr) || !ncol(expr)) stop("The counts assay must contain both genes and cells.", call. = FALSE)
    for (ids in list(rownames(expr), colnames(expr))) {
        if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
            stop("The counts assay requires unique, nonmissing gene and cell IDs.", call. = FALSE)
        }
    }
    methods::validObject(expr)
    expr
}
