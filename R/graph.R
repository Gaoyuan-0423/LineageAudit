# A single per-session entry bounds retained memory. Store only a fingerprint
# and materialized graph data, never the calling frame, CDS, or expression.
.graph_cache <- new.env(parent = emptyenv())
.graph_cache$hits <- 0L
.graph_cache$builds <- 0L

#' @rdname fast_graph_cache_info
#' @export
clear_fast_graph_cache <- function() {
    .row_diagnostics$native <- NULL
    .graph_cache$entry <- NULL
    .graph_cache$hits <- 0L
    .graph_cache$builds <- 0L
    invisible(NULL)
}

#' Inspect or clear the session's graph cache
#'
#' The cache holds one ordered cell graph, its input fingerprint, edge
#' arrays and graph constants. Only successful cache insertions replace it.
#' Counts, size factors and tests are read afresh on every call.
#' @return A list containing hits, builds (successful insertions), key
#'   (SHA-256 of graph inputs), and approximate entry bytes. Clearing
#'   discards the entry and counters and returns NULL invisibly.
#' @seealso [fast_graph_test()], [prepare_fast_graph()]
#' @examples
#' clear_fast_graph_cache()
#' fast_graph_cache_info()
#' @export
fast_graph_cache_info <- function() {
    entry <- .graph_cache$entry
    list(hits = .graph_cache$hits, builds = .graph_cache$builds, key = entry$key,
         bytes = as.numeric(utils::object.size(entry)))
}

graph_key <- function(cds, neighbor_graph, k, requested, resolved) {
    principal <- NULL
    if (neighbor_graph == "principal_graph") {
        g <- monocle3::principal_graph(cds)[["UMAP"]]
        aux <- monocle3::principal_graph_aux(cds)[["UMAP"]]
        # Hash graph contents, avoiding igraph's instance-specific pointers.
        principal <- list(
            directed = igraph::is_directed(g), vertices = igraph::vcount(g),
            edges = igraph::as_edgelist(g, names = FALSE),
            graph_attrs = igraph::graph_attr(g), vertex_attrs = igraph::vertex_attr(g),
            edge_attrs = igraph::edge_attr(g), nodes = aux$dp_mst,
            projection = aux$pr_graph_cell_proj_closest_vertex
        )
    }
    inputs <- list(
        versions = graph_versions(resolved$method, neighbor_graph),
        options = list(zero_policy = spdep::get.ZeroPolicyOption(),
                       sp_check = spdep::get.spChkOption(),
                       matrix_lag = asNamespace("spdep")$get.listw_is_CsparseMatrix_Option()),
        cells = colnames(cds), coords = as.matrix(SingleCellExperiment::reducedDim(cds, "UMAP")),
        neighbor_graph = neighbor_graph, principal = principal, k = k,
        requested = requested, resolved = resolved
    )
    digest::digest(inputs, algo = "sha256", serializeVersion = 2L)
}

build_listw <- function(cds, neighbor_graph, k, control, audited = audited_graph_builder(control$method, neighbor_graph)) {
    m3 <- asNamespace("monocle3")
    if (audited && neighbor_graph == "principal_graph" && auto_reuse(control)) {
        fit <- tryCatch(principal_direct(cds,k,control),FastGraphUnsupportedPrincipal=function(e) NULL)
        if (!is.null(fit)) {
            attr(fit,"FastGraph_builder") <- "direct_principal"
            return(fit)
        }
    }
    if (!audited || neighbor_graph != "knn") {
        return(m3$calculateLW(cds = cds, k = k, neighbor_graph = neighbor_graph,
                              reduction_method = "UMAP", nn_control = control))
    }
    coords <- SingleCellExperiment::reducedDim(cds, "UMAP")
    n <- nrow(coords)
    if (n < 2L) stop("At least two cells are required to build a KNN graph.", call. = FALSE)
    search_size <- min(k + 1, n)
    if (control$method == "nn2") {
        indices <- RANN::nn2(coords, coords, search_size, searchtype = "standard")[[1L]]
    } else {
        index <- m3$make_nn_index(subject_matrix = coords, nn_control = control, verbose = FALSE)
        matches <- m3$search_nn_index(query_matrix = coords, nn_index = index,
                                     k = search_size, nn_control = control, verbose = FALSE)
        indices <- m3$swap_nn_row_index_point(nn_res = matches, verbose = FALSE)[[1L]]
    }
    # calculateLW builds a Jaccard igraph but only reads it in principal mode.
    # KNN uses columns 2..k+1 directly, even for nn2 ties where column 1
    # can differ from the query index. Preserve this order and the labels.
    labels <- as.character(seq_len(n))
    knn_list <- lapply(seq_len(n), function(i) {
        neighbours <- as.integer(indices[i, -1L])
        names(neighbours) <- labels[neighbours]
        neighbours
    })
    names(knn_list) <- rep(NA_character_, n)
    class(knn_list) <- "nb"
    attr(knn_list, "region.id") <- colnames(cds)
    spdep::nb2listw(knn_list, zero.policy = TRUE)
}

prepare_graph <- function(lw, cells) {
    card <- graph_cards(lw, cells, as.character(attr(lw, "region.id")))
    edges <- spdep::listw2sn(lw)
    if (nrow(edges) != sum(card) || anyNA(edges$to) ||
        any(edges$to < 1L | edges$to > length(cells)) || any(!is.finite(edges$weights))) {
        stop("Graph edges need valid cell indices and finite numeric weights.", call. = FALSE)
    }
    ed <- list(to = edges$to, weights = edges$weights)
    graph <- fg_cpp_weights_v2(card, ed$to, ed$weights)
    n <- as.double(sum(card > 0))
    wc <- list(n = n, n1 = n - 1, n2 = n - 2, n3 = n - 3, nn = n^2,
               S0 = sum(ed$weights), S1 = graph$s1, S2 = sum(graph$degrees^2))
    list(lw = lw, ed = ed, graph = graph, wc = wc,
         centered_weight_sum = sum(graph$row_totals))
}

graph_versions <- function(method, neighbor_graph) {
    search_package <- switch(method, nn2 = "RANN", annoy = "RcppAnnoy", hnsw = "RcppHNSW")
    packages <- c("monocle3", "spdep", search_package)
    if (neighbor_graph == "principal_graph") packages <- c(packages, "igraph")
    installed <- vapply(packages, function(p) {
        if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_
    }, character(1))
    c(FastGraph = as.character(utils::packageVersion("LineageAudit")), installed)
}

cache_mode <- function(cache) {
    if (identical(cache, TRUE)) return("reuse")
    if (identical(cache, FALSE)) return("none")
    if (is.character(cache) && length(cache) == 1L && cache %in% c("auto", "none", "reuse")) {
        return(cache)
    }
    stop("cache must be 'auto', 'reuse', 'none', TRUE, or FALSE.", call. = FALSE)
}

auto_reuse <- function(control) {
    if (control$method == "nn2") return(TRUE)
    if (!isTRUE(control$cores == 1)) return(FALSE)
    if (control$method == "annoy") {
        seed <- control$annoy_random_seed
        return(length(seed) == 1L && is.finite(seed) && seed > 0)
    }
    # The audited hnsw_build() defaults to seed 100 and single-threaded
    # insertion order is stable. Concurrent insertion may change the graph.
    control$method == "hnsw"
}

graph_control <- function(nn_control, k) {
    if (!is.list(nn_control)) stop("nn_control must be a list.", call. = FALSE)
    m3 <- asNamespace("monocle3")
    m3$set_nn_control(
        mode = 3, nn_control = nn_control,
        nn_control_default = m3$get_global_variable("nn_control_annoy_euclidean"),
        nn_index = NULL, k = k, verbose = FALSE
    )
}

get_graph <- function(cds, neighbor_graph = "knn", k = 25L, nn_control = list(),
                      cache = "auto", explicit = FALSE,
                      audit_mode = getOption("LineageAudit.audit_mode", "warn")) {
    mode <- cache_mode(cache)
    amode <- resolve_audit_mode(audit_mode)
    control <- graph_control(nn_control, k)
    audited <- audited_graph_builder(control$method, neighbor_graph)
    if (explicit && !audited) {
        if (amode == "strict") {
            stop("Cannot prepare a reusable graph with an unaudited graph builder.", call. = FALSE)
        }
        warning("Preparing explicit graph with an unaudited upstream graph builder ",
                "(falling back to monocle3::calculateLW); set audit_mode = 'strict' to require audited versions.",
                call. = FALSE)
    }
    keep <- audited && (mode == "reuse" || (mode == "auto" && auto_reuse(control)))
    if (keep || explicit) key <- graph_key(cds, neighbor_graph, k, nn_control, control)
    if (keep && identical(.graph_cache$entry$key, key)) {
        .graph_cache$hits <- .graph_cache$hits + 1L
        prepared <- .graph_cache$entry$prepared
        prepared$action <- "hit"
    } else {
        lw <- build_listw(cds, neighbor_graph, k, control, audited)
        prepared <- prepare_graph(lw, colnames(cds))
        prepared$backend <- if (audited && neighbor_graph == "knn") "fast_knn" else if (identical(attr(lw,"FastGraph_builder"),"direct_principal")) "direct_principal" else "monocle3"
        prepared$action <- if (keep) "build" else "uncached"
        if (keep) {
            .graph_cache$entry <- list(key = key, prepared = prepared)
            .graph_cache$builds <- .graph_cache$builds + 1L
        }
    }
    if (!explicit) return(prepared)
    object <- list(format_version = 1L, source = prepared$backend, cell_ids = colnames(cds),
                   neighbor_graph = neighbor_graph, k = k, nn_control = nn_control,
                   resolved_control = control, key = key, prepared = prepared,
                   versions = graph_versions(control$method, neighbor_graph))
    # Detect accidental edits to payloads, including the flattened native arrays.
    object$checksum <- graph_checksum(object)
    structure(object, class = "FastGraphWeights")
}

graph_checksum <- function(x) digest::digest(x, algo = "xxhash64", serializeVersion = 2L)

#' Prepare an explicit, input-checked Monocle3 cell graph
#'
#' This object is independent of the single-entry session cache. It records
#' the realized graph, including for stochastic searches. Passing it back to
#' [fast_graph_test()] checks implementation compatibility, input identity
#' and accidental object changes. Create a new graph after changing inputs.
#' @inheritParams fast_graph_test
#' @return A FastGraphWeights list with a format version, source, cell IDs,
#'   graph type, controls, package versions, input fingerprint, a checksum
#'   and prepared weights, ordered edges and constants. The object has no
#'   expression assay or CDS. Store it with saveRDS if needed.
#' @export
prepare_fast_graph <- function(cds, neighbor_graph = c("knn", "principal_graph"),
                               k = 25L, nn_control = list(), cache = "auto",
                               audit_mode = getOption("LineageAudit.audit_mode", "warn")) {
    amode <- resolve_audit_mode(audit_mode)
    require_statistical_kernel(amode)
    validate_cds(cds)
    neighbor_graph <- match.arg(neighbor_graph)
    validate_embedding(cds, neighbor_graph)
    # Only retain simple parameter values, never arbitrary user objects.
    bare_scalar <- function(x) is.null(x) || (is.atomic(x) && length(x) == 1L && is.null(attributes(x)))
    if (!is.list(nn_control) || length(setdiff(names(attributes(nn_control)), "names")) ||
        !all(vapply(nn_control, bare_scalar, logical(1)))) {
        stop("Explicit graphs require plain scalar nearest-neighbour controls.", call. = FALSE)
    }
    get_graph(cds, neighbor_graph, positive_integer(k, "k"), nn_control, cache, explicit = TRUE, audit_mode = amode)
}

check_explicit_graph <- function(cds, graph, audit_mode = getOption("LineageAudit.audit_mode", "warn")) {
    amode <- resolve_audit_mode(audit_mode)
    if (!identical(class(graph), "FastGraphWeights") || !identical(graph$format_version, 1L)) {
        stop("Expected a graph from prepare_fast_graph() with a supported format.", call. = FALSE)
    }
    payload <- unclass(graph)
    payload$checksum <- NULL
    if (!identical(graph_checksum(payload), graph$checksum)) {
        stop("Prepared graph was changed. Run prepare_fast_graph() again.", call. = FALSE)
    }
    type <- graph$neighbor_graph
    validate_embedding(cds, type)
    control <- graph_control(graph$nn_control, graph$k)
    audited_ok <- if (amode == "strict") audited_graph_builder(control$method, type) else TRUE
    if (!audited_ok ||
        !identical(graph$cell_ids, colnames(cds)) ||
        !identical(graph$key, graph_key(cds, type, graph$k, graph$nn_control, control))) {
        stop("Prepared graph and current graph inputs or dependencies differ. ",
             "Run prepare_fast_graph() again.", call. = FALSE)
    }
    prepared <- graph$prepared
    prepared$action <- "explicit"
    prepared
}
