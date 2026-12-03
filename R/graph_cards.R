# Validate manually supplied rows before spdep::card() or listw2sn() enter C.
# In particular, 0L must never be mixed with ordinary neighbour indices.
graph_cards <- function(listw, cells, ids) {
    if (!inherits(listw, "listw") || !is.list(listw) ||
        !inherits(listw$neighbours, "nb") || !is.list(listw$neighbours) ||
        !is.list(listw$weights)) {
        stop("listw must contain spdep neighbour and weight lists.", call. = FALSE)
    }
    n <- length(cells)
    if (length(ids) != n || anyNA(ids) || anyDuplicated(ids) || anyNA(match(ids, cells))) {
        stop("Graph region IDs and CDS cells must match bijectively.", call. = FALSE)
    }
    nb <- listw$neighbours
    weights <- listw$weights
    nb_ids <- attr(nb, "region.id", exact = TRUE)
    if (!is.null(nb_ids) && !identical(as.character(nb_ids), ids)) {
        stop("listw and neighbour region IDs disagree.", call. = FALSE)
    }
    if (length(nb) != n || length(weights) != n) {
        stop("Expected one neighbour and weight row per cell.", call. = FALSE)
    }
    card <- vapply(nb, function(row) {
        if (!is.integer(row) || is.object(row) || !is.null(dim(row)) ||
            !length(row) || anyNA(row)) {
            stop("Neighbour rows must be nonempty integer vectors.", call. = FALSE)
        }
        if (length(row) == 1L && row[1L] == 0L) return(0L)
        if (min(row) <= 0L || max(row) > n || anyDuplicated(row)) {
            stop("Invalid or duplicate neighbour index. An isolate must be a single 0L.", call. = FALSE)
        }
        length(row)
    }, integer(1), USE.NAMES = FALSE)
    if (any(lengths(weights) != card) || sum(as.double(card)) > .Machine$integer.max) {
        stop("Invalid or unsupported listw edge counts.", call. = FALSE)
    }
    valid_weight <- function(w) {
        is.null(w) || (is.double(w) && !is.object(w) && is.null(dim(w)) && all(is.finite(w)))
    }
    if (!all(vapply(weights, valid_weight, logical(1)))) {
        stop("listw weights must be finite double vectors from spdep.", call. = FALSE)
    }
    card
}
