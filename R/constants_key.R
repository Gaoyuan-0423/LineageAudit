# Structural identity of the listw actually consumed by the statistic.
# Encoding is versioned separately from graph construction and inference.
# R serialization v2 writes XDR (including all double bits) and materializes
# ALTREP vectors. digest omits R's serialization header by default.
ordered_graph_hash <- function(lw, checked = FALSE) {
    ids <- as.character(attr(lw, "region.id", exact = TRUE))
    if (!checked) graph_cards(lw, ids, ids)
    nb <- lw$neighbours
    w <- lw$weights
    attributes(nb) <- NULL
    attributes(w) <- NULL
    payload <- list("FastGraph ordered listw v1", enc2utf8(ids),
                    lengths(nb, use.names = FALSE),
                    as.integer(unlist(nb, recursive = FALSE, use.names = FALSE)),
                    as.double(unlist(w, recursive = FALSE, use.names = FALSE)))
    # For a valid nb, a 0L row is an isolate and supplies zero weights.
    # Row boundaries, not just the flattened endpoints, are significant.
    digest::digest(payload, algo = "sha256", serializeVersion = 2L)
}

# Statistics audit is checked before lookup. Include the audited implementation
# and live options so changes to the dependency/configuration cannot reuse an
# entry produced under a different contract. These constants are independent of
# gene expression, the alternative and the number of workers.
native_constants_key <- function(graph_hash, zero.policy, adjust.n) {
    digest::digest(list("FastGraph native listw constants v1", graph_hash,
        spdep = getNamespaceVersion("spdep"), monocle3 = getNamespaceVersion("monocle3"),
        functions = .checked_functions$spdep[c("spweights.constants", "card", "Szero")],
        zero.policy = zero.policy, adjust.n = adjust.n,
        global_zero_policy = spdep::get.ZeroPolicyOption(), sp_check = spdep::get.spChkOption(),
        matrix_mode = asNamespace("spdep")$get.listw_is_CsparseMatrix_Option()),
        algo = "sha256", serializeVersion = 2L)
}
