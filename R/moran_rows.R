.row_diagnostics <- new.env(parent = emptyenv())

#' Inspect the most recent successful LineageAudit Moran test
#'
#' @return A list with statistical backend, graph backend and action, elapsed
#'   sparse transpose time (seconds), number of fallback rows, whether native
#'   graph constants were reused, and a fallback table of gene IDs, reasons,
#'   returned status and upstream errors. Set options(LineageAudit.record_graph_hash
#'   = TRUE) to also record ordered_graph_sha256 for the actual weights used.
#'   Fallback rows always trigger graph hashing. Before the first test returns NULL.
#' @export
fast_graph_diagnostics <- function() .row_diagnostics$last

# Native constants depend on the ordered neighbour and weight lists. This
# one-entry memo stores only a digest and scalar constants, never the CDS.
native_constants <- function(lw, zero.policy = TRUE, adjust.n = TRUE,
                             checked = FALSE, audit_mode = NULL) {
    require_statistical_kernel(audit_mode)
    graph_hash <- ordered_graph_hash(lw, checked = checked)
    key <- native_constants_key(graph_hash, zero.policy, adjust.n)
    old <- .row_diagnostics$native
    if (identical(key, old$key))
        return(list(wc = old$wc, reused = TRUE, graph_hash = graph_hash))
    wc <- spdep::spweights.constants(lw, zero.policy = zero.policy, adjust.n = adjust.n)
    .row_diagnostics$native <- list(key = key, wc = wc)
    list(wc = wc, reused = FALSE, graph_hash = graph_hash)
}

# A successful upstream test can return non-finite values. Preserve both its
# return status and its values so that BH sees exactly the upstream gene set.
native_row <- function(v, sf, lw, wc, alternative, raw) {
    x <- as.numeric(v)
    if (!raw) x <- suppressWarnings(log10(x / sf + 0.1))
    m3 <- asNamespace("monocle3")
    fit <- tryCatch(suppressWarnings(m3$my.moran.test(x, lw, wc, alternative = alternative)),
                    error = identity)
    if (inherits(fit, "error")) {
        return(list(values = rep(NA_real_, 6L), status = "FAIL", error = conditionMessage(fit)))
    }
    z <- x - mean(x)
    K <- length(z) * sum(z^4) / sum(z^2)^2
    list(values = c(unname(fit$estimate), K, unname(fit$statistic), fit$p.value),
         status = "OK", error = "")
}

moran_rows <- function(cds, expr, prepared, cores, alternative, expression_family, diagnostics,
                       audit_mode = NULL) {
    if (!is.character(expression_family) || length(expression_family) != 1L ||
        is.na(expression_family) || !nzchar(expression_family)) {
        stop("expression_family must be a single character string.", call. = FALSE)
    }
    raw <- expression_family %in% c("uninormal", "binomialff")
    lw <- prepared$lw
    ids <- as.character(attr(lw, "region.id"))
    if (!identical(ids, colnames(expr))) expr <- expr[, ids, drop = FALSE]
    start <- proc.time()[[3L]]
    xt <- Matrix::t(expr)
    transpose_s <- proc.time()[[3L]] - start
    sf <- unname(monocle3::size_factors(cds)[ids])
    if (!is.numeric(sf) || length(sf) != nrow(xt)) {
        stop("The CDS needs one numeric size factor per cell.", call. = FALSE)
    }
    ed <- prepared$ed
    graph <- prepared$graph
    wc <- prepared$wc
    n <- wc$n

    # Keep rowwise accumulation for centering, and flattened S0 for Monocle3's
    # inference. They can differ after floating-point summation on this graph.
    genes <- seq_len(ncol(xt))
    blocks <- split(genes, (genes - 1L) %/% 64L)
    rows <- parallel::mclapply(
        blocks, fg_cpp_rows_v2, expr_p = xt@p, expr_i = xt@i, values = xt@x,
        sf = sf, graph_p = graph$offsets, to = ed$to, weights = ed$weights,
        degrees = graph$degrees, raw = raw, s0 = wc$S0,
        centered_weight_sum = prepared$centered_weight_sum, n_eff = n, mc.cores = cores
    )
    if (any(!vapply(rows, is.matrix, logical(1)))) {
        stop("A LineageAudit row worker did not return its statistics.", call. = FALSE)
    }
    rows <- do.call(rbind, rows)
    I <- rows[, 1L]
    K <- rows[, 2L]
    ss <- rows[, 4L]
    EI <- -1 / wc$n1
    s02 <- wc$S0^2
    base <- n * (wc$S1 * (wc$nn - 3*n + 3) - n*wc$S2 + 3*s02)
    correction <- K * (wc$S1 * (wc$nn - n) - 2*n*wc$S2 + 6*s02)
    divisor <- wc$n1 * wc$n2 * wc$n3 * s02
    VI <- (base - correction) / divisor - EI^2
    Z <- suppressWarnings((I - EI) / sqrt(VI))
    p <- switch(alternative, greater = stats::pnorm(Z, lower.tail = FALSE),
                less = stats::pnorm(Z), two.sided = 2 * stats::pnorm(abs(Z), lower.tail = FALSE))
    v <- cbind(I, EI, VI, K, Z, p)
    v[which(ss == 0), ] <- NA_real_
    unstable <- abs(VI) <= 1e-9 * ((abs(base) + abs(correction)) / abs(divisor) + EI^2)
    reason <- rep("", length(I))
    reason[!is.finite(Z) | !is.finite(p)] <- "nonfinite_test"
    reason[which(VI < 0)] <- "negative_variance"
    reason[which(unstable)] <- "unstable_variance"
    reason[!is.finite(VI)] <- "nonfinite_variance"
    reason[!is.finite(I)] <- "nonfinite_I"
    reason[!is.finite(K)] <- "nonfinite_K"
    if (n <= 3 || wc$S0 == 0) reason[] <- "degenerate_graph"
    # An empty row with valid size factors has exactly zero centered
    # expression. Its upstream test always fails at the K comparison.
    empty <- ss == 0 & rows[, 3L] == 0
    reason[which(empty)] <- ""
    status <- rep("OK", length(I))
    status[which(empty)] <- "FAIL"
    flagged <- which(rows[, 3L] > 0 & rows[, 3L] <= 5L)
    native_reasons <- c("invalid_size_factor", "nonfinite_transform", "extreme_moment",
                        "nonfinite_K", "near_constant")
    reason[flagged] <- native_reasons[rows[flagged, 3L]]
    # Retain the original C++ and R-level diagnostics where applicable.
    # Singletons otherwise use the same native constants and scalar path.
    single <- which(rows[, 3L] == 6L & !nzchar(reason))
    reason[single] <- "singleton_expression"
    # K/N = sum(a_i^2), a_i = z_i^2 / sum(z^2). Since sum(a_i)=1,
    # max(a_i) >= K/N. Near 1, subtraction in the randomisation
    # variance loses precision even with several nonzero entries.
    # This is a conservative diagnostic, not a statistical threshold.
    concentrated <- which(!nzchar(reason) & is.finite(K) & K > 0.99 * nrow(xt))
    reason[concentrated] <- "concentrated_expression"
    fallback <- which(nzchar(reason))
    errors <- character(length(fallback))
    reused <- NA
    graph_hash <- NA_character_
    if (length(fallback)) {
        constants <- native_constants(lw, checked = TRUE, audit_mode = audit_mode)
        graph_hash <- constants$graph_hash
        reused <- constants$reused
        for (j in seq_along(fallback)) {
            g <- fallback[j]
            fit <- native_row(xt[, g], sf, lw, constants$wc, alternative, raw)
            v[g, ] <- fit$values
            status[g] <- fit$status
            errors[j] <- fit$error
        }
    }

    res <- data.frame(status = status,
                      p_value = v[, "p"], morans_test_statistic = v[, "Z"],
                      morans_I = v[, "I"], row.names = rownames(cds))
    if (diagnostics) res <- cbind(res, as.data.frame(v[, c("EI", "VI", "K"), drop = FALSE]))
    metadata <- SummarizedExperiment::rowData(cds)
    reserved <- c(names(res), "q_value", "Row.names")
    if (any(names(metadata) %in% reserved)) {
        all_names <- make.unique(c(reserved, names(metadata)), sep = ".metadata")
        names(metadata) <- all_names[-seq_along(reserved)]
    }
    res <- base::merge(res, metadata, by = "row.names")
    rownames(res) <- res[, 1L]
    res[, 1L] <- NULL
    res$q_value <- 1
    ok <- which(res$status == "OK")
    res$q_value[ok] <- stats::p.adjust(res$p_value[ok], method = "BH")
    result <- res[rownames(cds), , drop = FALSE]
    if (is.na(graph_hash) && isTRUE(getOption("LineageAudit.record_graph_hash", getOption("FastGraph.record_graph_hash", FALSE))))
        graph_hash <- ordered_graph_hash(lw, checked = TRUE)
    .row_diagnostics$last <- list(
        ordered_graph_sha256 = graph_hash,
        backend = if (length(fallback)) "sparse_cpp+monocle3_scalar" else "sparse_cpp",
        graph_backend = prepared$backend, graph_action = prepared$action,
        transpose_s = transpose_s, fallback_count = length(fallback),
        native_constants_reused = reused,
        fallback = data.frame(gene_id = rownames(cds)[fallback], reason = reason[fallback],
                              status = status[fallback], error = errors)
    )
    result
}
