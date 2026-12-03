if (!requireNamespace("monocle3", quietly = TRUE) ||
    !requireNamespace("spdep", quietly = TRUE) ||
    utils::packageVersion("monocle3") != "1.4.27" ||
    utils::packageVersion("spdep") != "1.4-2") {
    message("SKIP optional graph regressions requiring monocle3 1.4.27 and spdep 1.4-2")
} else {
# Package-level regression fixtures. Run with R CMD check or Rscript after installation.
suppressPackageStartupMessages(library(monocle3))
library(LineageAudit)

same_numeric <- function(actual, expected, tolerance) {
    actual <- as.numeric(actual)
    expected <- as.numeric(expected)
    stopifnot(length(actual) == length(expected),
              identical(is.na(actual), is.na(expected)),
              identical(is.nan(actual), is.nan(expected)),
              identical(actual == Inf, expected == Inf),
              identical(actual == -Inf, expected == -Inf))
    finite <- is.finite(expected)
    stopifnot(all(abs(actual[finite] - expected[finite]) <= tolerance))
}

expect_error <- function(expr, pattern = NULL) {
    result <- tryCatch({ force(expr); NULL }, error = identity)
    stopifnot(inherits(result, "error"))
    if (!is.null(pattern)) stopifnot(grepl(pattern, conditionMessage(result), fixed = TRUE))
}

ids <- sprintf("cell%02d", 1:10)
sf <- c(1, 2, 1, 3, 2, 5, 1, 2, 1, 4)
counts <- rbind(
    zero = numeric(10),
    normalized_constant = 3 * sf,
    raw_constant = rep(4, 10),
    singleton = c(0, 0, 5, 0, 0, 0, 0, 0, 0, 0),
    low = c(1, 0, 0, 0, 0, 0, 0, 0, 0, 1),
    heterogeneous = c(0, 11, 4, 3, 17, 2, 4, 0, 0, 7),
    abundant = c(1e8, 2e8, 5e6, 4e7, 3e8, 5e7, 5e8, 1e9, 3e6, 9e7)
)
colnames(counts) <- ids
cds <- monocle3::new_cell_data_set(
    methods::as(Matrix::Matrix(counts, sparse = TRUE), "dgCMatrix"),
    cell_metadata = data.frame(row.names = ids),
    gene_metadata = data.frame(gene_short_name = paste0("feature_", rownames(counts)),
                               row.names = rownames(counts))
)
SummarizedExperiment::colData(cds)$Size_Factor <- sf
SingleCellExperiment::reducedDim(cds, "UMAP") <- cbind(1:10, (1:10)^2)

# Two components, an incoming-only node (9) and a fully isolated node (10).
W <- matrix(0, 10, 10, dimnames = list(ids, ids))
W[cbind(c(1, 1, 2, 3, 3, 4, 5, 6, 6, 7, 8),
        c(2, 3, 4, 1, 4, 2, 6, 5, 7, 8, 9))] <- c(3, 1, 2, 4, 1, 1, 5, 2, 7, 2, 6)
W <- W / pmax(1, rowSums(W))
lw <- suppressWarnings(spdep::mat2listw(W, row.names = ids, style = "M", zero.policy = TRUE))

# Independent dense oracle for the toy graph, including expression moments at isolates.
dense_oracle <- function(x, alternative) {
    z <- x - mean(x)
    ss <- sum(z^2)
    if (ss == 0) return(c(I = NA, EI = NA, VI = NA, K = NA, Z = NA, P = NA))
    n <- sum(rowSums(W) != 0)
    s0 <- sum(W)
    s1 <- sum((W + t(W))^2) / 2
    s2 <- sum((rowSums(W) + colSums(W))^2)
    kurtosis <- length(x) * sum(z^4) / ss^2
    observed <- (n / s0) * drop(crossprod(z, W %*% z)) / ss
    expected <- -1 / (n - 1)
    a <- n * ((n^2 - 3*n + 3)*s1 - n*s2 + 3*s0^2)
    b <- kurtosis * ((n^2 - n)*s1 - 2*n*s2 + 6*s0^2)
    variance <- (a - b) / ((n-1)*(n-2)*(n-3)*s0^2) - expected^2
    Z <- suppressWarnings((observed - expected) / sqrt(variance))
    P <- switch(alternative,
                greater = pnorm(Z, lower.tail = FALSE),
                less = pnorm(Z),
                two.sided = 2 * pnorm(abs(Z), lower.tail = FALSE))
    c(I = observed, EI = expected, VI = variance, K = kurtosis, Z = Z, P = P)
}

stat_fields <- c(I = "morans_I", EI = "EI", VI = "VI", K = "K",
                 Z = "morans_test_statistic", P = "p_value")
for (alternative in c("greater", "less", "two.sided")) {
    actual <- fast_graph_test_listw(cds, lw, alternative = alternative, diagnostics = TRUE)
    oracle <- t(apply(counts, 1, function(v) dense_oracle(log10(v / sf + 0.1), alternative)))
    stopifnot(identical(rownames(actual), rownames(counts)),
              identical(as.character(actual$gene_short_name), paste0("feature_", rownames(counts))))
    for (field in names(stat_fields)) {
        same_numeric(actual[[stat_fields[[field]]]], oracle[, field], 1e-8)
    }
    good <- !is.na(oracle[, "I"])
    stopifnot(identical(as.character(actual$status), unname(ifelse(good, "OK", "FAIL"))))
    q <- rep(1, nrow(oracle))
    q[good] <- p.adjust(oracle[good, "P"], method = "BH")
    same_numeric(actual$q_value, q, 1e-8)
    stopifnot(actual["singleton", "status"] == "OK", actual["singleton", "VI"] < 0,
              is.nan(actual["singleton", "p_value"]), is.nan(actual["singleton", "q_value"]),
              actual["zero", "q_value"] == 1, actual["normalized_constant", "status"] == "FAIL")
}

baseline <- fast_graph_test_listw(cds, lw)
annotated_cds <- cds
SummarizedExperiment::rowData(annotated_cds)$status <- paste0("annotation_", rownames(cds))
SummarizedExperiment::rowData(annotated_cds)$q_value <- rep(-1, nrow(cds))
annotated <- fast_graph_test_listw(annotated_cds, lw)
stopifnot(identical(annotated[names(baseline)], baseline),
          identical(annotated$status.metadata1, paste0("annotation_", rownames(cds))),
          all(annotated$q_value.metadata1 == -1))
shuffled <- cds[rev(rownames(cds)), c(3, 8, 6, 7, 2, 5, 4, 9, 1, 10)]
observed <- fast_graph_test_listw(shuffled, lw)
stopifnot(identical(rownames(observed), rownames(shuffled)))
expected <- baseline[rownames(shuffled), , drop = FALSE]
stopifnot(identical(as.character(observed$status), as.character(expected$status)),
          identical(as.character(observed$gene_short_name), as.character(expected$gene_short_name)))
for (field in c("morans_I", "morans_test_statistic", "p_value", "q_value")) {
    same_numeric(observed[[field]], expected[[field]], 0)
}

for (family in c("uninormal", "binomialff")) {
    raw <- fast_graph_test_listw(cds, lw, expression_family = family)
    expected <- apply(counts, 1, function(v) dense_oracle(v, "greater")[["I"]])
    same_numeric(raw$morans_I, expected, 1e-8)
    stopifnot(raw["raw_constant", "status"] == "FAIL")
}

# Cover graph construction and the annotation merge using public installed functions.
control <- list(method = "nn2", cores = 1L)
native <- suppressWarnings(monocle3::graph_test(cds, neighbor_graph = "knn", k = 3L,
                                                cores = 1L, nn_control = control))
built <- fast_graph_test(cds, neighbor_graph = "knn", k = 3L, cores = 1L, nn_control = control)
stopifnot(identical(rownames(built), rownames(native)), identical(names(built), names(native)),
          identical(as.character(built$status), as.character(native$status)))
for (field in c("morans_I", "morans_test_statistic", "p_value", "q_value")) {
    same_numeric(built[[field]], native[[field]], 1e-6)
}

wrong_ids <- suppressWarnings(spdep::mat2listw(W, row.names = paste0("other_", ids),
                                                style = "M", zero.policy = TRUE))
expect_error(fast_graph_test_listw(cds, wrong_ids))
expect_error(fast_graph_test_listw(cds, lw, cores = 0L))
expect_error(fast_graph_test_listw(cds, lw, alternative = "unknown"))
dense_cds <- cds
SummarizedExperiment::assay(dense_cds, "counts") <- as.matrix(counts)
expect_error(fast_graph_test_listw(dense_cds, lw), "dgCMatrix")
expect_error(fast_graph_test(dense_cds, k = 3L, nn_control = control), "dgCMatrix")

# Cache only graph properties. A hit must still use the current RNA assay,
# size factors, gene set and alternative. A bypass leaves the cache intact.
run_knn <- function(x, k = 3L, cache = TRUE, alternative = "greater") {
    fast_graph_test(x, k = k, cache = cache, alternative = alternative, nn_control = control)
}
check_transition <- function(x, reuse, k = 3L, alternative = "greater") {
    before <- fast_graph_cache_info()
    answer <- run_knn(x, k, alternative = alternative)
    after <- fast_graph_cache_info()
    stopifnot(after$hits == before$hits + as.integer(reuse),
              after$builds == before$builds + as.integer(!reuse),
              identical(before$key, after$key) == reuse,
              identical(answer, run_knn(x, k, cache = FALSE, alternative = alternative)),
              identical(after, fast_graph_cache_info()))
    invisible(answer)
}
if (asNamespace("LineageAudit")$audited_graph_builder()) {
    clear_fast_graph_cache()
    first <- check_transition(cds, FALSE)
    stopifnot(identical(check_transition(cds, TRUE), first))
    updated <- cds
    SummarizedExperiment::assay(updated, "counts")["heterogeneous", 1] <- 500
    changed <- check_transition(updated, TRUE)
    stopifnot(changed["heterogeneous", "morans_I"] != first["heterogeneous", "morans_I"])
    SummarizedExperiment::colData(updated)$Size_Factor[1L] <- 11
    scaled <- check_transition(updated, TRUE)
    stopifnot(scaled["heterogeneous", "morans_I"] != changed["heterogeneous", "morans_I"])
    check_transition(updated[c(6, 5, 4), ], TRUE, alternative = "less")
    check_transition(cds, FALSE, k = 4L)
    check_transition(cds, FALSE)
    check_transition(cds[, 10:1], FALSE)
    check_transition(cds[, 10:2], FALSE)
    check_transition(cds, FALSE)
    renamed <- cds
    colnames(renamed)[1] <- "different_cell"
    check_transition(renamed, FALSE)
    check_transition(cds, FALSE)

    # Duplicate coordinates: removing only the first neighbour must match
    # Monocle3's index convention even if distance-zero neighbours tie.
    tied <- cds
    coords <- SingleCellExperiment::reducedDim(tied, "UMAP")
    coords[2L, ] <- coords[1L, ]
    SingleCellExperiment::reducedDim(tied, "UMAP") <- coords
    check_transition(tied, FALSE)
    upstream <- asNamespace("monocle3")$calculateLW(tied, k = 3L, neighbor_graph = "knn",
                                                     reduction_method = "UMAP", nn_control = control)
    cached <- asNamespace("LineageAudit")$.graph_cache$entry$prepared$lw
    stopifnot(identical(attr(upstream, "region.id"), attr(cached, "region.id")),
              identical(lapply(upstream$neighbours, as.integer),
                        lapply(cached$neighbours, as.integer)),
              identical(lapply(upstream$weights, as.numeric), lapply(cached$weights, as.numeric)))
    invalid <- tied
    coords[1L, 1L] <- NA_real_
    SingleCellExperiment::reducedDim(invalid, "UMAP") <- coords
    before <- fast_graph_cache_info()
    expect_error(run_knn(invalid))
    expect_error(run_knn(tied, cache = NA))
    stopifnot(identical(before, fast_graph_cache_info()))
    check_transition(tied, TRUE)
    graph <- prepare_fast_graph(tied, k = 3L, nn_control = control, cache = "none")
    explicit <- fast_graph_test(tied, graph = graph)
    stopifnot(identical(fast_graph_diagnostics()$graph_action, "explicit"),
              identical(explicit, run_knn(tied, cache = "none")))
    snapshot <- unserialize(serialize(graph, NULL))
    stopifnot(identical(explicit, fast_graph_test(tied, graph = snapshot)))
    expect_error(fast_graph_test(cds, graph = graph), "inputs")
    expect_error(fast_graph_test(tied, graph = graph, k = 4), "own controls")
    graph$prepared$ed$to[1L] <- -1L
    expect_error(fast_graph_test(tied, graph = graph), "changed")
    clear_fast_graph_cache()
    stopifnot(is.null(fast_graph_cache_info()$key), fast_graph_cache_info()$hits == 0L,
              fast_graph_cache_info()$builds == 0L)
} else {
    clear_fast_graph_cache()
    stopifnot(identical(run_knn(cds), built), fast_graph_cache_info()$hits == 0L,
              fast_graph_cache_info()$builds == 0L)
}
}
