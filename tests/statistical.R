if (!requireNamespace("monocle3", quietly = TRUE) ||
    !requireNamespace("spdep", quietly = TRUE) ||
    utils::packageVersion("monocle3") != "1.4.27" ||
    utils::packageVersion("spdep") != "1.4-2") {
    message("SKIP optional graph regressions requiring monocle3 1.4.27 and spdep 1.4-2")
} else {
# Standalone fixtures exercise the installed package, two upstream packages
# and explicit dense algebra. Set FASTGRAPH_REGRESSION_DIR to retain details.
suppressPackageStartupMessages(library(monocle3))
library(LineageAudit)
fg <- asNamespace("LineageAudit")
statistics <- constants <- fallbacks <- rejections <- list()

make_cds <- function(x, sf = rep(1, ncol(x)), explicit = FALSE) {
    if (is.null(colnames(x))) colnames(x) <- paste0("c", seq_len(ncol(x)))
    # New CDS size factor estimation expects valid depths even when the
    # actual test input intentionally contains NA, Inf or a zero library.
    template <- x
    template[] <- 1
    cds <- monocle3::new_cell_data_set(methods::as(Matrix::Matrix(template, sparse = TRUE), "dgCMatrix"),
        gene_metadata = data.frame(gene_short_name = rownames(x), row.names = rownames(x)))
    if (explicit) {
        value <- SingleCellExperiment::counts(cds)
        value@x <- as.numeric(x)
    } else {
        value <- methods::as(Matrix::Matrix(x, sparse = TRUE), "dgCMatrix")
    }
    SummarizedExperiment::assay(cds, "counts") <- value
    SummarizedExperiment::colData(cds)$Size_Factor <- sf
    a <- seq_len(ncol(x))
    SingleCellExperiment::reducedDim(cds, "UMAP") <- cbind(a, a^2)
    cds
}

category <- function(x) {
    ifelse(is.nan(x), "NaN", ifelse(is.na(x), "NA",
           ifelse(is.infinite(x), ifelse(x > 0, "Inf", "-Inf"), "finite")))
}
match_numeric <- function(a, b, tolerance) {
    category(a) == category(b) & (!is.finite(b) | abs(a - b) <= tolerance)
}
log_tail <- function(z, alternative) {
    switch(alternative, greater = pnorm(z, lower.tail = FALSE, log.p = TRUE),
           less = pnorm(z, log.p = TRUE),
           two.sided = log(2) + pnorm(abs(z), lower.tail = FALSE, log.p = TRUE))
}
dense_values <- function(x, W, n) {
    # With explicit zero weights, effective n is based on neighbour count.
    z <- x - mean(x)
    D <- sum(z^2)
    S0 <- sum(W)
    S1 <- sum((W + t(W))^2)/2
    S2 <- sum((rowSums(W) + colSums(W))^2)
    K <- length(x) * sum(z^4) / D^2
    I <- n / S0 * drop(crossprod(z, W %*% z)) / D
    EI <- -1/(n-1)
    A <- n * ((n^2-3*n+3)*S1 - n*S2 + 3*S0^2)
    B <- K * ((n^2-n)*S1 - 2*n*S2 + 6*S0^2)
    VI <- (A-B)/((n-1)*(n-2)*(n-3)*S0^2) - EI^2
    c(I = I, EI = EI, K = K, VI = VI)
}
native_fixed <- function(cds, lw, family, alternative) {
    f <- monocle3::graph_test
    e <- new.env(parent = environment(f))
    e$calculateLW <- function(...) lw
    environment(f) <- e
    # Only the graph constructor is replaced in a local function copy.
    call_test <- function() suppressWarnings(
        f(cds, expression_family = family, alternative = alternative, cores = 1L))
    res <- tryCatch(call_test(), error = identity)
    if (inherits(res, "error")) {
        # Some pbmcapply versions return a warning wrapper instead of rows
        # when an illegal negative log input triggers a warning. Preserve the
        # original failure, then silence only that warning in the local copy.
        err <- conditionMessage(res)
        if (!grepl("invalid list argument", err, fixed = TRUE)) stop(res)
        e$log10 <- function(x) suppressWarnings(base::log10(x))
        res <- call_test()
        attr(res, "native_full_error") <- err
    }
    res
}
check_case <- function(label, cds, lw, family = "uninormal", alternative = "greater") {
    actual <- fast_graph_test_listw(cds, lw, alternative = alternative,
                                     expression_family = family, diagnostics = TRUE)
    diag <- fast_graph_diagnostics()
    if (diag$fallback_count > 0L) {
        fallbacks[[label]] <<- data.frame(case = label, backend = diag$backend,
            reused_native_constants = diag$native_constants_reused, diag$fallback)
    }
    native <- native_fixed(cds, lw, family, alternative)
    stopifnot(identical(rownames(actual), rownames(cds)), identical(rownames(actual), rownames(native)))
    ids <- attr(lw, "region.id")
    W <- matrix(0, ncol(cds), ncol(cds))
    for (i in seq_len(nrow(W))) {
        if (length(lw$weights[[i]])) W[i, lw$neighbours[[i]]] <- lw$weights[[i]]
    }
    r <- spdep::spweights.constants(lw, zero.policy = TRUE, adjust.n = TRUE)
    q <- fg$prepare_graph(lw, colnames(cds))$wc
    fields <- c("n", "S0", "S1", "S2")
    sc <- data.frame(case = label, field = fields, native = unlist(r[fields]),
                     fast = unlist(q[fields]),
                     dense = c(sum(spdep::card(lw$neighbours) > 0), sum(W),
                               sum((W+t(W))^2)/2, sum((rowSums(W)+colSums(W))^2)))
    sc$abs_error <- abs(sc$native - sc$fast)
    constants[[label]] <<- sc
    stopifnot(all(sc$abs_error <= 1e-12*(1+abs(sc$native))))
    x <- as.matrix(SingleCellExperiment::counts(cds))[, ids, drop = FALSE]
    if (family == "quasipoisson") {
        x <- suppressWarnings(log10(sweep(x, 2, monocle3::size_factors(cds)[ids], "/") + 0.1))
    }
    rows <- data.frame(case = label, gene_id = rownames(x), family = family, alternative = alternative,
                       status = actual$status, reference_status = native$status)
    error <- attr(native,"native_full_error")
    rows$native_full_error <- if (is.null(error)) "" else error
    rows$pass <- rows$status == rows$reference_status
    tolerances <- c(morans_I = 1e-6, morans_test_statistic = 1e-6, p_value = 1e-8, q_value = 1e-8)
    for (field in names(tolerances)) {
        rows[[field]] <- actual[[field]]
        rows[[paste0("reference_", field)]] <- native[[field]]
        rows$pass <- rows$pass & match_numeric(actual[[field]], native[[field]], tolerances[field])
    }
    rows$logp <- log_tail(actual$morans_test_statistic, alternative)
    rows$reference_logp <- log_tail(native$morans_test_statistic, alternative)
    rows$pass <- rows$pass & match_numeric(rows$logp, rows$reference_logp,
                                            1e-5 + 1e-10 * abs(rows$reference_logp))
    rows$pass <- rows$pass & (is.finite(actual$q_value) & actual$q_value < 0.05) ==
                             (is.finite(native$q_value) & native$q_value < 0.05)
    independent <- t(apply(x, 1, dense_values, W = W, n = r$n))
    sp <- t(apply(x, 1, function(xi) tryCatch({
        v <- suppressWarnings(spdep::moran(xi, lw, r$n, r$S0, zero.policy = TRUE))
        c(I = unname(v$I), K = unname(v$K))
    }, error = function(e) c(I = NA_real_, K = NA_real_))))
    rows$dense_I <- independent[, "I"]
    rows$dense_K <- independent[, "K"]
    rows$dense_EI <- independent[, "EI"]
    rows$dense_VI <- independent[, "VI"]
    rows$spdep_I <- sp[, "I"]
    rows$spdep_K <- sp[, "K"]
    rows$K <- actual$K
    rows$VI <- actual$VI
    rows$EI <- actual$EI
    valid <- actual$status == "OK" & is.finite(actual$morans_I) & is.finite(actual$K)
    rows$math_checked <- valid
    rows$math_pass <- NA
    rows$math_pass[valid] <- (match_numeric(rows$morans_I, rows$dense_I, 1e-6) &
                              match_numeric(rows$morans_I, rows$spdep_I, 1e-6) &
                              match_numeric(rows$K, rows$dense_K, 1e-6) &
                              match_numeric(rows$K, rows$spdep_K, 1e-6) &
                              match_numeric(rows$EI, rows$dense_EI, 1e-6) &
                              match_numeric(rows$VI, rows$dense_VI, 1e-6))[valid]
    statistics[[label]] <<- rows
    invisible(actual)
}
a <- 1:5
X <- rbind(normal = a, high = a*1e100, low = a*1e-100, zero = 0, constant = 3,
           near_constant = 1+a*1e-12, mixed = c(1,4,5,3,2))
cds <- make_cds(X)
lw <- spdep::mat2listw(diag(5)[c(2:5,1),], row.names = colnames(cds), style = "W")
clear_fast_graph_cache()
out <- check_case("E01", cds, lw)
stopifnot(all(out[c("low","high"), "status"] == "FAIL"),
          !fast_graph_diagnostics()$native_constants_reused)
check_case("E01_repeat", cds, lw)
stopifnot(fast_graph_diagnostics()$native_constants_reused)
# Independently verify that fallback doesn't use deliberately broken fast S0.
prepared <- fg$prepare_graph(lw, colnames(cds))
prepared$wc$S0 <- 0
corrupt <- fg$moran_rows(cds, SingleCellExperiment::counts(cds), prepared, 1L,
                        "greater", "uninormal", TRUE)
stopifnot(identical(corrupt$status, out$status),
          all(match_numeric(corrupt$morans_I, out$morans_I, 1e-6)),
          all(match_numeric(corrupt$q_value, out$q_value, 1e-8)))
info <- fast_graph_diagnostics()
fallbacks$independent_constants <- data.frame(case = "independent_constants", backend = info$backend,
    reused_native_constants = info$native_constants_reused, info$fallback)

y <- rbind(X, tiny = a*1e-80, underflow = a*1e-200, overflow = a*1e280,
           missing = c(NA,a[-1]), nan = c(NaN,a[-1]), inf = c(Inf,a[-1]),
           minus_inf = c(-Inf,a[-1]), tiny_counts = a*1e-15)
for (family in c("uninormal","binomialff","quasipoisson")) {
    check_case(paste0("nonfinite_",family), make_cds(y), lw, family)
}
for (sf in list(0,-1,NA_real_,NaN,Inf,-Inf)) {
    check_case(paste0("size_factor_",sf), make_cds(X,c(sf,1:4)), lw, "quasipoisson")
}

# Non-finite output can also come from a successful native return.
# Use signed weights solely to exercise an exactly cancelling S0.
high_k <- make_cds(rbind(high_K = c(1e77,0,0,0,0), normal = 1:5))
out <- check_case("infinite_peak", high_k, lw)
stopifnot(out["high_K","status"] == "OK", is.infinite(out["high_K","K"]))
signed_cds <- make_cds(rbind(nan_I = c(1,2,1,2), positive_inf_I = c(1,1,0,0),
                            negative_inf_I = c(0,1,1,0)))
signed_lw <- spdep::mat2listw(diag(4)[c(2:4,1),],row.names=colnames(signed_cds),style="W")
signed_lw$weights <- as.list(c(1,-1,1,-1))
out <- check_case("zero_sum_signed_weights", signed_cds, signed_lw)
stopifnot(all(out$status == "OK"), is.nan(out$morans_I[1L]),
          out$morans_I[2L] == Inf, out$morans_I[3L] == -Inf)

# Graph contains two components, incoming-only and completely isolated cells.
# Retain a diagonal edge and an explicit zero-weight edge.
W <- matrix(0,10,10)
W[cbind(c(1,1,2,3,3,4,5,6,6,7,8),c(2,3,4,1,4,2,6,5,7,8,9))] <- c(3,1,2,4,1,1,5,2,7,2,6)
W <- W / pmax(1, rowSums(W))
sf <- c(1,2,1,3,2,5,1,2,1,4)
cds <- make_cds(rbind(singleton = c(0,0,5,rep(0,7)), normalized_constant = 3*sf,
                     varied = c(0,11,4,3,17,2,4,0,0,7)),sf)
lw <- suppressWarnings(spdep::mat2listw(W,row.names=colnames(cds),style="M",zero.policy=TRUE))
negative <- check_case("negative_variance",cds,lw,"quasipoisson")
stopifnot(negative["singleton","status"]=="OK",negative["singleton","VI"]<0,
          is.nan(negative["singleton","q_value"]))
W[1,1] <- 0.1
lw <- suppressWarnings(spdep::mat2listw(W,row.names=colnames(cds),style="M",zero.policy=TRUE))
lw$weights[[1]][2] <- 0
for (family in c("uninormal","binomialff","quasipoisson")) {
    for (tail in c("greater","less","two.sided")) {
        check_case(paste(family,tail,sep="_"),cds,lw,family,tail)
    }
}
check_case("reorder", cds[3:1,10:1],lw)
annotated <- cds
SummarizedExperiment::rowData(annotated)$q_value <- seq_len(nrow(cds))
baseline <- fast_graph_test_listw(cds,lw)
result <- fast_graph_test_listw(annotated,lw)
stopifnot(identical(result$q_value,baseline$q_value),
          identical(result$q_value.metadata1,seq_len(nrow(cds))))

reject <- function(label, f) {
    err <- tryCatch({force(f); NULL}, error = identity)
    stopifnot(inherits(err,"error"))
    rejections[[label]] <<- data.frame(case=label, rejected=TRUE, error=conditionMessage(err))
}
rows <- list(mixed_zero=c(0L,1L), late_zero=c(1L,0L), repeat_zero=c(0L,0L),
             negative=-1L, oversized=11L, duplicate=c(1L,1L), float=1.5,
             empty=integer(), missing=NA_integer_, factor=factor(1L))
for (label in names(rows)) {
    bad <- lw
    bad$neighbours[[1L]] <- rows[[label]]
    reject(label, fast_graph_test_listw(cds,bad))
}
for (bad_weight in list(c(1,1), c(0,Inf,1), c(0,NA_real_,1), c(0,NaN,1), 1:3)) {
    bad <- lw
    bad$weights[[1L]] <- bad_weight
    reject(paste0("weights_",paste(bad_weight,collapse="_")),fast_graph_test_listw(cds,bad))
}
bad <- lw
bad$weights[[10L]] <- 0
reject("isolated_weight",fast_graph_test_listw(cds,bad))
bad <- lw
attr(bad$neighbours,"region.id") <- rev(colnames(cds))
reject("conflicting_ids",fast_graph_test_listw(cds,bad))
for (type in c("RsparseMatrix","TsparseMatrix","matrix")) {
    other <- cds
    SummarizedExperiment::assay(other, "counts") <- methods::as(SingleCellExperiment::counts(cds), type)
    reject(type, fast_graph_test_listw(other,lw))
}

nzero <- c(0,1,10,49,50,51,90,100)
X <- t(vapply(nzero,function(k) c(rep(0,k),as.double(seq_len(100-k))),numeric(100)))
rownames(X) <- paste0("sparsity_",nzero)
cds <- make_cds(X)
lw <- spdep::mat2listw(diag(100)[c(2:100,1),],row.names=colnames(cds),style="W")
implicit <- check_case("implicit_zeros",cds,lw,"quasipoisson")
explicit <- check_case("explicit_zeros",make_cds(X,explicit=TRUE),lw,"quasipoisson")
stopifnot(identical(implicit$status,explicit$status),
          all(match_numeric(implicit$q_value,explicit$q_value,1e-8)))

outdir <- Sys.getenv("FASTGRAPH_REGRESSION_DIR")
all_rows <- do.call(rbind,statistics)
if (nzchar(outdir)) {
    save_table <- function(rows, file) {
        # Distinguish NA, NaN, Inf and -Inf in human-readable TSVs.
        rows[] <- lapply(rows,function(v) if(is.numeric(v)) sprintf("%.17g",v) else v)
        write.table(rows,file.path(outdir,file),sep="\t",row.names=FALSE,quote=FALSE)
    }
    save_table(all_rows, "statistical_edge_cases.tsv")
    save_table(do.call(rbind,constants),"graph_constant_comparison.tsv")
    save_table(do.call(rbind,fallbacks),"fallback_diagnostics.tsv")
    save_table(do.call(rbind,rejections),"invalid_inputs.tsv")
}
stopifnot(all(all_rows$pass), all(all_rows$math_pass[all_rows$math_checked]))
}
