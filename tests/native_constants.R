if (!requireNamespace("monocle3", quietly = TRUE) ||
    !requireNamespace("spdep", quietly = TRUE) ||
    utils::packageVersion("monocle3") != "1.4.27" ||
    utils::packageVersion("spdep") != "1.4-2") {
    message("SKIP optional graph regressions requiring monocle3 1.4.27 and spdep 1.4-2")
} else {
# Mutate one structural or inference input per test. No timing claims.
suppressPackageStartupMessages(library(monocle3))
library(LineageAudit)
fg <- asNamespace("LineageAudit")
ids <- paste0("c",1:5)
nb <- structure(list(c(2L,3L), c(4L,5L), 1L, c(1L,2L), 0L),
                class="nb",region.id=ids,sym=FALSE)
lw <- spdep::nb2listw(nb,zero.policy=TRUE)
tests <- list()
report <- function(label, hit, expected, h, same, native, got) {
    stopifnot(identical(hit,expected), identical(native,got))
    tests[[label]] <<- data.frame(test=label,expected_hit=expected,observed_hit=hit,
        graph_hash=h,graph_equal=same,native_n=native$n,native_S0=native$S0,
        native_S1=native$S1,native_S2=native$S2,exact=TRUE)
}
try_one <- function(label, w, hit, same=hit, a=TRUE, z=TRUE, setup=NULL, cleanup=NULL) {
    clear_fast_graph_cache()
    original <- fg$native_constants(lw)
    if(!is.null(setup)) setup()
    if(!is.null(cleanup)) on.exit(cleanup(),add=TRUE)
    result <- fg$native_constants(w,zero.policy=z,adjust.n=a)
    direct <- spdep::spweights.constants(w,zero.policy=z,adjust.n=a)
    stopifnot(identical(result$graph_hash==original$graph_hash, same))
    report(label,result$reused,hit,result$graph_hash,same,direct,result$wc)
}
try_one("same",lw,TRUE)
w <- lw
attr(w,"call") <- attr(w$weights,"call") <- attr(w$neighbours,"call") <- quote(f(q))
try_one("calls_only",w,TRUE)
attr(w$neighbours,"sym") <- TRUE # deliberately false; this release visits the actual edges
try_one("false_sym_metadata",w,TRUE)
ww <- w
ww$neighbours[[1]] <- c(2L,5L)
try_one("same_sym_but_different_edge",ww,FALSE)
w <- lw
w$weights[[1]][1] <- w$weights[[1]][1] + .Machine$double.eps
try_one("weight_one_epsilon",w,FALSE)
w <- lw
w$neighbours[[1]] <- rev(w$neighbours[[1]])
w$weights[[1]] <- rev(w$weights[[1]])
try_one("within_row_order",w,FALSE)
w <- lw
w$neighbours[[1]] <- 2L
w$neighbours[[2]] <- c(3L,4L,5L)
w$weights[[1]] <- .5
w$weights[[2]] <- rep(.5,3L)
try_one("same_flat_values_different_row_boundary",w,FALSE)
w <- lw
w$neighbours[[5]] <- 1L
w$weights[[5]] <- 0
try_one("isolated_vs_zero_weight_edge",w,FALSE)
w <- lw
w$weights[5] <- list(numeric())
try_one("null_vs_empty_isolate_weight",w,TRUE)
w <- lw
attr(w,"region.id") <- attr(w$neighbours,"region.id") <- rev(ids)
try_one("reordered_ids",w,FALSE)
w <- lw
attr(w,"region.id") <- attr(w$neighbours,"region.id") <- paste0("other",ids)
try_one("renamed_ids",w,FALSE)
try_one("effective_n_config",lw,FALSE,TRUE,a=FALSE)
old_zero <- spdep::get.ZeroPolicyOption()
try_one("global_zero_policy",lw,FALSE,TRUE,setup=function() spdep::set.ZeroPolicyOption(!old_zero),
        cleanup=function() spdep::set.ZeroPolicyOption(old_zero))
old_chk <- spdep::get.spChkOption()
try_one("global_spchk",lw,FALSE,TRUE,setup=function() spdep::set.spChkOption(!old_chk),
        cleanup=function() spdep::set.spChkOption(old_chk))
# Signed zero has distinct exact weight bits even though the arithmetic result is equal.
w <- lw
w$weights[[1]][1] <- 0
w2 <- w
w2$weights[[1]][1] <- -0.0
clear_fast_graph_cache()
x <- fg$native_constants(w)
y <- fg$native_constants(w2)
stopifnot(x$graph_hash!=y$graph_hash)
report("signed_zero_weight",y$reused,FALSE,y$graph_hash,FALSE,
       spdep::spweights.constants(w2,TRUE,TRUE),y$wc)
# Invalid zero-policy/isolated graph and malformed rows must not displace the last good entry.
clear_fast_graph_cache()
h <- fg$native_constants(lw)$graph_hash
bad <- lw
bad$neighbours[[1]] <- c(0L,3L)
stopifnot(inherits(try(fg$native_constants(bad),silent=TRUE),"try-error"),
          inherits(try(fg$native_constants(lw,zero.policy=FALSE),silent=TRUE),"try-error"))
ok <- fg$native_constants(lw)
report("failed_calls_keep_old_entry",ok$reused,TRUE,h,TRUE,
       spdep::spweights.constants(lw,TRUE,TRUE),ok$wc)
# Process-local compatibility check before reading cache. Restore the exact
# function/option in this standalone test session even when an assertion fails.
test_guard <- function() {
    ns <- asNamespace("spdep")
    if (ns$get.listw_is_CsparseMatrix_Option()) stop("Expected default listw mode")
    ns$set.listw_is_CsparseMatrix_Option(TRUE)
    on.exit(ns$set.listw_is_CsparseMatrix_Option(FALSE))
    stopifnot(inherits(try(fg$native_constants(lw),silent=TRUE),"try-error"))
}
test_guard()
test_trace <- function() {
    ns <- asNamespace("spdep")
    trace("spweights.constants",where=ns,print=FALSE,tracer=quote(invisible(NULL)))
    on.exit(untrace("spweights.constants",where=ns))
    stopifnot(inherits(try(fg$native_constants(lw, audit_mode = "strict"),silent=TRUE),"try-error"))
    warned <- FALSE
    res <- withCallingHandlers(
        fg$native_constants(lw, audit_mode = "warn"),
        warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") }
    )
    stopifnot(warned, is.list(res$wc))
}
test_trace()
ok <- fg$native_constants(lw)
report("unsupported_dependency_or_matrix_mode_rejected",ok$reused,TRUE,h,TRUE,
       spdep::spweights.constants(lw,TRUE,TRUE),ok$wc)
tab <- do.call(rbind,tests)
stopifnot(nrow(tab)==17L, all(tab$exact))
outdir <- Sys.getenv("FG_PHASE4_CONSTANTS_OUT")
if(nzchar(outdir)) write.table(tab,file.path(outdir,"constants_mutations.tsv"),
         sep="\t",quote=FALSE,row.names=FALSE)
}
