if (!requireNamespace("monocle3", quietly = TRUE) ||
    !requireNamespace("spdep", quietly = TRUE) ||
    utils::packageVersion("monocle3") != "1.4.27" ||
    utils::packageVersion("spdep") != "1.4-2") {
    message("SKIP optional graph regressions requiring monocle3 1.4.27 and spdep 1.4-2")
} else {
# Installed-package regression for ordered principal-graph edges, including ties.
suppressPackageStartupMessages(library(monocle3))
suppressPackageStartupMessages(library(LineageAudit))
fg <- asNamespace("LineageAudit")
m3 <- asNamespace("monocle3")
if (fg$audited_graph_builder("nn2","principal_graph") && fg$audited_statistical_kernel()) {
    ids <- sprintf("cell_%02d",1:30)
    vals <- matrix(rep(c(0,1,3,2,5,1,2),length.out=90),3L,
                   dimnames=list(c("a","b","c"),ids))
    x <- methods::as(Matrix::Matrix(vals,sparse=TRUE),"dgCMatrix")
    cds <- monocle3::new_cell_data_set(x,gene_metadata=data.frame(
        gene_short_name=rownames(x),row.names=rownames(x)))
    xy <- cbind(rep(1:15,each=2), rep(c(0,0,2),10))
    rownames(xy) <- ids
    SingleCellExperiment::reducedDim(cds,"UMAP") <- xy
    g <- igraph::make_graph(c("v11","v4","v4","v2","v4","v27"),directed=FALSE)
    cds@principal_graph$UMAP <- g
    vertices <- c("v2","v11","v4","v27")
    proj <- matrix(rep(c(1,2,3,2,4),6),30L,dimnames=list(ids,NULL))
    cds@principal_graph_aux$UMAP <- list(
        dp_mst=matrix(1:8,2,dimnames=list(NULL,vertices)),
        pr_graph_cell_proj_closest_vertex=proj[rev(ids),,drop=FALSE])
    nn <- list(method="nn2",cores=1L)
    ctl <- fg$graph_control(nn,5L)
    oracle <- function(z) m3$calculateLW(z,5L,"principal_graph","UMAP",nn_control=ctl)
    a <- suppressWarnings(oracle(cds))
    b <- fg$build_listw(cds,"principal_graph",5L,ctl)
    stopifnot(identical(attr(b,"FastGraph_builder"),"direct_principal"),
              identical(fg$ordered_graph_hash(a),fg$ordered_graph_hash(b)),
              identical(attr(a,"region.id"),attr(b,"region.id")),
              identical(lapply(unname(a$neighbours),as.integer),
                        lapply(unname(b$neighbours),as.integer)),
              identical(lapply(unname(a$weights),as.double),
                        lapply(unname(b$weights),as.double)),
              identical(spdep::spweights.constants(a,TRUE,TRUE),
                        spdep::spweights.constants(b,TRUE,TRUE)))
    ref <- suppressWarnings(monocle3::graph_test(cds,neighbor_graph="principal_graph",
                                               nn_control=nn,k=5L,cores=1L))
    got <- fast_graph_test(cds,neighbor_graph="principal_graph",nn_control=nn,k=5L,cores=1L)
    stopifnot(identical(rownames(ref),rownames(got)),identical(ref$status,got$status))
    for (v in c("morans_I","morans_test_statistic","p_value","q_value"))
        stopifnot(isTRUE(all.equal(ref[[v]],got[[v]],tolerance=1e-8,scale=1)))
    cds@principal_graph_aux$UMAP$pr_graph_cell_proj_closest_vertex[,] <- 1L
    refusal <- tryCatch(fg$principal_direct(cds,5L,ctl),error=identity)
    native_error <- tryCatch(oracle(cds),error=identity)
    actual <- tryCatch(fg$build_listw(cds,"principal_graph",5L,ctl),error=identity)
    stopifnot(inherits(refusal,"FastGraphUnsupportedPrincipal"),inherits(native_error,"error"),
              inherits(actual,"error"),identical(conditionMessage(actual),conditionMessage(native_error)))
}

# Non-default igraph options must bypass both construction and session reuse.
if (fg$audited_graph_builder("nn2","principal_graph")) {
    (function() {
        old <- igraph::igraph_options(sparsematrices = FALSE)
        on.exit(igraph::igraph_options(old))
        stopifnot(!fg$audited_graph_builder("nn2","principal_graph"))
    })()
}
}
