# Ordered cell graph for the audited Monocle3 principal-graph path.
# Projection values denote column positions in dp_mst, never igraph vertex IDs.
principal_unsupported <- function(message) {
    stop(structure(list(message=message,call=NULL), class=c("FastGraphUnsupportedPrincipal","error","condition")))
}
principal_direct <- function(cds,k,control,knn=NULL) {
    m <- asNamespace("monocle3")
    ids <- colnames(cds)
    n <- length(ids)
    x <- SingleCellExperiment::reducedDim(cds,"UMAP")
    aux <- cds@principal_graph_aux[["UMAP"]]
    g <- cds@principal_graph[["UMAP"]]
    nodes <- colnames(aux$dp_mst)
    p <- aux$pr_graph_cell_proj_closest_vertex
    if (min(k+1,n)<3L || n<3L || anyDuplicated(ids) || is.null(nodes) ||
        anyDuplicated(nodes) || !length(nodes) || !inherits(g,"igraph"))
        principal_unsupported("Outside the audited principal graph layout")
    orig <- igraph::vertex_attr(g,"name")
    if (is.null(orig) || anyDuplicated(orig) || !all(nodes %in% orig) ||
        is.null(dim(p)) || ncol(p)!=1L || is.null(rownames(p)) ||
        anyDuplicated(rownames(p)) || !all(ids %in% rownames(p)))
        principal_unsupported("Invalid vertex names or unavailable cell projections")
    factor_p <- as.factor(p[ids,1])
    lev <- suppressWarnings(as.numeric(levels(factor_p)))
    if (length(lev)<2L || anyNA(factor_p) || any(!is.finite(lev)) ||
        any(lev<1 | lev>length(nodes) | lev!=trunc(lev)))
        principal_unsupported("Unusable or degenerate projected membership")
    group <- lev[as.integer(factor_p)]
    # Directed edges in the principal graph refer to names, then to dp_mst order.
    e <- igraph::as_edgelist(g,names=FALSE)
    first <- match(orig[e[,1L]],nodes)
    second <- match(orig[e[,2L]],nodes)
    good <- !is.na(first) & !is.na(second)
    first <- as.double(first[good]); second <- as.double(second[good])
    if (max(n,length(nodes))>2^26) principal_unsupported("Pair keys exceed exact integer precision")
    key <- function(a,b) as.double(a)+(as.double(b)-1)*length(nodes)
    permit <- key(first,second)
    if (!igraph::is_directed(g)) permit <- c(permit,key(second,first))
    permit <- unique(permit)
    if (is.null(knn)) {
        if (control$method=="nn2") {
            knn <- RANN::nn2(x,x,min(k+1,n),searchtype="standard")[[1L]]
        } else if (control$method %in% c("annoy","hnsw")) {
            idx <- m$make_nn_index(subject_matrix=x,nn_control=control,verbose=FALSE)
            z <- m$search_nn_index(query_matrix=x,nn_index=idx,k=min(k+1,n),nn_control=control,verbose=FALSE)
            knn <- m$swap_nn_row_index_point(nn_res=z,verbose=FALSE)[[1L]]
        } else principal_unsupported("Unsupported nearest-neighbour method")
    }
    if(!is.matrix(knn) || nrow(knn)!=n || ncol(knn)!=min(k+1,n) ||
       anyNA(knn) || min(knn)<1L || max(knn)>n || any(knn != trunc(knn)))
       principal_unsupported("Unexpected nearest-neighbour result")
    to <- as.integer(knn[,-1L,drop=FALSE])
    from <- rep.int(seq_len(n),ncol(knn)-1L)
    a <- group[from]; b <- group[to]
    keep <- (a==b) | key(a,b) %in% permit
    # The native igraph adjacency counts parallel edges. The final predicate
    # is strictly positive. Its which() order is increasing column position.
    from <- from[keep];to <- to[keep]
    sort_index <- order(from,to,method="radix")
    from <- from[sort_index];to <- to[sort_index]
    if(length(to)>1L) {
        different <- c(TRUE,diff(from)!=0L | diff(to)!=0L)
        from <- from[different];to <- to[different]
    }
    nb <- unname(split(to, factor(from,levels=seq_len(n))))
    nb[lengths(nb)==0L] <- list(0L)
    # slam simplifies an all-length-one result to an atomic vector,
    # which is rejected by the native spdep path. Delegate this case.
    if (all(lengths(nb)==1L)) principal_unsupported("Uniform singleton/isolate output triggers upstream simplification")
    names(nb) <- sprintf("%d",seq_len(n))
    class(nb) <- "nb"
    attr(nb,"region.id") <- ids
    attr(nb,"call") <- match.call()
    spdep::nb2listw(nb,zero.policy=TRUE)
}
