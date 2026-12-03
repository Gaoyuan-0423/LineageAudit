# Fingerprint only covariates entering a fit. Store no training expression.
dyn_hash <- function(x) digest::digest(x, algo = "sha256")
dyn_payload <- function(fit) {
    fields <- c("backend", "settings", "input_hash", "tests", "smooth_expression",
                "grid", "heatmap_matrix", "used_cells", "shared_cells", "status")
    dyn_hash(fit[intersect(fields, names(fit))])
}
dyn_input <- function(x, settings) {
    fg_check(x)
    y <- SummarizedExperiment::assay(x$sce)
    g <- trajectory_ids(rownames(y), "Genes")
    id <- trajectory_ids(colnames(y), "Cells")
    chosen <- trajectory_ids(settings$genes, "genes")
    paths <- trajectory_ids(settings$paths, "paths")
    if (length(paths)>2L || any(!chosen %in% g) || any(!paths %in% names(x$paths)))
        stop("Specify known genes and one or two named paths.")
    if (!identical(x$expression_type, "counts") && !identical(x$expression_type, "normalized"))
        stop("Declare unmodified counts or non-imputed normalized values.")
    sf <- x$size_factors
    if (x$expression_type=="counts" &&
        (!is.numeric(sf) || !identical(names(sf), id) || any(!is.finite(sf) | sf<=0)))
        stop("Counts require named, aligned and positive size factors.")
    pts <- x$paths[paths]
    for (p in pts) {
        if (!is.data.frame(p) || !identical(as.character(p$cell), id) ||
            !is.logical(p$member) || anyNA(p$member) || !is.numeric(p$pseudotime) ||
            any(!is.finite(p$pseudotime[p$member])))
            stop("Path IDs, membership or member pseudotimes are invalid.")
    }
    y <- y[chosen,,drop=FALSE]
    # Skip generated igraph environments. Numeric geometry is sufficient.
    key <- dyn_hash(list(y, sf, x$expression_type, pts, x$root,
                         x$graph$nodes, x$graph$edges, settings))
    list(y=y, sf=sf, pts=pts, hash=key)
}

#' Exploratory comparisons of expression curves on fixed paths
#'
#' One path compares a natural cubic spline to an intercept. Two paths
#' compare separate intercepts and splines to one shared curve, including
#' both offset and shape. Shared members are excluded from this comparison
#' and listed. Each remaining span is separately scaled from zero to one. This
#' alignment compares relative positions without assuming matched biological times.
#' Knots are equally spaced on the scaled domain. All paths must have a
#' full-rank design and residual degrees of freedom.
#'
#' The ordinary least squares nested F test assumes independent Gaussian
#' errors with constant variance. This is a descriptive, conditional
#' analysis, distinct from BEAM and tradeSeq. It does not account for
#' trajectory selection, related cells, missing intermediates or donor effects.
#' Do not use imputed values. Counts use natural log1p(count/size factor);
#' user-declared normalized responses are modeled unchanged.
#'
#' @param x An fg_trajectory with one or more named paths.
#' @param paths One path name, or two distinct path names for a direct comparison.
#' @param genes Unique feature IDs in the desired BH family. NULL uses all.
#' @param df Number of spline columns per curve, including the linear trend.
#' @param grid_size Number of prediction positions per path (at least two).
#' @return A frozen snapshot with tests, smooth_expression, grid (path,
#'   Pseudotime in the original coordinate and relative position), used_cells,
#'   shared_cells, settings and input/output hashes. BH uses the requested
#'   family size. Constant and unestimable rows have NA tests and explicit
#'   status. The snapshot contains no copy of the training expression matrix.
#' @export
fit_dynamics <- function(x, paths=names(x$paths)[1L], genes=NULL, df=3L, grid_size=51L) {
    df <- positive_integer(df, "df")
    grid_size <- positive_integer(grid_size, "grid_size")
    if (grid_size < 2L) stop("Use at least two grid positions.")
    if (is.null(genes)) genes <- rownames(x$sce)
    contrast <- if(length(paths)==2L) "separate vs common spline" else "spline vs intercept"
    settings <- list(paths=paths, genes=genes, df=df, grid_size=grid_size,
                     formula=contrast, basis="natural spline with equally spaced interior knots")
    inputs <- dyn_input(x, settings)
    id <- colnames(inputs$y)
    used <- lapply(inputs$pts, function(p) id[p$member])
    shared <- if(length(paths)==2L) intersect(used[[1]],used[[2]]) else character()
    used <- lapply(used, setdiff, y=shared)
    grid <- seq(0,1,length.out=grid_size)
    knots <- seq_len(df-1L)/df
    basis <- function(t) cbind(1,splines::ns(t,knots=knots,Boundary.knots=c(0,1)))
    model <- lapply(paths,function(s) {
        t <- inputs$pts[[s]]$pseudotime[match(used[[s]],id)]
        if (length(t)<=df+1L || length(unique(t))<df+1L)
            stop("Insufficient distinct positions or exclusive members for path ", s, ".")
        a <- min(t)
        span <- max(t)-a
        if (!is.finite(span) || span<=0) stop("Invalid coordinate span.")
        list(design=basis((t-a)/span),
             grid=data.frame(path=s,Pseudotime=a+span*grid,position=grid))
    })
    new <- basis(grid)
    full <- model[[1]]$design
    small <- matrix(1,nrow(full),1L)
    if(length(paths)==2L) {
        second <- model[[2]]$design
        small <- rbind(full,second)
        block_diag <- function(a,b) rbind(cbind(a,a*0),cbind(b*0,b))
        full <- block_diag(full,second)
        new <- block_diag(new,new)
    }
    q <- qr(full)
    q0 <- qr(small)
    if (q$rank!=ncol(full) || q0$rank!=ncol(small))
        stop("Rank deficient spline. Choose a smaller df or review path support.")
    rdf <- nrow(full)-q$rank
    ndf <- q$rank-q0$rank
    cells <- unlist(used, use.names=FALSE)
    grd <- do.call(rbind,lapply(model,"[[","grid"))
    rownames(grd) <- paste0("pos",seq_len(nrow(grd)))
    smooth <- matrix(NA_real_,length(genes),nrow(grd),dimnames=list(genes,rownames(grd)))
    test <- data.frame(gene_id=genes,status="OK",statistic=NA_real_,
                       numerator_df=ndf,residual_df=rdf,p_value=NA_real_,q_value=NA_real_)
    for (first in seq.int(1L,length(genes),by=64L)) {
        ii <- seq.int(first,min(first+63L,length(genes)))
        v <- t(as.matrix(inputs$y[ii,cells,drop=FALSE]))
        if (x$expression_type=="counts") {
            if (any(!is.finite(v)) || any(v<0 | v!=floor(v))) stop("Invalid raw counts.")
            v <- log1p(v/as.numeric(inputs$sf[cells]))
        }
        if (any(!is.finite(v))) stop("Non-finite response.")
        # Center before the QR calculation to limit large-offset cancellation.
        means <- colMeans(v)
        constant <- apply(v,2L,function(a) all(a==a[1L]))
        v <- sweep(v,2L,means,"-")
        smooth[ii,] <- t(sweep(new %*% qr.coef(q,v),2L,means,"+"))
        rss <- colSums(qr.resid(q,v)^2)
        rss0 <- colSums(qr.resid(q0,v)^2)
        stat <- pmax(0,rss0-rss)/ndf/(rss/rdf)
        bad <- !is.finite(stat) | rss<=.Machine$double.eps^2*100*colSums(v^2)
        bad[is.na(bad)] <- TRUE
        test$status[ii[bad]] <- "DEGENERATE"
        test$status[ii[constant]] <- "CONSTANT"
        valid <- !bad & !constant
        test$statistic[ii[valid]] <- stat[valid]
        test$p_value[ii[valid]] <- stats::pf(stat[valid],ndf,rdf,lower.tail=FALSE)
    }
    test$q_value <- stats::p.adjust(test$p_value,"BH",n=length(genes))
    fit <- list(tests=test,smooth_expression=smooth,grid=grd,used_cells=used,
                shared_cells=shared,settings=settings,input_hash=inputs$hash,
                backend="LineageAudit/stats conditional spline F")
    fit$output_hash <- dyn_payload(fit)
    fit
}

dyn_native_key <- function(cds,settings) {
    require_m2(cds)
    # igraph carries a private environment that changes on serialization.
    # Preserve graph order, direction and all attributes without the handle.
    graph_key <- function(g) {
        if(!inherits(g,"igraph") || !length(unclass(g))) return(g)
        list(n=igraph::vcount(g), directed=igraph::is_directed(g),
             edges=igraph::as_edgelist(g,names=FALSE),
             vertex=igraph::vertex_attr(g),edge=igraph::edge_attr(g),
             graph=igraph::graph_attr(g))
    }
    nm <- methods::slotNames(cds)
    slots <- stats::setNames(lapply(nm,function(s) methods::slot(cds,s)),nm)
    slots$minSpanningTree <- graph_key(slots$minSpanningTree)
    slots$auxOrderingData <- lapply(as.list(slots$auxOrderingData,all.names=TRUE,sorted=TRUE),
        function(z) if(is.list(z)) lapply(z, graph_key) else graph_key(z))
    dyn_hash(list(slots,attr(cds,"expression_units"),settings))
}

#' Check whether a prediction snapshot still applies to supplied data
#'
#' @param fit A result of fit_dynamics or either native Monocle2 heatmap.
#' @param x The current trajectory or native Monocle2 CellDataSet.
#' @param settings Full settings list, defaulting to the stored fit settings.
#' @return Invisible TRUE for an exact match. An error requires a new fit.
#'   Redrawing without data uses only archived predictions and makes no
#'   assertion about the current data. Comparisons are conservative,
#'   particularly across R sessions and versions.
#' @export
validate_dynamics <- function(fit,x,settings=fit$settings) {
    dyn_check_output(fit)
    if (!identical(settings,fit$settings))
        stop("Prediction or model settings changed. Refit the model.")
    key <- if(identical(fit$backend,"monocle2-native")) {
        check_heatmap_backend(settings$branched)
        dyn_native_key(x,settings)
    } else dyn_input(x,settings)$hash
    if (!identical(key,fit$input_hash))
        stop("Prediction inputs changed. Refit the model.")
    invisible(TRUE)
}

dyn_check_output <- function(fit) {
    if (!is.list(fit) || is.null(fit$output_hash) ||
        !identical(fit$output_hash, dyn_payload(fit)))
        stop("Missing or modified prediction snapshot. Refit the model.")
}

#' Recluster or draw a frozen expression prediction matrix without refitting
#'
#' @param fit Output from fit_dynamics or a LineageAudit native Monocle2 heatmap.
#' @param k Positive number of clusters. Cannot exceed eligible row count.
#' @param draw Draw a row-standardized heatmap on the current graphics device.
#' @param colors Optional heatmap color vector.
#' @param labels NULL for automatic labels, FALSE to suppress, or a character
#'   vector named by eligible gene IDs.
#' @param cex Positive text scaling factor.
#' @param x Optional current trajectory or native CDS. When supplied, inputs
#'   must match; otherwise plot the historical snapshot only.
#' @param font_family Optional graphics device font family.
#' @param genes Optional subset of fitted gene IDs for module discovery.
#' @return A list with modules, peaks (one row per eligible gene and path,
#'   including maximum, minimum, amplitude and the first maximum in
#'   displayed order), matrix (row z-scores), grid, dropped_genes, and
#'   prediction_hash. Clustering uses complete linkage and Euclidean
#'   distances on standardized fitted responses. This is a new clustering
#'   of archived values, distinct from Monocle2's native clipped heatmap
#'   clustering. Native branch grid orientation is retained. Distances for
#'   hierarchical clustering need quadratic memory. Select at most
#'   5000 eligible genes for clustering. Subsetting here preserves the
#'   original BH family and predictions.
#' @export
dynamics_modules <- function(fit,k=4L,draw=FALSE,colors=NULL,labels=NULL,
                             cex=1,x=NULL,font_family=NULL,genes=NULL) {
    dyn_check_output(fit)
    if (!is.null(x)) validate_dynamics(fit,x)
    k <- positive_integer(k,"k")
    if(!is.logical(draw) || length(draw)!=1L || is.na(draw)) stop("Invalid draw.")
    M <- as.matrix(fit$smooth_expression)
    grid <- fit$grid
    if(is.null(grid$path)) grid$path <- if(is.null(grid$Branch))
        "native" else as.character(grid$Branch)
    ok <- apply(M,1L,function(y) all(is.finite(y)) && stats::sd(y)>0)
    if(!is.null(fit$tests)) ok <- ok & fit$tests$status=="OK"
    if(!is.null(fit$heatmap_matrix)) ok <- ok & rownames(M)%in%rownames(fit$heatmap_matrix)
    if(is.null(genes)) genes <- fit$settings$genes
    if(any(!trajectory_ids(genes,"genes")%in%fit$settings$genes))
        stop("Select only genes in the fitted family.")
    eligible <- intersect(genes,rownames(M)[ok])
    dropped <- setdiff(genes,eligible)
    if(length(eligible)<k) stop("Too few eligible rows for k.")
    if(length(eligible)>5000L) stop("Quadratic memory limit. Subset with genes.")
    M <- M[eligible,,drop=FALSE]
    Z <- t(scale(t(M)))
    if(nrow(M)==1L) {
        order <- 1L
        cluster <- 1L
    } else {
        tree <- stats::hclust(stats::dist(Z),method="complete")
        order <- tree$order
        cluster <- unname(stats::cutree(tree,k))
    }
    mods <- data.frame(gene_id=rownames(M),module=cluster)
    peaks <- lapply(unique(grid$path),function(path) {
        idx <- which(grid$path==path)
        tab <- M[,idx,drop=FALSE]
        loc <- idx[max.col(tab,ties.method="first")]
        top <- M[cbind(seq_len(nrow(M)),loc)]
        low <- apply(tab,1L,min)
        data.frame(mods,path=path,peak_time=grid$Pseudotime[loc],
                   peak_index=loc,maximum=top,minimum=low,amplitude=top-low,
                   row.names=NULL)
    })
    if(draw) {
        if(!is.numeric(cex) || length(cex)!=1L || !is.finite(cex) || cex<=0)
            stop("Invalid text size.")
        ids <- rownames(M)[order]
        if(is.null(labels)) labels <- if(length(ids)<=60L) stats::setNames(ids,ids) else FALSE
        show <- !identical(labels,FALSE)
        if(show && (!is.character(labels) || anyDuplicated(names(labels)) ||
                    !all(ids%in%names(labels)))) stop("Label every displayed gene by ID.")
        if(is.null(colors)) colors <- grDevices::colorRampPalette(c("#204C72","#FAF7ED","#AD3A31"))(101)
        old <- graphics::par(mar=c(3.5,1.5,2,if(show) 9 else 2))
        on.exit(graphics::par(old),add=TRUE)
        if(!is.null(font_family)) {
            old_font <- graphics::par(family=font_family)
            on.exit(graphics::par(old_font),add=TRUE)
        }
        z <- t(Z[rev(order),,drop=FALSE])
        z[z>3] <- 3
        z[z< -3] <- -3
        graphics::image(seq_len(ncol(M)+1)-.5,seq_len(nrow(M)+1)-.5,z,
                        zlim=c(-3,3),col=colors,axes=FALSE,xlab="",ylab="",
                        useRaster=TRUE)
        if(show) graphics::axis(4L,at=seq_len(nrow(M)),labels=rev(labels[ids]),
                                tick=FALSE,las=2,cex.axis=cex)
        cuts <- which(diff(cluster[rev(order)])!=0)
        if(length(cuts)) graphics::abline(h=cuts+.5,col="white",lwd=1.5)
        for(path in unique(grid$path)) {
            idx <- which(grid$path==path)
            if(min(idx)>1) graphics::abline(v=min(idx)-.5,col="black",lwd=1)
            pos <- range(idx)
            txt <- paste0(path,"   ",paste(signif(grid$Pseudotime[pos],3),collapse=" to "))
            graphics::axis(1L,at=mean(pos),labels=txt,tick=FALSE,cex.axis=cex)
        }
        graphics::title(main="Fitted expression (row z-scores, display capped at +/-3)",
                        cex.main=.85)
    }
    list(modules=mods,peaks=do.call(rbind,peaks),matrix=Z,order=order,
         grid=grid,dropped_genes=dropped,prediction_hash=fit$output_hash)
}
