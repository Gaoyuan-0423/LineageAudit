fg_values<-function(x,genes=x$gene_id) {
    fg_check(x)
    if(!all(trajectory_ids(genes,"features")%in%x$gene_id))stop("Unknown feature")
    v<-SummarizedExperiment::assay(x$sce)[genes,,drop=FALSE]
    if(x$expression_type=="unknown")stop("Declare expression units")
    if(x$expression_type=="counts"){
        sf<-x$size_factors
        if(!identical(names(sf),x$cell_id)||any(!is.finite(sf)|sf<=0))stop("Invalid factors")
        if(is.matrix(v))v<-log1p(sweep(v,2,sf,"/")) else {
            v@x<-log1p(v@x/rep(unname(sf),diff(v@p)))
        }
    }
    v
}

#' Select descriptive ordering features with a fixed budget
#' @param x A trajectory with declared units.
#' @param method Global or local variance of log1p(count/size factor)
#'  or supplied normalized expression, absolute endpoint mean difference,
#'  or explicit custom features. These rankings are not significance tests.
#' @param n Number to select (custom returns the supplied list).
#' @param cells Local candidate cell IDs.
#' @param start,end Cell sets for endpoint comparison.
#' @param genes Custom ordered gene IDs.
#' @return Ordered character vector of feature IDs.
#' @export
ordering_features<-function(x,method=c("global","local","endpoint","custom"),
                n=min(300L,length(x$gene_id)),cells=NULL,start=NULL,end=NULL,genes=NULL){
    fg_check(x);method<-match.arg(method)
    if(method=="custom"){
        if(!all(trajectory_ids(genes,"features")%in%x$gene_id))stop("Unknown feature")
        return(genes)
    }
    if(length(n)!=1||!is.finite(n)||n<1||n!=as.integer(n)||n>length(x$gene_id))stop("Invalid budget")
    ids<-function(z){if(!all(trajectory_ids(z,"cells")%in%x$cell_id))stop("Unknown cell");z}
    v<-fg_values(x)
    if(method=="endpoint"){
        if(length(intersect(start,end)))stop("Endpoints overlap")
        s<-abs(Matrix::rowMeans(v[,ids(start),drop=FALSE])-Matrix::rowMeans(v[,ids(end),drop=FALSE]))
    } else {
        if(method=="local")v<-v[,ids(cells),drop=FALSE]
        if(ncol(v)<2L) stop("Variance requires at least two cells")
        s<-Matrix::rowMeans(v^2)-Matrix::rowMeans(v)^2
    }
    x$gene_id[order(-s,x$gene_id,method="radix")[seq_len(n)]]
}

#' Learn a trajectory using a classical or native backend
#'
#' The classical PCA/centroid MST assumes connectivity. Slingshot also
#' retains its native pseudotimes and weights separately from distance along
#' the graph of cluster centers. These backends do not establish lineage.
#' Native Monocle2 requires its native initialized CDS and ordering genes.
#' Native Monocle3 requires a preprocessed and clustered CDS with UMAP.
#' @param x fg_trajectory for mst/slingshot or native CDS for monocle2/3.
#' @param engine Backend name.
#' @param genes Ordering features. For mst/slingshot NULL uses an existing
#'   embedding or selects global features; supplied features force fresh PCA.
#' @param clusters Metadata column name or cell-named vector for mst/slingshot.
#' @param n_clusters Number of k-means centers when clusters are omitted.
#' @param dims PCA dimension budget.
#' @param seed Seed for reproducibility.
#' @param root_state Optional native Monocle2 state to reroot.
#' @param expression_type Declaration for native CDS import.
#' @param return_native Return the learned native CDS instead of a view.
#' @param ... Passed to slingshot, reduceDimension or learn_graph.
#' @return fg_trajectory with graph; native CDS when explicitly requested.
#' @export
learn_trajectory<-function(x,engine=c("mst","slingshot","monocle2","monocle3"),
            genes=NULL,clusters=NULL,n_clusters=12L,dims=6L,seed=42L,
            root_state=NULL,expression_type="unknown",return_native=FALSE,...){
    engine<-match.arg(engine)
    if(!is.null(root_state)&&engine!="monocle2")stop("root_state is for Monocle2")
    old<-get0(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    on.exit(if(is.null(old))rm(".Random.seed",envir=.GlobalEnv) else assign(".Random.seed",old,.GlobalEnv))
    set.seed(seed)
    if(engine %in% c("monocle2","monocle3")){
        if(!is.null(clusters))stop("Use the native CDS cluster information")
        if(engine=="monocle2"){
            require_m2(x)
            if(!all(trajectory_ids(genes,"ordering genes")%in%rownames(x)))stop("Unknown gene")
            # Native ordering writes into an environment shared by S4 copies.
            x@auxOrderingData <- unserialize(serialize(x@auxOrderingData,NULL))
            x<-monocle::setOrderingFilter(x,genes)
            x<-monocle::reduceDimension(x,reduction_method="DDRTree",...)
            x<-monocle::orderCells(x)
            if(!is.null(root_state))x<-monocle::orderCells(x,root_state=root_state)
        } else {
            if(!requireNamespace("monocle3",quietly=TRUE)||!methods::is(x,"cell_data_set"))stop("Provide native Monocle3 CDS")
            if(!is.null(genes))stop("Set genes in native preprocessing before learn_graph")
            x<-monocle3::learn_graph(x,...)
        }
        if(return_native)return(x)
        return(fg_log(fg_trajectory(x,expression_type),"learn",list(engine=engine,genes=genes,seed=seed,root_state=root_state,args=list(...))))
    }
    if(return_native)stop("Expected a Monocle backend")
    fg_check(x)
    if(!is.null(genes)||is.null(x$embedding)){
        if(is.null(genes))genes<-ordering_features(x)
        if(length(genes)*as.double(length(x$cell_id))>5e6)stop("Dense PCA limit (5M entries); supply an external embedding")
        z<-t(as.matrix(fg_values(x,genes)))
        if(length(dims)!=1||!is.finite(dims)||dims<1||dims!=floor(dims))stop("Invalid dimensions")
        E<-stats::prcomp(z,rank.=min(nrow(z)-1L,ncol(z),dims))$x
    } else E<-fg_coords(x$embedding,x$cell_id)
    if(is.null(clusters))cl<-stats::kmeans(E,n_clusters,nstart=5)$cluster
    else if(length(clusters)==1L && is.character(clusters))cl<-SummarizedExperiment::colData(x$sce)[[clusters]]
    else {
        if(!setequal(trajectory_ids(names(clusters),"cluster IDs"),x$cell_id))stop("Cluster cell mismatch")
        cl<-clusters[x$cell_id]
    }
    cl<-as.character(cl);u<-sort(unique(cl))
    if(length(cl)!=nrow(E)||anyNA(cl)||any(!nzchar(cl))||length(u)<2L)stop("Invalid clusters")
    Y<-do.call(rbind,lapply(u,function(j)colMeans(E[cl==j,,drop=FALSE])));rownames(Y)<-u
    extra<-NULL
    if(engine=="mst"){
        if(length(list(...)))stop("Unused MST arguments")
        if(length(u)>2000L)stop("Too many centroid nodes")
        if(anyDuplicated(Y))stop("Coincident centroids")
        tree<-igraph::mst(igraph::graph_from_adjacency_matrix(as.matrix(stats::dist(Y)),mode="undirected",weighted=TRUE))
        version<-as.character(utils::packageVersion("igraph"))
    }else{
        if(!requireNamespace("slingshot",quietly=TRUE))stop("Install optional slingshot")
        fit<-slingshot::slingshot(E,clusterLabels=cl,...)
        tree<-slingshot::slingMST(fit)
        if(!setequal(igraph::V(tree)$name,u))stop("Unsupported Slingshot cluster graph")
        extra<-list(pseudotime=slingshot::slingPseudotime(fit),
             weights=slingshot::slingCurveWeights(fit),lineages=slingshot::slingLineages(fit))
        version<-as.character(utils::packageVersion("slingshot"))
    }
    x<-set_trajectory_graph(x,Y,igraph::as_edgelist(tree),E,paste(engine,version))
    x$slingshot<-extra;x$clusters<-stats::setNames(cl,x$cell_id)
    fg_log(x,"learn",list(engine=engine,version=version,genes=genes,dims=ncol(E),
        n_clusters=length(u),seed=seed,args=list(...)))
}
