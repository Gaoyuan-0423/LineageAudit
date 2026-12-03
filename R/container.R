fg_align <- function(meta, ids, label) {
    if (is.null(meta)) return(data.frame(row.names=ids))
    meta <- as.data.frame(meta)
    if (!setequal(trajectory_ids(rownames(meta), label), ids) || anyDuplicated(names(meta)))
        stop(label, " mismatch or duplicate column.")
    meta[ids,,drop=FALSE]
}

fg_log <- function(x,operation,args) {
    x$history[[length(x$history)+1L]]<-list(operation=operation,parameters=args)
    x
}

#' Construct a single-assay trajectory view
#'
#' Expression units must be explicitly declared before modeling. Metadata,
#' factors and coordinates are aligned by ID. Native State, Partition, Branch
#' and pseudotime are separate from projected paths. Keep the original native
#' object for BEAM, graph_test and other native operations.
#' @param x Matrix, dgCMatrix, SingleCellExperiment, Seurat v5 or native CDS.
#' @param expression_type Explicit provenance: counts, normalized, or unknown.
#' @param cells,genes Metadata with named rows, for matrix input only.
#' @param size_factors Optional positive vector named by cell. Counts default
#'   to library totals divided by their geometric mean if no factors exist.
#' @param assay For SCE, assay name; for Seurat, RNA assay with counts layers.
#' @param reduction Optional SCE or Seurat reduction name for the embedding.
#' @return A list of class fg_trajectory containing one assay in sce.
#' @export
fg_trajectory <- function(x,expression_type=c("unknown","counts","normalized"),
                          cells=NULL,genes=NULL,size_factors=NULL,assay=NULL,reduction=NULL) {
    type<-match.arg(expression_type)
    native<-coords<-layers<-nodes<-edges<-sf<-NULL
    source<-"matrix";version<-as.character(utils::packageVersion("LineageAudit"))
    plain<-is.matrix(x)||methods::is(x,"dgCMatrix")
    if (!plain && (!is.null(cells)||!is.null(genes))) stop("Metadata overrides require matrix input")
    if (methods::is(x,"CellDataSet")||methods::is(x,"cell_data_set")) {
        if(!is.null(assay)||!is.null(reduction))stop("Native CDS reduction and assay are fixed")
        native<-as_fast_trajectory(x)
        source<-native$source;version<-native$version;reduction<-native$reduction
        vals<-native$expression;cells<-native$cell_metadata;genes<-native$gene_metadata
        coords<-native$coordinates;sf<-native$size_factors
        if(!is.null(native$graph)){
            nodes<-if(source=="monocle2") t(monocle::reducedDimK(x)) else
                t(monocle3::principal_graph_aux(x)[["UMAP"]]$dp_mst)
            edges<-igraph::as_edgelist(native$graph,names=TRUE)
            if(!setequal(rownames(nodes),igraph::V(native$graph)$name))
                stop("Native graph has no matching node coordinates")
        }
    } else if (inherits(x,"Seurat")){
        if(type!="counts")stop("Confirm raw counts by specifying expression_type='counts'")
        if(!requireNamespace("SeuratObject",quietly=TRUE)||utils::packageVersion("SeuratObject")<"5.0.0")stop("SeuratObject >= 5 required")
        source<-"SeuratObject";version<-as.character(utils::packageVersion(source))
        if(is.null(assay))assay<-"RNA"
        s<-collect_seurat(x,assay);vals<-s$x;cells<-s$pd;genes<-s$fd;layers<-s$layers
        if(!is.null(reduction))coords<-SeuratObject::Embeddings(x[[reduction]])
    } else if(methods::is(x,"SingleCellExperiment")){
        source<-"SingleCellExperiment";version<-as.character(utils::packageVersion(source))
        if(is.null(assay)){
            if(length(SummarizedExperiment::assays(x))!=1L)stop("Choose an assay explicitly")
            assay<-1L
        }
        vals<-SummarizedExperiment::assay(x,assay)
        cells<-SummarizedExperiment::colData(x);genes<-SummarizedExperiment::rowData(x)
        sf<-SingleCellExperiment::sizeFactors(x)
        if(!is.null(reduction))coords<-SingleCellExperiment::reducedDim(x,reduction)
    } else {
        if(!is.null(assay)||!is.null(reduction))stop("Matrix input has no assay or reduction name")
        vals<-x
    }
    if(!is.matrix(vals)&&!methods::is(vals,"dgCMatrix"))stop("Expected an in-memory numeric matrix or dgCMatrix")
    if(methods::is(vals,"dgCMatrix"))methods::validObject(vals)
    v<-if(is.matrix(vals))vals else vals@x
    if(!is.numeric(v)||any(!is.finite(v)))stop("Expression must be finite and numeric")
    if(type=="counts"&&(any(v<0)||any(v!=floor(v))))stop("Invalid declared counts")
    id<-trajectory_ids(colnames(vals),"cells");g<-trajectory_ids(rownames(vals),"genes")
    cells<-fg_align(cells,id,"Cell metadata");genes<-fg_align(genes,g,"Gene metadata")
    if(!is.null(size_factors))sf<-size_factors else if(!is.null(sf)&&is.null(names(sf)))names(sf)<-id
    if(is.null(sf)&&type=="counts") {
        lib<-Matrix::colSums(vals)
        if(any(lib<=0))stop("Zero library: provide validated factors or exclude with documentation")
        sf<-stats::setNames(lib/exp(mean(log(lib))),id)
    }
    if(!is.null(sf)){
        if(!is.numeric(sf)||!is.null(dim(sf))||!setequal(trajectory_ids(names(sf),"factor IDs"),id)||
           any(!is.finite(sf)|sf<=0))stop("Invalid or misaligned size factors")
        sf<-sf[id]
    }
    sce<-SingleCellExperiment::SingleCellExperiment(
        assays=stats::setNames(list(vals),type),colData=cells,rowData=genes)
    out<-structure(list(sce=sce,cell_id=id,gene_id=g,source=source,version=version,
        expression_type=type,size_factors=sf,embedding=NULL,graph=NULL,graph_source=NULL,
        state=native$state,branch=native$branch,partition=native$partition,
        native_time=native$pseudotime,native_root=native$root,root=NULL,
        targets=NULL,paths=list(),projection=NULL,history=list()),class="fg_trajectory")
    if(!is.null(coords))out$embedding<-fg_coords(coords,id)
    out<-fg_log(out,"import",list(source=source,version=version,units=type,assay=assay,layers=layers,reduction=reduction))
    if(!is.null(nodes))out<-set_trajectory_graph(out,nodes,edges,source=paste(source,version))
    out
}
fg_coords<-function(coords,id){
    if(!is.matrix(coords)||!is.numeric(coords)||any(!is.finite(coords))||
       !setequal(trajectory_ids(rownames(coords),"coordinate IDs"),id))stop("Invalid named coordinates")
    coords[id,,drop=FALSE]
}
fg_check<-function(x){
    if(!inherits(x,"fg_trajectory")||!identical(rownames(x$sce),x$gene_id)||
       !identical(colnames(x$sce),x$cell_id))stop("Invalid or reordered trajectory object")
}
#' Supply an undirected metric graph and matching embedding
#' @param x A trajectory from fg_trajectory.
#' @param nodes Named numeric node-by-dimension matrix.
#' @param edges Two columns of node IDs. Simple undirected edges only.
#' @param embedding Named cell-by-dimension matrix in the same coordinate system.
#' @param source Source and version of graph. External geometry is the caller's responsibility.
#' @return Updated object with prior projected paths cleared.
#' @export
set_trajectory_graph<-function(x,nodes,edges,embedding=x$embedding,source="external"){
    fg_check(x)
    x$embedding<-fg_coords(embedding,x$cell_id)
    if(ncol(nodes)!=ncol(x$embedding))stop("Coordinate dimension mismatch")
    x$graph<-gt_graph(nodes,edges)
    x$graph_source<-source;x$root<-x$targets<-x$projection<-NULL;x$paths<-list()
    x$slingshot<-NULL
    fg_log(x,"graph",list(source=source,geometry=digest::digest(list(nodes,edges,x$embedding))))
}

#' @importFrom SingleCellExperiment SingleCellExperiment
#' @importFrom SummarizedExperiment assay
NULL
