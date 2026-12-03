# Fixed undirected Euclidean metric graph. No transcriptomic inference.
gt_graph <- function(nodes, edges) {
  if (!is.matrix(nodes) || !is.numeric(nodes) || ncol(nodes)<1 || nrow(nodes)<1 ||
      any(!is.finite(nodes)) || is.null(rownames(nodes)) || anyNA(rownames(nodes)) ||
      any(!nzchar(rownames(nodes))) || anyDuplicated(rownames(nodes))) stop("invalid named nodes")
  if (is.null(edges)) edges <- matrix(character(),0,2)
  edges <- as.matrix(edges)
  if (ncol(edges)!=2L || anyNA(edges) || !all(edges %in% rownames(nodes))) stop("invalid named edges")
  u<-match(edges[,1],rownames(nodes));v<-match(edges[,2],rownames(nodes))
  if (any(u==v) || anyDuplicated(paste(pmin(u,v),pmax(u,v),sep=":"))) stop("simple non-loop graph required")
  dif <- nodes[v,,drop=FALSE]-nodes[u,,drop=FALSE]; lens <- sqrt(rowSums(dif^2))
  if (any(!is.finite(lens)|lens<=0)) stop("zero-length edge or unrepresentable length")
  ed<-data.frame(from=edges[,1],to=edges[,2],weight=lens)
  g<-igraph::graph_from_data_frame(ed,directed=FALSE,vertices=data.frame(name=rownames(nodes)))
  list(nodes=nodes,u=u,v=v,edges=edges,dif=dif,len=lens,g=g,isolated=which(igraph::degree(g)==0),
       tol=1e-12*(if(length(lens))max(lens) else 1))
}
gt_location <- function(g, x) {
  # Root/target specification: node ID, or list(edge=c(from,to), fraction=0..1).
  if (is.character(x)&&length(x)==1L) {
    i<-match(x,rownames(g$nodes)); if(is.na(i))stop("unknown node")
    return(list(node=i,e=NA_integer_,t=NA_real_))
  }
  if (!is.list(x)||length(x$edge)!=2L||!is.numeric(x$fraction)||length(x$fraction)!=1L||
      !is.finite(x$fraction)||x$fraction<0||x$fraction>1) stop("invalid edge location")
  x1<-match(x$edge[1],rownames(g$nodes));x2<-match(x$edge[2],rownames(g$nodes))
  fwd<-which(g$u==x1 & g$v==x2); rev<-which(g$u==x2 & g$v==x1)
  if(length(c(fwd,rev))!=1L)stop("edge absent")
  e<-c(fwd,rev);t<-if(length(fwd)) x$fraction else 1-x$fraction
  if(t==0)return(list(node=g$u[e],e=NA_integer_,t=NA_real_))
  if(t==1)return(list(node=g$v[e],e=NA_integer_,t=NA_real_))
  list(node=NA_integer_,e=e,t=t)
}
gt_anchor <- function(g, root) {
  a<-gt_location(g,root)
  if(!is.na(a$node)) {
    dd<-as.numeric(igraph::distances(g$g,v=a$node, weights=igraph::E(g$g)$weight))
  } else {
    e<-a$e; d<-igraph::distances(g$g,v=c(g$u[e],g$v[e]), weights=igraph::E(g$g)$weight)
    dd<-pmin(d[1,]+a$t*g$len[e],d[2,]+(1-a$t)*g$len[e])
  }
  list(a=a,dd=dd)
}
gt_length_to <- function(g,anchor,node,e,t) {
  if(!is.na(node))return(unname(anchor$dd[node]))
  d<-min(anchor$dd[g$u[e]]+t*g$len[e],anchor$dd[g$v[e]]+(1-t)*g$len[e])
  if(!is.na(anchor$a$e)&&anchor$a$e==e)d<-min(d,abs(anchor$a$t-t)*g$len[e])
  unname(d)
}
gt_project <- function(g,cells,root,target=NULL,max_residual=Inf) {
  if(!is.matrix(cells)||!is.numeric(cells)||ncol(cells)!=ncol(g$nodes)||!nrow(cells)||
     is.null(rownames(cells))||anyDuplicated(rownames(cells))||anyNA(rownames(cells))||
     any(!nzchar(rownames(cells)))||any(!is.finite(cells)))stop("invalid named cell coordinates")
  if(length(max_residual)!=1||is.na(max_residual)||max_residual<0)stop("invalid residual limit")
  a<-gt_anchor(g,root);scale<-NA_real_
  if(!is.null(target)) {
    s<-gt_location(g,target);scale<-gt_length_to(g,a,s$node,s$e,s$t)
    if(!is.finite(scale)||scale<=0) stop("root-to-target normalization needs a positive finite distance")
  }
  cand<-out<-vector("list",nrow(cells))
  for(i in seq_len(nrow(cells))) {
    z<-cells[i,]; e<-seq_along(g$len)
    t<-pmin(1,pmax(0,rowSums(sweep(g$nodes[g$u,,drop=FALSE],2,z,"-")*(-g$dif))/g$len^2))
    t[t<=1e-12]<-0;t[t>=1-1e-12]<-1
    node<-ifelse(t==0,g$u,ifelse(t==1,g$v,NA_integer_))
    pos<-g$nodes[g$u,,drop=FALSE]+g$dif*t
    if(length(g$isolated)) {
      node<-c(node,g$isolated); e<-c(e,rep(NA_integer_,length(g$isolated)))
      t<-c(t,rep(NA_real_,length(g$isolated)));pos<-rbind(pos,g$nodes[g$isolated,,drop=FALSE])
    }
    resid<-sqrt(rowSums(sweep(pos,2,z,"-")^2))
    keep<-which(resid<=min(resid)+g$tol)
    key<-ifelse(is.na(node[keep]),paste0("e",e[keep]),paste0("n",node[keep]))
    j<-keep[!duplicated(key)]
    d<-vapply(j,function(k)gt_length_to(g,a,node[k],e[k],t[k]),numeric(1))
    ids<-rownames(g$nodes); interior<-is.na(node[j]);ee<-e[j];ee[!interior]<-NA_integer_
    cand[[i]]<-cbind(data.frame(cell=rownames(cells)[i],node=ids[node[j]],from=ids[g$u[ee]],to=ids[g$v[ee]],
      fraction=ifelse(interior,t[j],NA_real_),residual=resid[j],raw_length=d),stats::setNames(as.data.frame(pos[j,,drop=FALSE]),paste0("proj_",seq_along(z))))
    status<-if(min(resid)>max_residual)"too_far" else if(length(j)>1)"ambiguous" else if(is.infinite(d))"unreachable" else "ok"
    time<-if(status=="ok")d else if(status=="unreachable") Inf else NA_real_
    out[[i]]<-data.frame(cell=rownames(cells)[i],status=status,n_positions=length(j),residual=min(resid),
                         arc_length=time,relative_to_target=if(status=="ok")time/scale else NA_real_)
  }
  result<-do.call(rbind,out);candidates<-do.call(rbind,cand);rownames(candidates)<-NULL
  list(cells=result,candidates=candidates,root=root,target=target,root_to_target_length=scale)
}

#' Project cells onto an undirected Euclidean metric graph
#'
#' Membership requires a unique projection on a shortest root to target route.
#' All tied shortest routes are eligible. Cyclic graphs are explicitly flagged.
#' Distances are descriptive, not elapsed biological time.
#' @param x A trajectory with graph and embedding.
#' @param root Node ID or list(edge=c("u","v"), fraction=0.5).
#' @param targets Named vector or named list of node IDs or edge locations.
#'   NULL reports distances to all reachable unique projections.
#' @param max_residual Maximum Euclidean projection distance.
#' @return Object with projection candidates, paths and rules in history.
#' @export
project_trajectory <- function(x,root,targets=NULL,max_residual=Inf) {
    fg_check(x)
    if(is.null(x$graph))stop("Supply or learn a graph first")
    if(!is.null(targets))trajectory_ids(names(targets),"target names")
    g<-x$graph;xy<-fg_coords(x$embedding,x$cell_id)
    p<-gt_project(g,xy,root,max_residual=max_residual)
    z<-p$cells;pt<-z$arc_length;base<-z$status=="ok"
    z$member<-base;z$pseudotime<-ifelse(base,pt,NA_real_)
    paths<-list(all=z)
    if(!is.null(targets)){
        a<-gt_anchor(g,root);paths<-list();ix<-which(base)
        cnd<-p$candidates[match(z$cell[ix],p$candidates$cell),,drop=FALSE]
        node<-match(cnd$node,rownames(g$nodes))
        e<-match(paste(match(cnd$from,rownames(g$nodes)),match(cnd$to,rownames(g$nodes))),
                 paste(g$u,g$v))
        for(name in names(targets)){
            b<-gt_anchor(g,targets[[name]]);q<-b$a
            L<-gt_length_to(g,a,q$node,q$e,q$t)
            if(L==0)stop("Target coincides with root")
            z<-p$cells;z$member<-FALSE;z$relative_to_target<-z$pseudotime<-NA_real_
            if(is.finite(L)){
                d<-vapply(seq_along(ix),function(i)gt_length_to(g,b,node[i],e[i],cnd$fraction[i]),numeric(1))
                ok<-ix[abs(pt[ix]+d-L)<=max(g$tol,L*1e-12)]
                z$member[ok]<-TRUE;z$pseudotime[ok]<-pt[ok]
                z$relative_to_target[ok]<-pt[ok]/L
                z$status[base&!z$member]<-"off_path"
            } else z$status[base]<-"target_unreachable"
            paths[[name]]<-z
        }
    }
    p$cells$n_paths<-rowSums(do.call(cbind,lapply(paths,function(q)q$member)))
    x$root<-root;x$targets<-targets;x$paths<-paths;x$projection<-p
    cycle<-igraph::ecount(g$g)>igraph::vcount(g$g)-igraph::components(g$g)$no
    x$topology<-if(cycle)"cyclic: distance does not specify unique ordering" else "forest"
    fg_log(x,"GraphTime",list(root=root,targets=targets,max_residual=max_residual,
        topology=x$topology,rule="unique nearest projection on any shortest route"))
}

#' Inspect the specified root and actual nearest sampled cells
#' @param x A projected trajectory.
#' @param time_col Optional metadata column of measured times.
#' @param state_col Optional metadata column for source labels.
#' @return Root position, native root, nearest cells and observed time table.
#' @export
root_diagnostics<-function(x,time_col=NULL,state_col=NULL){
    fg_check(x);if(is.null(x$projection))stop("Specify a root by projecting first")
    d<-as.data.frame(SummarizedExperiment::colData(x$sce))
    if(!all(c(time_col,state_col)%in%names(d))) stop("Missing diagnostic metadata")
    g<-x$graph;a<-gt_location(g,x$root)
    pos<-if(!is.na(a$node))g$nodes[a$node,] else g$nodes[g$u[a$e],]+g$dif[a$e,]*a$t
    delta<-sqrt(rowSums(sweep(x$embedding,2,pos)^2))
    cl<-x$projection$cells;cl$root_distance_in_embedding<-unname(delta)
    if(!is.null(state_col))cl$state<-d[[state_col]] else cl$state<-x$state
    if(!is.null(time_col))cl$observed_time<-d[[time_col]]
    hit<-delta<=min(delta)+g$tol
    list(root=x$root,native_root=x$native_root,location=pos,nearest=cl[hit,,drop=FALSE],
         projected_at_root=cl[is.finite(cl$arc_length)&cl$arc_length<=g$tol,,drop=FALSE],
         native_root_cells=cl[cl$cell %in% x$native_root,,drop=FALSE],
         time_distribution=if(is.null(time_col))NULL else table(d[[time_col]],useNA="ifany"),
         by_state=if(is.null(time_col)||is.null(cl$state))NULL else table(cl$state,cl$observed_time,useNA="ifany"))
}

#' Display a path on two coordinates of the fitted representation
#' @param x Projected trajectory.
#' @param path Path name.
#' @param dims Two coordinate indices. Projection uses all dimensions.
#' @return Invisibly, the path table. Color indicates increasing arc length.
#' @export
plot_paths<-function(x,path=names(x$paths)[1],dims=c(1L,2L)){
    fg_check(x)
    p<-x$paths[[path]];g<-x$graph
    if(is.null(p)||!identical(p$cell,x$cell_id)||length(dims)!=2L||
       anyDuplicated(dims)||!all(dims%in%seq_len(ncol(x$embedding))))stop("Invalid path or coordinates")
    xy<-x$embedding[,dims,drop=FALSE];y<-g$nodes[,dims,drop=FALSE]
    graphics::plot(rbind(xy,y),type="n",asp=1,xlab=paste("Coordinate",dims[1]),
        ylab=paste("Coordinate",dims[2]),main=path,sub="Blue to orange: increasing distance. Gray: outside the reported path.")
    color<-rep("#C8CDD2",nrow(xy))
    v<-p$pseudotime[p$member]
    if(length(v))color[p$member]<-grDevices::colorRampPalette(c("#265887","#278471","#E38C26"))(101)[
        1L+floor(100*v/max(v,1e-100))]
    graphics::points(xy,col=color,pch=16,cex=.55)
    graphics::segments(y[g$u,1],y[g$u,2],y[g$v,1],y[g$v,2])
    graphics::points(y,pch=21,bg="white")
    graphics::text(y,labels=rownames(y),pos=3,cex=.8)
    invisible(p)
}
