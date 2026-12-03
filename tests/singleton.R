if (!requireNamespace("monocle3", quietly = TRUE) ||
    !requireNamespace("spdep", quietly = TRUE) ||
    utils::packageVersion("monocle3") != "1.4.27" ||
    utils::packageVersion("spdep") != "1.4-2") {
    message("SKIP optional graph regressions requiring monocle3 1.4.27 and spdep 1.4-2")
} else {
# Test the installed scalar fallback on an asymmetric graph of 31,021 cells.
suppressPackageStartupMessages(library(monocle3))
suppressPackageStartupMessages(library(LineageAudit))
fg <- asNamespace("LineageAudit")
m <- asNamespace("monocle3")
n <- 31021L
ids <- paste0("c",seq_len(n))
nm <- c("one_A","one_B","one_with_zeros","two","all_zero","control","one_extreme","weak_second")
cells <- seq_len(n)
# one_with_zeros is one real value, one stored +0, one stored -0.
x <- Matrix::sparseMatrix(i=c(1,2,3,3,3,4,4,5,rep(6,n),7,8,8),
     j=c(1800,7839,12100,12704,12,5,51,11,cells,27,1800,1801),
     x=c(1,4,3,0,-0,2,5,0,2+(cells%%7),1e100,1,1e-7),
     dims=c(length(nm),n),dimnames=list(nm,ids))
stopifnot(inherits(x,"dgCMatrix"),sum(x@x==0)==3L)
cds <- monocle3::new_cell_data_set(x,gene_metadata=data.frame(gene_short_name=nm,row.names=nm))
sf <- rep(c(.7,1.1,2.0,1.8),length.out=n)
SummarizedExperiment::colData(cds)$Size_Factor <- sf
nb <- lapply(cells,function(i) sort(as.integer(1L+(c(i,i+if(i%%6L==0L) 6L else 1L)%%n))))
class(nb) <- "nb"; attr(nb,"region.id") <- ids
lw <- spdep::nb2listw(nb,zero.policy=TRUE)
wc <- spdep::spweights.constants(lw,adjust.n=TRUE,zero.policy=TRUE)
clear_fast_graph_cache()
reference <- function(family,alt) {
    y <- lapply(seq_len(nrow(x)),function(i) {
        v <- as.numeric(x[i,])
        if(family=="quasipoisson")v<-log10(v/sf+.1)
        fit <- tryCatch(suppressWarnings(m$my.moran.test(v,lw,wc,alternative=alt)),error=identity)
        if(inherits(fit,"error"))return(list(status="FAIL",I=NA_real_,Z=NA_real_,P=NA_real_))
        list(status="OK",I=unname(fit$estimate[[1L]]),Z=unname(fit$statistic[[1L]]),P=unname(fit$p.value))
    })
    y <- do.call(rbind,lapply(y,as.data.frame))
    rownames(y) <- nm
    y$q <- 1
    ok <- y$status=="OK";y$q[ok] <- p.adjust(y$P[ok],"BH")
    y
}
category <- function(x) ifelse(is.nan(x),"NaN",ifelse(is.na(x),"NA",ifelse(is.finite(x),"finite",as.character(x))))
counter <- 0L
for(family in c("quasipoisson","uninormal")) for(alt in c("greater","less","two.sided")){
    counter <- counter+1L
    a <- reference(family,alt)
    b <- fast_graph_test_listw(cds,lw,expression_family=family,alternative=alt)
    dg <- fast_graph_diagnostics()
    stopifnot(identical(rownames(a),rownames(b)),identical(a$status,b$status),
              identical(dg$native_constants_reused,counter!=1L))
    why <- setNames(dg$fallback$reason,dg$fallback$gene_id)
    sg <- c("one_A","one_B","one_with_zeros")
    stopifnot(all(why[sg]=="singleton_expression"),!"two" %in% names(why),
              identical(unname(why["all_zero"]),"near_constant"),!"control" %in% names(why))
    if(family=="uninormal")stopifnot(why["one_extreme"] %in% c("extreme_moment","nonfinite_K"))
    stopifnot(why["weak_second"]=="concentrated_expression")
    sg <- c(sg, "weak_second")
    for(k in c(I="morans_I",Z="morans_test_statistic",P="p_value",q="q_value")){
        refkey <- unname(c(morans_I="I",morans_test_statistic="Z",p_value="P",q_value="q")[[k]])
        u <- a[[refkey]];v <- b[[k]]
        stopifnot(identical(category(u),category(v)))
        if(k!="q_value")stopifnot(identical(u[match(sg,nm)],v[match(sg,nm)]))
        fin <- is.finite(u); stopifnot(all(abs(u[fin]-v[fin])<=if(k %in% c("p_value","q_value"))1e-8 else 1e-6))
    }
    stopifnot(identical(which(is.finite(a$q)&a$q<.05),which(is.finite(b$q_value)&b$q_value<.05)))
}
}
