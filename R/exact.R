#' Inclusive conditional upper tail of Moran's I on a fixed graph
#'
#' Optional research bridge to Python 3.9+ (standard library). Permutes the
#' observed value multiset over all nodes, including isolates. Already
#' transformed exceptional values are relative to a common zero background.
#' Binary64 inputs are transported as hex floats, then treated as rationals.
#' No normal approximation, size normalization or automatic BH adjustment.
#' @param x Named finite numeric vector, at most two nonzero entries.
#' @param edges Data frame with from, to (cell IDs) and nonnegative weight.
#'   Directed arcs are additive and self loops are allowed.
#' @param exchangeable Explicit confirmation of exchangeability on this graph.
#' @param python Trusted path to the Python 3 interpreter.
#' @return Status, integer rank counts as strings and numeric upper-tail p value.
#'   Constant or degenerate cases give a conservative value of one.
#' @export
conditional_exact<-function(x,edges,exchangeable=FALSE,python=Sys.which("python3")){
    if(!isTRUE(exchangeable))stop("Explicitly confirm fixed graph and exchangeable positions")
    if(!is.numeric(x)||!is.null(dim(x))||length(x)<2||any(!is.finite(x)))stop("Invalid vector")
    ids<-trajectory_ids(names(x),"nodes")
    ix<-which(x!=0)
    if(length(ix)>2L)stop("Exact tails only support one or two detections")
    if(!is.data.frame(edges)||anyDuplicated(names(edges))||
       !all(c("from","to","weight")%in%names(edges)))stop("Expected directed edge table")
    i<-match(edges$from,ids);j<-match(edges$to,ids);w<-edges$weight
    if(anyNA(i)||anyNA(j)||!is.numeric(w)||!is.null(dim(w))||
       any(!is.finite(w)|w<0)||!any(w>0))stop("Invalid edge")
    if(length(python)!=1L||!nzchar(python)) stop("Install Python 3.9+")
    driver<-system.file("python","driver.py",package="LineageAudit",mustWork=TRUE)
    f<-tempfile();on.exit(unlink(f))
    hex<-function(v)chartr(",",".",sprintf("%a",as.double(v)))
    writeLines(c(paste(length(x),length(ix)),if(length(ix))paste(ix-1L,hex(x[ix])),
                 paste(i-1L,j-1L,hex(w))),f)
    a<-system2(python,c("-I","-B",shQuote(driver),shQuote(f)),stdout=TRUE)
    if(!is.null(attr(a,"status"))||length(a)!=1L)stop("Exact backend failed")
    z<-strsplit(a,"\t",fixed=TRUE)[[1]]
    if(length(z)!=3L||!all(grepl("^[0-9]+$",z[1:2])))stop("Malformed backend output")
    list(numerator=z[1],denominator=z[2],status=z[3],
         p_value=as.numeric(z[1])/as.numeric(z[2]),backend="conditional_exact_python")
}
