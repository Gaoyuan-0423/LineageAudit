library(LineageAudit)
bad <- function(y) inherits(try(y,silent=TRUE),"try-error")
id <- paste0("cell",1:80)
set.seed(181)
z <- matrix(stats::rpois(7*80,4),nrow=7,dimnames=list(paste0("g",1:7),id))
z[7,] <- 0L
x <- fg_trajectory(z,expression_type="counts")
x$size_factors <- stats::setNames(rep(1,80),id)
path <- function(m) data.frame(cell=id,member=m,pseudotime=ifelse(m,seq_along(id),NA_real_))
x$paths <- list(one=path(seq_along(id)<=48),two=path(seq_along(id)>32))
g <- c("g2","g7","g5","g1","g3")
one <- fit_dynamics(x,genes=g)
q <- fit_dynamics(x,paths=c("one","two"),genes=g)
stopifnot(identical(one$tests$gene_id,g),identical(one$tests$status[2],"CONSTANT"),
          is.na(one$tests$p_value[2]),length(q$shared_cells)==16L,validate_dynamics(q,x),
          isTRUE(all.equal(one$tests$q_value,p.adjust(one$tests$p_value,"BH",n=length(g)))))
for(pair in c(FALSE,TRUE)){
    fit <- if(pair)q else one
    cells <- unlist(fit$used_cells,use.names=FALSE)
    y <- log1p(z["g2",cells])
    n <- lengths(fit$used_cells)
    t <- unlist(lapply(n,function(j)seq(0,1,length.out=j)),use.names=FALSE)
    B <- splines::ns(t,knots=c(1/3,2/3),Boundary.knots=c(0,1))
    branch <- rep(names(fit$used_cells),n)
    full <- if(pair)lm(y~B*branch)else lm(y~B)
    small <- if(pair)lm(y~B)else lm(y~1)
    ref <- anova(small,full)[2L,"Pr(>F)"]
    stopifnot(abs(fit$tests$p_value[1]-ref)<1e-10)
}
grDevices::pdf(NULL)
u <- dynamics_modules(q,2,TRUE,x=x,cex=0.7)
v <- dynamics_modules(q,3,TRUE,x=x,colors=c("green","yellow"),labels=FALSE)
grDevices::dev.off()
stopifnot(nrow(u$peaks)==8L,identical(u$dropped_genes,"g7"),
          length(unique(u$modules$module))==2L,length(unique(v$modules$module))==3L,
          identical(u$prediction_hash,v$prediction_hash),bad(dynamics_modules(q,5L)))
subset <- dynamics_modules(q,1,genes=c("g3","g7","g1"))
stopifnot(identical(subset$modules$gene_id,c("g3","g1")),
          identical(subset$dropped_genes,"g7"),
          identical(subset$prediction_hash,u$prediction_hash),
          bad(dynamics_modules(q,1,genes="gX")))
changes <- list(
    function(y){SummarizedExperiment::assay(y$sce)[2,1]<-400;y},
    function(y){y$paths$one$pseudotime[1]<-4;y},
    function(y){y$paths$one$member[1]<-FALSE;y},
    function(y){y$size_factors[1]<-4;y},
    function(y){y$root<-"different";y})
for(change in changes)stopifnot(bad(validate_dynamics(q,change(x))))
settings <- q$settings; settings$df <- 2L
stopifnot(bad(validate_dynamics(q,x,settings)))
q$smooth_expression[1,1] <- 1234
stopifnot(bad(dynamics_modules(q,2)))
single <- fit_dynamics(x,"one",genes="g2",df=1,grid_size=2)
stopifnot(nrow(dynamics_modules(single,1)$modules)==1L)
