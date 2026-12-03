library(LineageAudit)
fail<-function(z)inherits(try(z,silent=TRUE),"try-error")
id<-paste0("c",1:20)
m<-rbind(up=1:20,down=20:1);colnames(m)<-id
md<-data.frame(day=20:1,row.names=rev(id))
x<-fg_trajectory(m,"counts",cells=md,genes=data.frame(z=2:1,row.names=rev(rownames(m))))
stopifnot(identical(x$sce$day,1:20),identical(SummarizedExperiment::rowData(x$sce)$z,1:2),
 identical(fg_trajectory(x$sce,"counts")$gene_id,rownames(m)),fail(fg_trajectory(m[,c(1,1)],"counts")),
 fail(fg_trajectory(m[c(1,1),],"counts")),fail(fg_trajectory(m,cells=md[-1,,drop=FALSE])),
 fail(fg_trajectory(m,"counts",size_factors=rep(1,20))))
f<-ordering_features(x);a<-learn_trajectory(x,"mst",genes=f,n_clusters=4)
stopifnot(length(a$graph$len)==3)
y<-rbind(A=c(1,0),B=c(20,0),C=c(40,0))
xy<-cbind(1:20,0);rownames(xy)<-id
a<-set_trajectory_graph(x,y,rbind(c("A","B")),xy[20:1,])
b<-project_trajectory(a,"A",c(ok="B",none="C"))
stopifnot(all(b$paths$ok$member),!any(b$paths$none$member),all(abs(b$paths$ok$pseudotime-(0:19))<1e-10),
 root_diagnostics(b,"day")$nearest$observed_time==1)
d<-fit_dynamics(b,"ok",genes=f)
stopifnot(all(d$tests$status=="OK"),nrow(dynamics_modules(d,k=1,x=b)$modules)==2)
if(nzchar(Sys.which("python3")) && system2("python3",c("-I","-c",shQuote("import math; assert hasattr(math,'lcm')")),stderr=FALSE)==0){
 z<-c(a=1,b=0,c=0,d=0);e<-data.frame(from=c("a","b"),to=c("b","c"),weight=c(.1,.2))
 stopifnot(fail(conditional_exact(z,e)),fail(conditional_exact(z+1,e,TRUE)),
          conditional_exact(z,e,TRUE)$numerator=="2")
 z[2]<- -1
 stopifnot(conditional_exact(z,e,TRUE)$denominator=="12")
}
