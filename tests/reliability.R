library(LineageAudit)
stopifnot(requireNamespace("Matrix",quietly=TRUE))
reject <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
x <- c(a=1,b=1,c=7,d=4,e=4,f=0)
st <- list(early=list(reference=c("a","b"),core="a",boundary=c("b","c")),
           late=list(reference=c("d","e"),core="d",boundary=c("e","f")))
f <- c(0,.1,.5,1)
s <- member_sensitivity(x,st,c(late=1,early=-1),f)
stopifnot(identical(s$effects$lower,c(3,3,-2,-2)),all(s$effects$upper==3),
          s$limits$supremum==.5,!s$limits$inclusive,
          reject(member_sensitivity(x[c(1,1,3:6)],st,c(-1,1))),
          reject(member_sensitivity(x,st,c(-1,1),-.1)))
y <- rbind(gene=x,flat=x*0,nan=x*NA)
z <- member_sensitivity(y,st,c(-1,1),f)
stopifnot(identical(z$limits$direction,c("up","undecided","unevaluable")),
          identical(member_sensitivity(methods::as(y,"dgCMatrix"),st,c(-1,1),f)$effects,z$effects))
b <- lapply(st,function(a)c(a,list(min=1,max=1)))
v <- member_effect(x,b,c(-1,1))
stopifnot(v$reference==3,v$lower==-2,v$upper==3,v$exact)
b$late$boundary <- c("e","c","f")
stopifnot(reject(member_effect(x,b,c(-1,1))),
          member_effect(x,b,c(-1,1),joint="enumerate")$exact,
          !member_effect(x,b,c(-1,1),joint="outer")$exact,
          reject(member_effect(x,b,c(-1,1),joint="enumerate",total=3)))
u <- data.frame(cell=letters[1:6],member=c(TRUE,TRUE,TRUE,TRUE,FALSE,NA),pseudotime=1:6)
v <- u;v$member[c(4,5,6)]<-c(FALSE,TRUE,TRUE)
P <- list(global=u,local=v[6:1,])
Q <- list(global=c(gene=.001,flat=NA),local=c(flat=NA,gene=.5))
T <- list(global="a",local="b")
V <- matrix(0,2,2,dimnames=list(c("gene","flat"),c("early","late")))
D <- list(global=V,local=V[2:1,])
cmp <- compare_paths(P,predictions=D,q_values=Q,trunks=T,grid_label="shared stages")
e <- cmp$summary[2,]
stopifnot(e$entered==1,e$exited==1,e$common==3,e$jaccard==.6,
          e$n_unknown==1,e$spearman==1,e$trunk_jaccard==0,e$dynamic_jaccard==0,
          reject(compare_paths(P,predictions=D)),
          reject(compare_paths(P,trunks=list(global="e",local="a"))))
a <- trajectory_audit(cmp,z,cmp)
stopifnot(all(a$paths$status==c("ordering_sensitive","root_sensitive","membership_sensitive")),
          all(a$genes$status[a$genes$gene=="gene"]==a$paths$status),
          is.na(compare_paths(P,q_values=list(global=c(gene=.01),local=c(other=.2)))$summary$dynamic_jaccard[2]))
protected <- st
protected$late$core <- st$late$reference
protected$late$boundary <- "f"
no_perturbation <- member_sensitivity(x,protected,c(0,1),fractions=1)
stopifnot(all(trajectory_audit(membership=no_perturbation)$paths$status=="insufficient_evidence"))
