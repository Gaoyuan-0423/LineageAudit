# LineageAudit

LineageAudit is an R package for comparing how single-cell trajectory choices affect path membership and gene expression trends. Version 0.5.1 is a research release candidate. The package includes continuous projection onto a fixed graph, membership sensitivity bounds and a sparse Moran's I implementation for Monocle3 cell graphs.

## Installation

Run the following commands in R in your project library. Building from source requires a C++ toolchain. SingleCellExperiment and SummarizedExperiment are Bioconductor dependencies.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("Gaoyuan-0423/LineageAudit", update = FALSE, ask = FALSE,
                     build_vignettes = TRUE)
library(LineageAudit)
vignette("seurat-workflow", package = "LineageAudit")
```

For the vignette build, install knitr and rmarkdown and make Pandoc available. The [Seurat v5 tutorial](vignettes/seurat-workflow.Rmd) can also be read directly in the repository.

## A standalone analysis

```r
library(LineageAudit)
m <- rbind(up=1:40, down=40:1)
colnames(m) <- paste0("c",1:40)
md <- data.frame(group=rep(c("A","B","C","D"),each=10), row.names=colnames(m))
x <- fg_trajectory(m,"counts",cells=md)
x <- learn_trajectory(x,"mst",clusters="group")
x <- project_trajectory(x,"A",c(example="D"))
plot_paths(x)
d <- fit_dynamics(x,"example",genes=rownames(m))
d$tests
modules <- dynamics_modules(d,k=2,x=x,draw=TRUE)
modules$peaks
```

For Seurat v5 use fg_trajectory(seurat_object, "counts") and a metadata column with cluster labels. Always verify the representation, roots, residuals and connectivity. An MST imposes connectivity. GraphTime distances are geometric. Branch F tests on log-normalized values are exploratory and ignore trajectory selection and donor dependence. Use member_sensitivity for conditional effect bounds and compare_paths with trajectory_audit for sensitivity rules. See the installed help pages for arguments, scope and assumptions.

For reproducible Monocle3 graph statistics, use the audited Monocle3 1.4.27 and spdep 1.4-2 with `audit_mode = "strict"`. The default `"warn"` mode permits statistical dependency drift with a warning. Numerical parity on other releases requires independent verification. The Python bridge provides conditional exact tails for fixed graphs with one or two detections. Native Monocle2 branch and gene tests require the original objects and a compatible Monocle2 library.

The package declares the MIT license. See [LICENSE](LICENSE) and the [upstream attribution notices](inst/NOTICE).
