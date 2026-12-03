library(LineageAudit)
loadNamespace("Matrix")
fails <- function(x) inherits(try(force(x), silent = TRUE), "try-error")
set.seed(42)
id <- paste0("cell", 1:24)
g <- paste0("g", 1:5)
x <- methods::as(matrix(as.double(rpois(120, 6)), nrow = 5,
                         dimnames = list(g, id)), "dgCMatrix")
fd <- data.frame(gene_short_name = g, row.names = g)
pd <- data.frame(condition = rep(c("A", "B"), 12), row.names = id)
if (requireNamespace("monocle3", quietly = TRUE)) {
suppressPackageStartupMessages(library(monocle3))
z <- monocle3::new_cell_data_set(x, cell_metadata = pd, gene_metadata = fd)
a <- as_fast_trajectory(z)
stopifnot(identical(a$cell_id, id), identical(a$gene_id, g),
          is.null(a$state), is.null(a$pseudotime), is.null(a$graph),
          identical(a$expression_scale, "unspecified"),
          fails(as_fast_trajectory(x)), fails(trajectory_gene_test(z)))
if (requireNamespace("SeuratObject", quietly = TRUE) &&
    utils::packageVersion("SeuratObject") >= "5.0.0") {
    so <- SeuratObject::CreateSeuratObject(
        counts = SeuratObject::CreateAssay5Object(x), meta.data = pd)
    so[["RNA"]] <- split(so[["RNA"]], f = so$condition)
    zz <- trajectory_from_seurat(so, raw_counts = TRUE)
    stopifnot(fails(trajectory_from_seurat(so)),
              identical(as_fast_trajectory(zz)$expression, x),
              identical(as_fast_trajectory(zz)$expression_scale, "user_declared_raw_counts"))
}
}
if (requireNamespace("monocle", quietly = TRUE)) {
    pd$Pseudotime <- seq_along(id)
    z <- monocle::newCellDataSet(x, phenoData = Biobase::AnnotatedDataFrame(pd),
                                 featureData = Biobase::AnnotatedDataFrame(fd),
                                 expressionFamily = VGAM::negbinomial.size())
    if (!exists("sm.ns", mode = "function"))
        stopifnot(fails(trajectory_gene_test(z)))
    suppressPackageStartupMessages(library(monocle))
    g <- rev(g)
    z <- estimateSizeFactors(z)
    m2_supported <- requireNamespace("pheatmap", quietly = TRUE) &&
        identical(as.character(utils::packageVersion("monocle")), "2.38.0") &&
        identical(as.character(utils::packageVersion("pheatmap")), "1.0.13")
    if (m2_supported) {
        h <- plot_trajectory_heatmap(z, genes = g, num_clusters = 2, draw = FALSE)
        stopifnot(setequal(h$modules$gene_id, g), identical(dim(h$heatmap_matrix), c(5L, 100L)),
                  fails(plot_trajectory_heatmap(z, genes = g, draw = FALSE, fake_option = 1)))
    } else {
        err <- tryCatch(
            plot_trajectory_heatmap(z, genes = g, num_clusters = 2, draw = FALSE),
            error = identity
        )
        stopifnot(
            inherits(err, "error"),
            grepl("Heatmap extraction requires monocle 2\\.38\\.0 and pheatmap 1\\.0\\.13",
                  conditionMessage(err))
        )
        message("NOTE: Verified documented incompatibility error for monocle ",
                as.character(utils::packageVersion("monocle")),
                if (requireNamespace("pheatmap", quietly = TRUE))
                    paste0(" / pheatmap ", as.character(utils::packageVersion("pheatmap")))
                else " (pheatmap absent)",
                "; continuing non-heatmap Monocle2 adapter tests.")
    }
    fit <- trajectory_gene_test(z, genes = g)
    stopifnot(identical(attr(fit, "backend"), "monocle::differentialGeneTest"))
    attr(fit, "backend") <- NULL
    stopifnot(identical(fit, monocle::differentialGeneTest(z[g, ])),
              any(fit$status == "OK"),
              identical(unname(as_fast_trajectory(z)$pseudotime), pd$Pseudotime),
              is.null(as_fast_trajectory(z)$partition),
              fails(trajectory_gene_test(z, backend = "fast")),
              fails(trajectory_gene_test(z, genes = c("g1", "g1"))),
              fails(trajectory_branch_test(z)))
}
