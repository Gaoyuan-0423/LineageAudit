# Canonical declarations from the installed, audited release. Re-hash the
# selected R functions at use time to detect in-session patches and traces.
.m2_heatmap_hashes <- c(
    plot_pseudotime_heatmap = "0f13f86ac527799708bc4405307861d8466a97a847d1693c0142019d5e044f38",
    plot_genes_branched_heatmap = "77e64b5fc04f5d8195f6af3111c3ee7bbfebe13fad2aea6e867de2f48505ff25",
    genSmoothCurves = "666b04db82828943f7e695a5fd96907d9ca5f738f227178909e55118e37e8df9",
    fit_model_helper = "90726cd09ddbad9196bc645e836434f29d546950ffeac4a43623d6e36ef63fd4",
    responseMatrix = "46aa1a3932e018c089431fb69a57eb46558289296f14308138868d6eca0e4e0d",
    buildBranchCellDataSet = "fc453f0524753e61701e5b3bb544b5f438ce0368501ec1b2ef49af2ae7ec9bda",
    calculate_NB_dispersion_hint = "e215d5ac29aac08c43824aad08227429a43de784ca91509f00b0c74d8daaaecb",
    vstExprs = "903d7b7e87b768459c676236cd2dcec8125847103c49594b3935d3dab972fc41",
    smartEsApply = "bc77ee5ed6378332eec3780d6aae4ccc17fd92dbd0caf4eee1a6baa41324eff8",
    mcesApply = "f78875a18068e8b79d56d0b4f1f082968c6d91fe74dd5942dcf125228e45d685",
    pheatmap = "06b8894358e374392e54aa6765e7c3ee0b561e6d65944aa311958bdd8c9acf98"
)

check_heatmap_backend <- function(branched) {
    ns <- asNamespace("monocle")
    renderer <- asNamespace("pheatmap")
    if (getNamespaceVersion(ns) != "2.38.0" ||
        getNamespaceVersion(renderer) != "1.0.13") {
        stop("Heatmap extraction requires monocle 2.38.0 and pheatmap 1.0.13.",
             call. = FALSE)
    }
    labels <- c(if (branched) c("plot_genes_branched_heatmap","buildBranchCellDataSet")
                else "plot_pseudotime_heatmap",
                "genSmoothCurves", "fit_model_helper", "responseMatrix",
                "calculate_NB_dispersion_hint", "vstExprs", "smartEsApply",
                "mcesApply", "pheatmap")
    for (label in labels) {
        f <- get0(label, envir = ns, mode = "function", inherits = TRUE)
        provider <- if (label == "pheatmap") renderer else ns
        if (is.function(f) && identical(environment(f), provider)) {
            decl <- as.call(list(as.name("function"), formals(f), body(f), NULL))
            code <- paste(deparse(decl, width.cutoff = 500L), collapse = "\n")
            if (identical(digest::digest(code, algo = "sha256", serialize = FALSE),
                          .m2_heatmap_hashes[[label]])) next
        }
        stop("Unsupported Monocle2 heatmap implementation in ", label,
             ". Restore the audited dependencies before extracting predictions.",
             call. = FALSE)
    }
    invisible(TRUE)
}
