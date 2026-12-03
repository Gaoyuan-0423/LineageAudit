require_m2 <- function(cds) {
    if (!requireNamespace("monocle", quietly = TRUE))
        stop("Install the optional Bioconductor package monocle for Monocle2.", call. = FALSE)
    if (!missing(cds) && !methods::is(cds, "CellDataSet"))
        stop("Expected a native Monocle2 CellDataSet.", call. = FALSE)
    invisible(TRUE)
}

require_spline <- function() {
    spline <- get0("sm.ns", envir = .GlobalEnv, mode = "function", inherits = TRUE)
    if (is.null(spline) || !identical(spline, VGAM::sm.ns))
        stop("Attach monocle with library(monocle) and ensure VGAM::sm.ns is not masked.",
             call. = FALSE)
    invisible(TRUE)
}

trajectory_ids <- function(x, label) {
    if (!is.character(x) || !length(x) || anyNA(x) ||
        any(!nzchar(x)) || anyDuplicated(x))
        stop(label, " must contain unique nonempty character IDs.", call. = FALSE)
    x
}

trajectory_subset <- function(cds, genes) {
    ids <- trajectory_ids(rownames(cds), "Genes")
    trajectory_ids(colnames(cds), "Cells")
    if (is.null(genes)) return(cds)
    trajectory_ids(genes, "genes")
    if (!all(genes %in% ids)) stop("Unknown gene ID in genes.", call. = FALSE)
    cds[genes, , drop = FALSE]
}

aligned_field <- function(x, ids, label) {
    if (is.null(x) || !length(x)) return(NULL)
    if (length(x) != length(ids) || !is.null(dim(x)) ||
        (!is.null(names(x)) && !identical(names(x), ids)))
        stop(label, " is not aligned with the cell IDs.", call. = FALSE)
    stats::setNames(x, ids)
}

#' Read native trajectory data without inferring missing cell labels
#'
#' Monocle2 reducedDimS is transposed into cells by dimensions. The returned
#' graph is the native tree or UMAP principal graph. Its vertices need not
#' correspond to cells. It cannot be supplied to [fast_graph_test()].
#' Monocle3 trajectories use the UMAP reduction. Missing fields are NULL.
#' @param cds A native Monocle2 CellDataSet or Monocle3 cell_data_set.
#' @return A list with native expression, gene and cell identifiers and metadata,
#'   size factors, pseudotime, state, branch, partition, coordinates, graph,
#'   root and software version. Expression units are unspecified unless
#'   explicitly declared at import. Root retains its native representation.
#' @export
as_fast_trajectory <- function(cds) {
    if (methods::is(cds, "CellDataSet")) {
        require_m2(cds)
        source <- "monocle2"
        pkg <- "monocle"
        x <- Biobase::exprs(cds)
        cells <- Biobase::pData(cds)
        genes <- Biobase::fData(cds)
        reduction <- cds@dim_reduce_type
        coords <- monocle::reducedDimS(cds)
        coords <- if (length(coords)) t(coords) else NULL
        graph <- monocle::minSpanningTree(cds)
        if (!length(unclass(graph)) || !inherits(graph, "igraph")) graph <- NULL
        aux <- if (length(reduction) == 1L && !is.na(reduction) && nzchar(reduction))
            cds@auxOrderingData[[reduction]]
        root <- aux[["root_cell"]]
        pt <- cells[["Pseudotime"]]
        state <- cells[["State"]]
        partition <- NULL
        assay <- "exprs"
    } else if (methods::is(cds, "cell_data_set")) {
        source <- pkg <- "monocle3"
        x <- SingleCellExperiment::counts(cds)
        cells <- as.data.frame(SummarizedExperiment::colData(cds))
        genes <- as.data.frame(SummarizedExperiment::rowData(cds))
        reduction <- "UMAP"
        coords <- if (reduction %in% SingleCellExperiment::reducedDimNames(cds))
            SingleCellExperiment::reducedDim(cds, reduction, withDimnames = FALSE)
        graph <- monocle3::principal_graph(cds)[[reduction]]
        aux <- cds@principal_graph_aux[[reduction]]
        root <- aux[["root_pr_nodes"]]
        pt <- aux[["pseudotime"]]
        partition <- cds@clusters[[reduction]][["partitions"]]
        state <- NULL
        assay <- "counts"
    } else stop("Expected a Monocle2 or Monocle3 object.", call. = FALSE)
    g <- trajectory_ids(rownames(x), "Genes")
    id <- trajectory_ids(colnames(x), "Cells")
    if (!identical(rownames(cells), id) || !identical(rownames(genes), g))
        stop("Trajectory metadata and expression IDs differ.", call. = FALSE)
    if (!is.null(coords)) {
        if (nrow(coords) != length(id) ||
            (!is.null(rownames(coords)) && !identical(rownames(coords), id)))
            stop("Trajectory coordinates and expression IDs differ.", call. = FALSE)
        rownames(coords) <- id
    }
    scale <- attr(cds, "FastGraph_expression_scale", exact = TRUE)
    if (is.null(scale)) scale <- attr(cds, "expression_units", exact = TRUE)
    list(source = source, version = as.character(utils::packageVersion(pkg)),
         gene_id = g, cell_id = id, expression = x, assay = assay,
         expression_scale = if (is.null(scale)) "unspecified" else scale,
         size_factors = aligned_field(cells[["Size_Factor"]], id, "Size factors"),
         pseudotime = aligned_field(pt, id, "Pseudotime"),
         state = aligned_field(state, id, "State"),
         branch = aligned_field(cells[["Branch"]], id, "Branch"),
         partition = aligned_field(partition, id, "Partition"),
         coordinates = coords, reduction = reduction, graph = graph, root = root,
         cell_metadata = cells, gene_metadata = genes)
}

native_args <- function(cds, engine, backend, full_formula, reduced_formula,
                        relative_expr, cores) {
    require_m2(cds)
    if (!identical(engine, "monocle2") || !identical(backend, "native"))
        stop("Only the native Monocle2 model backend is available.", call. = FALSE)
    for (f in list(full_formula, reduced_formula))
        if (!is.character(f) || length(f) != 1L || is.na(f) ||
            !startsWith(trimws(f), "~"))
            stop("Supply one-sided model formula strings.", call. = FALSE)
    if (any(grepl("sm.ns", c(full_formula, reduced_formula), fixed = TRUE)))
        require_spline()
    if (!identical(relative_expr, TRUE) && !identical(relative_expr, FALSE))
        stop("relative_expr must be TRUE or FALSE.", call. = FALSE)
    if (any(c("status", "family", "pval", "qval", "Row.names") %in% names(Biobase::fData(cds))))
        stop("Gene metadata collide with native test columns.", call. = FALSE)
    list(fullModelFormulaStr = full_formula, reducedModelFormulaStr = reduced_formula,
         relative_expr = relative_expr, cores = validate_cores(cores))
}

native_result <- function(x, genes, backend) {
    if (!identical(rownames(x), genes))
        stop("Native results have unexpected gene IDs or order.", call. = FALSE)
    attr(x, "backend") <- backend
    x
}

#' Test gene expression with native Monocle2 models
#'
#' The supplied gene set defines the native multiple-testing family. Both
#' functions return the native status, family, pval, qval and feature data.
#' Attach monocle with library(monocle) before using sm.ns.
#' Errors from incompatible upstream libraries are propagated.
#' @param cds Native Monocle2 CellDataSet.
#' @param engine Must be "monocle2".
#' @param full_formula,reduced_formula One-sided model strings passed unchanged
#'   to Monocle2. BEAM requires Branch in the full model.
#' @param relative_expr Use native relative expression handling.
#' @param genes Unique gene IDs in requested order. NULL selects all genes.
#' @param cores Positive worker count. Use one on Windows.
#' @param backend Must be "native".
#' @param branch_point Index of a native branch point. Omit when selecting states.
#' @param branch_states Optional pair of terminal State values.
#' @param branch_labels Optional distinct labels for the two paths.
#' @param progenitor_method "sequential_split" alternates ancestors in
#'   pseudotime order and duplicates the earliest cell. "duplicate" includes
#'   every ancestor on both paths.
#' @param stretch Pass native branch pseudotime stretching through unchanged.
#' @return The native data frame with a backend attribute identifying the function.
#' @export
trajectory_gene_test <- function(cds, engine = "monocle2",
                                 full_formula = "~sm.ns(Pseudotime, df=3)",
                                 reduced_formula = "~1", relative_expr = TRUE,
                                 genes = NULL, cores = 1L, backend = "native") {
    args <- native_args(cds, engine, backend, full_formula, reduced_formula, relative_expr, cores)
    x <- trajectory_subset(cds, genes)
    result <- do.call(monocle::differentialGeneTest, c(list(cds = x), args))
    native_result(result, rownames(x), "monocle::differentialGeneTest")
}

#' @rdname trajectory_gene_test
#' @export
trajectory_branch_test <- function(cds, branch_point = 1L, engine = "monocle2",
                                   backend = "native", cores = 1L, genes = NULL,
                                   branch_states = NULL, branch_labels = NULL,
                                   full_formula = "~sm.ns(Pseudotime, df = 3)*Branch",
                                   reduced_formula = "~sm.ns(Pseudotime, df = 3)",
                                   relative_expr = TRUE, progenitor_method = "sequential_split",
                                   stretch = TRUE) {
    args <- native_args(cds, engine, backend, full_formula, reduced_formula, relative_expr, cores)
    if (!"Branch" %in% all.vars(stats::as.formula(full_formula)))
        stop("The BEAM full model must contain Branch.", call. = FALSE)
    if (!identical(stretch, TRUE) && !identical(stretch, FALSE))
        stop("stretch must be TRUE or FALSE.", call. = FALSE)
    if (!identical(progenitor_method, "sequential_split") &&
        !identical(progenitor_method, "duplicate"))
        stop("Unknown progenitor_method.", call. = FALSE)
    pd <- Biobase::pData(cds)
    if (is.null(pd[["State"]]) || anyNA(pd$State) ||
        is.null(pd[["Pseudotime"]]) || any(!is.finite(pd$Pseudotime)))
        stop("BEAM requires State and finite Pseudotime.", call. = FALSE)
    if (!is.null(branch_states)) {
        if (!missing(branch_point) && !is.null(branch_point))
            stop("Select branch_states or branch_point.", call. = FALSE)
        if (length(branch_states) != 2L || anyDuplicated(branch_states) ||
            !all(branch_states %in% pd$State))
            stop("Select two distinct terminal states.", call. = FALSE)
        branch_point <- NULL
    } else {
        branch_point <- positive_integer(branch_point, "branch_point")
        if (!length(cds@dim_reduce_type) ||
            branch_point > length(cds@auxOrderingData[[cds@dim_reduce_type]]$branch_points))
            stop("No such native branch point.", call. = FALSE)
    }
    if (!is.null(branch_labels) && length(trajectory_ids(branch_labels, "branch_labels")) != 2L)
        stop("Supply two branch labels.", call. = FALSE)
    x <- trajectory_subset(cds, genes)
    args <- c(list(cds = x, branch_point = branch_point, branch_states = branch_states,
                   branch_labels = branch_labels, progenitor_method = progenitor_method,
                   stretch = stretch), args)
    native_result(do.call(monocle::BEAM, args), rownames(x), "monocle::BEAM")
}

#' Import explicitly identified raw RNA counts from Seurat v5
#'
#' All counts and counts.* layers in the selected assay are used. They must
#' have identical feature sets and partition all object cells without overlap.
#' Feature IDs and cell IDs are matched before merging. Missing panels are
#' rejected because missing features cannot safely be interpreted as zero.
#' The assay's feature order and the object's cell order are retained.
#' @param object A Seurat object accessible with SeuratObject 5 or later.
#' @param engine "monocle2" or "monocle3".
#' @param assay RNA assay name.
#' @param raw_counts Must be explicitly TRUE to confirm that the layers
#'   contain untransformed counts. Integer checks cannot establish provenance.
#' @return A native CDS with sparse counts, feature and cell metadata. No
#'   embeddings, states or trajectories are inferred. Monocle2 uses the
#'   negative binomial size family. Estimate its size factors and dispersions
#'   before analysis. Monocle3 estimates size factors in its constructor.
#' @export
trajectory_from_seurat <- function(object, engine = c("monocle3", "monocle2"),
                                   assay = "RNA", raw_counts = FALSE) {
    engine <- match.arg(engine)
    if (!identical(raw_counts, TRUE))
        stop("Confirm untransformed count provenance with raw_counts = TRUE.", call. = FALSE)
    if (!requireNamespace("SeuratObject", quietly = TRUE) ||
        utils::packageVersion("SeuratObject") < "5.0.0" || !inherits(object, "Seurat"))
        stop("Expected a Seurat object and SeuratObject >= 5.", call. = FALSE)
    if (engine == "monocle2") require_m2()
    s <- collect_seurat(object, assay)
    x <- s$x; pd <- s$pd; fd <- s$fd; g <- rownames(x)
    if (any(c("Size_Factor", "Pseudotime", "State", "Branch") %in% names(pd)))
        stop("Rename reserved Monocle cell metadata columns before import.", call. = FALSE)
    if (!"gene_short_name" %in% names(fd)) fd$gene_short_name <- g
    cds <- if (engine == "monocle2")
        monocle::newCellDataSet(x, phenoData = Biobase::AnnotatedDataFrame(pd),
                                featureData = Biobase::AnnotatedDataFrame(fd),
                                expressionFamily = VGAM::negbinomial.size())
    else monocle3::new_cell_data_set(x, cell_metadata = pd, gene_metadata = fd)
    attr(cds, "FastGraph_expression_scale") <- "user_declared_raw_counts"
    cds
}

collect_seurat <- function(object, assay) {
    a <- object[[assay]]
    layers <- grep("^counts($|[.])", SeuratObject::Layers(a, search = NA), value = TRUE)
    if (!length(layers)) stop("No counts layers found.", call. = FALSE)
    ids <- trajectory_ids(colnames(object), "Cells")
    g <- trajectory_ids(rownames(a), "Features")
    mats <- lapply(layers, function(name) {
        x <- SeuratObject::LayerData(a, layer = name)
        trajectory_ids(colnames(x), "Layer cells")
        if (!setequal(trajectory_ids(rownames(x), "Layer features"), g))
            stop("Inconsistent counts layer feature sets.", call. = FALSE)
        if (!methods::is(x, "dgCMatrix") && !is.matrix(x))
            stop("Only dgCMatrix and in-memory matrix layers are supported.", call. = FALSE)
        x <- methods::as(x, "dgCMatrix")
        methods::validObject(x)
        if (any(!is.finite(x@x)) || any(x@x < 0) || any(x@x != floor(x@x)))
            stop("Counts must be finite nonnegative integers.", call. = FALSE)
        if (!identical(rownames(x), g)) x <- x[g, , drop = FALSE]
        x
    })
    used <- unlist(lapply(mats, colnames), use.names = FALSE)
    if (anyDuplicated(used) || !setequal(used, ids))
        stop("Counts layers must cover every cell exactly once.", call. = FALSE)
    x <- if (length(mats) == 1L) mats[[1L]] else do.call(cbind, mats)
    if (!identical(colnames(x), ids)) x <- x[, ids, drop = FALSE]
    pd <- object[[]]
    fd <- a[[]]
    if (!identical(rownames(pd), ids) || !identical(rownames(fd), g))
        stop("Seurat metadata IDs differ from the assay.", call. = FALSE)
    list(x=x, pd=pd, fd=fd, layers=layers)
}
