# Restrict ... to exact native arguments. Some upstream functions silently
# ignore unknown arguments through their own ellipses.
plot_options <- function(fun, args, reserved = character()) {
    nm <- names(args)
    allowed <- setdiff(names(formals(fun))[-1L], c("...", reserved))
    if (length(args) && (is.null(nm) || anyDuplicated(nm) || any(!nm %in% allowed))) {
        stop("Use distinct, supported native plot arguments. Available arguments are ",
             paste(allowed, collapse = ", "), ".", call. = FALSE)
    }
    args
}

plot_subset <- function(cds, genes) {
    if (!length(genes)) stop("Specify gene IDs to plot.", call. = FALSE)
    trajectory_subset(cds, genes)
}

#' Plot native Monocle trajectories and gene trends
#'
#' Monocle2 calls plot_cell_trajectory, plot_genes_in_pseudotime or
#' plot_genes_branched_pseudotime. Monocle3 uses plot_cells and its own
#' plot_genes_in_pseudotime, with Monocle3's native model and defaults.
#' Only Monocle2 supports the branch interface. Attach `library(monocle)`
#' before fitting its spline models.
#'
#' @param cds A prepared Monocle2 CellDataSet or Monocle3 cell_data_set.
#' @param color_by An existing column, or a native trajectory field
#'   (Pseudotime, or Partition/cluster for Monocle3). Order cells first
#'   when plotting pseudotime.
#' @param genes Gene IDs, in the requested subset order. For facet order,
#'   also pass the native panel_order matching the displayed gene labels.
#' @param branch_point Native Monocle2 branch point. To select two
#'   branch_states instead, leave branch_point unspecified.
#' @param ... Exact named arguments to the corresponding native function,
#'   such as cell_size or ncol. For gene curves use color_by (Monocle2) or
#'   color_cells_by (Monocle3). The native reducedModelFormulaStr option
#'   is disabled because the underlying branch plot hard-codes that model.
#' @return A native ggplot. Access its data and layer data for export.
#'   Customize colors or fonts with ggplot2 scales and themes, and export
#'   with ggplot2::ggsave().
#' @export
plot_trajectory <- function(cds, color_by = "Pseudotime", ...) {
    if (!is.character(color_by) || length(color_by) != 1L || is.na(color_by))
        stop("color_by must be one field name.", call. = FALSE)
    if (methods::is(cds, "cell_data_set")) {
        meta <- names(SummarizedExperiment::colData(cds))
        if (!color_by %in% meta && tolower(color_by) %in% c("pseudotime", "partition", "cluster"))
            color_by <- tolower(color_by)
        if (!color_by %in% c(meta, "pseudotime", "partition", "cluster"))
            stop("Unknown Monocle3 color field.", call. = FALSE)
        fun <- monocle3::plot_cells
        args <- c(list(color_cells_by = color_by), plot_options(fun, list(...), "color_cells_by"))
    } else {
        require_m2(cds)
        if (!color_by %in% names(Biobase::pData(cds)))
            stop("Unknown Monocle2 color field.", call. = FALSE)
        fun <- monocle::plot_cell_trajectory
        args <- c(list(color_by = color_by), plot_options(fun, list(...), "color_by"))
    }
    do.call(fun, c(list(cds), args))
}

#' @rdname plot_trajectory
#' @export
plot_trajectory_genes <- function(cds, genes, ...) {
    if (methods::is(cds, "cell_data_set")) {
        fun <- monocle3::plot_genes_in_pseudotime
    } else {
        require_m2(cds)
        require_spline()
        fun <- monocle::plot_genes_in_pseudotime
    }
    do.call(fun, c(list(plot_subset(cds, genes)), plot_options(fun, list(...))))
}

plot_branch_options <- function(args, point, supplied) {
    if (!is.null(args$branch_states)) {
        if (supplied && !is.null(point))
            stop("Specify either branch_states or branch_point.", call. = FALSE)
        point <- NULL
    } else {
        point <- positive_integer(point, "branch_point")
    }
    c(list(branch_point = point), args)
}

#' @rdname plot_trajectory
#' @export
plot_branch_genes <- function(cds, genes, branch_point = 1L, ...) {
    require_m2(cds)
    require_spline()
    fun <- monocle::plot_genes_branched_pseudotime
    args <- plot_options(fun, list(...), c("branch_point", "reducedModelFormulaStr"))
    args <- plot_branch_options(args, branch_point, !missing(branch_point))
    do.call(fun, c(list(plot_subset(cds, genes)), args))
}

#' Obtain the native Monocle2 heatmap and its fitted expression data
#'
#' A local copy of the native plotting function records its intermediate
#' prediction grid, genSmoothCurves output and pheatmap input. No additional
#' models are fitted and the installed namespace is untouched. This path
#' requires audited heatmap functions in monocle 2.38.0 and pheatmap
#' 1.0.13. Unknown versions or helper implementations raise an error.
#' Monocle2 may remove zero, constant or failed fits before clustering.
#' Attach `library(monocle)` before fitting spline models. Choose enough
#' variable genes for the requested clusters.
#'
#' @param cds Ordered Monocle2 CellDataSet with valid size factors.
#' @param genes Gene IDs. At least two variable fitted rows are needed.
#' @param num_clusters Number of gene modules to cut from the native tree.
#' @param cores Number of native model workers.
#' @param draw Draw the native heatmap on the current device. If FALSE,
#'   the upstream drawing step runs on a temporary null PDF device.
#' @param branch_point Native branch point, or omit when using branch_states.
#' @param ... Named native plotting options such as hmcols, trend_formula,
#'   add_annotation_row (indexed by gene ID), or branch_labels. For a
#'   linear grid add_annotation_col uses 100 prediction points, not cells.
#'   Branch plots use the native stretched, duplicated-progenitor grid and
#'   its own column annotation. Gene IDs and row clustering are required.
#' @return A list with heatmap (native pheatmap object), heatmap_matrix
#'   (standardized and clipped, before row clustering), smooth_expression
#'   (untransformed predictions in displayed column order, including
#'   any dropped rows), grid (Pseudotime and, for branches, actual Branch
#'   and display_label), annotation_row, annotation_col, modules (gene ID
#'   and module, in matrix row order), dropped_genes and backend.
#'   To export, open a PDF or PNG device and call
#'   `grid::grid.draw(result$heatmap$gtable)`, then close the device.
#' @export
plot_trajectory_heatmap <- function(cds, genes, num_clusters = 4L, cores = 1L,
                                    draw = TRUE, ...) {
    require_m2(cds)
    native_heatmap(cds, genes, num_clusters, cores, draw, list(...), FALSE)
}

#' @rdname plot_trajectory_heatmap
#' @export
plot_branch_heatmap <- function(cds, genes, branch_point = 1L, num_clusters = 4L,
                                cores = 1L, draw = TRUE, ...) {
    require_m2(cds)
    args <- plot_branch_options(list(...), branch_point, !missing(branch_point))
    native_heatmap(cds, genes, num_clusters, cores, draw, args, TRUE)
}

native_heatmap <- function(cds, genes, num_clusters, cores, draw, args, branched) {
    check_heatmap_backend(branched)
    require_spline()
    x <- plot_subset(cds, genes)
    num_clusters <- positive_integer(num_clusters, "num_clusters")
    cores <- validate_cores(cores)
    if (nrow(x) < 2L || !is.logical(draw) || length(draw) != 1L || is.na(draw))
        stop("Specify at least two genes and TRUE or FALSE for draw.", call. = FALSE)
    fun <- if (branched) monocle::plot_genes_branched_heatmap else monocle::plot_pseudotime_heatmap
    reserved <- c("return_heatmap", "use_gene_short_name", "cluster_rows",
                  if (branched) "add_annotation_col")
    args <- plot_options(fun, args, reserved)
    if (!is.null(args$add_annotation_row) &&
        !all(rownames(x) %in% rownames(args$add_annotation_row)))
        stop("Row annotation must include every requested gene ID.", call. = FALSE)

    scope <- new.env(parent = environment(fun))
    captured <- new.env(parent = emptyenv())
    predict_curves <- get("genSmoothCurves", envir = environment(fun))
    render <- get("pheatmap", envir = environment(fun))
    scope$genSmoothCurves <- function(..., new_data) {
        captured$grid <- new_data
        captured$pred <- predict_curves(..., new_data = new_data)
        captured$pred
    }
    scope$pheatmap <- function(mat, ...) {
        opt <- list(...)
        captured$mat <- mat
        captured$row <- opt$annotation_row
        captured$col <- opt$annotation_col
        render(mat, ...)
    }
    environment(fun) <- scope
    if (!draw) {
        grDevices::pdf(NULL)
        on.exit(grDevices::dev.off(), add = TRUE)
    }
    out <- do.call(fun, c(list(x, num_clusters = num_clusters, cores = cores,
                               return_heatmap = TRUE, use_gene_short_name = FALSE), args))
    hm <- if (branched) out$ph_res else out
    mat <- captured$mat
    pred <- captured$pred
    grid <- captured$grid
    if (is.null(hm$tree_row) || is.null(mat) || is.null(grid) || is.null(pred) ||
        nrow(grid) != ncol(mat) || ncol(pred) != ncol(mat) ||
        !all(rownames(mat) %in% rownames(pred)) ||
        !identical(rownames(mat), rownames(captured$row)) ||
        is.null(captured$row$Cluster) || is.null(grid$Pseudotime))
        stop("Unrecognized Monocle2 heatmap layout.", call. = FALSE)
    if (branched) {
        if (ncol(mat) != 200L || is.null(grid$Branch) || out$col_gap_ind != 101L ||
            !identical(mat, out$heatmap_matrix))
            stop("Unrecognized Monocle2 branch grid.", call. = FALSE)
        ord <- c(100:1, 101:200)
        grid <- grid[ord, , drop = FALSE]
        pred <- pred[, ord, drop = FALSE]
        labels <- names(out$annotation_colors[[1L]])[-1L]
        grid$display_label <- rep(labels, each = 100L)
    }
    rownames(grid) <- colnames(pred) <- colnames(mat)
    modules <- data.frame(gene_id = rownames(mat), module = captured$row$Cluster)
    fit <- list(heatmap = hm, heatmap_matrix = mat, smooth_expression = pred, grid = grid,
         annotation_row = captured$row,
         annotation_col = if (is.data.frame(captured$col)) captured$col else NULL,
         modules = modules, dropped_genes = setdiff(rownames(x), rownames(mat)),
         backend = "monocle2-native")
    fit$settings <- list(genes=genes,branched=branched,args=args,cores=cores,
                         version=as.character(utils::packageVersion("monocle")))
    fit$input_hash <- dyn_native_key(cds,fit$settings)
    fit$output_hash <- dyn_payload(fit)
    fit
}
