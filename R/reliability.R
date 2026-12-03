fg_ids <- function(ids, allowed = NULL) {
    if (!is.character(ids) || !is.null(dim(ids)) || anyNA(ids) ||
        any(!nzchar(ids)) || anyDuplicated(ids))
        stop("Expected unique nonempty string IDs.", call. = FALSE)
    if (!is.null(allowed) && !all(ids %in% allowed))
        stop("Unknown ID.", call. = FALSE)
    unname(ids)
}
fg_scalar <- function(v, lower = 0, upper = Inf, integer = FALSE) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) ||
        v < lower || v > upper || (integer && floor(v) != v))
        stop("Invalid scalar parameter: ", deparse(substitute(v)), call. = FALSE)
    unname(v)
}
fg_weights <- function(stages, weights, fields, optional = NULL) {
    if (!is.list(stages) || !length(stages) || !is.numeric(weights) ||
        !is.null(dim(weights)) || !all(is.finite(weights)) ||
        length(weights) != length(stages))
        stop("Provide one numeric weight per stage.", call. = FALSE)
    if (!is.null(names(stages))) fg_ids(names(stages))
    if (!is.null(names(weights))) {
        if (!setequal(fg_ids(names(weights)), names(stages)))
            stop("Weight names must match stages.")
        weights <- weights[names(stages)]
    }
    for (s in stages) {
        if (!is.list(s) || !all(fields %in% names(s)) ||
            anyDuplicated(names(s)) || length(setdiff(names(s), c(fields, optional))))
            stop("Invalid stage specification; required fields: ", paste(fields, collapse=", "))
    }
    unname(weights)
}
fg_sign <- function(lo, hi, margin) {
    ifelse(lo > margin, "up", ifelse(hi < -margin, "down", "undecided"))
}
fg_extrema <- function(x, s) {
    c0 <- x[s$core]
    b <- x[s$boundary]
    k <- seq.int(max(s$min, 1L-length(c0)), s$max)
    if (length(k)==1L) {
        if (k==0L || k==length(b)) return(rep(mean(c(c0,b[seq_len(k)])), 2L))
        b <- sort(b, partial=unique(c(k,length(b)-k+1L)))
        return(c(mean(c(c0,b[seq_len(k)])),mean(c(c0,b[length(b)+1L-seq_len(k)]))))
    }
    b <- sort(b)
    f <- function(v) (sum(c0)+c(0,cumsum(v))[1L+k])/(length(c0)+k)
    c(min(f(b)),max(f(rev(b))))
}
fg_joint <- function(x, stages, weights, total) {
    sizes <- vapply(stages,function(s) sum(choose(length(s$boundary),
                      seq.int(max(s$min,1L-length(s$core)),s$max))),numeric(1))
    if (prod(sizes)>1e5 || length(stages)>30L ||
        sum(sizes*vapply(stages,function(s) s$max + length(s$core),numeric(1)))>2e6)
        stop("Joint enumeration limited to small examples. Use an explicit outer bound.")
    low <- Inf; high <- -Inf
    rec <- function(j, taken, score) {
        if (j>length(stages)) {
            if (is.null(total) || total==length(taken)) {
                low <<- min(low,score); high <<- max(high,score)
            }
            return(NULL)
        }
        s <- stages[[j]]
        if (any(s$core %in% taken)) return(NULL)
        b <- setdiff(s$boundary, taken)
        for (k in seq.int(max(s$min,1L-length(s$core)),s$max)) {
            if (k>length(b)) next
            choices <- if (!k) list(character()) else utils::combn(b,k,simplify=FALSE)
            for (a in choices) {
                ids <- c(s$core,a)
                rec(j+1L,c(taken,ids),score+weights[j]*mean(x[ids]))
            }
        }
    }
    rec(1L,character(),0)
    if (low>high) stop("Infeasible joint constraints.")
    c(low,high)
}

#' Bound a fixed-stage mean contrast over permitted memberships
#'
#' Every stage is nonempty. For independent sets and fixed counts, partial
#' sorting selects extreme observations; variable counts use cumulative sums.
#' Shared trunk terms must first be combined into a single weighted stage.
#' These are finite-cohort sensitivity bounds, never confidence intervals.
#' @param expr Named finite numeric expression vector indexed by cell ID.
#' @param stages List of stages with character ID vectors core and boundary,
#'   integer min and max numbers of optional boundary cells, and optionally
#'   reference (one complete feasible set of cell IDs per stage).
#' @param weights Numeric coefficients in stage order or named by stage.
#' @param margin Nonnegative threshold in expression units. Equalities are undecided.
#' @param joint With overlapping candidates or a total count, reject by
#'   default. "enumerate" searches small exclusive assignments exactly.
#'   "outer" ignores cross-stage constraints and requires a feasible
#'   reference to rule out an empty joint set.
#' @param total Optional exact total number of distinct cells.
#' @return List with reference (NA if unspecified), lower, upper, direction,
#'   method, exact, and the rules used. Different genes can have different
#'   extremizing assignments.
#' @export
member_effect <- function(expr, stages, weights, margin=.1,
                          joint=c("reject","enumerate","outer"), total=NULL) {
    joint <- match.arg(joint)
    w <- fg_weights(stages,weights,c("core","boundary","min","max"),"reference")
    ids <- fg_ids(names(expr))
    margin <- fg_scalar(margin)
    if (!is.numeric(expr) || !is.null(dim(expr)) || !length(ids) || !all(is.finite(expr)))
        stop("Expected a named, finite expression vector.")
    if (!is.null(total)) total <- fg_scalar(total,1,length(ids),TRUE)
    referenced <- vapply(stages,function(s)"reference" %in% names(s),logical(1))
    if (any(referenced) && !all(referenced)) stop("Supply references in all stages or none.")
    used <- cores <- refs <- character()
    for (s in stages) {
        pool <- fg_ids(c(fg_ids(s$core),fg_ids(s$boundary)),ids)
        used <- c(used,pool)
        cores <- c(cores,s$core)
        fg_scalar(s$max,0,length(s$boundary),TRUE)
        fg_scalar(s$min,0,s$max,TRUE)
        if (s$max+length(s$core)==0) stop("Stage cannot be empty.")
        if (all(referenced)) {
            ref <- fg_ids(s$reference,pool)
            k <- length(ref)-length(s$core)
            if (!length(ref) || !all(s$core %in% ref) || k<s$min || k>s$max)
                stop("Illegal reference configuration.")
            refs <- c(refs,ref)
        }
    }
    if (anyDuplicated(cores)) stop("Repeated compulsory IDs. Combine shared trunk terms.")
    if (all(referenced) && (anyDuplicated(refs) || (!is.null(total) && total!=length(refs))))
        stop("Reference violates joint constraints.")
    ref <- if (all(referenced))
        sum(w*vapply(stages,function(s) mean(expr[s$reference]),numeric(1))) else NA_real_
    dependent <- !is.null(total) || anyDuplicated(used)>0L
    if (dependent && joint=="reject") stop("Overlapping pools or total constraint; specify joint.")
    if (dependent && joint=="outer" && !all(referenced))
        stop("Supply a jointly feasible reference for outer bounds.")
    if (dependent && joint=="enumerate") {
        z <- fg_joint(expr, stages, w, total)
        method <- "exclusive_enumeration"
    } else {
        v <- vapply(stages,function(s) fg_extrema(expr,s),numeric(2))
        z <- c(sum(pmin(w*v[1,],w*v[2,])),sum(pmax(w*v[1,],w*v[2,])))
        method <- if (dependent) "outer_envelope" else "independent_extremes"
    }
    if (!all(is.finite(z)) || z[1]>z[2]) stop("Numerical failure in bounds.")
    list(reference=ref,lower=z[1],upper=z[2],direction=fg_sign(z[1],z[2],margin),
         method=method,exact=method!="outer_envelope",
         rules=list(stages=stages,weights=w,margin=margin,total=total))
}

#' Evaluate fixed-size membership exchanges and the first loss of direction
#'
#' Counts, stages and expression are fixed. Each exchange removes one
#' non-core reference cell and inserts one previously unselected candidate.
#' Stages are independent and disjoint. No path continuity is assumed.
#' Bounds are sharp separately for each gene. A core defined by intersecting
#' observed routes is a user assumption, not verified membership.
#' @param expr A gene by cell numeric matrix, dgCMatrix, or named vector.
#'   Supply observed expression on the desired scale. No transformation is made.
#' @param stages List of lists with reference, core and boundary cell IDs.
#'   Reference includes core and a subset of boundary. Boundary excludes core.
#' @inheritParams member_effect
#' @param fractions Requested budgets between zero and one. Each allows
#'   up to that fraction of each stage's reference size to be exchanged.
#' @return List with effects, limits and rules. limits gives the last
#'   direction-preserving discrete breakpoint and the supremum over real
#'   fractions. A noninclusive supremum is the first budget losing the
#'   reference direction; when all budgets preserve it, one is included.
#'   If initially undecided or unestimable, limits are NA. These are
#'   sensitivity bounds without a confidence level.
#' @export
member_sensitivity <- function(expr,stages,weights,fractions=c(0,.05,.1,.2),margin=.1) {
    w <- fg_weights(stages,weights,c("core","boundary","reference"))
    fg_scalar(margin)
    if (!is.numeric(fractions) || !length(fractions) || any(!is.finite(fractions)) ||
        any(fractions<0 | fractions>1)) stop("Invalid exchange fractions.")
    fractions <- sort(unique(c(0, fractions)))
    if (is.numeric(expr) && is.null(dim(expr)))
        expr <- matrix(expr,1,dimnames=list("gene",names(expr)))
    if (!(is.matrix(expr) && is.numeric(expr)) && !methods::is(expr,"dgCMatrix"))
        stop("Supply a numeric matrix, dgCMatrix, or a named vector.")
    genes <- fg_ids(rownames(expr)); ids <- fg_ids(colnames(expr))
    if (!length(genes) || !length(ids)) stop("Expression is empty.")
    used <- character()
    blocks <- lapply(stages,function(s) {
        pool <- fg_ids(c(fg_ids(s$core),fg_ids(s$boundary)),ids)
        ref <- fg_ids(s$reference,pool)
        if (!length(ref) || !all(s$core %in% ref)) stop("Reference must contain all core IDs.")
        used <<- c(used,pool)
        from <- setdiff(ref,s$core); to <- setdiff(pool,ref)
        k <- min(length(from),length(to))
        list(ref=match(ref,ids),from=match(from,ids),to=match(to,ids),k=k,
             breaks=(0:k)/length(ref))
    })
    if (anyDuplicated(used)) stop("Exchange sensitivity requires disjoint independent stages.")
    used <- match(used,ids)
    breaks <- sort(unique(c(1,unlist(lapply(blocks,function(b)b$breaks)))))
    grid <- sort(unique(c(breaks,fractions))); requested <- match(fractions,grid)
    discrete <- match(breaks,grid)
    idx <- lapply(blocks,function(s) findInterval(grid,s$breaks))
    # Transpose sparse input once; materialize only one gene at a time.
    sparse <- methods::is(expr,"dgCMatrix")
    if (sparse) tr <- Matrix::t(expr)
    effects <- limits <- vector("list",length(genes))
    for (i in seq_along(genes)) {
        x <- if (sparse) as.numeric(tr[,i]) else as.numeric(expr[i,])
        lo <- hi <- numeric(length(grid))
        ok <- all(is.finite(x[used]))
        if (ok) for (j in seq_along(blocks)) {
            s <- blocks[[j]]; n <- length(s$ref); K <- seq_len(s$k)
            base <- w[j]*mean(x[s$ref])
            from <- sort(x[s$from]); to <- sort(x[s$to])
            loss <- c(0,cumsum(pmin(0,to[K]-rev(from)[K])))/n
            gain <- c(0,cumsum(pmax(0,rev(to)[K]-from[K])))/n
            l <- w[j]*loss[idx[[j]]]; h <- w[j]*gain[idx[[j]]]
            lo <- lo + (base+pmin(l,h)); hi <- hi + (base+pmax(l,h))
        }
        ok <- ok && all(is.finite(lo)) && all(is.finite(hi))
        last <- sup <- NA_real_; inc <- NA
        if (!ok) {
            lo[] <- hi[] <- NA_real_
            dir <- rep("unevaluable",length(grid))
        } else {
            dir <- fg_sign(lo,hi,margin)
            if (dir[1]!="undecided") {
                last <- max(breaks[dir[discrete]==dir[1]])
                inc <- last==1
                sup <- if (inc) 1 else min(breaks[breaks>last])
            }
        }
        effects[[i]] <- data.frame(gene=genes[i],fraction=fractions,reference=lo[1],
                    lower=lo[requested],upper=hi[requested],direction=dir[requested])
        limits[[i]] <- data.frame(gene=genes[i],direction=dir[1],
                    last_stable_breakpoint=last,supremum=sup,inclusive=inc)
    }
    structure(list(effects=do.call(rbind,effects),limits=do.call(rbind,limits),
              rules=list(stages=stages,weights=w,margin=margin,fractions=fractions,
                         exact=TRUE,scope="fixed-stage, independent exchanges")),
              class="fg_member_sensitivity")
}

fg_named_list <- function(x, ids, what) {
    if (is.null(x)) return(NULL)
    if (!is.list(x) || !setequal(fg_ids(names(x)),ids))
        stop(what, " must be a named list with one entry per path.")
    x[ids]
}
fg_jaccard <- function(a,b) {
    den <- length(union(a,b))
    if (den) length(intersect(a,b))/den else NA_real_
}
fg_curves <- function(a,b,qa,qb,alpha,ref,id) {
    g <- unique(c(rownames(a),rownames(b),names(qa),names(qb)))
    if (!length(g)) return(data.frame())
    val <- function(q) if (is.null(q)) rep(NA_real_,length(g)) else unname(q[g])
    u <- val(qa); v <- val(qb)
    same <- length(qa)>0L && setequal(names(qa),names(qb)) &&
        setequal(names(qa)[is.finite(qa)],names(qb)[is.finite(qb)])
    rmse <- rep(NA_real_,length(g))
    both <- intersect(rownames(a),rownames(b))
    if (length(both)) {
        err <- sqrt(rowMeans((a[both,,drop=FALSE]-b[both,,drop=FALSE])^2))
        rmse[match(both,g)] <- ifelse(is.finite(err),err,NA_real_)
    }
    data.frame(reference=ref,comparison=id,gene=g,q_reference=u,q_alternative=v,
        same_family=same,significance_changed=if (same) (u<alpha)!=(v<alpha) else NA,
        curve_rmse=rmse)
}

#' Compare alternate assignments to the same target path
#'
#' Pools are aligned by unique cell ID. An unknown membership is distinct
#' from exclusion. Overlap uses only pairs of known assignments; rank
#' correlation uses only common members with two finite coordinates.
#' The corresponding denominators and missing counts accompany every score.
#' @param paths Named list of data frames with cell, logical member and
#'   numeric pseudotime columns, or an object whose paths field holds them.
#' @param reference Name of one entry (defaults to the first).
#' @param predictions Optional named list of numeric gene by grid matrices
#'   with matching ordered column names. Genes are aligned by row name.
#' @param q_values Optional named list of numeric vectors named by gene.
#'   Supply the entire tested family; use NA for unavailable tests.
#' @param trunks Optional named list of shared-trunk cell IDs per entry.
#'   Each must be a known member of that entry. Trunk definition is external.
#' @param grid_label Required when comparing predictions. Describe the
#'   common evaluation scale and expression units. Matching labels do
#'   not establish equal biological times across inferred trajectories.
#' @param alpha Strict q-value cutoff on equal families only.
#' @return List of summary statistics, per-cell transitions, per-gene
#'   contrasts and rules. Empty unions have undefined Jaccard.
#' @export
compare_paths <- function(paths, reference=NULL, predictions=NULL, q_values=NULL,
                          trunks=NULL, grid_label=NULL, alpha=.05) {
    if (inherits(paths,"fg_trajectory")) paths <- paths$paths
    if (!is.list(paths) || !length(paths)) stop("No paths to compare.")
    ids <- fg_ids(names(paths)); if (is.null(reference)) reference <- ids[1]
    if (!is.character(reference) || length(reference)!=1 || !reference %in% ids)
        stop("Unknown reference path.")
    fg_scalar(alpha,0,1)
    cells <- fg_ids(paths[[reference]]$cell)
    if (!length(cells)) stop("Cell universe is empty.")
    paths <- lapply(paths,function(a) {
        if (!is.data.frame(a) || !all(c("cell","member","pseudotime")%in%names(a)) ||
            anyDuplicated(names(a)) || !is.logical(a$member) || !is.numeric(a$pseudotime) ||
            !is.null(dim(a$member)) || !is.null(dim(a$pseudotime)) ||
            !setequal(cells,fg_ids(a$cell)))
            stop("Paths need unique common cell IDs, logical membership and numeric times.")
        a[match(cells,a$cell),,drop=FALSE]
    })
    predictions <- fg_named_list(predictions,ids,"predictions")
    q_values <- fg_named_list(q_values,ids,"q_values")
    trunks <- fg_named_list(trunks,ids,"trunks")
    if (!is.null(predictions)) {
        if (length(fg_ids(grid_label))!=1L) stop("Declare the common prediction scale.")
        for (v in predictions) {
            if (!is.numeric(v) || !is.matrix(v) || !length(fg_ids(rownames(v))) ||
                !length(fg_ids(colnames(v))) ||
                !identical(colnames(v),colnames(predictions[[reference]])))
                stop("Supply numeric prediction matrices with matching named grids.")
        }
    }
    for (v in q_values) {
        if (!is.numeric(v) || !is.null(dim(v)) || !length(fg_ids(names(v))) ||
            any(!is.na(v)&(v<0|v>1))) stop("Invalid q values.")
    }
    for (id in names(trunks)) fg_ids(trunks[[id]],cells[which(paths[[id]]$member)])
    a <- paths[[reference]]
    cat0 <- !is.null(trunks)
    summary <- gene <- changes <- vector("list",length(ids))
    for (j in seq_along(ids)) {
        id <- ids[j]; b <- paths[[id]]
        known <- !is.na(a$member)&!is.na(b$member)
        u <- a$member&known; v <- b$member&known
        both <- u&v
        ok <- both & is.finite(a$pseudotime) & is.finite(b$pseudotime)
        rho <- if (sum(ok)>=3L && length(unique(a$pseudotime[ok]))>1L &&
                   length(unique(b$pseudotime[ok]))>1L)
            stats::cor(a$pseudotime[ok],b$pseudotime[ok],method="spearman") else NA_real_
        enter <- v&!u; exit <- u&!v
        df <- fg_curves(predictions[[reference]],predictions[[id]],
                        q_values[[reference]],q_values[[id]],alpha,reference,id)
        gene[[j]] <- df
        available <- nrow(df)>0 && any(!is.na(df$significance_changed))
        dyn <- if (available) fg_jaccard(df$gene[which(df$q_reference<alpha)],
                                          df$gene[which(df$q_alternative<alpha)]) else NA_real_
        summary[[j]] <- data.frame(reference=reference,comparison=id,n_total=length(cells),
            n_reference=sum(a$member,na.rm=TRUE),n_members=sum(b$member,na.rm=TRUE),
            n_unknown=sum(!known),common=sum(both),entered=sum(enter),exited=sum(exit),
            jaccard=fg_jaccard(cells[u],cells[v]),n_rank=sum(ok),spearman=rho,
            n_trunk=if(cat0)length(trunks[[id]])else NA_integer_,
            trunk_common=if(cat0)length(intersect(trunks[[reference]],trunks[[id]]))else NA_integer_,
            trunk_jaccard=if(cat0)fg_jaccard(trunks[[reference]],trunks[[id]])else NA_real_,
            n_q_compared=sum(!is.na(df$significance_changed)),dynamic_jaccard=dyn,
            n_curves_compared=sum(!is.na(df$curve_rmse)))
        state <- rep("outside",length(cells))
        state[!known] <- "unknown"; state[both] <- "common"
        state[exit] <- "exited"; state[enter] <- "entered"
        changes[[j]] <- data.frame(reference=reference,comparison=id,cell=cells,
            member_reference=a$member,member_alternative=b$member,transition=state,
            pt_reference=a$pseudotime,pt_alternative=b$pseudotime,
            trunk_reference=if(cat0)cells %in% trunks[[reference]] else NA,
            trunk_alternative=if(cat0)cells %in% trunks[[id]] else NA)
    }
    structure(list(summary=do.call(rbind,summary),cells=do.call(rbind,changes),
        genes=do.call(rbind,gene),rules=list(alpha=alpha,grid=grid_label,
        predictions=!is.null(predictions),q_values=!is.null(q_values),trunks=cat0,
        missing="Overlap on jointly known membership; rank on finite times among common cells.")),
        class="fg_path_comparison")
}

#' Audit membership, ordering features and root perturbations
#'
#' Call once per target path. Each supplied comparison should vary only
#' the named factor. Each status applies just to its level and factor.
#' Path-level assignment and gene-level expression statuses are separate.
#' Stability here does not assess biological accuracy.
#' @param ordering,roots Results of compare_paths for changed ordering
#'   features or changed roots, respectively. Omitted factors are recorded.
#' @param membership Result of member_sensitivity at fixed stages.
#' @param path Target path label.
#' @param min_jaccard,min_rho Minimum membership overlap and rank correlation
#'   for path-level stability. min_jaccard also applies to supplied trunks.
#' @param max_rmse Maximum common-grid expression error for stability.
#' @param fraction Requested exchange budget to audit. Defaults to the
#'   largest budget supplied in membership.
#' @return Long paths and genes data frames, retaining status by comparison
#'   (stable, ordering_sensitive, root_sensitive, membership_sensitive,
#'   insufficient_evidence or unevaluable), and explicit classification rules.
#' @export
trajectory_audit <- function(ordering=NULL,membership=NULL,roots=NULL,path="target",
                             min_jaccard=.8,min_rho=.9,max_rmse=.2,fraction=NULL) {
    if (length(fg_ids(path))!=1L) stop("Supply one path label.")
    fg_scalar(min_jaccard,0,1); fg_scalar(min_rho,-1,1); fg_scalar(max_rmse)
    if (is.null(ordering)&&is.null(membership)&&is.null(roots)) stop("Supply at least one analysis.")
    specs <- list(ordering=ordering,root=roots)
    if (!is.null(membership)&&!inherits(membership,"fg_member_sensitivity"))
        stop("Supply a member_sensitivity result.")
    if (!all(vapply(specs,function(i)is.null(i)||inherits(i,"fg_path_comparison"),logical(1))))
        stop("Use compare_paths for both ordering and root analyses.")
    universe <- unique(c(membership$limits$gene,ordering$genes$gene,roots$genes$gene))
    pg <- gg <- list()
    record <- function(factor,id,status,gstatus) {
        pg[[length(pg)+1L]] <<- data.frame(path=path,factor=factor,comparison=id,status=status)
        if (length(universe)) gg[[length(gg)+1L]] <<- data.frame(path=path,factor=factor,
                             comparison=id,gene=universe,status=unname(gstatus))
    }
    for (fac in names(specs)) {
        s <- specs[[fac]]; sensitive <- paste0(fac,"_sensitive")
        a <- s$summary
        if (is.null(a) || !any(a$comparison!=a$reference)) {
            record(fac,NA_character_,"insufficient_evidence","insufficient_evidence")
            next
        }
        for (i in which(a$comparison!=a$reference)) {
            x <- a[i,]; pstatus <- "stable"
            if (is.na(x$jaccard)) pstatus <- "unevaluable"
            else if (x$jaccard<min_jaccard || isTRUE(x$spearman<min_rho) ||
                     isTRUE(x$trunk_jaccard<min_jaccard)) pstatus <- sensitive
            else if (x$n_unknown>0 || x$n_rank<x$common || is.na(x$spearman))
                pstatus <- "insufficient_evidence"
            z <- s$genes
            gstatus <- rep("insufficient_evidence",length(universe))
            if (nrow(z)) {
                z <- z[z$comparison==x$comparison,,drop=FALSE]
                change <- z$significance_changed %in% TRUE |
                    (!is.na(z$curve_rmse) & z$curve_rmse>max_rmse)
                qok <- !is.na(z$significance_changed)
                rok <- is.finite(z$curve_rmse)
                enough <- (qok|!s$rules$q_values) & (rok|!s$rules$predictions)
                gstatus[match(z$gene,universe)] <- ifelse(change,sensitive,
                     ifelse(!qok & !rok,"unevaluable",ifelse(enough,"stable","insufficient_evidence")))
            }
            record(fac,x$comparison,pstatus,gstatus)
        }
    }
    if (is.null(membership)) {
        if (!is.null(fraction)) stop("No membership analysis for this budget.")
        record("membership",NA_character_,"insufficient_evidence","insufficient_evidence")
    } else {
        if (is.null(fraction)) fraction <- max(membership$rules$fractions)
        if (!fg_scalar(fraction,0,1) %in% membership$rules$fractions)
            stop("Select a requested budget.")
        m <- membership$effects
        m <- m[m$fraction==fraction,,drop=FALSE]
        initial <- membership$limits$direction[match(m$gene,membership$limits$gene)]
        tested <- any(membership$rules$weights!=0 & vapply(membership$rules$stages,function(s)
            length(s$core)<length(s$reference) && length(setdiff(s$boundary,s$reference))>0L &&
            fraction>=1/length(s$reference),logical(1)))
        gs <- rep("insufficient_evidence",length(universe))
        gs[match(m$gene,universe)] <- ifelse(m$direction=="unevaluable","unevaluable",
            ifelse(!tested | initial=="undecided","insufficient_evidence",
                   ifelse(initial==m$direction,"stable","membership_sensitive")))
        ps <- if (any(gs=="membership_sensitive")) "membership_sensitive" else
              if (all(gs=="stable")) "stable" else
              if (all(gs=="unevaluable")) "unevaluable" else "insufficient_evidence"
        record("membership",as.character(fraction),ps,gs)
    }
    list(paths=do.call(rbind,pg),genes=if(length(gg))do.call(rbind,gg)else data.frame(),
         rules=list(path=path,min_jaccard=min_jaccard,min_rho=min_rho,max_rmse=max_rmse,
              fraction=fraction,ordering=ordering$rules,root=roots$rules,
              membership=membership$rules,
              path_rule="Below minimum Jaccard or Spearman flags sensitivity. Missing scores or incomplete membership preclude stability.",
              gene_rule="Changed q decision for equal families or RMSE above cutoff flags sensitivity. Stability requires all requested gene metrics.",
              member_rule="Loss of a reportable reference direction flags sensitivity; no exchange or no initial direction is insufficient. Any sensitive gene flags the path."))
}
