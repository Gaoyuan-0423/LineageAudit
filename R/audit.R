# SHA-256 of deparsed function declarations from the audited installations.
.checked_versions <- c(monocle3 = "1.4.27", spdep = "1.4-2", RANN = "2.6.3",
                       RcppAnnoy = "0.0.23", RcppHNSW = "0.7.0", igraph = "2.3.4", slam = "0.1-56")
.checked_functions <- list(
    slam = c(rowapply_simple_triplet_matrix = "0d844cc247a6d8b354c494a9830e42b41e363d2fb0181646b05b4bc8cc46bae1"),
    monocle3 = c(
        graph_test = "9ae83308f821e1900c1caa4e1de4fa597ee74b3298cd092e1153ea9e5bb30424",
        my.moran.test = "8806ffaa1cd52c1174ad64bbf9f1b1386b34df5fabe7deb52c4392f303e3cf7e",
        size_factors = "696455d9cf546fb7ff2c8fad49b2c294d75b0970d433310a3237bab6d014cfa1",
        calculateLW = "ef887525cce05e5cee4c803c99807d6e93f75b24c152cc6c42e3bc2fd5ee89d2",
        set_nn_control = "1d6f2f0da2e4646d472e66dd2472c5bede43c3b30483e12c587a6c5e045a6774",
        get_global_variable = "9b45155e4d4de36469c5850f50f911e4b86215132ca07f98d7f73dc3a0d2effb",
        select_nn_parameter_value = "dc11b015301a39aea4331475fc105cccbaa4470d79a439dc6ecbe8cf744639bc",
        select_annoy_search_k = "1df944036a4257fe2162ded1d94d5a4b2ad46dd57ba8bb94b1ae079cd79a912a",
        make_nn_index = "ac8963c21aaae4df0169018c46fecc40734dc1f9bff4621240440a846f7bad60",
        search_nn_index = "92a094ffbe3c454a5de476912037f7ef4aea78731d43b67f883afaafb21af056",
        swap_nn_row_index_point = "dea7680c9406f3a37f8415dd96f39db87de08ad8dca77841bfa76ca78ba94090",
        new_annoy_index = "9eee3d1cd6e5bf30260d3c6243c3c1f30c9d5776af53f5c6dba21df0b5e651e3",
        search_nn_annoy_index = "5c0dda2d4998b2771fa69838aab8915c5a24bee4b2ad708aae6e043c8b5dc449"
    ),
    spdep = c(
        moran = "b4b7743edab654bb4e8a4c68b1a47d9a7348ee23b55e0b4bff38aa6dfad63997",
        spweights.constants = "d6bcb5119cbd560be1268bf16f81ea9d59248a226a8d99fbab67d15ea05e6120",
        Szero = "0f1caa562783bf8d6e99ec8e44cf016149ab7d8b7c58229489adb08094347189",
        lag.listw = "7c87f5e4090daed0b0ba9aeda67847ad9b67950c75ce922b73f0ebc2df370d9e",
        listw2sn = "06360b62ccbf14aee1011f76794bc7ec6e59a47205b3c2cc781513a93ef507c6",
        card = "360b5b2ee4cb3eab9601da18a24ad05cae15761bfc54303ebcc59083be0f67c1",
        nb2listw = "dca65918106f340dc7794fec6c6c11590a789a17fb00c067fbb6ca954c5b526b",
        get.listw_is_CsparseMatrix_Option = "8677691712159b97ea1f138679b029d0237de501a89b5b00af92a1d7b4a141c3"
    ),
    RANN = c(
        nn2 = "fe3f958482b9486a1cfdcdc1ee8da0e213810b1046b7e3467c1078fabe83cb32"
    ),
    RcppHNSW = c(
        hnsw_build = "9ada3bb470cf8ec54544ae085dc58cd80ef17233818c0c0129984ecb43234363",
        hnsw_search = "f146c2fa41efff8501e0762f00891caa1c3a370f364f057801ac534efe365039",
        check_random_seed = "e12cbfe7d82250983e4833c0c09fbd59712f205f81791e571dc6469ba809aaad"
    )
)

# Recheck namespace bindings even after a successful check. Comparing the
# current function to the previously validated one avoids repeated deparsing
# on the common path and detects a trace/patch made during the same session.
.audited_functions <- new.env(parent = emptyenv())

matches_release <- function(package, declarations = character()) {
    if (!isNamespaceLoaded(package) && !requireNamespace(package, quietly = TRUE))
        return(FALSE)
    ns <- asNamespace(package)
    if (as.character(getNamespaceVersion(ns)) != .checked_versions[[package]]) return(FALSE)
    for (name in declarations) {
        f <- ns[[name]]
        if (!is.function(f) || !identical(environment(f), ns)) return(FALSE)
        id <- paste(package, name, sep = "/")
        if (identical(.audited_functions[[id]], f)) next
        code <- deparse(f, width.cutoff = 500L, control = c("keepInteger", "keepNA"))
        hash <- digest::digest(paste(code, collapse = "\n"), algo = "sha256", serialize = FALSE)
        if (!identical(hash, .checked_functions[[package]][[name]])) return(FALSE)
        .audited_functions[[id]] <- f
    }
    TRUE
}

audited_statistical_kernel <- function() {
    matches_release("monocle3", c("graph_test", "my.moran.test", "size_factors")) &&
        matches_release("spdep", c("moran", "spweights.constants", "Szero", "lag.listw",
                                   "listw2sn", "card", "get.listw_is_CsparseMatrix_Option"))
}

resolve_audit_mode <- function(audit_mode = NULL) {
    if (is.null(audit_mode)) {
        audit_mode <- getOption("LineageAudit.audit_mode", "warn")
    }
    if (!is.character(audit_mode) || length(audit_mode) != 1L ||
        !(audit_mode %in% c("warn", "strict"))) {
        stop("audit_mode must be 'warn' or 'strict'.", call. = FALSE)
    }
    audit_mode
}

require_statistical_kernel <- function(audit_mode = NULL) {
    mode <- resolve_audit_mode(audit_mode)
    if (!requireNamespace("monocle3", quietly = TRUE) ||
        !requireNamespace("spdep", quietly = TRUE)) {
        stop("This optional graph test requires the monocle3 and spdep packages.",
             call. = FALSE)
    }
    if (!audited_statistical_kernel()) {
        msg <- paste0(
            "Installed monocle3 (", as.character(utils::packageVersion("monocle3")),
            ") / spdep (", as.character(utils::packageVersion("spdep")),
            ") differ from the audited release pair (monocle3 1.4.27, spdep 1.4-2). ",
            "Exact parity with upstream is only verified for the audited versions."
        )
        if (mode == "strict") {
            stop(msg, " Set audit_mode = 'warn' to proceed anyway or call ",
                 "monocle3::graph_test() directly.", call. = FALSE)
        }
        warning(msg, " Proceeding under audit_mode = 'warn'; set ",
                "audit_mode = 'strict' to enforce exact release matching.",
                call. = FALSE)
    }
    if (isTRUE(asNamespace("spdep")$get.listw_is_CsparseMatrix_Option())) {
        stop("The spdep CsparseMatrix option conflicts with listw inference. ",
             "Start a fresh R session with spdep's default listw options.",
             call. = FALSE)
    }
}

audit_nn <- function(method) {
    if (method == "nn2") return(matches_release("RANN", "nn2"))
    if (!matches_release("monocle3", c("make_nn_index", "search_nn_index",
                                       "swap_nn_row_index_point"))) return(FALSE)
    switch(method,
        annoy = matches_release("RcppAnnoy") &&
            matches_release("monocle3", c("new_annoy_index", "search_nn_annoy_index",
                                         "select_annoy_search_k")),
        hnsw = matches_release("RcppHNSW", c("hnsw_build", "hnsw_search", "check_random_seed")),
        FALSE)
}

audited_graph_builder <- function(method = "nn2", neighbor_graph = "knn") {
    matches_release("monocle3", c("calculateLW", "set_nn_control", "get_global_variable",
                                  "select_nn_parameter_value")) &&
        matches_release("spdep", "nb2listw") &&
        (neighbor_graph != "principal_graph" || (matches_release("igraph") &&
            isTRUE(igraph::igraph_opt("sparsematrices")) &&
            isTRUE(igraph::igraph_opt("add.vertex.names")) &&
            identical(as.character(utils::packageVersion("Matrix")), "1.7.5") &&
            requireNamespace("slam", quietly = TRUE) &&
            matches_release("slam", "rowapply_simple_triplet_matrix") &&
            identical(paste(deparse(asNamespace("monocle3")$jaccard_coeff),collapse="\n"), .jaccard_body))) &&
        audit_nn(method)
}
