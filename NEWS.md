# LineageAudit 0.5.1

- Added non-blocking `audit_mode = c("warn", "strict")` (default `"warn"`, configurable via `options(LineageAudit.audit_mode = "strict")`) to `fast_graph_test()`, `fast_graph_test_listw()`, and `prepare_fast_graph()`, preventing hard errors when upstream `monocle3`, `spdep`, `Matrix`, or `igraph` versions advance past the exact audited pair while preserving strict release checking on request.
- Recorded actual installed dependency versions in `FastGraphWeights` objects.
- Adopted the MIT license (`License: MIT + file LICENSE`; upstream notices preserved in `inst/NOTICE`).
- Added an end-to-end Seurat v5 vignette (`vignettes/seurat-workflow.Rmd`) and cross-platform GitHub Actions CI (`.github/workflows/R-CMD-check.yaml`) covering native Windows, Ubuntu Linux, and macOS.

# LineageAudit 0.5.0 Alpha

- Single-assay SCE view with explicit measurement units and native labels.
- Independent Euclidean graph projection, standard centroid MST, optional native learners.
- Conditional descriptive spline models, direct curve comparison, checked prediction reuse.
- Root and feature audits, joint and independent membership bounds and exchange limits.
- Retain repaired singleton fallback. Route strongly concentrated rows to native statistics.
- Optional Python exact upper ranks for fixed exchangeable singleton and doubleton inputs.
- Renamed from the local FastGraph integration build. Local research build. Historical NO-GO learners remain outside this package.
