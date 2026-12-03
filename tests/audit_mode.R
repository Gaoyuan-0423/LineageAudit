# Tests for non-blocking vs strict audit_mode resolution
ns <- asNamespace("LineageAudit")

stopifnot(identical(ns$resolve_audit_mode(NULL), "warn"))
stopifnot(identical(ns$resolve_audit_mode("warn"), "warn"))
stopifnot(identical(ns$resolve_audit_mode("strict"), "strict"))

old_opt <- options(LineageAudit.audit_mode = "strict")
on.exit(options(old_opt), add = TRUE)
stopifnot(identical(ns$resolve_audit_mode(NULL), "strict"))
stopifnot(identical(ns$resolve_audit_mode("warn"), "warn"))
options(old_opt)

bad <- tryCatch(ns$resolve_audit_mode("invalid"), error = identity)
stopifnot(inherits(bad, "error"))
