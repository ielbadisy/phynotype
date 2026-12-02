kmm_ref <- local({
  e <- new.env(parent = asNamespace("stats"))
  sys.source(test_path("ref-kmm-r.R"), envir = e)
  e
})
