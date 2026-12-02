test_that("C++ KMM engine reproduces the original R implementation exactly", {
  set.seed(9); n <- 120
  mx <- data.frame(a = rnorm(n), b = rexp(n), g = sample(c("x", "y", "z"), n, TRUE), h = factor(sample(1:4, n, TRUE)))
  na <- mx; na$a[sample(n, 12)] <- NA; na$g[sample(n, 12)] <- NA
  for (x in list(mx, na, mx[c("g", "h")], mx[c("a", "b")])) for (cn in c("mean", "median")) for (k in 2:4) {
    o <- kmm_ref$kmm(x, k = k, seed = k, center_num = cn); w <- phynotype:::kmm(x, k = k, seed = k, center_num = cn)
    expect_identical(w$cluster, o$cluster)
    expect_identical(w$objective, o$objective)
    expect_identical(w$prototypes, o$prototypes)
    expect_equal(w$within_components, o$within_components)
  }
})
