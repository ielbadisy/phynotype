test_that("engine = \"r\" reproduces the original R implementation exactly", {
  set.seed(9); n <- 120
  mx <- data.frame(a = rnorm(n), b = rexp(n), g = sample(c("x", "y", "z"), n, TRUE), h = factor(sample(1:4, n, TRUE)))
  na <- mx; na$a[sample(n, 12)] <- NA; na$g[sample(n, 12)] <- NA
  for (x in list(mx, na, mx[c("g", "h")], mx[c("a", "b")])) for (cn in c("mean", "median")) for (k in 2:4) {
    o <- kmm_ref$kmm(x, k = k, seed = k, center_num = cn); w <- phynotype:::kmm(x, k = k, seed = k, center_num = cn, engine = "r")
    expect_identical(w$cluster, o$cluster)
    expect_identical(w$objective, o$objective)
    expect_identical(w$prototypes, o$prototypes)
    expect_equal(w$within_components, o$within_components)
  }
})

test_that("adaptive KMM: predict() agrees with the fit and weights stay within their bounds", {
  set.seed(3); n <- 150; y <- rep(1:3, each = 50)
  x <- data.frame(a = rnorm(n, 3 * y), noise = rnorm(n), g = factor(ifelse(runif(n) < 0.8, y, sample(3, n, TRUE))),
                  h = factor(sample(letters[1:2], n, TRUE)))
  x$a[sample(n, 10)] <- NA; x$g[sample(n, 10)] <- NA
  f <- cluster(x, "kmm", k = 3, seed = 1)
  expect_identical(predict(f, x)$clusters, f$clusters)
  w <- f$fitted_object$weights
  expect_true(all(w$num >= sqrt(0.8) - 1e-12 & w$num <= 2 + 1e-12))  # [T / (W + T / 4)]^(1/2), 0 <= W <= T
  expect_gt(w$num[["a"]], w$num[["noise"]]); expect_gt(w$cat[["g"]], w$cat[["h"]])
  fx <- cluster(x, "kmm", k = 3, seed = 1, weights = "fixed")
  expect_gt(mclust::adjustedRandIndex(f$clusters, y), mclust::adjustedRandIndex(fx$clusters, y))
  expect_identical(cluster(x, "kmm", k = 3, seed = 1)$clusters, f$clusters)
})
