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
  f <- cluster(x, "kmm", k = 3, seed = 1, model = "adaptive")
  expect_identical(predict(f, x)$clusters, f$clusters)
  w <- f$fitted_object$weights
  expect_true(all(w$num >= sqrt(0.8) - 1e-12 & w$num <= 2 + 1e-12))  # [T / (W + T / 4)]^(1/2), 0 <= W <= T
  expect_gt(w$num[["a"]], w$num[["noise"]]); expect_gt(w$cat[["g"]], w$cat[["h"]])
  fx <- cluster(x, "kmm", k = 3, seed = 1, model = "fixed")
  expect_gt(mclust::adjustedRandIndex(f$clusters, y), mclust::adjustedRandIndex(fx$clusters, y))
  expect_identical(cluster(x, "kmm", k = 3, seed = 1, model = "adaptive")$clusters, f$clusters)
})

test_that("latent KMM: MIXMOD likelihood, BIC, posteriors, missing values", {
  set.seed(4); n <- 200; y <- rep(1:2, each = 100)
  x <- data.frame(a = rnorm(n, 2 * y), b = rnorm(n) * 10 + 50, g = factor(ifelse(runif(n) < 0.8, y, 3 - y)),
                  h = factor(sample(letters[1:3], n, TRUE)))
  f <- kmm(x, 2, seed = 1, transform = "none")
  th <- f$parameters
  # log-likelihood recomputed by hand on the original scale
  mu <- sweep(sweep(th$mu, 2, f$num_scale, "*"), 2, f$num_center, "+")
  lev <- f$factor_levels; L <- lengths(lev)
  dens <- vapply(1:2, function(g) {
    th$pi[g] * dnorm(x$a, mu[g, 1], sqrt(th$sigma2[1])) * dnorm(x$b, mu[g, 2], sqrt(th$sigma2[2])) *
      vapply(seq_len(n), function(i) prod(vapply(c("g", "h"), function(v) {
        e <- th$eps[[v]]; if (as.integer(x[[v]][i]) == th$modes[g, match(v, c("g", "h"))]) 1 - e else e / (L[[v]] - 1)
      }, 0)), 0)
  }, numeric(n))
  expect_equal(f$loglik, sum(log(rowSums(dens))), tolerance = 1e-6)
  expect_equal(f$bic, -2 * f$loglik + (1 + 2 * 2 + 2 + 2) * log(n))
  expect_equal(kmm(x, 2, seed = 1)$npar, f$npar + 2)
  expect_equal(unname(f$posterior), unname(dens / rowSums(dens)), tolerance = 1e-6)
  expect_gt(mclust::adjustedRandIndex(f$cluster, y), 0.5)  # Rmixmod reaches the same 0.61 here
  # missing values: dropped from the likelihood; an empty row gets the mixing proportions
  x2 <- x; x2[1, ] <- NA; x2$a[2:40] <- NA; x2$g[41:80] <- NA
  f2 <- cluster(x2, "kmm", k = 2, seed = 1)
  expect_equal(unname(f2$membership[1, ]), f2$fitted_object$parameters$pi)
  expect_identical(predict(f2, x2)$clusters, f2$clusters)
  expect_equal(unname(predict(f2, x2)$membership), unname(f2$membership), tolerance = 1e-10)
  expect_identical(certainty(f2)$basis[1], "membership")
})

test_that("latent KMM Yeo-Johnson: likelihood with Jacobian, recovery under skew, predict, inverse", {
  set.seed(7); n <- 300; y <- rep(1:3, each = 100)
  x <- data.frame(a = exp(rnorm(n, y, 0.6)), b = exp(rnorm(n, -y / 2, 0.6)) * 100, g = factor(ifelse(runif(n) < 0.7, y, 1)))
  f <- kmm(x, 3, seed = 1)
  th <- f$parameters
  z <- scale(as.matrix(x[c("a", "b")]))
  yy <- sapply(1:2, function(j) phynotype:::.kmm_yj(z[, j], th$yj[j]))
  jac <- sum(sapply(1:2, function(j) (th$yj[j] - 1) * sum(sign(z[, j]) * log1p(abs(z[, j]))))) - n * sum(log(f$num_scale))
  dens <- sapply(1:3, function(g) th$pi[g] * dnorm(yy[, 1], th$mu[g, 1], sqrt(th$s2[1])) * dnorm(yy[, 2], th$mu[g, 2], sqrt(th$s2[2])) *
    ifelse(as.integer(x$g) == th$modes[g, 1], 1 - th$eps[1], th$eps[1] / 2))
  expect_equal(f$loglik, sum(log(rowSums(dens))) + jac, tolerance = 1e-6)
  expect_true(all(th$yj < 0.7))  # log-normal variables: transform close to log
  expect_gt(mclust::adjustedRandIndex(f$cluster, y), mclust::adjustedRandIndex(kmm(x, 3, seed = 1, transform = "none")$cluster, y))
  fe <- kmm(x, 3, seed = 1, transform = "yj_em")
  expect_gt(mclust::adjustedRandIndex(fe$cluster, y), 0.5)
  # discrete variables (< 10 distinct values) are left untransformed
  xd <- cbind(x, d = as.numeric(sample(0:4, n, TRUE)))
  expect_identical(unname(kmm(xd, 3, seed = 1)$parameters$yj[["d"]]), 1)
  fc <- cluster(x, "kmm", k = 3, seed = 1)
  expect_identical(predict(fc, x)$clusters, fc$clusters)
  v <- c(-3, -0.5, 0, 0.7, 4)
  for (l in c(-1, 0, 0.5, 2, 3)) expect_equal(phynotype:::.kmm_yj_inv(phynotype:::.kmm_yj(v, l), l), v)
  expect_true(all(f$prototypes_original$num[, "a"] > 0))
})

test_that("distance KMM gives rows with no observed value the largest cluster", {
  set.seed(3); x <- data.frame(a = c(rnorm(30), rnorm(20, 4)), g = factor(rep(c("u", "v"), c(30, 20))))
  x[c(5, 40), ] <- NA
  for (mo in c("adaptive", "fixed")) {
    f <- kmm(x, 2, seed = 1, model = mo)
    expect_length(f$cluster, 50)
    expect_identical(f$cluster[c(5, 40)], rep(which.max(f$size[1:2] - tabulate(f$cluster[c(5, 40)], 2)), 2))
  }
})
