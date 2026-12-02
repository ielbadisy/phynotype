two_groups <- function(n = 300, sd = 2) {
  set.seed(2)
  g <- rbind(matrix(rnorm(2 * n, 0, sd), n), matrix(rnorm(2 * n, 8, sd), n))
  rbind(g, (colMeans(g[1:n, ]) + colMeans(g[n + 1:n, ])) / 2)
}

test_that("uncertainty() returns consistent tables", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  u <- uncertainty(fit, n_boot = 30, seed = 1)
  expect_s3_class(u, "cluster_uncertainty")
  expect_equal(unname(rowSums(u$membership)), rep(1, 150))
  al <- u$allocation
  expect_equal(al$p_cluster, u$membership[cbind(1:150, match(as.character(fit$clusters), colnames(u$membership)))])
  expect_true(all(al$p_cluster + al$p_alternative <= 1 + 1e-12))
  expect_equal(al$verdict == "secure", al$p_cluster >= 0.9)
  cl <- u$clusters
  expect_equal(cl$size, as.vector(table(fit$clusters)) / 150)
  expect_true(all(cl$size_lower <= cl$size & cl$size <= cl$size_upper))
  expect_true(all(cl$jaccard >= 0 & cl$jaccard <= 1))
  pr <- u$profiles
  expect_equal(nrow(pr), 3 * 4)
  expect_true(all(pr$lower <= pr$mean & pr$mean <= pr$upper))
  ex <- explore(fit)$profile_table
  expect_equal(pr$mean[order(pr$cluster, pr$feature)], ex$mean[order(ex$cluster, ex$feature)])
  expect_length(u$ari, 30)
  expect_identical(uncertainty(fit, n_boot = 30, seed = 1), u)
  expect_output(print(u), "secure")
})

test_that("allocation probabilities follow the geometry", {
  x <- two_groups()
  u <- uncertainty(cluster(x, method = "kmeans", k = 2, seed = 1), n_boot = 200, seed = 1)
  far <- c(sqrt(rowSums(sweep(x[-601, ], 2, x[601, ])^2)) > 5, FALSE)
  expect_true(all(u$allocation$p_cluster[far] == 1))
  expect_gt(u$allocation$p_cluster[601], 0.3)
  expect_lt(u$allocation$p_cluster[601], 0.7)
  expect_true(all(u$clusters$jaccard > 0.99))
  expect_true(all(u$clusters$verdict == "highly stable"))
})

test_that("subsampling, noise, mixed data, and parallel runs work", {
  x <- iris[, 1:4]
  db <- uncertainty(cluster(x, method = "dbscan", eps = 0.5, minPts = 5), n_boot = 20, seed = 1, resample = "subsample")
  expect_true("0" %in% colnames(db$membership))
  expect_false("0" %in% db$clusters$cluster)
  mix <- data.frame(iris[, 1:3], sp = iris$Species)
  kp <- uncertainty(cluster(mix, method = "kproto", k = 3, seed = 1), n_boot = 5, seed = 1)
  sh <- kp$profiles[kp$profiles$share, ]
  expect_true(nrow(sh) > 0 && all(sh$lower >= 0 & sh$upper <= 1))
  expect_error(uncertainty(cluster(dist(x), method = "pam", k = 3)), "distance object")
  skip_on_cran()
  fit <- cluster(x, method = "kmeans", k = 3, seed = 1)
  expect_identical(
    uncertainty(fit, n_boot = 10, seed = 4, parallel = TRUE, cores = 2)$membership,
    uncertainty(fit, n_boot = 10, seed = 4)$membership
  )
})

test_that("uncertainty plots render with question titles", {
  fit <- cluster(iris[, 1:4], method = "agnes", k = 3)
  u <- uncertainty(fit, n_boot = 30, seed = 1)
  db <- uncertainty(cluster(iris[, 1:4], method = "dbscan", eps = 0.5, minPts = 5), n_boot = 20, seed = 1)
  pdf(NULL); on.exit(dev.off())
  for (t in c("allocation", "stability", "profiles")) {
    expect_no_warning(print(plot(u, type = t)))
    expect_no_warning(print(plot(db, type = t)))
  }
  expect_equal(plot(u)$labels$title, "How sure are we of each observation's cluster?")
  expect_match(plot(u)$labels$subtitle, sprintf("%d of 150 stay", sum(u$allocation$p_cluster < 0.9)))
  w <- u$clusters[which.min(u$clusters$jaccard), ]
  expect_match(plot(u, type = "stability")$labels$subtitle, sprintf("^Least stable: cluster %s \\(%.2f", w$cluster, w$jaccard))
  expect_equal(plot(u, type = "profiles")$labels$title, "How precisely do we know each cluster's profile?")
})

test_that("uncertainty() supports metacluster fits", {
  mf <- metacluster(iris[, 1:4], methods = c("kmeans", "pam"), k = 2:4, seed = 1)
  u <- uncertainty(mf, n_boot = 15, seed = 1)
  expect_s3_class(u, "cluster_uncertainty")
  expect_equal(u$clusters$cluster, as.character(sort(unique(mf$final_clusters))))
  expect_equal(u$clusters$size, as.vector(table(mf$final_clusters)) / 150)
  drawn <- !is.na(u$allocation$p_cluster)
  expect_gt(mean(drawn), 0.95)
  expect_equal(unname(rowSums(u$membership[drawn, , drop = FALSE])), rep(1, sum(drawn)))
  expect_true(all(u$clusters$jaccard > 0.5))
  expect_identical(uncertainty(mf, n_boot = 15, seed = 1), u)
  pdf(NULL); on.exit(dev.off())
  for (t in c("allocation", "stability", "profiles")) expect_no_warning(print(plot(u, type = t)))
})
