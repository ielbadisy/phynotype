test_that("plot_silhouette returns a ggplot with one segment per observation", {
  skip_if_not_installed("cluster")
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  p <- plotsilhouette(fit)

  expect_s3_class(p, "ggplot")
  expect_true(inherits(p$layers[[1]]$geom, "GeomSegment"))
  expect_equal(nrow(p$data), nrow(iris))
  expect_equal(p$labels$title, "How well does each observation fit its cluster?")
})

test_that("plot.cluster_fit dispatches to plot_clusters", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  p <- plot(fit)

  expect_s3_class(p, "ggplot")
  expect_equal(p$labels$title, "Which observations group together?")
})

test_that("plotsilhouette sorts widths within clusters", {
  skip_if_not_installed("cluster")
  d <- plotsilhouette(cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1))$data
  expect_false(is.unsorted(as.integer(d$cluster)))
  expect_true(all(tapply(d$width, d$cluster, function(w) !is.unsorted(rev(w)))))
})

test_that("plotsilhouette leaves DBSCAN noise out", {
  fit <- cluster(iris[, 1:4], method = "dbscan", eps = 0.5, minPts = 5)
  p <- plotsilhouette(fit)
  keep <- which(fit$clusters != 0)
  ref <- cluster::silhouette(fit$clusters[keep], dist(iris[keep, 1:4]))[, "sil_width"]
  expect_setequal(p$data$row, keep)
  expect_equal(p$data$width, unname(ref[match(p$data$row, keep)]))
  expect_match(p$labels$subtitle, "17 noise points")
})
