test_that("plot_dendrogram returns the hclust object invisibly for a hierarchical cluster_fit", {
  d <- mixeddistance(iris[, 1:4])
  fit <- cluster(d, method = "hclust", k = 3)

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  out <- plotdendrogram(fit)

  expect_s3_class(out, "hclust")
  expect_identical(out, fit$fitted_object)
})

test_that("plot_dendrogram errors for non-hierarchical cluster_fit objects", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  expect_error(plotdendrogram(fit), "hierarchical fits")
})

test_that("plot_dendrogram returns the consensus hclust object for metacluster_fit", {
  mfit <- metacluster(
    iris[, 1:4],
    methods = c("kmeans", "hclust"),
    k = 2:3,
    seed = 1
  )

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  out <- plotdendrogram(mfit)

  expect_identical(out, mfit$consensus_fit)
})

test_that("plotdendrogram works on agnes fits", {
  skip_if_not_installed("cluster")
  fit <- cluster(iris[, 1:4], method = "agnes", k = 3)
  pdf(NULL); on.exit(dev.off())
  expect_s3_class(plotdendrogram(fit), "hclust")
})

test_that("plotdendrogram passes its arguments on", {
  pdf(NULL); on.exit(dev.off())
  fit <- cluster(iris[1:20, 1:4], method = "hclust", k = 2)
  expect_no_error(plotdendrogram(fit, labels = FALSE, hang = -1, ylab = "h"))
})
