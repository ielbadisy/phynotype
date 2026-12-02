#' Plot a clustering dendrogram
#'
#' Draw the dendrogram from a hierarchical `cluster_fit` (fitted via
#' `"hclust"` or `"agnes"`) or the consensus hierarchical tree from a
#' `metacluster_fit`. Colored boxes show the clusters of the fit and the dashed
#' line shows where the tree is cut. Leaf labels are hidden by default when
#' there are more than 50 observations (set `labels` to show them).
#'
#' @param x A hierarchical `cluster_fit` or a `metacluster_fit` object.
#' @param ... Additional arguments passed to the base `plot()` method for
#'   `hclust` objects.
#'
#' @return The underlying `hclust` object, invisibly.
#'
#' @seealso [cluster()], [metacluster()], [plotconsensus()]
#'
#' @export
#'
#' @examples
#' d <- mixeddistance(iris[, 1:4])
#' fit <- cluster(d, method = "hclust", k = 3)
#' plotdendrogram(fit)
#'
#' mfit <- metacluster(iris[, 1:4], methods = c("kmeans", "hclust"),
#'                     k = 2:3, seed = 1)
#' plotdendrogram(mfit)
plotdendrogram <- function(x, ...) {
  UseMethod("plotdendrogram")
}

#' @export
plotdendrogram.cluster_fit <- function(x, ...) {
  hc <- if (inherits(x$fitted_object, "hclust")) x$fitted_object else x$extras$hclust
  if (!inherits(hc, "hclust")) {
    stop("`plotdendrogram()` is only available for hierarchical fits.", call. = FALSE)
  }
  draw_dendrogram(hc, x$clusters, main = "How do the clusters merge?", ...)
  invisible(hc)
}

#' @export
plotdendrogram.metacluster_fit <- function(x, ...) {
  draw_dendrogram(x$consensus_fit, x$final_clusters, main = "How do the consensus clusters merge?", ...)
  invisible(x$consensus_fit)
}

draw_dendrogram <- function(hc, cl, main, labels = if (length(cl) > 50L) FALSE else NULL,
                            xlab = "", sub = "Boxes = clusters; dashed line = where the tree is cut", ...) {
  graphics::plot(hc, main = main, labels = labels, xlab = xlab, sub = sub, ...)
  k <- length(unique(cl))
  if (k < length(cl)) {
    lev <- levels(cluster_factor(cl))
    cols <- cluster_colors(lev)
    graphics::abline(h = mean(rev(hc$height)[(k - 1L):k]), lty = 2, col = "grey40")
    # boxes are drawn from left to right, so colors follow the leaf order
    stats::rect.hclust(hc, k = k, cluster = cl, border = cols[as.character(unique(cl[hc$order]))])
    graphics::legend("topright", legend = lev, col = cols, lwd = 2, title = "Cluster", bty = "n")
  }
}
