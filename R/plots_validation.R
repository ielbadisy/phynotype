#' Plot silhouette widths
#'
#' Display observation-level silhouette widths colored by cluster, grouped by
#' cluster and sorted by decreasing width within each cluster. Observations
#' with negative widths lie closer to a neighboring cluster than to their own
#' and may be misclassified. The dashed line is the overall mean width, and the
#' legend gives the mean width and size of each cluster. DBSCAN noise points are
#' not a cluster, so they are left out. The `row` column of the plot data gives the
#' original row index.
#'
#' @param x A `cluster_fit` object.
#' @param ... Unused.
#'
#' @return A `ggplot` object.
#'
#' @seealso [validate()]
#'
#' @export
#'
#' @examples
#' if (requireNamespace("cluster", quietly = TRUE)) {
#'   fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#'   plotsilhouette(fit)
#' }
plotsilhouette <- function(x, ...) {
  UseMethod("plotsilhouette")
}

#' @export
plotsilhouette.cluster_fit <- function(x, ...) {
  if (!requireNamespace("cluster", quietly = TRUE)) {
    stop("Package `cluster` is required for silhouette plots.", call. = FALSE)
  }
  data <- metric_basis(x$data_info$original_data, x$data_info)
  keep <- which(x$clusters != 0L)
  if (length(unique(x$clusters[keep])) < 2L) {
    stop("Silhouette plots need at least two clusters.", call. = FALSE)
  }
  sil <- cluster::silhouette(as.integer(x$clusters[keep]), stats::dist(data[keep, , drop = FALSE]))
  # classic silhouette layout: clusters in turn, widths decreasing within each
  o <- order(sil[, "cluster"], -sil[, "sil_width"])
  sil_df <- data.frame(
    observation = seq_along(o),
    row = keep[o],
    cluster = factor(sil[o, "cluster"]),
    width = sil[o, "sil_width"]
  )
  lev <- levels(sil_df$cluster)
  means <- tapply(sil_df$width, sil_df$cluster, mean)
  n_noise <- length(x$clusters) - length(keep)
  ggplot2::ggplot(
    sil_df,
    ggplot2::aes(
      x = .data[["observation"]],
      xend = .data[["observation"]],
      y = 0,
      yend = .data[["width"]],
      color = .data[["cluster"]]
    )
  ) +
    ggplot2::geom_segment(linewidth = 0.7) +
    ggplot2::geom_hline(yintercept = mean(sil_df$width), linetype = "dashed", linewidth = 0.4) +
    ggplot2::labs(
      title = "How well does each observation fit its cluster?",
      subtitle = paste0(
        "Mean width ", sprintf("%.2f", mean(sil_df$width)), " (dashed). Best fit: cluster ", names(which.max(means)),
        sprintf(" (%.2f). ", max(means)), sum(sil_df$width < 0), " below 0, closer to another cluster",
        if (n_noise > 0L) paste0("; ", n_noise, " noise points left out")
      ),
      x = "Observation (sorted within cluster)", y = "Silhouette width", color = "Cluster: mean (n)"
    ) +
    scale_color_cluster(lev, labels = sprintf("%s: %.2f (%d)", lev, means, as.integer(table(sil_df$cluster)))) +
    themephynotype()
}

#' @export
plot.cluster_fit <- function(x, ...) {
  plotclusters(x, ...)
}
