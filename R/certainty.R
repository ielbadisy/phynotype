#' Assignment certainty
#'
#' For each observation, give the assigned cluster, the closest alternative
#' cluster, and the gap between the two. Observations with a small gap are
#' borderline: their cluster should be read with caution.
#'
#' For distance-based methods, with \eqn{d_1} the distance to the assigned
#' cluster and \eqn{d_2} the smallest distance to another cluster,
#'
#' \deqn{gap = \frac{d_2 - d_1}{d_2}.}
#'
#' It is 0 on the boundary between two clusters and 1 on a cluster center. It
#' is a simplified silhouette that uses centers or prototypes, and it does not
#' depend on the score bandwidth used by [ceterisparibus()]. For Gaussian
#' mixtures, the gap is the difference between the two largest posterior
#' probabilities. The two scales cannot be compared with each other. The gap
#' describes the fitted rule. It does not show that the clusters are real or
#' stable; see [validate()].
#'
#' @param object A `cluster_fit` object whose predictions give distances or
#'   membership probabilities (every method with prediction except
#'   `"dbscan"`), with at least two clusters.
#' @param new_data Row-by-feature data. Defaults to the training data.
#' @param threshold Observations with a gap below this value are flagged as
#'   borderline. The default, 0.1, is a convention, not a tested cutoff.
#'
#' @return A `cluster_certainty` data frame (with a [plot()][plot.cluster_certainty]
#'   method) with one row per observation: `observation` (row
#'   index), `cluster` (predicted cluster), `alternative` (closest other
#'   cluster), `gap`, `basis` (`"distance"` or `"membership"`), and
#'   `borderline`.
#'
#' @seealso [switchpoints()] for the changes that move an observation,
#'   [plotsilhouette()], [membership()]
#'
#' @export
#'
#' @examples
#' fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#' cert <- certainty(fit)
#' head(cert[order(cert$gap), ])
#' table(cert$cluster, cert$borderline)
certainty <- function(object, new_data = NULL, threshold = 0.1) {
  new_data <- prepare_interpretability_data(object, new_data, arg = "new_data")
  pred <- stats::predict(object, new_data)
  basis <- if (is.null(pred$membership)) "distance" else "membership"
  m <- if (basis == "distance") pred$distances else pred$membership
  if (is.null(m) || NCOL(m) < 2L) {
    stop("`certainty()` needs distances or memberships for at least two clusters.", call. = FALSE)
  }
  m <- as.matrix(m)
  own <- cbind(seq_len(nrow(m)), pred$clusters)
  first <- m[own]
  m[own] <- if (basis == "distance") Inf else -Inf
  alt <- max.col(if (basis == "distance") -m else m, ties.method = "first")
  second <- m[cbind(seq_len(nrow(m)), alt)]
  gap <- if (basis == "distance") ifelse(second > 0, (second - first) / second, 0) else first - second
  out <- data.frame(
    observation = seq_len(nrow(m)),
    cluster = pred$clusters,
    alternative = alt,
    gap = round_results(gap),
    basis = basis,
    borderline = gap < threshold
  )
  structure(out, class = c("cluster_certainty", "data.frame"), threshold = threshold)
}

#' Plot assignment certainty
#'
#' Answer: how safely is each observation inside its cluster? Each dot is one
#' observation, placed by its gap to the closest other cluster, from 0 (on a
#' border, left) to 1 (on a center, right). The grey zone marks borderline
#' observations, and the number of them is written for each cluster.
#'
#' @param x A `cluster_certainty` object from [certainty()].
#' @param ... Unused.
#'
#' @return A `ggplot` object.
#'
#' @export
#'
#' @examples
#' fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#' plot(certainty(fit))
plot.cluster_certainty <- function(x, ...) {
  thr <- attr(x, "threshold")
  if (is.null(thr)) thr <- 0.1
  d <- as.data.frame(x)
  d$cluster <- cluster_factor(d$cluster)
  # spread the dots of a cluster vertically without randomness
  d$y <- as.integer(d$cluster) + 0.36 * (stats::ave(d$gap, d$cluster, FUN = function(g) (rank(g, ties.method = "first") * 0.618) %% 1) - 0.5)
  n_b <- tapply(d$borderline, d$cluster, sum)
  counts <- data.frame(y = seq_along(n_b), label = paste(n_b, "borderline"))
  ggplot2::ggplot(d, ggplot2::aes(x = .data[["gap"]], y = .data[["y"]], color = .data[["cluster"]])) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = thr, ymin = -Inf, ymax = Inf, fill = "grey88") +
    ggplot2::annotate("text", x = thr / 2, y = Inf, vjust = 1.3, label = "on a\nborder", size = 3, lineheight = 0.9) +
    ggplot2::geom_point(size = 1.8, alpha = 0.75) +
    ggplot2::geom_text(
      data = counts, ggplot2::aes(x = 1.03, y = .data[["y"]], label = .data[["label"]]),
      hjust = 0, size = 3.2, color = "grey20", inherit.aes = FALSE
    ) +
    scale_color_cluster(levels(d$cluster), guide = "none") +
    ggplot2::scale_y_continuous(breaks = seq_along(n_b), labels = names(n_b)) +
    ggplot2::scale_x_continuous(
      limits = c(min(0, d$gap), 1.25), breaks = c(0, 0.25, 0.5, 0.75, 1),
      labels = c("0\nborder", "0.25", "0.5", "0.75", "1\ncenter")
    ) +
    ggplot2::labs(
      title = "How safely is each observation inside its cluster?",
      subtitle = sprintf("%d of %d observations are on a border (gap < %s)", sum(d$borderline), nrow(d), format(thr)),
      x = if (d$basis[1] == "membership") "Gap between the two highest posterior probabilities" else "Relative gap to the closest other cluster",
      y = "Cluster"
    ) +
    themephynotype()
}
