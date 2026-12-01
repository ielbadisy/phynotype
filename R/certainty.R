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
#' @return A data frame with one row per observation: `observation` (row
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
  data.frame(
    observation = seq_len(nrow(m)),
    cluster = pred$clusters,
    alternative = alt,
    gap = round_results(gap),
    basis = basis,
    borderline = gap < threshold
  )
}
