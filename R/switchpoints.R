#' Switch points: the smallest one-feature change that moves an observation
#'
#' For each observation and feature, find the value closest to the observed one
#' at which the fitted rule assigns another cluster, with all other features
#' held fixed. A feature with no switch cannot move the observation on its own
#' within the observed range.
#'
#' Continuous features are searched over their training range on a regular grid
#' of `grid_size` values. The closest switch is then refined on finer grids
#' inside the grid step where it occurs. A switch region narrower than one grid
#' step can be missed, so increase `grid_size` for irregular rules such as
#' Gaussian mixtures or DBSCAN. Discrete numeric features (at most 10 distinct
#' values) are only moved to values seen in the training data. Categorical
#' features give one row per level that changes the cluster.
#'
#' Switch points describe the fitted rule, not the effect of an intervention.
#' When features are correlated, changing one alone can give an unrealistic
#' observation.
#'
#' @param object A `cluster_fit` object with prediction support.
#' @param new_data Row-by-feature data containing observations to explain.
#' @param features Optional character vector or numeric column index specifying
#'   features to search.
#' @param grid_size Number of grid values for continuous features.
#'
#' @return A `switch_points` object. Its `table` data frame is sorted by
#'   observation, then by the absolute size of the change in SD. Changes with
#'   no SD (categorical) come next, then features with no switch. Columns:
#'   `observation` (row index in `new_data`), `feature`, `from` and `to`
#'   (clusters; 0 is DBSCAN noise), `observed`, `switch_value` (the first value
#'   found in the new cluster, not rounded), `change` (in original units) and
#'   `change_sd` (in training SDs). `to`, `switch_value`, and the changes are
#'   `NA` when there is no switch. The two value columns are character if any
#'   searched feature is categorical.
#'
#' @seealso [ceterisparibus()] for the full profiles, [certainty()] for a
#'   one-number summary per observation.
#'
#' @export
#'
#' @examples
#' fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#' sw <- switchpoints(fit, iris[c(1, 51), 1:4])
#' sw
#' plot(sw)
switchpoints <- function(object, new_data, features = NULL, grid_size = 201L) {
  check_interpretable_fit(object)
  new_data <- prepare_interpretability_data(object, new_data, arg = "new_data")
  training <- prepare_interpretability_data(object, NULL)
  features <- match_interpretability_features(features, training)
  from <- stats::predict(object, new_data)$clusters

  search <- function(i, f) {
    x0 <- as.vector(new_data[i, f, drop = TRUE])
    if (is.factor(x0)) x0 <- as.character(x0)
    z <- make_feature_grid(training, f, grid_size = as.integer(grid_size))
    assign_at <- function(v) {
      d <- new_data[rep(i, length(v)), , drop = FALSE]
      d[, f] <- v
      stats::predict(object, d)$clusters
    }
    row <- function(to = NA_integer_, value = x0[NA], change = NA_real_, change_sd = NA_real_) {
      data.frame(observation = i, feature = f, from = from[i], to = to, observed = x0,
                 switch_value = value, change = change, change_sd = change_sd)
    }
    cl <- assign_at(z)
    hit <- which(cl != from[i])
    if (!length(hit)) return(row())
    if (!is.numeric(z)) return(row(cl[hit], z[hit]))
    best <- hit[which.min(abs(z[hit] - x0))]
    value <- z[best]; to <- cl[best]
    if (length(unique(training[, f])) > 10L) {
      # last value before the switch: the next grid point toward x0, or x0 itself
      between <- z[(z - x0) * (value - x0) >= 0 & abs(z - x0) < abs(value - x0)]
      start <- if (length(between)) between[which.max(abs(between - x0))] else x0
      for (r in 1:3) {
        fine <- seq(start, value, length.out = 101L)
        cf <- assign_at(fine)
        j <- which(cf != from[i])[1]
        value <- fine[j]; to <- cf[j]
        start <- fine[max(j - 1L, 1L)]
      }
    }
    row(to, value, value - x0, (value - x0) / stats::sd(training[, f]))
  }

  tasks <- expand.grid(f = features, i = seq_len(nrow(new_data)), stringsAsFactors = FALSE)
  table <- do.call(rbind, Map(search, tasks$i, tasks$f))
  table <- table[order(table$observation, is.na(table$to), abs(table$change_sd)), ]
  rownames(table) <- NULL
  structure(
    list(
      table = table,
      settings = list(
        observations = observation_names(new_data), features = features,
        clusters = sort(unique(object$clusters)), method = object$method
      )
    ),
    class = "switch_points"
  )
}

#' @export
print.switch_points <- function(x, ...) {
  cat("<switch_points>\n")
  cat("  Observations: ", length(x$settings$observations), "\n", sep = "")
  cat("  Features: ", length(x$settings$features), "\n", sep = "")
  print(round_results(x$table), row.names = FALSE)
  invisible(x)
}

#' Plot switch points
#'
#' Show, for each observation and feature, how far the feature must move (in
#' SD) to change the cluster. The color is the new cluster. Categorical
#' switches and features without a switch have no distance, so they are written
#' as text.
#'
#' @param x A `switch_points` object from [switchpoints()].
#' @param ... Unused.
#'
#' @return A `ggplot` object.
#'
#' @export
#'
#' @examples
#' fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#' plot(switchpoints(fit, iris[c(1, 51, 101), 1:4]))
plot.switch_points <- function(x, ...) {
  d <- x$table
  obs <- paste0("Obs. ", x$settings$observations, "\ncluster ",
                d$from[match(seq_along(x$settings$observations), d$observation)])
  d$panel <- factor(obs[d$observation], levels = unique(obs))
  lev <- levels(cluster_factor(character(), c(x$settings$clusters, stats::na.omit(d$to))))
  d$to_cluster <- factor(ifelse(d$to == 0L, "Noise", d$to), levels = lev)
  num <- d[!is.na(d$change_sd), ]
  txt <- d[is.na(d$change_sd), ]
  txt$label <- ifelse(is.na(txt$to), "no switch",
                      paste0(txt$switch_value, " (to ", ifelse(txt$to == 0L, "noise", txt$to), ")"))
  # several levels of one categorical feature share a line
  if (nrow(txt)) txt <- stats::aggregate(label ~ feature + panel, txt, paste, collapse = "\n")
  ggplot2::ggplot(num, ggplot2::aes(y = .data[["feature"]])) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.4) +
    (if (nrow(num)) list(
      ggplot2::geom_segment(
        ggplot2::aes(x = 0, xend = .data[["change_sd"]], yend = .data[["feature"]], color = .data[["to_cluster"]]),
        linewidth = 1
      ),
      ggplot2::geom_point(
        ggplot2::aes(x = .data[["change_sd"]], color = .data[["to_cluster"]]), size = 2.8, show.legend = TRUE
      ),
      scale_color_cluster(lev, name = "New cluster")
    )) +
    ggplot2::geom_text(
      data = txt, ggplot2::aes(x = -Inf, label = .data[["label"]]), hjust = -0.1, size = 3, lineheight = 0.9, color = "grey30"
    ) +
    ggplot2::facet_wrap(ggplot2::vars(.data[["panel"]])) +
    ggplot2::scale_y_discrete(limits = rev(x$settings$features)) +
    ggplot2::labs(
      title = "Smallest one-feature change that switches the cluster",
      subtitle = "Other features fixed; searched within the observed range",
      x = "Change needed (SD)", y = NULL
    ) +
    themephynotype() +
    ggplot2::theme(legend.position = "bottom")
}
