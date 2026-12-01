#' Ceteris paribus profiles for clustering
#'
#' Compute individual conditional profiles for a fitted clustering rule. A
#' ceteris paribus profile varies one feature over a grid while holding all
#' other features fixed at an observed profile. It describes how the predicted
#' cluster assignment or a cluster score changes locally as a single feature is
#' perturbed.
#'
#' For observation \eqn{x_i}, feature \eqn{j}, and grid value \eqn{z}, define
#' \eqn{x_{i,-j}} as all coordinates of \eqn{x_i} except feature \eqn{j}. The
#' ceteris paribus profile is
#'
#' \deqn{
#'   CP_{i,j}(z) = g\{f(x_{i,-j}, z)\},
#' }
#'
#' where \eqn{f} is the fitted clustering rule and \eqn{g} extracts either the
#' predicted cluster label or a cluster-specific score. For methods that return
#' membership probabilities, the score is the predicted membership. For
#' distance-based methods, phynotype converts distances into normalized radial
#' similarity scores \eqn{\exp\{-d^2 / (2\sigma^2)\}}, normalized over
#' clusters, so that larger values indicate stronger association with a
#' cluster prototype. The bandwidth \eqn{\sigma} is the median distance of the
#' training rows to their nearest cluster center, fixed at fit time, so a row's
#' score does not depend on the other rows scored with it. These scores rank
#' the clusters for a row. They are not calibrated probabilities; see
#' [certainty()] for a measure that does not depend on \eqn{\sigma}.
#'
#' These profiles are local diagnostic curves. They should be interpreted as
#' behavior of the fitted clustering rule under controlled perturbation, not as
#' causal effects.
#'
#' @param object A `cluster_fit` object with prediction support.
#' @param new_data Row-by-feature data containing observations to explain.
#' @param features Optional character vector or numeric column index specifying
#'   features to profile.
#' @param grid Optional vector or named list of vectors giving profile values.
#'   If `NULL`, numeric features use a grid of `grid_size` values built as set
#'   by `grid_type`, and categorical features use their observed levels.
#' @param grid_size Number of grid values per feature when `grid = NULL`.
#' @param target Output target. `"cluster"` records predicted labels;
#'   `"score"` records a cluster-specific prediction score.
#' @param cluster Optional cluster whose score should be profiled when
#'   `target = "score"`. If `NULL`, each observation is profiled for its
#'   baseline predicted cluster.
#' @param parallel Logical; if `TRUE`, use `functionals::fmap()` when the
#'   suggested `functionals` package is installed.
#' @param cores Optional positive integer number of cores passed to
#'   `functionals::fmap()` when `parallel = TRUE`.
#' @param workers Optional number of workers passed to `functionals::fmap()`.
#'   Deprecated alias for `cores`.
#' @param progress Logical; if `TRUE`, request progress reporting from
#'   `functionals::fmap()`.
#' @param grid_type How the default numeric grid is built: `"uniform"`
#'   (default) uses equally spaced values over the observed range, so the tails
#'   are covered as densely as the centre; `"quantile"` uses equally spaced
#'   sample quantiles, which follow the data density and are sparse in the
#'   tails. Discrete features (at most 10 distinct values, and no more than
#'   `grid_size`) use their observed values.
#' @param ... Reserved for future extensions.
#'
#' @return A `ceteris_paribus` object with a tidy `profiles` data frame. Each
#'   row records: the observation index, the feature being varied, the grid
#'   value at that step, the predicted target (cluster label or score), the
#'   observed feature value, and the baseline prediction. The `scores` data
#'   frame holds what `plot()` draws: at each grid point, the assigned cluster
#'   and the score of every cluster.
#'
#' @seealso [limeexplain()] for local linear surrogate explanations,
#'   [featureimportance()] for global permutation importance,
#'   [switchpoints()] for the smallest change that moves an observation,
#'   [predict.cluster_fit()] which is used internally.
#'
#' @references
#' Biecek, P. and Burzykowski, T. (2021). *Explanatory Model Analysis*.
#' Chapman and Hall/CRC, Boca Raton. \url{https://ema.drwhy.ai/}
#'
#' Gosiewska, A. and Biecek, P. (2019). iBreakDown: Uncertainty of model
#' explanations for non-additive predictive models. *arXiv:1903.11420*.
#'
#' Apley, D.W. and Zhu, J. (2020). Visualizing the effects of predictor
#' variables in black box supervised learning models. *Journal of the Royal
#' Statistical Society: Series B*, **82**(4), 1059--1086.
#'
#' @export
#'
#' @examples
#' fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#' cp <- ceterisparibus(fit, iris[1:3, 1:4], features = 1:2, grid_size = 10)
#' head(cp$profiles)
ceterisparibus <- function(object,
                            new_data,
                            features = NULL,
                            grid = NULL,
                            grid_size = 101L,
                            target = c("cluster", "score"),
                            cluster = NULL,
                            parallel = FALSE,
                            cores = NULL,
                            workers = NULL,
                            progress = FALSE,
                            grid_type = c("uniform", "quantile"),
                            ...) {
  check_interpretable_fit(object)
  target <- match.arg(target)
  grid_type <- match.arg(grid_type)
  if (!is.numeric(grid_size) || length(grid_size) != 1L || grid_size < 2L || is.na(grid_size)) {
    stop("`grid_size` must be an integer greater than or equal to 2.", call. = FALSE)
  }
  new_data <- prepare_interpretability_data(object, new_data, arg = "new_data")
  training_data <- prepare_interpretability_data(object, NULL)
  features <- match_interpretability_features(features, training_data)

  baseline <- predict_interpretability(object, new_data)
  baseline_clusters <- baseline$prediction$clusters
  tasks <- expand.grid(observation = seq_len(nrow(new_data)), feature = features, stringsAsFactors = FALSE)
  task_rows <- split(tasks, seq_len(nrow(tasks)))

  worker <- function(task) {
    task <- task[1, , drop = FALSE]
    obs_id <- task$observation
    feature <- task$feature
    values <- make_feature_grid(training_data, feature, grid, as.integer(grid_size), grid_type)
    profile_data <- new_data[rep(obs_id, length(values)), , drop = FALSE]
    profile_data[, feature] <- values
    pred <- predict_interpretability(object, profile_data)
    if (target == "cluster") {
      out_value <- pred$prediction$clusters
      out_cluster <- pred$prediction$clusters
      baseline_value <- baseline_clusters[[obs_id]]
      baseline_cluster <- baseline_clusters[[obs_id]]
    } else {
      score_col <- cluster_score_column(pred$scores, cluster, fallback = baseline_clusters[[obs_id]])
      out_value <- pred$scores[, score_col]
      out_cluster <- rep(score_col, length(values))
      baseline_value <- baseline$scores[obs_id, score_col]
      baseline_cluster <- score_col
    }
    # categorical values are drawn at positions 1, 2, ... of their grid
    pos <- if (is.numeric(values)) values else seq_along(values)
    n <- length(pos)
    mid <- pos[-1] - diff(pos) / 2
    ends <- if (is.numeric(values) && n > 1L) pos[c(1L, n)] else c(pos[1] - 0.5, pos[n] + 0.5)
    obs_value <- as.vector(new_data[obs_id, feature, drop = TRUE])
    labels <- score_labels(pred$scores)
    scores <- data.frame(
      observation = obs_id,
      feature = feature,
      feature_value = values,
      position = pos,
      xmin = c(ends[1], mid),
      xmax = c(mid, ends[2]),
      observed = if (is.numeric(values)) obs_value else match(obs_value, values),
      assigned = as.character(pred$prediction$clusters),
      cluster = rep(labels, each = n),
      score = as.vector(pred$scores)
    )
    profile <- data.frame(
      observation = obs_id,
      feature = feature,
      feature_value = values,
      target = target,
      cluster = as.character(out_cluster),
      value = as.numeric(out_value),
      observed_value = as.vector(new_data[obs_id, feature, drop = TRUE]),
      baseline_value = as.numeric(baseline_value),
      baseline_cluster = as.character(baseline_cluster)
    )
    list(profile = profile, scores = scores, levels = if (is.numeric(values)) NULL else values)
  }

  pieces <- phynotype_map(task_rows, worker, parallel = parallel, cores = cores, workers = workers, progress = progress)
  profiles <- do.call(rbind, lapply(pieces, `[[`, "profile"))
  scores <- do.call(rbind, lapply(pieces, `[[`, "scores"))
  rownames(profiles) <- rownames(scores) <- NULL
  levels <- lapply(pieces[match(features, tasks$feature)], `[[`, "levels")
  new_ceteris_paribus(
    profiles = round_results(profiles),
    scores = scores,
    settings = list(
      features = features,
      levels = stats::setNames(levels, features),
      observations = observation_names(new_data),
      clusters = sort(unique(object$clusters)),
      target = target,
      cluster = cluster,
      grid_size = as.integer(grid_size),
      grid_type = grid_type,
      method = object$method,
      parallel = parallel,
      cores = cores,
      workers = workers
    )
  )
}

#' Plot ceteris paribus profiles
#'
#' Show where an observation would change cluster as one feature varies. The
#' color of the band is the assigned cluster, so a color change is a switch
#' point, and the dashed line is the observed value. A band of one color means
#' that this feature alone does not move the observation.
#'
#' With `target = "cluster"` there is one band per observation. With
#' `target = "score"` there is one row of panels per observation, and the lines
#' give the score of every cluster (or only of `cluster`, if it was set).
#'
#' @param x A `ceteris_paribus` object from [ceterisparibus()].
#' @param ... Unused.
#'
#' @return A `ggplot` object.
#'
#' @export
#'
#' @examples
#' fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#' plot(ceterisparibus(fit, iris[c(1, 51, 101), 1:4]))
#' plot(ceterisparibus(fit, iris[51, 1:4], target = "score"))
plot.ceteris_paribus <- function(x, ...) {
  s <- x$settings
  d <- x$scores
  obs <- paste("Obs.", s$observations)
  # categorical panels sit beyond every numeric value, so one x scale can label both
  base <- if (all(lengths(s$levels))) 0 else {
    num <- d$feature %in% s$features[!lengths(s$levels)]
    ceiling(2 * max(abs(unlist(d[num, c("xmin", "xmax", "observed")])), na.rm = TRUE)) + 100
  }
  width <- max(lengths(s$levels)) + 10
  offset <- ifelse(lengths(s$levels) > 0, base + width * seq_along(s$levels), 0)
  shift <- offset[match(d$feature, s$features)]
  for (v in c("position", "xmin", "xmax", "observed")) d[[v]] <- d[[v]] + shift
  ticks <- unlist(Map(function(l, o) stats::setNames(o + seq_along(l), l), unname(s$levels), offset))
  x_breaks <- function(lim) {
    inside <- ticks[ticks > lim[1] & ticks < lim[2]]
    if (length(inside)) unname(inside) else pretty(lim, 4)
  }
  x_labels <- function(b) ifelse(b %in% ticks, names(ticks)[match(b, ticks)], format(b, trim = TRUE, drop0trailing = TRUE))

  d$feature <- factor(d$feature, levels = s$features)
  d$row <- factor(obs[d$observation], levels = unique(obs))
  d$assigned <- cluster_factor(d$assigned, s$clusters)
  d$cluster <- cluster_factor(d$cluster, s$clusters)
  band <- d[!duplicated(d[c("observation", "feature", "position")]), ]
  seen <- d[!duplicated(d[c("observation", "feature")]), ]
  p <- ggplot2::ggplot() +
    scale_fill_cluster(levels(d$cluster), name = "Assigned cluster") +
    ggplot2::scale_x_continuous(breaks = x_breaks, labels = x_labels) +
    themephynotype() +
    ggplot2::theme(legend.position = "bottom")
  if (length(ticks)) p <- p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))

  if (identical(s$target, "cluster")) {
    n_obs <- length(obs)
    band$y <- n_obs + 1 - band$observation
    seen$y <- n_obs + 1 - seen$observation
    return(
      p +
        ggplot2::geom_rect(
          data = band,
          ggplot2::aes(
            xmin = .data[["xmin"]], xmax = .data[["xmax"]],
            ymin = .data[["y"]] - 0.35, ymax = .data[["y"]] + 0.35, fill = .data[["assigned"]]
          ),
          show.legend = TRUE
        ) +
        ggplot2::geom_segment(
          data = seen,
          ggplot2::aes(
            x = .data[["observed"]], xend = .data[["observed"]],
            y = .data[["y"]] - 0.45, yend = .data[["y"]] + 0.45
          ),
          linetype = "dashed", linewidth = 0.7, na.rm = TRUE
        ) +
        ggplot2::scale_y_continuous(breaks = seq_len(n_obs), labels = rev(obs)) +
        ggplot2::facet_wrap(ggplot2::vars(.data[["feature"]]), scales = "free_x") +
        ggplot2::labs(
          title = "Ceteris paribus profiles",
          subtitle = "Color change = switch to another cluster; dashed line = observed value",
          x = "Feature value", y = NULL
        )
    )
  }

  lines <- if (is.null(s$cluster)) d else d[d$cluster == sub("^cluster_", "", s$cluster), ]
  few <- stats::ave(lines$position, lines$observation, lines$feature, lines$cluster, FUN = length) <= 10
  p +
    ggplot2::geom_rect(
      data = band,
      ggplot2::aes(xmin = .data[["xmin"]], xmax = .data[["xmax"]], ymin = 0, ymax = 1, fill = .data[["assigned"]]),
      alpha = 0.2, show.legend = c(fill = TRUE, colour = FALSE)
    ) +
    ggplot2::geom_line(
      data = lines,
      ggplot2::aes(x = .data[["position"]], y = .data[["score"]], color = .data[["cluster"]]),
      linewidth = 0.8
    ) +
    ggplot2::geom_point(
      data = lines[few, ],
      ggplot2::aes(x = .data[["position"]], y = .data[["score"]], color = .data[["cluster"]]),
      size = 1.8
    ) +
    ggplot2::geom_vline(
      data = seen, ggplot2::aes(xintercept = .data[["observed"]]),
      linetype = "dashed", linewidth = 0.4, na.rm = TRUE
    ) +
    scale_color_cluster(levels(d$cluster), name = "Cluster score") +
    (if (length(obs) > 1L) {
      ggplot2::facet_grid(ggplot2::vars(.data[["row"]]), ggplot2::vars(.data[["feature"]]), scales = "free_x")
    } else {
      ggplot2::facet_wrap(ggplot2::vars(.data[["feature"]]), scales = "free_x")
    }) +
    ggplot2::labs(
      title = paste0("Ceteris paribus profiles", if (length(obs) == 1L) paste0(": ", obs)),
      subtitle = "Background = assigned cluster; dashed line = observed value",
      x = "Feature value", y = "Cluster score"
    )
}
