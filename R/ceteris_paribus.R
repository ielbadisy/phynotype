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
#' @param n_boot Number of bootstrap resamples for border intervals; 0 (default)
#'   skips them. Each resample refits the clustering with the same settings (as
#'   in [uncertainty()]), and the border between the same two clusters closest
#'   to the original one gives a location; the interval is the percentile
#'   interval of these locations. Only continuous features get intervals.
#' @param level Confidence level of the border intervals.
#' @param seed Optional integer seed for the resamples.
#' @param ... Reserved for future extensions.
#'
#' @return A `ceteris_paribus` object with a tidy `profiles` data frame. Each
#'   row records: the observation index, the feature being varied, the grid
#'   value at that step, the predicted target (cluster label or score), the
#'   observed feature value, and the baseline prediction. The `scores` data
#'   frame holds what `plot()` draws: at each grid point, the assigned cluster
#'   and the score of every cluster. The `borders` data frame gives, for
#'   numeric features, each change of cluster along the grid: the last value
#'   in the left cluster (`left_value`), the first value in the right cluster
#'   (`right_value`), and the two clusters. For continuous features the two
#'   values are refined to within about 1e-5 of the grid step (`exact = TRUE`);
#'   for discrete features they are the two grid values on either side. With
#'   `n_boot > 0`, `borders` also has `lower` and `upper` (the bootstrap
#'   interval) and `present` (the share of resamples that have this border).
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
                            n_boot = 0L,
                            level = 0.95,
                            seed = NULL,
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
    # borders between grid points; continuous features are refined to the exact value
    cl <- pred$prediction$clusters
    k <- if (is.numeric(values)) which(cl[-1] != cl[-n]) else integer()
    exact <- length(unique(training_data[, feature])) > 10L
    ends <- vapply(k, function(j) {
      if (exact) refine_border(object, new_data[obs_id, , drop = FALSE], feature, values[j], values[j + 1L])
      else values[c(j, j + 1L)]
    }, numeric(2))
    borders <- data.frame(
      observation = rep(obs_id, length(k)), feature = rep(feature, length(k)),
      left_value = ends[1, ], right_value = ends[2, ],
      left = as.character(cl[k]), right = as.character(cl[k + 1L]), exact = rep(exact, length(k))
    )
    list(profile = profile, scores = scores, borders = borders, levels = if (is.numeric(values)) NULL else values)
  }

  pieces <- phynotype_map(task_rows, worker, parallel = parallel, cores = cores, workers = workers, progress = progress)
  profiles <- do.call(rbind, lapply(pieces, `[[`, "profile"))
  scores <- do.call(rbind, lapply(pieces, `[[`, "scores"))
  borders <- do.call(rbind, lapply(pieces, `[[`, "borders"))
  rownames(borders) <- NULL
  if (n_boot > 0 && any(borders$exact)) {
    if (inherits(object$data_info$original_data, "dist")) {
      stop("Border intervals need a fit on row-by-feature data, not a distance object.", call. = FALSE)
    }
    grids <- lapply(stats::setNames(features, features), function(f) {
      make_feature_grid(training_data, f, grid, as.integer(grid_size), grid_type)
    })
    borders <- border_intervals(object, new_data, borders, grids, n_boot, level, seed, parallel, cores)
  }
  rownames(profiles) <- rownames(scores) <- NULL
  levels <- lapply(pieces[match(features, tasks$feature)], `[[`, "levels")
  new_ceteris_paribus(
    profiles = round_results(profiles),
    scores = scores,
    borders = borders,
    settings = list(
      assigned = as.character(baseline_clusters),
      sds = vapply(features, function(f) {
        v <- training_data[, f]
        if (is.numeric(v)) stats::sd(v) else NA_real_
      }, numeric(1)),
      features = features,
      levels = stats::setNames(levels, features),
      observations = observation_names(new_data),
      clusters = sort(unique(object$clusters)),
      target = target,
      cluster = cluster,
      grid_size = as.integer(grid_size),
      grid_type = grid_type,
      n_boot = n_boot,
      level = level,
      method = object$method,
      parallel = parallel,
      cores = cores,
      workers = workers
    )
  )
}

# Narrow the bracket [a, b] around a change of cluster with three finer grids.
# Bootstrap interval of each exact border: on every refit, find the borders of
# the same observation and feature, keep the one between the same two clusters
# closest to the original, and take percentiles of its location.
border_intervals <- function(object, new_data, borders, grids, n_boot, level, seed, parallel, cores) {
  keys <- unique(borders[borders$exact, c("observation", "feature")])
  seeds <- with_seed(seed, sample.int(.Machine$integer.max, n_boot))
  one <- function(s) {
    r <- resample_fit(object, s)
    do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
      o <- keys$observation[i]
      f <- keys$feature[i]
      v <- grids[[f]]
      d <- new_data[rep(o, length(v)), , drop = FALSE]
      d[, f] <- v
      cl <- as.character(stats::predict(r$fit, d)$clusters)
      k <- which(cl[-1] != cl[-length(v)])
      if (!length(k)) return(NULL)
      at <- vapply(k, function(j) mean(refine_border(r$fit, new_data[o, , drop = FALSE], f, v[j], v[j + 1L])), numeric(1))
      lab <- function(z) ifelse(is.na(r$map[z]), "other", unname(r$map[z]))
      data.frame(b = s, observation = o, feature = f, value = at, left = lab(cl[k]), right = lab(cl[k + 1L]))
    }))
  }
  boot <- do.call(rbind, phynotype_map(seeds, one, parallel = parallel, cores = cores))
  a <- (1 - level) / 2
  st <- t(vapply(seq_len(nrow(borders)), function(i) {
    br <- borders[i, ]
    if (!br$exact || is.null(boot)) return(c(NA, NA, NA))
    m <- boot[boot$observation == br$observation & boot$feature == br$feature & boot$left == br$left & boot$right == br$right, ]
    if (!nrow(m)) return(c(NA, NA, 0))
    v0 <- (br$left_value + br$right_value) / 2
    near <- vapply(split(m$value, m$b), function(z) z[which.min(abs(z - v0))], numeric(1))
    c(stats::quantile(near, c(a, 1 - a), names = FALSE), length(near) / n_boot)
  }, numeric(3)))
  borders$lower <- st[, 1]
  borders$upper <- st[, 2]
  borders$present <- st[, 3]
  borders
}

refine_border <- function(object, row, feature, a, b) {
  for (r in 1:3) {
    z <- seq(a, b, length.out = 51L)
    d <- row[rep(1L, 51L), , drop = FALSE]
    d[, feature] <- z
    cl <- stats::predict(object, d)$clusters
    j <- which(cl != cl[1])[1]
    if (is.na(j)) break
    a <- z[j - 1L]; b <- z[j]
  }
  c(a, b)
}

#' Plot ceteris paribus profiles
#'
#' The default `"map"` style answers one question: what single change of one
#' feature would move the observation to another cluster? Each bar is one
#' feature over its observed range, with the other features unchanged. The
#' color is the cluster the observation would be in at that value, and the
#' color fades where the observation is close to a border (the gap between the
#' two highest cluster scores is small). The triangle is the observed value,
#' black ticks are the borders (with their value for continuous features), and
#' the sentence above each bar gives the closest move. Bars are sorted from the
#' smallest move, in SD, to features that cannot move the observation alone.
#'
#' The `"profiles"` style draws the score curves: with `target = "cluster"`
#' one band per observation, with `target = "score"` the score of every cluster
#' (or only of `cluster`, if it was set) over a background colored by the
#' assigned cluster.
#'
#' @param x A `ceteris_paribus` object from [ceterisparibus()].
#' @param style `"map"` (default) or `"profiles"`.
#' @param ... Unused.
#'
#' @return A `ggplot` object.
#'
#' @export
#'
#' @examples
#' fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#' plot(ceterisparibus(fit, iris[51, 1:4]))
#' plot(ceterisparibus(fit, iris[c(1, 51), 1:4]))
#' plot(ceterisparibus(fit, iris[51, 1:4], target = "score"), style = "profiles")
plot.ceteris_paribus <- function(x, style = c("map", "profiles"), ...) {
  style <- match.arg(style)
  if (style == "map") cp_map(x) else cp_profiles(x)
}

cluster_name <- function(cl) ifelse(cl %in% c("0", "Noise"), "noise", paste("cluster", cl))

# Opaque mix of a color with white: adjacent tiles then join without seams.
blend_white <- function(col, a) {
  m <- grDevices::col2rgb(col) / 255
  grDevices::rgb(t(m * rep(a, each = 3) + (1 - rep(a, each = 3))))
}

fmt_value <- function(v) trimws(formatC(v, digits = 3, format = "fg"))

# Scores with categorical features moved to positions beyond every numeric
# value, so one continuous x scale can hold both kinds of panels.
cp_layout <- function(x) {
  s <- x$settings
  d <- x$scores
  cat_f <- lengths(s$levels) > 0
  base <- if (all(cat_f)) 0 else {
    num <- d$feature %in% s$features[!cat_f]
    ceiling(2 * max(abs(unlist(d[num, c("xmin", "xmax", "observed")])), na.rm = TRUE)) + 100
  }
  width <- max(lengths(s$levels)) + 10
  offset <- ifelse(cat_f, base + width * seq_along(s$levels), 0)
  shift <- offset[match(d$feature, s$features)]
  for (v in c("position", "xmin", "xmax", "observed")) d[[v]] <- d[[v]] + shift
  ticks <- unlist(Map(function(l, o) stats::setNames(o + seq_along(l), l), unname(s$levels), offset))
  d$assigned <- cluster_factor(d$assigned, s$clusters)
  d$cluster <- cluster_factor(d$cluster, s$clusters)
  list(d = d, ticks = ticks, categorical = s$features[cat_f], obs = paste("Obs.", s$observations))
}

# Closest move of one observation along one feature, as a sentence.
cp_move <- function(g, x) {
  s <- x$settings
  i <- g$observation[1]; f <- as.character(g$feature[1]); now <- s$assigned[i]
  if (f %in% names(s$levels)[lengths(s$levels) > 0]) {
    lev <- s$levels[[f]]
    away <- g[as.character(g$assigned) != now & !duplicated(g$position), ]
    if (!nrow(away)) return(data.frame(text = "cannot move it alone", ease = Inf))
    to <- paste0(lev[away$position - min(g$position) + 1L], " (", cluster_name(as.character(away$assigned)), ")")
    return(data.frame(text = paste("changing it to", paste(to, collapse = " or "), "moves it"), ease = 1e6))
  }
  x0 <- g$observed[1]
  b <- x$borders[x$borders$observation == i & x$borders$feature == f, ]
  if (!nrow(b)) return(data.frame(text = "cannot move it alone within the observed range", ease = Inf))
  right <- b$left_value >= x0
  v <- ifelse(right, b$right_value, b$left_value)
  j <- which.min(abs(v - x0))
  change <- (v[j] - x0) / s$sds[[f]]
  ci <- if (!is.null(b$lower) && !is.na(b$lower[j])) sprintf(" [%s, %s]", fmt_value(b$lower[j]), fmt_value(b$upper[j])) else ""
  data.frame(
    text = sprintf("%s to %s%s moves it to %s (%+.2f SD)", fmt_value(x0), fmt_value(v[j]), ci,
                   cluster_name(if (right[j]) b$right[j] else b$left[j]), change),
    ease = abs(change)
  )
}

cp_map <- function(x) {
  s <- x$settings
  lay <- cp_layout(x)
  key <- c("observation", "feature", "position")
  # fade where the two highest cluster scores are close
  d <- lay$d
  margin <- stats::aggregate(list(margin = d$score), d[key], function(v) {
    v <- sort(v, decreasing = TRUE)
    v[1] - c(v[-1], 0)[1]
  })
  band <- merge(d[!duplicated(d[key]), ], margin, by = key)
  band <- band[order(band$observation, band$feature, band$position), ]
  moves <- do.call(rbind, lapply(split(band, list(band$observation, band$feature), drop = TRUE), function(g) {
    data.frame(observation = g$observation[1], feature = g$feature[1], cp_move(g, x))
  }))
  ease <- tapply(moves$ease, moves$feature, min)
  order_f <- names(sort(ease[s$features]))
  n_obs <- length(lay$obs)
  panel <- function(o, f) {
    lab <- if (n_obs > 1L) paste0(lay$obs[o], " (", cluster_name(s$assigned[o]), "): ", f) else f
    factor(lab, levels = unique(unlist(lapply(order_f, function(ff) {
      if (n_obs > 1L) paste0(lay$obs, " (", cluster_name(s$assigned), "): ", ff) else ff
    }))))
  }
  band$panel <- panel(band$observation, band$feature)
  band$fill <- blend_white(cluster_colors(levels(band$assigned))[as.character(band$assigned)],
                           0.15 + 0.85 * pmin(pmax(band$margin, 0), 1))
  band$xmax <- band$xmax + 0.004 * (band$xmax - band$xmin)
  moves$panel <- panel(moves$observation, moves$feature)

  # name each run of one cluster at its centre, when it is wide enough to hold the name
  num_band <- band[!band$feature %in% lay$categorical, ]
  runs <- do.call(rbind, lapply(split(num_band, num_band$panel, drop = TRUE), function(g) {
    r <- cumsum(c(TRUE, g$assigned[-1] != g$assigned[-nrow(g)]))
    w <- diff(range(g$xmin, g$xmax))
    do.call(rbind, lapply(split(g, r), function(h) {
      data.frame(panel = h$panel[1], assigned = h$assigned[1], x = (min(h$xmin) + max(h$xmax)) / 2,
                 wide = (max(h$xmax) - min(h$xmin)) / w > 0.08)
    }))
  }))
  cats <- band[band$feature %in% lay$categorical, ]
  cats$label <- if (nrow(cats)) {
    paste0(names(lay$ticks)[match(cats$position, lay$ticks)], "\n", cluster_name(as.character(cats$assigned)))
  } else character()
  b <- x$borders
  b$panel <- panel(b$observation, b$feature)
  b$x <- ifelse(b$exact, b$right_value, (b$left_value + b$right_value) / 2)
  boot <- isTRUE(s$n_boot > 0) && !is.null(b$lower)
  bands <- if (boot) b[!is.na(b$lower), ] else b[0, ]
  band_layer <- if (nrow(bands)) {
    ggplot2::geom_rect(
      data = bands, ggplot2::aes(xmin = .data[["lower"]], xmax = .data[["upper"]], ymin = -0.06, ymax = 1.06),
      fill = "white", alpha = 0.55, color = "grey20", linetype = "dashed", linewidth = 0.35
    )
  }
  seen <- band[!duplicated(band$panel), ]
  seen$label <- ifelse(seen$feature %in% lay$categorical, "now", paste("now", fmt_value(seen$observed)))
  if (nrow(bands)) {
    inside <- vapply(seq_len(nrow(seen)), function(i) {
      z <- bands[bands$observation == seen$observation[i] & bands$feature == seen$feature[i], ]
      any(seen$observed[i] >= z$lower & seen$observed[i] <= z$upper)
    }, logical(1))
    seen$label[inside] <- paste0(seen$label[inside], ", inside band")
  }
  # categorical observed values were shifted with the positions
  title <- if (n_obs == 1L) {
    sprintf("%s is in %s. What single change would move it?", lay$obs, cluster_name(s$assigned))
  } else {
    "What single change would move each observation to another cluster?"
  }

  ggplot2::ggplot() +
    ggplot2::geom_rect(
      data = band,
      ggplot2::aes(xmin = .data[["xmin"]], xmax = .data[["xmax"]], ymin = 0, ymax = 1, fill = .data[["fill"]])
    ) +
    ggplot2::geom_text(
      data = runs[runs$wide, ], ggplot2::aes(x = .data[["x"]], y = 0.5, label = cluster_name(as.character(.data[["assigned"]]))),
      size = 3.3, fontface = "bold", color = "grey15"
    ) +
    ggplot2::geom_text(
      data = cats, ggplot2::aes(x = .data[["position"]], y = 0.5, label = .data[["label"]]),
      size = 3.1, fontface = "bold", color = "grey15", lineheight = 0.9
    ) +
    ggplot2::geom_segment(
      data = cats[cats$position != stats::ave(cats$position, cats$panel, FUN = min), ],
      ggplot2::aes(x = .data[["xmin"]], xend = .data[["xmin"]], y = 0, yend = 1), color = "white", linewidth = 1.5
    ) +
    band_layer +
    ggplot2::geom_segment(
      data = b, ggplot2::aes(x = .data[["x"]], xend = .data[["x"]], y = -0.12, yend = 1.12), linewidth = 0.5
    ) +
    ggplot2::geom_text(
      data = b[b$exact, ], ggplot2::aes(x = .data[["x"]], y = 1.3, label = fmt_value(.data[["x"]])), size = 2.9,
      check_overlap = TRUE
    ) +
    ggplot2::geom_point(
      data = seen, ggplot2::aes(x = .data[["observed"]], y = -0.3), shape = 17, size = 3.4, na.rm = TRUE
    ) +
    ggplot2::geom_text(
      data = seen, ggplot2::aes(x = .data[["observed"]], y = -0.62, label = .data[["label"]]), size = 2.9, na.rm = TRUE
    ) +
    ggplot2::geom_text(
      data = moves, ggplot2::aes(x = -Inf, y = 1.75, label = .data[["text"]]), hjust = -0.02, size = 3.3
    ) +
    ggplot2::facet_wrap(ggplot2::vars(.data[["panel"]]), ncol = n_obs, scales = "free_x") +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_x_continuous(breaks = function(lim) if (any(lay$ticks > lim[1] & lay$ticks < lim[2])) NULL else pretty(lim, 5)) +
    ggplot2::scale_y_continuous(limits = c(-0.8, 2), breaks = NULL) +
    ggplot2::labs(
      title = title,
      subtitle = paste0(
        "Each bar: the cluster at each value of one feature, the others unchanged. Faded = near a border.",
        if (boot) sprintf("\nDashed bands and [ ] = %.0f%% bootstrap intervals of the borders (%d resamples): inside one, the cluster is uncertain.",
                          100 * s$level, s$n_boot)
      ),
      x = NULL, y = NULL
    ) +
    themephynotype() +
    ggplot2::theme(
      axis.line.y = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(hjust = 0, size = 10)
    )
}

cp_profiles <- function(x) {
  s <- x$settings
  lay <- cp_layout(x)
  d <- lay$d
  ticks <- lay$ticks
  obs <- lay$obs
  x_breaks <- function(lim) {
    inside <- ticks[ticks > lim[1] & ticks < lim[2]]
    if (length(inside)) unname(inside) else pretty(lim, 4)
  }
  x_labels <- function(b) ifelse(b %in% ticks, names(ticks)[match(b, ticks)], format(b, trim = TRUE, drop0trailing = TRUE))
  d$feature <- factor(d$feature, levels = s$features)
  d$row <- factor(obs[d$observation], levels = unique(obs))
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
          title = "Where does each observation change cluster?",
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
      title = paste0("How strongly does ", if (length(obs) == 1L) obs else "each observation",
                     " belong to each cluster?"),
      subtitle = "Lines = cluster scores; background = assigned cluster; dashed line = observed value",
      x = "Feature value", y = "Cluster score"
    )
}
