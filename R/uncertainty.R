#' Allocation uncertainty by resampling
#'
#' Refits the clustering on `n_boot` resamples of the training data, with the
#' same method and settings, and measures how much the result moves. It
#' answers three questions:
#'
#' * **Observations**: how sure are we of each observation's cluster?
#' * **Clusters**: which clusters are real, and how large are they?
#' * **Profiles**: how precisely do we know each cluster's means?
#'
#' @details
#' On resample \eqn{b}, the refit assigns every original observation with
#' [predict()], including those left out. Refits number their clusters
#' arbitrarily, so each refit cluster is matched to the original cluster it
#' overlaps most (one to one, largest overlap first); a refit cluster with no
#' match is labelled `"other"`. The allocation probability of observation
#' \eqn{i} to cluster \eqn{k} is
#' \deqn{p_{ik} = \frac{1}{B} \sum_{b=1}^{B} 1\{\hat c_b(x_i) = k\}.}
#' It is itself the uncertainty measure, so it has no interval. The verdict is
#' `"secure"` when \eqn{p_{i,\hat c(i)} \ge 0.9}, `"uncertain"` from 0.5, and
#' `"unstable"` below 0.5 (more often elsewhere). These cutoffs are conventions.
#'
#' Cluster stability is the Jaccard similarity between an original cluster
#' \eqn{C}, restricted to the distinct resampled observations, and the most
#' similar refit cluster \eqn{D}: \eqn{|C \cap D| / |C \cup D|} (Hennig, 2007).
#' A cluster is `"dissolved"` in a resample when this is at most 0.5. The
#' verdict uses the mean over resamples: at least 0.85 `"highly stable"`, at
#' least 0.75 `"stable"`, at least 0.6 `"doubtful"`, below 0.6 `"not trusted"`,
#' following the guidance in the documentation of `fpc::clusterboot()`. Its
#' interval is the middle `level` share of the resampled values.
#'
#' Cluster sizes and means are recomputed on each resample from the refit
#' clusters. Their intervals are nonparametric percentile intervals. With
#' `resample = "subsample"` (80% of rows without replacement), the deviations
#' from the full-data estimate are multiplied by \eqn{\sqrt{m / (n - m)}}, so
#' that for means and proportions the width matches the bootstrap one.
#'
#' The number of clusters stays fixed: the results describe sampling
#' uncertainty given `k`, not the choice of `k`.
#'
#' For a [metacluster()] fit, each resample reruns the whole ensemble with the
#' same settings and cuts the consensus tree at the original number of
#' clusters. The consensus has no prediction rule, so \eqn{p_{ik}} is computed
#' over the resamples that contain observation \eqn{i} (about 63% of them with
#' the bootstrap). Each resample refits every candidate, so this is slower.
#' Fits on a distance object are not supported, because prediction needs the
#' features.
#'
#' @param x A `cluster_fit` from [cluster()], fitted on row-by-feature data, or
#'   a `metacluster_fit` from [metacluster()].
#' @param n_boot Number of resamples. Use at least 1000 for published intervals.
#' @param resample `"bootstrap"` (default, rows drawn with replacement) or
#'   `"subsample"` (80% of rows without replacement, which avoids duplicated
#'   rows for density-based and hierarchical methods).
#' @param level Confidence level of the intervals.
#' @param seed Optional integer seed. Results do not depend on `parallel`.
#' @param parallel Logical; if `TRUE`, refit in parallel with `functionals::fmap()`.
#' @param cores Optional number of cores when `parallel = TRUE`.
#'
#' @return An object of class `cluster_uncertainty`, a list with
#' \describe{
#'   \item{`allocation`}{One row per observation: `observation`, `cluster`,
#'     `p_cluster` (share of resamples in its cluster), `alternative`,
#'     `p_alternative`, `verdict`.}
#'   \item{`membership`}{Matrix of \eqn{p_{ik}}, one column per cluster.}
#'   \item{`clusters`}{One row per cluster: `size` (share of observations) with
#'     `size_lower`/`size_upper`, mean `jaccard` with
#'     `jaccard_lower`/`jaccard_upper`, `dissolved` (share of resamples), `verdict`.}
#'   \item{`profiles`}{One row per cluster and feature: `mean` with
#'     `lower`/`upper`, the same in SD from the overall mean (`z`, `z_lower`,
#'     `z_upper`), and `share` (`TRUE` for a category, where the mean is a share).}
#'   \item{`ari`}{Adjusted Rand index between the original and refit clusters
#'     of the distinct resampled observations, one value per resample.}
#'   \item{`settings`}{`n_boot`, `resample`, `level`, `method`, `n`.}
#' }
#'
#' @references
#' Hennig, C. (2007). Cluster-wise assessment of cluster stability.
#' *Computational Statistics and Data Analysis*, **52**, 258-271.
#'
#' @seealso [plot.cluster_uncertainty()], [certainty()] for a single-fit,
#'   geometric view of the same question.
#'
#' @export
#'
#' @examples
#' fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#' u <- uncertainty(fit, n_boot = 50, seed = 1)
#' u
#' head(u$allocation[order(u$allocation$p_cluster), ])
#' u$clusters
uncertainty <- function(x, n_boot = 200, resample = c("bootstrap", "subsample"), level = 0.95,
                        seed = NULL, parallel = FALSE, cores = NULL) {
  resample <- match.arg(resample)
  if (!inherits(x, c("cluster_fit", "metacluster_fit"))) {
    stop("`x` must be a `cluster_fit` from cluster() or a `metacluster_fit` from metacluster().", call. = FALSE)
  }
  data <- x$data_info$original_data
  if (inherits(data, "dist")) {
    stop("uncertainty() needs a fit on row-by-feature data, not a distance object.", call. = FALSE)
  }
  n <- nrow(data)
  ref <- ref_labels(x)
  noise <- noise_label(x)
  labs <- levels(cluster_factor(setdiff(unique(ref), noise)))
  X <- encode_profile_data(data)
  m <- if (resample == "subsample") floor(0.8 * n) else n
  seeds <- with_seed(seed, sample.int(.Machine$integer.max, n_boot))

  one <- function(s) {
    r <- resample_fit(x, s, resample)
    idx <- r$idx; pred <- r$pred; own <- r$own; map <- r$map
    u <- !duplicated(idx)
    real <- own[u][own[u] != noise | is.na(noise)]
    jac <- vapply(labs, function(k) {
      a <- ref[idx[u]] == k
      if (!any(a)) return(NA_real_)
      max(vapply(unique(real), function(j) {
        b <- own[u] == j
        sum(a & b) / sum(a | b)
      }, numeric(1)), 0)
    }, numeric(1))
    lab <- map[own]
    keep <- lab %in% labs
    list(
      alloc = unname(map[pred]),
      jac = jac,
      size = as.vector(table(factor(lab[keep], labs))) / m,
      means = group_means(X[idx[keep], , drop = FALSE], lab[keep], labs),
      ari = adjustedrandindex(ref[idx[u]], own[u])
    )
  }
  res <- phynotype_map(seeds, one, parallel = parallel, cores = cores)

  A <- vapply(res, `[[`, character(n), "alloc")
  cols <- c(labs, intersect(c(noise, "other"), A[!is.na(A)]))
  P <- vapply(cols, function(k) rowMeans(A == k, na.rm = TRUE), numeric(n))
  P <- matrix(P, n, dimnames = list(NULL, cols))
  p_own <- P[cbind(seq_len(n), match(ref, cols))]
  Q <- P
  Q[cbind(seq_len(n), match(ref, cols))] <- -1
  alt <- max.col(Q, ties.method = "first")
  allocation <- data.frame(
    observation = seq_len(n), cluster = if (is.null(x$clusters)) x$final_clusters else x$clusters, p_cluster = p_own,
    alternative = cols[alt], p_alternative = pmax(Q[cbind(seq_len(n), alt)], 0),
    verdict = as.character(cut(p_own, c(-Inf, 0.5, 0.9, Inf), c("unstable", "uncertain", "secure"), right = FALSE))
  )

  r <- if (resample == "subsample") sqrt(m / (n - m)) else 1
  a <- (1 - level) / 2
  ci <- function(est, draws) {
    q <- apply(matrix(draws, nrow = length(est)), 1, stats::quantile, c(a, 1 - a), na.rm = TRUE, names = FALSE)
    list(est + r * (q[1, ] - est), est + r * (q[2, ] - est))
  }
  J <- vapply(res, `[[`, numeric(length(labs)), "jac")
  J <- matrix(J, length(labs))
  jq <- apply(J, 1, stats::quantile, c(a, 1 - a), na.rm = TRUE, names = FALSE)
  size <- as.vector(table(factor(ref, labs))) / n
  sz <- ci(size, vapply(res, `[[`, numeric(length(labs)), "size"))
  jm <- rowMeans(J, na.rm = TRUE)
  clusters <- data.frame(
    cluster = labs, size = size, size_lower = pmax(sz[[1]], 0), size_upper = pmin(sz[[2]], 1),
    jaccard = jm, jaccard_lower = jq[1, ], jaccard_upper = jq[2, ],
    dissolved = rowMeans(J <= 0.5, na.rm = TRUE),
    verdict = as.character(cut(jm, c(-Inf, 0.6, 0.75, 0.85, Inf),
                               c("not trusted", "doubtful", "stable", "highly stable"), right = FALSE))
  )

  keep <- ref %in% labs
  est <- group_means(X[keep, , drop = FALSE], ref[keep], labs)
  mc <- ci(as.vector(est), vapply(res, function(z) as.vector(z$means), numeric(length(est))))
  mu <- colMeans(X)
  sds <- apply(X, 2, stats::sd)
  sds[!is.finite(sds) | sds == 0] <- 1
  f <- rep(colnames(X), each = length(labs))
  zf <- function(v) (v - mu[f]) / sds[f]
  share <- f %in% attr(X, "share")
  lo <- ifelse(share, pmax(mc[[1]], 0), mc[[1]])
  hi <- ifelse(share, pmin(mc[[2]], 1), mc[[2]])
  profiles <- data.frame(
    cluster = rep(labs, ncol(X)), feature = f, mean = as.vector(est), lower = lo, upper = hi,
    z = zf(as.vector(est)), z_lower = zf(lo), z_upper = zf(hi), share = share
  )
  rownames(profiles) <- NULL

  structure(
    list(
      allocation = allocation, membership = P, clusters = clusters, profiles = profiles,
      ari = vapply(res, `[[`, numeric(1), "ari"),
      settings = list(n_boot = n_boot, resample = resample, level = level, method = x$method, n = n)
    ),
    class = "cluster_uncertainty"
  )
}

noise_label <- function(x) if (x$method == "dbscan") as.character(x$extras$noise_label) else NA_character_
ref_labels <- function(x) as.character(if (inherits(x, "metacluster_fit")) x$final_clusters else x$clusters)

# Refit on one resample (seed s); `map` turns refit labels into original ones.
resample_fit <- function(x, s, resample = "bootstrap") {
  data <- x$data_info$original_data
  n <- nrow(data)
  idx <- with_seed(s, sample.int(n, if (resample == "subsample") floor(0.8 * n) else n, replace = resample == "bootstrap"))
  args <- x$params
  ref <- ref_labels(x)
  if (inherits(x, "metacluster_fit")) {
    # no prediction: labels exist only for the rows drawn; k stays at the original final_k
    args$seed <- s %% 1e8
    fit <- do.call(metacluster, c(list(x = data[idx, , drop = FALSE]), args))
    own <- as.character(stats::cutree(fit$consensus_fit, k = x$final_k))
    pred <- rep(NA_character_, n)
    pred[idx] <- own
  } else {
    args$seed <- s
    fit <- do.call(cluster, c(list(x = data[idx, , drop = FALSE], method = x$method), args))
    pred <- as.character(stats::predict(fit, data)$clusters)
    own <- as.character(fit$clusters)
  }
  list(fit = fit, idx = idx, pred = pred, own = own, map = match_labels(c(pred, own), c(ref, ref[idx]), noise_label(x)))
}

# Means by group, one row per label in `labs` (NA when a group is empty).
group_means <- function(X, g, labs) {
  out <- matrix(NA_real_, length(labs), ncol(X), dimnames = list(labs, colnames(X)))
  if (length(g)) {
    s <- rowsum(X, g)
    out[rownames(s), ] <- s / as.vector(table(g)[rownames(s)])
  }
  out
}

# One-to-one map of refit labels to original labels, largest overlap first.
match_labels <- function(new, ref, noise) {
  lab <- unique(new)
  out <- stats::setNames(rep("other", length(lab)), lab)
  if (!is.na(noise)) out[lab == noise] <- noise
  ok <- !is.na(new) & !(new %in% noise) & !(ref %in% noise)
  tab <- unclass(table(new[ok], ref[ok]))
  while (length(tab) && max(tab) > 0) {
    w <- which(tab == max(tab), arr.ind = TRUE)[1, ]
    out[rownames(tab)[w[1]]] <- colnames(tab)[w[2]]
    tab <- tab[-w[1], -w[2], drop = FALSE]
  }
  out
}

#' @export
print.cluster_uncertainty <- function(x, ...) {
  s <- x$settings
  v <- table(factor(x$allocation$verdict, c("secure", "uncertain", "unstable")))
  pct <- function(p) sprintf("%.0f%%", 100 * p)
  cat("Allocation uncertainty:", s$method, "with", s$n_boot, if (s$resample == "bootstrap") "bootstrap resamples" else "subsamples (80%)", "\n\n")
  cat(sprintf("Observations: %d secure (>= 90%% in their cluster), %d uncertain, %d unstable (< 50%%)\n",
              v[["secure"]], v[["uncertain"]], v[["unstable"]]))
  q <- stats::quantile(x$ari, c(0.025, 0.975), na.rm = TRUE)
  cat(sprintf("Agreement with the original clusters (ARI): %.2f [%.2f, %.2f]\n\n", mean(x$ari, na.rm = TRUE), q[1], q[2]))
  cl <- x$clusters
  print(data.frame(
    cluster = cl$cluster,
    size = sprintf("%s [%s, %s]", pct(cl$size), pct(cl$size_lower), pct(cl$size_upper)),
    jaccard = sprintf("%.2f [%.2f, %.2f]", cl$jaccard, cl$jaccard_lower, cl$jaccard_upper),
    dissolved = pct(cl$dissolved),
    verdict = cl$verdict
  ), row.names = FALSE, right = FALSE)
  cat(sprintf("\nIntervals: %.0f%%. Cluster means with intervals: $profiles. Per observation: $allocation.\n", 100 * s$level))
  invisible(x)
}

#' Plot allocation uncertainty
#'
#' Three views of a [uncertainty()] result:
#'
#' * `"allocation"` (default) answers: how sure are we of each observation's
#'   cluster? Each thin bar is one observation, split into the clusters it
#'   joined across resamples. A solid bar is a secure observation; a mixed bar
#'   is an uncertain one. Observations are grouped by cluster and sorted from
#'   the most to the least secure.
#' * `"stability"` answers: which clusters are real? Each dot is the mean
#'   Jaccard similarity of a cluster to its best match on resampled data, with
#'   the middle range of resamples, over the zones of Hennig (2007).
#' * `"profiles"` answers: how precisely do we know each cluster's profile?
#'   Each point is a cluster mean in SD from the overall mean, with its
#'   bootstrap interval. Features are sorted by how far apart the clusters are.
#'
#' @param x A `cluster_uncertainty` object from [uncertainty()].
#' @param type `"allocation"`, `"stability"`, or `"profiles"`.
#' @param ... Unused.
#'
#' @return A `ggplot` object.
#'
#' @export
#'
#' @examples
#' fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#' u <- uncertainty(fit, n_boot = 50, seed = 1)
#' plot(u)
#' plot(u, type = "stability")
#' plot(u, type = "profiles")
plot.cluster_uncertainty <- function(x, type = c("allocation", "stability", "profiles"), ...) {
  switch(match.arg(type), allocation = unc_allocation(x), stability = unc_stability(x), profiles = unc_profiles(x))
}

unc_fill <- function(cols) {
  lev <- levels(cluster_factor(setdiff(cols, "other")))
  c(cluster_colors(lev), other = "grey35")
}

unc_allocation <- function(x) {
  al <- x$allocation
  P <- x$membership
  cols <- colnames(P)
  lab <- ifelse(cols == "other", "other", as.character(cluster_factor(cols, setdiff(cols, "other"))))
  fill <- unc_fill(cols)
  own <- cluster_factor(al$cluster)
  ord <- order(own, -al$p_cluster)
  pos <- stats::ave(seq_along(ord), own[ord], FUN = seq_along)
  d <- data.frame(
    pos = rep(pos, ncol(P)), own = rep(own[ord], ncol(P)),
    joined = factor(rep(lab, each = nrow(P)), levels = names(fill)), p = as.vector(P[ord, ])
  )
  d <- d[d$p > 0, ]
  # the observation's own cluster at the bottom of its bar
  d$stack <- ifelse(as.character(d$joined) == as.character(d$own), 0L, as.integer(d$joined))
  n_u <- tapply(al$p_cluster < 0.9, own, sum)
  strip <- stats::setNames(paste0(ifelse(names(n_u) == "Noise", "noise", paste("cluster", names(n_u))), "\n",
                                  n_u, " of ", table(own), " uncertain"), names(n_u))
  ggplot2::ggplot(d, ggplot2::aes(x = .data[["pos"]], y = .data[["p"]], fill = .data[["joined"]], group = .data[["stack"]])) +
    ggplot2::geom_col(width = 1, position = ggplot2::position_stack(reverse = TRUE)) +
    ggplot2::geom_hline(yintercept = 0.9, linetype = "dashed", linewidth = 0.3) +
    ggplot2::facet_grid(cols = ggplot2::vars(.data[["own"]]), scales = "free_x", space = "free_x",
                        labeller = ggplot2::as_labeller(strip)) +
    ggplot2::scale_fill_manual(values = fill, drop = TRUE) +
    ggplot2::scale_x_continuous(breaks = NULL, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(labels = function(v) paste0(100 * v, "%"), expand = c(0, 0)) +
    ggplot2::labs(
      title = "How sure are we of each observation's cluster?",
      subtitle = sprintf(
        "Each bar is one observation, colored by the clusters it joins over %d resamples. %d of %d stay in their cluster less than 90%% of the time (dashed line).",
        x$settings$n_boot, sum(al$p_cluster < 0.9), nrow(al)
      ),
      x = "Observations, from the most to the least secure", y = "Share of resamples", fill = "Joins"
    ) +
    themephynotype() +
    ggplot2::theme(panel.spacing.x = ggplot2::unit(4, "pt"), legend.position = "bottom",
                   plot.subtitle = ggplot2::element_text(size = 9))
}

unc_stability <- function(x) {
  cl <- x$clusters
  cl$f <- factor(cl$cluster, levels = rev(cl$cluster))
  lev <- levels(cluster_factor(cl$cluster))
  zones <- data.frame(xmin = c(0, 0.6, 0.75, 0.85), xmax = c(0.6, 0.75, 0.85, 1),
                      label = c("not trusted", "doubtful", "stable", "highly\nstable"),
                      fill = c("#F4D6CC", "#F8EBC8", "#DDEFE6", "#BFE3D2"))
  worst <- cl[which.min(cl$jaccard), ]
  ggplot2::ggplot(cl, ggplot2::aes(y = .data[["f"]])) +
    ggplot2::geom_rect(data = zones, ggplot2::aes(xmin = .data[["xmin"]], xmax = .data[["xmax"]], ymin = -Inf, ymax = Inf),
                       fill = zones$fill, inherit.aes = FALSE) +
    ggplot2::geom_text(data = zones, ggplot2::aes(x = (.data[["xmin"]] + .data[["xmax"]]) / 2, y = Inf, label = .data[["label"]]),
                       vjust = 1.2, size = 3.2, lineheight = 0.9, color = "grey25", inherit.aes = FALSE) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data[["jaccard_lower"]], xmax = .data[["jaccard_upper"]],
                                         color = .data[["cluster"]]), linewidth = 1.2) +
    ggplot2::geom_point(ggplot2::aes(x = .data[["jaccard"]], color = .data[["cluster"]]), size = 3.5) +
    ggplot2::geom_text(ggplot2::aes(x = .data[["jaccard"]], label = sprintf("%.2f", .data[["jaccard"]])),
                       vjust = -1.1, size = 3.2) +
    ggplot2::scale_color_manual(values = stats::setNames(cluster_colors(lev), cl$cluster), guide = "none") +
    ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::scale_y_discrete(labels = function(k) paste0("cluster ", k), expand = ggplot2::expansion(add = c(0.6, 1.2))) +
    ggplot2::labs(
      title = "Which clusters are real?",
      subtitle = sprintf(
        "Least stable: cluster %s (%.2f, %s; dissolved in %.0f%% of resamples). Lines = middle %.0f%% of resamples.",
        worst$cluster, worst$jaccard, worst$verdict, 100 * worst$dissolved, 100 * x$settings$level
      ),
      x = "Jaccard similarity to the same cluster on resampled data (zones: Hennig, 2007)", y = NULL
    ) +
    themephynotype() +
    ggplot2::theme(plot.margin = ggplot2::margin(5.5, 18, 5.5, 5.5))
}

unc_profiles <- function(x) {
  pr <- x$profiles
  spread <- tapply(pr$z, pr$feature, function(z) diff(range(z)))
  feats <- names(sort(spread))
  k <- unique(pr$cluster)
  lev <- levels(cluster_factor(k))
  pr$cl <- factor(pr$cluster, levels = k)
  off <- if (length(k) > 1) seq(0.25, -0.25, length.out = length(k)) else 0
  pr$y <- match(pr$feature, feats) + off[as.integer(pr$cl)]
  pr$label <- ifelse(pr$share, sprintf("%.0f%%", 100 * pr$mean), formatC(pr$mean, digits = 3, format = "fg"))
  cl <- x$clusters
  pct <- function(p) sprintf("%.0f", 100 * p)
  sizes <- paste(sprintf("%s %s%% [%s, %s]", cl$cluster, pct(cl$size), pct(cl$size_lower), pct(cl$size_upper)),
                 collapse = "; ")
  ggplot2::ggplot(pr, ggplot2::aes(y = .data[["y"]], color = .data[["cl"]])) +
    ggplot2::geom_vline(xintercept = 0, color = "grey50") +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data[["z_lower"]], xmax = .data[["z_upper"]]), linewidth = 0.9) +
    ggplot2::geom_point(ggplot2::aes(x = .data[["z"]]), size = 2.4) +
    ggplot2::geom_text(ggplot2::aes(x = .data[["z_upper"]], label = .data[["label"]]), hjust = -0.25, size = 2.8,
                       show.legend = FALSE) +
    ggplot2::scale_color_manual(values = stats::setNames(cluster_colors(lev), k), labels = paste("cluster", k)) +
    ggplot2::scale_y_continuous(breaks = seq_along(feats), labels = feats, expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.12))) +
    ggplot2::labs(
      title = "How precisely do we know each cluster's profile?",
      subtitle = paste0("Points = cluster means, lines = ", 100 * x$settings$level,
                        "% bootstrap intervals; text = mean in original units (% for categories).\nSize: ", sizes),
      x = "SD from the overall mean", y = NULL, color = NULL
    ) +
    themephynotype() +
    ggplot2::theme(legend.position = "bottom")
}
