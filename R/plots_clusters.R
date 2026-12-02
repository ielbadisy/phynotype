#' Plot clustered observations in 2D
#'
#' Project observations onto a two-dimensional embedding and color them by
#' cluster assignment. For `metacluster_fit` objects, delegates to
#' [plotconsensus()].
#'
#' @param x A `cluster_fit`, `metacluster_fit`, or `cluster_explore` object.
#' @param data Optional numeric matrix, data frame, or distance object used to
#'   compute the embedding. Defaults to the training data stored in `x`.
#' @param embedding Embedding method. `"auto"` selects PCA for numeric data,
#'   FAMD for mixed numeric/categorical data, MCA for categorical data, and
#'   classical MDS for distance inputs. `"pca"`, `"famd"`, `"mca"`, and
#'   `"mds"` may be selected explicitly.
#' @param ... Unused.
#'
#' @return A `ggplot` object.
#'
#' @seealso [explore()] for the underlying embedding, [plotclustersizes()],
#'   [plotfeatureprofiles()]
#'
#' @export
#'
#' @examples
#' fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#' plotclusters(fit)
plotclusters <- function(x, data = NULL, embedding = c("auto", "pca", "famd", "mca", "mds"), ...) {
  UseMethod("plotclusters")
}

#' @export
plotclusters.cluster_fit <- function(x, data = NULL, embedding = c("auto", "pca", "famd", "mca", "mds"), ...) {
  embedding <- match.arg(embedding)
  exp <- explore(x, data = data, embedding = embedding)
  plotclusters(exp)
}

#' @export
plotclusters.metacluster_fit <- function(x, data = NULL, embedding = c("auto", "pca", "famd", "mca", "mds"), ...) {
  embedding <- match.arg(embedding)
  plotconsensus(x, data = data, embedding = embedding, ...)
}

#' @export
plotclusters.cluster_explore <- function(x, ...) {
  labels <- x$embedding_labels
  if (is.null(labels)) {
    labels <- list(x = "PC1", y = "PC2")
  }
  embedding_plot(x$plot_data, labels, "Which observations group together?")
}

# Scatter colored by cluster, with each cluster named at its median point.
embedding_plot <- function(d, labels, title) {
  d$cluster <- cluster_factor(d$cluster)
  mid <- stats::aggregate(d[c("x", "y")], d["cluster"], stats::median)
  ggplot2::ggplot(d, ggplot2::aes(x = .data[["x"]], y = .data[["y"]], color = .data[["cluster"]])) +
    ggplot2::geom_point(size = 2, alpha = 0.8) +
    ggrepel::geom_label_repel(
      data = mid[mid$cluster != "Noise", ], ggplot2::aes(label = .data[["cluster"]]),
      color = "black", fontface = "bold", size = 3.5, min.segment.length = 0, max.overlaps = Inf, seed = 1, show.legend = FALSE
    ) +
    ggplot2::labs(
      title = title,
      subtitle = sprintf(
        "%d clusters, %d observations%s; nearby points are similar",
        sum(levels(d$cluster) != "Noise"), nrow(d),
        if (any(d$cluster == "Noise")) paste0(" (", sum(d$cluster == "Noise"), " noise)") else ""
      ),
      x = labels$x, y = labels$y, color = "Cluster"
    ) +
    scale_color_cluster(levels(d$cluster)) +
    themephynotype()
}

#' Plot a cluster biplot
#'
#' A self-contained reimplementation of `factoextra`'s `fviz_pca_biplot()`
#' and `fviz_mca_biplot()` geometry (individual points/arrows, variable
#' arrows or category points, axis percentage labels, dashed origin lines),
#' producing the same plots without depending on `factoextra`. Only the
#' `"pca"` and `"mca"` embeddings are supported, matching the biplot
#' functions `factoextra` itself provides; there is no FAMD biplot
#' equivalent, and MDS has no variable space to project.
#'
#' Three display variants, matching `factoextra`'s own documented examples
#' (`?factoextra::fviz_pca`):
#' \describe{
#'   \item{`"cluster"`}{Individuals colored by cluster assignment, and also
#'     shaped by it when there are at most six clusters. The default.}
#'   \item{`"cos2"`}{Individuals colored by their quality of representation
#'     (`cos2`) on a grey-blue-orange gradient.}
#'   \item{`"label"`}{Individuals shown as text labels (observation names or
#'     row numbers) instead of points.}
#' }
#'
#' For a `"pca"` embedding, variables are drawn as arrows from the origin,
#' scaled so their spread matches that of the individuals (`factoextra`'s own
#' scaling rule (`ratio * 0.7`), where `ratio` is the ratio of the individuals' to
#' variables' coordinate ranges). For a `"mca"` embedding, variable
#' categories are drawn as unscaled points (matching
#' `factoextra::fviz_mca_biplot()`'s default `arrows = c(FALSE, FALSE)`).
#'
#' @param x A `cluster_fit`, `metacluster_fit`, or `cluster_explore` object.
#' @param data Optional numeric matrix, data frame, or distance object used to
#'   compute the embedding. Defaults to the training data stored in `x`.
#' @param embedding Embedding method. `"auto"` selects PCA for numeric data
#'   and MCA for categorical data. `"pca"` and `"mca"` may be selected
#'   explicitly.
#' @param variant Display variant: `"cluster"`, `"cos2"`, or `"label"`. See
#'   Details.
#' @param top_n Optional integer; if supplied, only the `top_n` variables (or
#'   categories) contributing the most to the plotted axes are drawn.
#' @param ... Reserved for future extensions.
#'
#' @return A `ggplot` object.
#'
#' @seealso [plotclusters()], [explore()] for the underlying embedding.
#'
#' @export
#'
#' @examples
#' fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#' plotbiplot(fit)
#' plotbiplot(fit, variant = "cos2")
#' plotbiplot(fit, variant = "label")
plotbiplot <- function(x, data = NULL, embedding = c("auto", "pca", "mca"),
                         variant = c("cluster", "cos2", "label"), top_n = NULL, ...) {
  UseMethod("plotbiplot")
}

#' @export
plotbiplot.cluster_fit <- function(x, data = NULL, embedding = c("auto", "pca", "mca"),
                                     variant = c("cluster", "cos2", "label"), top_n = NULL, ...) {
  embedding <- match.arg(embedding)
  variant <- match.arg(variant)
  exp <- explore(x, data = data, embedding = embedding)
  plotbiplot(exp, variant = variant, top_n = top_n, ...)
}

#' @export
plotbiplot.metacluster_fit <- function(x, data = NULL, embedding = c("auto", "pca", "mca"),
                                         variant = c("cluster", "cos2", "label"), top_n = NULL, ...) {
  embedding <- match.arg(embedding)
  variant <- match.arg(variant)
  exp <- explore(x, data = data, embedding = embedding)
  plotbiplot(exp, variant = variant, top_n = top_n, ...)
}

#' @export
plotbiplot.cluster_explore <- function(x, data = NULL, embedding = c("auto", "pca", "mca"),
                                         variant = c("cluster", "cos2", "label"), top_n = NULL, ...) {
  if (is.null(x$embedding_fit) || !x$embedding_method %in% c("pca", "mca")) {
    stop(
      "Biplots require a `\"pca\"` or `\"mca\"` embedding; ",
      "the `\"", x$embedding_method, "\"` embedding is not supported.",
      call. = FALSE
    )
  }
  variant <- match.arg(variant)
  biplot_data <- biplot_layers(x$embedding_fit, x$embedding_method, x$plot_data, top_n = top_n)
  ind_df <- biplot_data$ind
  ind_df$cluster <- cluster_factor(ind_df$cluster)
  var_df <- biplot_data$var
  # ggplot2 has six default shapes; with more clusters, color alone is used
  cluster_aes <- if (nlevels(ind_df$cluster) > 6L) {
    ggplot2::aes(x = .data[["x"]], y = .data[["y"]], color = .data[["cluster"]])
  } else {
    ggplot2::aes(x = .data[["x"]], y = .data[["y"]], color = .data[["cluster"]], shape = .data[["cluster"]])
  }

  p <- ggplot2::ggplot()
  p <- p + switch(
    variant,
    cluster = list(
      ggplot2::geom_point(
        data = ind_df,
        cluster_aes,
        size = 1.5
      ),
      scale_color_cluster(levels(ind_df$cluster)),
      ggplot2::labs(color = "Cluster"),
      if (nlevels(ind_df$cluster) <= 6L) ggplot2::labs(shape = "Cluster")
    ),
    cos2 = ggplot2::geom_point(
      data = ind_df,
      ggplot2::aes(x = .data[["x"]], y = .data[["y"]], color = .data[["cos2"]]),
      size = 1.5
    ),
    label = NULL
  )
  if (variant == "cos2") {
    p <- p + ggplot2::scale_color_gradientn(colors = c("grey75", "#56B4E9", "#D55E00"), limits = c(0, 1), name = "cos2")
  }

  # one text layer for all labels, so variable and observation names repel each other
  text_df <- data.frame(var_df[c("x", "y", "name")], color = biplot_data$var_color, size = 4)
  if (variant == "label") {
    text_df <- rbind(data.frame(ind_df[c("x", "y", "name")], color = "black", size = 3), text_df)
  }
  p <- p + biplot_variable_layer(var_df, biplot_data$var_geom, biplot_data$var_color) +
    ggrepel::geom_text_repel(
      data = text_df,
      ggplot2::aes(x = .data[["x"]], y = .data[["y"]], label = .data[["name"]]),
      color = text_df$color, size = text_df$size, max.overlaps = Inf, seed = 1
    )

  p +
    ggplot2::geom_hline(yintercept = 0, color = "black", linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 0, color = "black", linetype = "dashed") +
    ggplot2::labs(
      title = "Which features separate the clusters?",
      subtitle = if (biplot_data$var_geom == "arrow") {
        "Arrows point to higher values: points near an arrow are high on that feature"
      } else {
        "Triangles are categories: points near a category often have it"
      },
      x = biplot_data$xlab, y = biplot_data$ylab
    ) +
    themephynotype()
}

biplot_variable_layer <- function(var_df, geom, color) {
  if (identical(geom, "arrow")) {
    ggplot2::geom_segment(
      data = var_df,
      ggplot2::aes(x = 0, y = 0, xend = .data[["x"]], yend = .data[["y"]]),
      arrow = grid::arrow(length = grid::unit(0.2, "cm")), color = color, linetype = "dashed"
    )
  } else {
    ggplot2::geom_point(
      data = var_df, ggplot2::aes(x = .data[["x"]], y = .data[["y"]]),
      color = color, shape = 17, size = 1.5
    )
  }
}

#' Compute biplot individual/variable coordinates for one embedding
#'
#' Reimplements the coordinate, scaling, cos2, and contribution formulas
#' `factoextra::get_pca_var()`/`get_pca_ind()` and `FactoMineR::MCA()`'s own
#' `$var`/`$ind` elements use, so `plotbiplot()` reproduces the same
#' geometry without depending on `factoextra`.
#'
#' @noRd
biplot_layers <- function(fit, method, plot_data, top_n = NULL) {
  ind_names <- rownames(plot_data)
  if (is.null(ind_names)) {
    ind_names <- as.character(seq_len(nrow(plot_data)))
  }

  if (method == "pca") {
    pc <- fit
    eig <- pc$sdev^2
    pct <- 100 * eig / sum(eig)
    var_coord <- sweep(pc$rotation[, 1:2, drop = FALSE], 2, pc$sdev[1:2], `*`)
    var_cos2 <- var_coord^2
    comp_cos2 <- colSums(var_cos2)
    var_contrib <- sweep(var_cos2, 2, comp_cos2, function(a, b) a * 100 / b)
    contrib <- rowSums(sweep(var_contrib, 2, eig[1:2], `*`)) / sum(eig[1:2])
    d2 <- rowSums(pc$x^2)
    ind_cos2 <- (plot_data$x^2 + plot_data$y^2) / d2
    var_geom <- "arrow"
    var_color <- "steelblue"
  } else {
    mca <- fit
    eig <- mca$eig[, 1]
    pct <- mca$eig[, 2]
    var_coord <- mca$var$coord[, 1:2, drop = FALSE]
    contrib <- rowSums(sweep(mca$var$contrib[, 1:2, drop = FALSE], 2, eig[1:2], `*`)) / sum(eig[1:2])
    ind_cos2 <- rowSums(mca$ind$cos2[, 1:2, drop = FALSE])
    var_geom <- "point"
    var_color <- "red"
  }

  var_names <- rownames(var_coord)
  if (is.null(var_names)) {
    var_names <- as.character(seq_len(nrow(var_coord)))
  }
  var_df <- data.frame(x = var_coord[, 1], y = var_coord[, 2], name = var_names, contrib = contrib)
  if (!is.null(top_n) && top_n < nrow(var_df)) {
    var_df <- var_df[order(var_df$contrib, decreasing = TRUE)[seq_len(top_n)], , drop = FALSE]
  }

  if (var_geom == "arrow") {
    r <- min(
      (max(plot_data$x) - min(plot_data$x)) / (max(var_df$x) - min(var_df$x)),
      (max(plot_data$y) - min(plot_data$y)) / (max(var_df$y) - min(var_df$y))
    )
    var_df$x <- var_df$x * r * 0.7
    var_df$y <- var_df$y * r * 0.7
  }

  ind_df <- data.frame(
    x = plot_data$x, y = plot_data$y, cluster = plot_data$cluster,
    cos2 = ind_cos2, name = ind_names
  )

  list(
    ind = ind_df,
    var = var_df,
    var_geom = var_geom,
    var_color = var_color,
    xlab = sprintf("Dim1 (%.1f%%)", pct[1]),
    ylab = sprintf("Dim2 (%.1f%%)", pct[2])
  )
}

#' Plot cluster sizes
#'
#' Display a bar chart of the number and percentage of observations per
#' cluster. DBSCAN noise is shown in grey.
#'
#' @param x A `cluster_fit`, `metacluster_fit`, or `cluster_explore` object.
#' @param ... Unused.
#'
#' @return A `ggplot` object.
#'
#' @seealso [sizes()], [plotclusters()], [plotfeatureprofiles()]
#'
#' @export
#'
#' @examples
#' fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#' plotclustersizes(fit)
plotclustersizes <- function(x, ...) {
  UseMethod("plotclustersizes")
}

#' @export
plotclustersizes.cluster_fit <- function(x, ...) {
  exp <- explore(x)
  plotclustersizes(exp)
}

#' @export
plotclustersizes.metacluster_fit <- function(x, ...) {
  exp <- explore(x)
  plotclustersizes(exp)
}

#' @export
plotclustersizes.cluster_explore <- function(x, ...) {
  dat <- x$size_table
  dat$cluster <- cluster_factor(dat$cluster)
  dat$label <- sprintf("%d (%.1f%%)", dat$size, 100 * dat$size / sum(dat$size))
  ggplot2::ggplot(dat, ggplot2::aes(x = .data[["cluster"]], y = .data[["size"]], fill = .data[["cluster"]])) +
    ggplot2::geom_col(width = 0.7, show.legend = FALSE) +
    ggplot2::geom_text(ggplot2::aes(label = .data[["label"]]), vjust = -0.5, size = 3.3) +
    scale_fill_cluster(levels(dat$cluster)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.1))) +
    ggplot2::labs(
      title = "How large is each cluster?",
      subtitle = with(dat[dat$cluster != "Noise", ], sprintf(
        "Largest: cluster %s (%.0f%%). Smallest: cluster %s (%.0f%%).",
        cluster[which.max(size)], 100 * max(size) / sum(dat$size),
        cluster[which.min(size)], 100 * min(size) / sum(dat$size)
      )),
      x = "Cluster", y = "Number of observations"
    ) +
    themephynotype()
}

#' Plot feature profiles by cluster
#'
#' Display a heatmap of cluster means. The color is the standardized mean
#' (cluster mean minus overall mean, divided by the overall SD), so features
#' with different units can be compared. The text is the mean in original
#' units, or the percentage of the cluster for a category. Features are sorted
#' by their largest absolute standardized mean.
#'
#' @param x A `cluster_explore` object (produced by [explore()]), or a
#'   `cluster_fit` or `metacluster_fit`, which is passed to [explore()] first.
#' @param features Optional character vector of feature names to include.
#'   Defaults to all features.
#' @param ... Unused.
#'
#' @return A `ggplot` object.
#'
#' @seealso [explore()], [plotclusters()], [plotclustersizes()]
#'
#' @export
#'
#' @examples
#' fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#' plotfeatureprofiles(fit)
#' exp <- explore(fit)
#' plotfeatureprofiles(exp)
#' plotfeatureprofiles(exp, features = c("Sepal.Length", "Petal.Length"))
plotfeatureprofiles <- function(x, features = NULL, ...) {
  UseMethod("plotfeatureprofiles")
}

#' @export
plotfeatureprofiles.cluster_fit <- function(x, features = NULL, ...) {
  plotfeatureprofiles(explore(x), features = features, ...)
}

#' @export
plotfeatureprofiles.metacluster_fit <- function(x, features = NULL, ...) {
  plotfeatureprofiles(explore(x), features = features, ...)
}

#' @export
plotfeatureprofiles.cluster_explore <- function(x, features = NULL, ...) {
  dat <- x$profile_table
  if (is.null(dat)) {
    stop("Feature profiles are unavailable for this explore object.", call. = FALSE)
  }
  if (!is.null(features)) {
    dat <- dat[dat$feature %in% features, , drop = FALSE]
  }
  dat$cluster <- cluster_factor(dat$cluster)
  dat$label <- ifelse(dat$share, sprintf("%.0f%%", 100 * dat$mean), formatC(dat$mean, digits = 3, format = "fg"))
  lim <- max(abs(dat$z), 1e-8)
  ggplot2::ggplot(dat, ggplot2::aes(x = .data[["cluster"]], y = .data[["feature"]], fill = .data[["z"]])) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(ggplot2::aes(label = .data[["label"]]), size = 3.3) +
    ggplot2::scale_y_discrete(limits = names(sort(tapply(abs(dat$z), dat$feature, max)))) +
    ggplot2::scale_fill_gradient2(low = "#56B4E9", mid = "white", high = "#E69F00", limits = c(-lim, lim)) +
    ggplot2::labs(
      title = "What characterizes each cluster?",
      subtitle = profile_takeaway(dat),
      x = "Cluster", y = NULL, fill = "SD from\noverall mean"
    ) +
    themephynotype()
}

# One line per cluster (up to six): its most distinctive feature.
profile_takeaway <- function(dat) {
  top <- do.call(rbind, lapply(split(dat, dat$cluster, drop = TRUE), function(g) g[which.max(abs(g$z)), ]))
  if (nrow(top) > 6L) return("Color = standardized mean (SD from overall mean); text = cluster mean (% for categories)")
  word <- ifelse(top$z > 0, "high", "low")
  what <- ifelse(top$share, sprintf("%s %s (%.0f%%)", ifelse(top$z > 0, "often", "rarely"), top$feature, 100 * top$mean),
                 sprintf("%s %s (%s)", word, top$feature, formatC(top$mean, digits = 3, format = "fg")))
  paste(paste0(ifelse(top$cluster == "Noise", "Noise", paste("Cluster", top$cluster)), ": ", what), collapse = "\n")
}
