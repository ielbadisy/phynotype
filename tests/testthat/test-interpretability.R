test_that("feature_importance returns reproducible permutation summaries", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  imp1 <- featureimportance(fit, features = 1:2, n_repeats = 2, seed = 10)
  imp2 <- featureimportance(fit, features = 1:2, n_repeats = 2, seed = 10)

  expect_s3_class(imp1, "feature_importance")
  expect_true(all(c("feature", "importance", "std_error", "n_repeats") %in% names(imp1$summary)))
  expect_equal(imp1$summary, imp2$summary)
  expect_equal(nrow(imp1$results), 4)
})

test_that("interpretability works with hierarchical nearest-centroid prediction", {
  fit_hclust <- cluster(iris[, 1:4], method = "hclust", k = 3)
  imp <- featureimportance(fit_hclust, features = 1, n_repeats = 1, seed = 1)
  cp <- ceterisparibus(fit_hclust, iris[1, 1:4, drop = FALSE], features = 1, grid_size = 3)
  lx <- limeexplain(fit_hclust, iris[1, 1:4, drop = FALSE], n_features = 2, n_permutations = 20, seed = 1)

  expect_s3_class(imp, "feature_importance")
  expect_s3_class(cp, "ceteris_paribus")
  expect_s3_class(lx, "lime_explanation")
})

test_that("interpretability smoke-tests all supported numeric clustering methods", {
  x <- iris[1:60, 1:4]
  fits <- list(
    kmeans = cluster(x, method = "kmeans", k = 2, seed = 1),
    hclust = cluster(x, method = "hclust", k = 2)
  )
  if (requireNamespace("cluster", quietly = TRUE)) {
    fits$pam <- cluster(x, method = "pam", k = 2)
    fits$agnes <- cluster(x, method = "agnes", k = 2)
  }
  if (requireNamespace("dbscan", quietly = TRUE)) {
    fits$dbscan <- cluster(x, method = "dbscan", eps = 0.7, minPts = 3)
  }
  if (requireNamespace("mclust", quietly = TRUE)) {
    fits$gmm <- cluster(x, method = "gmm", k = 2)
  }

  for (fit in fits) {
    pred <- predict(fit, x[1:3, , drop = FALSE])
    imp <- featureimportance(fit, features = 1, n_repeats = 1, seed = 1)
    cp <- ceterisparibus(fit, x[1, , drop = FALSE], features = 1, grid_size = 3)

    expect_s3_class(pred, "cluster_prediction")
    expect_s3_class(imp, "feature_importance")
    expect_s3_class(cp, "ceteris_paribus")
  }
})

test_that("interpretability works with native mixed-data kproto fits", {
  skip_if_not_installed("clustMixType")
  mixed <- data.frame(
    x = c(1, 1.2, 5, 5.2, 1.1, 5.1),
    y = c(0, 0.1, 3, 3.2, 0.2, 3.1),
    group = factor(c("a", "a", "b", "b", "a", "b"))
  )
  fit_kproto <- cluster(mixed, method = "kproto", k = 2, seed = 1, nstart = 2)
  imp <- featureimportance(fit_kproto, features = "group", n_repeats = 1, seed = 1)
  cp <- ceterisparibus(
    fit_kproto,
    mixed[1, , drop = FALSE],
    features = "group",
    target = "score"
  )
  lx <- limeexplain(fit_kproto, mixed[1, , drop = FALSE], n_features = 2, n_permutations = 20, seed = 1)

  expect_s3_class(imp, "feature_importance")
  expect_s3_class(cp, "ceteris_paribus")
  expect_s3_class(lx, "lime_explanation")
  expect_true(all(cp$profiles$feature_value %in% c("a", "b")))
})

test_that("cores controls functionals-backed parallel dispatch", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  imp <- featureimportance(
    fit,
    features = 1:2,
    n_repeats = 1,
    seed = 1,
    parallel = TRUE,
    cores = 1
  )

  expect_s3_class(imp, "feature_importance")
  expect_equal(imp$settings$cores, 1)
})

test_that("distance-only hierarchical fits have an explicit interpretability boundary", {
  skip_if_not_installed("cluster")
  d <- mixeddistance(data.frame(x = c(1, 2, 8, 9), group = factor(c("a", "a", "b", "b"))))
  fit <- cluster(d, method = "hclust", k = 2)
  expect_error(
    featureimportance(fit, data = d, n_repeats = 1),
    "row-by-feature data"
  )
})

test_that("ceteris_paribus returns one row per observation-feature-grid point", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  cp <- ceterisparibus(fit, iris[1:2, 1:4], features = 1:2, grid_size = 4)

  expect_s3_class(cp, "ceteris_paribus")
  expect_true(all(c(
    "observation", "feature", "feature_value", "target", "cluster", "value",
    "observed_value", "baseline_value", "baseline_cluster"
  ) %in% names(cp$profiles)))
  expect_equal(nrow(cp$profiles), 2 * 2 * 4)
})

test_that("ceteris_paribus can profile cluster scores", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  cp <- ceterisparibus(fit, iris[1, 1:4, drop = FALSE], features = "Sepal.Length", grid_size = 3, target = "score")

  expect_s3_class(cp, "ceteris_paribus")
  expect_true(all(cp$profiles$value >= 0))
  expect_true(all(cp$profiles$value <= 1))
})

test_that("ceteris_paribus plot uses the profile display path", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  cp <- ceterisparibus(fit, iris[1, 1:4, drop = FALSE], features = 1:2, grid_size = 4, target = "score")
  plt <- plot(cp, style = "profiles")

  expect_s3_class(plt, "ggplot")
  expect_equal(plt$labels$title, "How strongly does Obs. 1 belong to each cluster?")
  expect_equal(plt$labels$y, "Cluster score")
  expect_equal(plot(cp)$labels$title, "Obs. 1 is in cluster 3. What single change would move it?")
})

test_that("lime_explain returns local surrogate effects", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  lx <- limeexplain(fit, iris[1:2, 1:4], n_features = 2, n_permutations = 30, seed = 1)

  expect_s3_class(lx, "lime_explanation")
  expect_true(all(c("observation", "cluster", "feature", "estimate", "absolute_effect", "rank") %in% names(lx$explanations)))
  expect_equal(nrow(lx$explanations), 4)
  expect_equal(nrow(lx$neighborhoods), 60)
})

test_that("soft scores do not depend on the other rows predicted in the same call", {
  X <- as.matrix(iris[, 1:4])
  fit <- cluster(X, method = "kmeans", k = 3, seed = 1)
  one <- phynotype:::predict_interpretability(fit, X[1, , drop = FALSE])$scores
  many <- phynotype:::predict_interpretability(fit, X[1:150, ])$scores
  expect_equal(one[1, ], many[1, ])
  expect_true(is.numeric(fit$extras$score_sigma))
})

test_that("ceterisparibus uses a uniform grid by default and a quantile grid on request", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  cp <- ceterisparibus(fit, iris[1, 1:4], features = "Sepal.Length", grid_size = 5)
  r <- range(iris$Sepal.Length)
  expect_equal(cp$profiles$feature_value, seq(r[1], r[2], length.out = 5))
  cq <- ceterisparibus(fit, iris[1, 1:4], features = "Sepal.Length", grid_size = 5, grid_type = "quantile")
  expect_equal(cq$profiles$feature_value,
               signif(quantile(iris$Sepal.Length, seq(0, 1, 0.25), names = FALSE, type = 8), 4))
})

test_that("score labels match assigned clusters and far rows do not underflow", {
  x <- iris[, 1:4]
  mix <- data.frame(iris[, 1:3], sp = iris$Species)
  fits <- lapply(c("kmeans", "pam", "hclust", "agnes", "gmm"), function(m) cluster(x, method = m, k = 3, seed = 1))
  fits <- c(fits, lapply(c("kproto", "kmm"), function(m) cluster(mix, method = m, k = 3, seed = 1)))
  for (fit in fits) {
    d <- if (fit$data_info$input_type == "mixed") mix else as.matrix(x)
    pr <- predict_interpretability(fit, d)
    expect_equal(score_labels(pr$scores)[max.col(pr$scores, "first")], as.character(pr$prediction$clusters))
  }
  far <- predict_interpretability(fits[[1]], as.matrix(x[1:2, ]) + 1000)$scores
  expect_equal(unname(rowSums(far)), c(1, 1))
})

test_that("score bandwidth is the median distance to the nearest center", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  # cluster() centers the data by default, so the centers are on the centered scale
  d <- sqrt(rowSums((scale(iris[, 1:4], scale = FALSE) - fit$centers[fit$clusters, ])^2))
  expect_equal(fit$extras$score_sigma, median(d))
})

test_that("internal importance metrics use the scale of the fit", {
  fit <- cluster(mtcars, method = "kmeans", k = 3, seed = 1, scale = TRUE)
  z <- scale(mtcars)
  sil <- mean(cluster::silhouette(fit$clusters, dist(z))[, "sil_width"])
  wss <- sum((z - fit$centers[fit$clusters, ])^2)
  imp <- function(m) featureimportance(fit, metric = m, features = 1, n_repeats = 1, seed = 1)$results$baseline
  expect_equal(imp("silhouette"), signif(sil, 4))
  expect_equal(imp("total_within"), signif(wss, 4))
})

test_that("per-cluster importance averages to the overall instability", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  imp <- featureimportance(fit, n_repeats = 3, seed = 1)
  size <- sizes(fit)
  avg <- sapply(split(imp$by_cluster, imp$by_cluster$feature), function(d) sum(d$importance * size[d$cluster]) / 150)
  expect_equal(unname(avg[imp$summary$feature]), imp$summary$importance, tolerance = 1e-3)
  expect_s3_class(plot(imp, type = "cluster"), "ggplot")
})

test_that("ceteris paribus plots draw one unbroken band per observation and feature", {
  mix <- data.frame(iris[, 1:3], sp = iris$Species)
  fit <- cluster(mix, method = "kproto", k = 3, seed = 1)
  pdf(NULL); on.exit(dev.off())
  for (target in c("cluster", "score")) {
    cp <- ceterisparibus(fit, mix[c(1, 51), ], target = target, grid_size = 20)
    expect_no_warning(print(plot(cp)))
    one <- subset(cp$scores, observation == 1 & feature == "Sepal.Length" & cluster == "1")
    expect_equal(one$xmin[-1], one$xmax[-nrow(one)])
    expect_equal(range(one$xmin, one$xmax), range(mix$Sepal.Length))
  }
  db <- cluster(iris[, 1:4], method = "dbscan", eps = 0.5, minPts = 5)
  expect_no_warning(print(plot(ceterisparibus(db, iris[1, 1:4], target = "score", cluster = 1))))
})

test_that("LIME reports the weighted R2 of its surrogate", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  lx <- limeexplain(fit, iris[51, 1:4], n_permutations = 200, seed = 1)
  nb <- lx$neighborhoods
  set.seed(2)
  z <- sapply(iris[1:4], function(v) rnorm(200, v[51], sd(v)))
  z[1, ] <- unlist(iris[51, 1:4])
  ref <- summary(lm(nb$response ~ sweep(z, 2, sapply(iris[1:4], sd), "/"), weights = nb$weight))$r.squared
  expect_equal(unique(lx$explanations$r_squared), ref, tolerance = 1e-3)
  pdf(NULL); on.exit(dev.off())
  expect_no_warning(print(plot(lx)))
})

test_that("switchpoints() finds the closed-form k-means boundary", {
  x <- as.matrix(iris[, 1:4])
  for (scaled in c(FALSE, TRUE)) {
    fit <- cluster(x, method = "kmeans", k = 2, seed = 1, scale = scaled)
    sw <- switchpoints(fit, x[c(1, 60, 99), ])
    tab <- sw$table[!is.na(sw$table$to), ]
    expect_gt(nrow(tab), 0)
    # centers in original units; boundary of |x - a|^2 = |x - b|^2 in the scaled metric
    s <- if (scaled) apply(x, 2, sd) else rep(1, 4)
    ctr <- sweep(sweep(fit$centers, 2, s, "*"), 2, colMeans(x), "+")
    for (r in seq_len(nrow(tab))) {
      x0 <- x[c(1, 60, 99)[tab$observation[r]], ]
      j <- match(tab$feature[r], colnames(x))
      w <- (ctr[1, ] - ctr[2, ]) / s^2
      mid <- colMeans(ctr)
      expect_equal(tab$switch_value[r], unname(mid[j] - sum((w * (x0 - mid))[-j]) / w[j]), tolerance = 1e-5)
      expect_equal(tab$change_sd[r], (tab$switch_value[r] - x0[[j]]) / sd(x[, j]))
      x0[j] <- tab$switch_value[r]
      expect_equal(predict(fit, t(x0))$clusters, tab$to[r])
    }
  }
})

test_that("switchpoints() handles categories, discrete features, noise, and no switch", {
  mix <- data.frame(iris[, 1:3], sp = iris$Species)
  fit <- cluster(mix, method = "kproto", k = 3, seed = 1)
  sw <- switchpoints(fit, mix[c(1, 51), ])
  cat_rows <- subset(sw$table, feature == "sp" & !is.na(to))
  for (r in seq_len(nrow(cat_rows))) {
    d <- mix[c(1, 51)[cat_rows$observation[r]], ]
    d$sp <- factor(cat_rows$switch_value[r], levels = levels(mix$sp))
    expect_equal(predict(fit, d)$clusters, cat_rows$to[r])
  }
  fm <- cluster(mtcars, method = "kmeans", k = 3, seed = 1, scale = TRUE)
  cyl <- switchpoints(fm, mtcars, features = "cyl")$table
  expect_true(all(is.na(cyl$switch_value) | cyl$switch_value %in% mtcars$cyl))
  db <- cluster(iris[, 1:4], method = "dbscan", eps = 0.5, minPts = 5)
  sd <- switchpoints(db, iris[1, 1:4])
  expect_true(0 %in% sd$table$to)
  none <- switchpoints(cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1), iris[1, 1:4], features = "Sepal.Width")
  expect_true(is.na(none$table$to))
  pdf(NULL); on.exit(dev.off())
  for (s in list(sw, sd, none)) expect_no_warning(print(plot(s)))
  expect_output(print(sw), "switch_points")
})

test_that("certainty() matches hand-computed gaps", {
  x <- as.matrix(iris[, 1:4])
  fit <- cluster(x, method = "kmeans", k = 3, seed = 1)
  ce <- certainty(fit)
  ctr <- sweep(fit$centers, 2, colMeans(x), "+")
  d <- t(apply(sapply(1:3, function(k) sqrt(colSums((t(x) - ctr[k, ])^2))), 1, sort))
  expect_equal(ce$gap, signif((d[, 2] - d[, 1]) / d[, 2], 4))
  expect_true(all(ce$cluster != ce$alternative))
  expect_equal(certainty(fit, ctr)$gap, rep(1, 3))
  g <- cluster(x, method = "gmm", k = 3)
  p <- t(apply(predict(g, x)$membership, 1, sort, decreasing = TRUE))
  expect_equal(certainty(g)$gap, signif(p[, 1] - p[, 2], 4))
  expect_error(certainty(cluster(x, method = "dbscan", eps = 0.5, minPts = 5)), "distances or memberships")
})

test_that("prediction next to a boundary is deterministic and leaves the RNG alone", {
  x <- cbind(a = c(0, 0.1, 1, 1.1), b = 0)
  fits <- lapply(c("kmeans", "pam", "hclust"), function(m) cluster(x, method = m, k = 2, seed = 1))
  for (fit in fits) {
    mid <- cbind(a = mean(x[c(1, 4), 1]) + 1e-8, b = 0)
    set.seed(1); before <- .Random.seed
    expect_length(unique(replicate(30, predict(fit, mid)$clusters)), 1)
    expect_identical(.Random.seed, before)
  }
})

test_that("cluster map borders agree with switchpoints() and the map renders on hard cases", {
  x <- iris[, 1:4]
  fit <- cluster(x, method = "kmeans", k = 3, seed = 1)
  cp <- ceterisparibus(fit, x[c(1, 51), ])
  sw <- switchpoints(fit, x[c(1, 51), ])$table
  for (r in which(!is.na(sw$to))) {
    b <- cp$borders[cp$borders$observation == sw$observation[r] & cp$borders$feature == sw$feature[r], ]
    ends <- c(b$left_value, b$right_value)
    expect_equal(min(abs(ends - sw$switch_value[r])), 0, tolerance = 1e-5)
  }
  # each border separates two clusters at the reported values
  b <- cp$borders[1, ]
  probe <- x[rep(c(1, 51)[b$observation], 2), ]
  probe[[b$feature]] <- c(b$left_value, b$right_value)
  expect_equal(as.character(predict(fit, probe)$clusters), c(b$left, b$right))

  mix <- data.frame(iris[, 1:3], sp = iris$Species)
  fm <- cluster(mtcars, method = "kmeans", k = 3, seed = 1, scale = TRUE)
  cases <- list(
    ceterisparibus(fit, x[51, ]), cp,
    ceterisparibus(cluster(mix, method = "kproto", k = 3, seed = 1), mix[c(1, 51), ]),
    ceterisparibus(cluster(x, method = "dbscan", eps = 0.5, minPts = 5), x[51, ]),
    ceterisparibus(fm, mtcars[1, ], features = c("cyl", "am", "hp"))
  )
  pdf(NULL); on.exit(dev.off())
  for (c in cases) {
    expect_no_warning(print(plot(c)))
    expect_no_warning(print(plot(c, style = "profiles")))
  }
  expect_false(any(cases[[5]]$borders$exact & cases[[5]]$borders$feature %in% c("cyl", "am")))
})

test_that("cluster map sentences name the closest move", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  p <- plot(ceterisparibus(fit, iris[51, 1:4]))
  txt <- p$layers[[length(p$layers)]]$data
  expect_match(txt$text[txt$feature == "Petal.Length"], "^4\\.7 to 4\\.73 moves it to cluster 2 \\(\\+0\\.01 SD\\)$")
  expect_equal(levels(p$layers[[1]]$data$panel)[1], "Petal.Length")
  p1 <- plot(ceterisparibus(fit, iris[1, 1:4]))
  txt1 <- p1$layers[[length(p1$layers)]]$data
  expect_equal(sum(txt1$text == "cannot move it alone within the observed range"), 3)
})

test_that("LIME and certainty plots render and grade trust", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  lx <- limeexplain(fit, iris[c(1, 101), 1:4], n_permutations = 200, seed = 1)
  pdf(NULL); on.exit(dev.off())
  expect_no_warning(print(plot(lx)))
  expect_no_warning(print(plot(lx, style = "bars")))
  r2 <- unique(lx$explanations$r_squared)
  grade <- as.character(cut(r2, c(-Inf, 0.4, 0.7, Inf), labels = c("weak", "moderate", "good")))
  expect_true(all(vapply(grade, function(g) any(grepl(paste("trust", g), levels(plot(lx)$data$panel))), TRUE)))
  ce <- certainty(fit)
  expect_s3_class(ce, "cluster_certainty")
  expect_s3_class(ce[ce$cluster == 1, ], "cluster_certainty")
  p <- plot(ce)
  expect_no_warning(print(p))
  expect_equal(p$labels$subtitle, sprintf("%d of 150 observations are on a border (gap < 0.1)", sum(ce$borderline)))
  expect_no_warning(print(plot(certainty(cluster(iris[, 1:4], method = "gmm", k = 3)))))
})

test_that("one-line answers match the data they summarize", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  n <- sizes(fit)
  expect_equal(plotclustersizes(fit)$labels$subtitle,
               sprintf("Largest: cluster %s (%.0f%%). Smallest: cluster %s (%.0f%%).",
                       names(which.max(n)), 100 * max(n) / 150, names(which.min(n)), 100 * min(n) / 150))
  sil <- cluster::silhouette(fit$clusters, dist(scale(iris[, 1:4], scale = FALSE)))
  m <- tapply(sil[, "sil_width"], sil[, "cluster"], mean)
  expect_match(plotsilhouette(fit)$labels$subtitle, sprintf("Best fit: cluster %s \\(%.2f\\)", names(which.max(m)), max(m)))
  imp <- featureimportance(fit, n_repeats = 3, seed = 1)
  expect_match(plot(imp)$labels$subtitle, sprintf("^Shuffling %s reassigns %.0f%%", imp$summary$feature[1], 100 * imp$summary$importance[1]))
  prof <- explore(fit)$profile_table
  top3 <- prof[prof$cluster == "3", ][which.max(abs(prof$z[prof$cluster == "3"])), ]
  expect_match(plotfeatureprofiles(fit)$labels$subtitle, paste0("(^|\n)Cluster 3: ", ifelse(top3$z > 0, "high ", "low "), top3$feature))
})

test_that("border intervals bracket the borders and appear on the map", {
  x <- iris[, 1:4]
  fit <- cluster(x, method = "kmeans", k = 3, seed = 1)
  plain <- ceterisparibus(fit, x[51, ])
  expect_null(plain$borders$lower)
  cp <- ceterisparibus(fit, x[51, ], n_boot = 40, seed = 1)
  b <- cp$borders
  expect_equal(b[, names(plain$borders)], plain$borders)
  v <- (b$left_value + b$right_value) / 2
  expect_true(all(b$lower <= v & v <= b$upper))
  expect_true(all(b$present > 0.5 & b$present <= 1))
  expect_identical(ceterisparibus(fit, x[51, ], n_boot = 40, seed = 1)$borders, b)
  p <- plot(cp)
  expect_match(p$labels$subtitle, "bootstrap intervals of the borders \\(40 resamples\\)")
  txt <- p$layers[[length(p$layers)]]$data
  expect_match(txt$text[txt$feature == "Petal.Length"], "^4\\.7 to 4\\.73 \\[[0-9.]+, [0-9.]+\\] moves it to cluster 2")
  now <- p$layers[[length(p$layers) - 1L]]$data
  expect_true(all(grepl("inside band", now$label)))
  pdf(NULL); on.exit(dev.off())
  expect_no_warning(print(p))
  far <- plot(ceterisparibus(fit, x[1, ], n_boot = 40, seed = 1))
  expect_false(any(grepl("inside band", far$layers[[length(far$layers) - 1L]]$data$label)))
  expect_error(ceterisparibus(cluster(dist(x), method = "hclust", k = 3), x[1, ], n_boot = 5), "distance|row-by-feature")
})
