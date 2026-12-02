.kmm_check_data <- function(data) {
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  if (nrow(data) == 0L || ncol(data) == 0L) {
    stop("`data` must contain at least one row and one column.", call. = FALSE)
  }
  data
}

.kmm_split_vars <- function(data) {
  num_vars <- names(data)[vapply(data, is.numeric, logical(1))]
  cat_vars <- setdiff(names(data), num_vars)
  list(num = num_vars, cat = cat_vars)
}

.kmm_prepare <- function(data, scale_numeric = TRUE, num_center = NULL,
                         num_scale = NULL, factor_levels = NULL) {
  data <- .kmm_check_data(data)
  vars <- .kmm_split_vars(data)
  for (v in vars$cat) {
    data[[v]] <- as.factor(data[[v]])
    if (!is.null(factor_levels) && !is.null(factor_levels[[v]])) {
      data[[v]] <- factor(as.character(data[[v]]), levels = factor_levels[[v]])
    }
  }
  x_num <- data[vars$num]
  x_cat <- data[vars$cat]
  if (length(vars$num) > 0L && scale_numeric) {
    if (is.null(num_center)) num_center <- vapply(x_num, mean, numeric(1), na.rm = TRUE)
    if (is.null(num_scale)) {
      num_scale <- vapply(x_num, stats::sd, numeric(1), na.rm = TRUE)
      num_scale[is.na(num_scale) | num_scale == 0] <- 1
    }
    x_num <- as.data.frame(scale(x_num, center = num_center, scale = num_scale))
  }
  list(x_num = x_num, x_cat = x_cat, num_vars = vars$num, cat_vars = vars$cat,
       num_center = num_center, num_scale = num_scale)
}

.kmm_mode_value <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_character_)
  tab <- table(x)
  names(tab)[which.max(tab)]
}

.kmm_center_value <- function(x, center_num) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_real_)
  switch(center_num, mean = mean(x), median = stats::median(x), trimmed = mean(x, trim = 0.1))
}

.kmm_n <- function(x_num, x_cat) {
  if (ncol(x_num) > 0L) nrow(x_num) else nrow(x_cat)
}

# Numeric block as a double matrix and categorical block as integer codes against `lev`
.kmm_codes <- function(x, lev) {
  m <- matrix(NA_integer_, NROW(x), length(lev))
  for (j in seq_along(lev)) m[, j] <- match(as.character(x[, j]), lev[[j]])
  m
}

.kmm_num <- function(x) {
  m <- if (is.null(x)) matrix(0, 0L, 0L) else as.matrix(x)
  storage.mode(m) <- "double"
  m
}

.kmm_mats <- function(x_num, x_cat, lev) {
  list(num = .kmm_num(x_num), cat = .kmm_codes(x_cat, lev), nlev = lengths(lev), n = .kmm_n(x_num, x_cat))
}

.kmm_proto_codes <- function(proto, lev) list(num = .kmm_num(proto$num), cat = .kmm_codes(proto$cat, lev))

.kmm_dist <- function(m, pr, lambda, missing = "pairwise") {
  .kmm_dist_cpp(m$num, m$cat, pr$num, pr$cat, m$n, max(nrow(pr$num), nrow(pr$cat)), lambda, missing == "fail")
}

# Prototypes as codes; mode ties go to the first level, as table() + which.max() did
.kmm_update <- function(m, cluster, k, center_num = "mean") {
  pr <- .kmm_update_cpp(m$num, m$cat, as.integer(cluster), k, center_num == "mean", m$nlev)
  if (center_num != "mean" && ncol(m$num)) {
    pr$num <- do.call(rbind, lapply(seq_len(k), function(g) {
      apply(m$num[cluster == g, , drop = FALSE], 2L, .kmm_center_value, center_num = center_num)
    }))
  }
  pr
}

.kmm_proto_labels <- function(pr, lev, num_vars, cat_vars) {
  k <- max(nrow(pr$num), nrow(pr$cat)); rn <- paste0("cluster_", seq_len(k))
  num <- if (length(num_vars)) matrix(pr$num, k, dimnames = list(rn, num_vars))
  cat <- if (length(cat_vars)) {
    matrix(vapply(seq_along(lev), function(j) lev[[j]][pr$cat[, j]], character(k)), k,
           dimnames = list(rn, cat_vars))
  }
  list(num = num, cat = cat)
}

update_prototypes <- function(x_num, x_cat, cluster, k, center_num = "mean") {
  lev <- lapply(x_cat, function(z) levels(as.factor(z)))
  pr <- .kmm_update(.kmm_mats(x_num, x_cat, lev), cluster, k, center_num)
  .kmm_proto_labels(pr, lev, names(x_num), names(x_cat))
}

.kmm_within_components <- function(m, cluster, pr, lambda) {
  num <- if (ncol(m$num)) sum((m$num - pr$num[cluster, , drop = FALSE])^2) else 0
  cat <- if (ncol(m$cat)) sum(m$cat != pr$cat[cluster, , drop = FALSE]) else 0
  list(numeric = num, categorical = lambda * cat, total = num + lambda * cat)
}

.kmm_distance_matrix <- function(x_num, x_cat, proto, lambda, missing = "pairwise") {
  lev <- lapply(seq_along(x_cat), function(j) levels(factor(c(as.character(x_cat[[j]]), proto$cat[, j]))))
  .kmm_dist(.kmm_mats(x_num, x_cat, lev), .kmm_proto_codes(proto, lev), lambda, missing)
}

# yj: Yeo-Johnson parameters of a transformed latent fit; the centres (means on the transformed scale)
# are mapped back through the inverse transform, i.e. to cluster medians under the model
.kmm_prototypes_original_scale <- function(prototypes, num_center, num_scale, scale_numeric, yj = NULL) {
  proto <- prototypes
  if (!is.null(yj) && !is.null(proto$num)) {
    proto$num[] <- vapply(seq_len(ncol(proto$num)), function(j) .kmm_yj_inv(proto$num[, j], yj[j]), proto$num[, 1])
  }
  if (scale_numeric && !is.null(proto$num) && !is.null(num_center) && !is.null(num_scale)) {
    proto$num <- sweep(proto$num, 2L, num_scale, `*`)
    proto$num <- sweep(proto$num, 2L, num_center, `+`)
  }
  proto
}

.kmm_combined_prototypes <- function(prototypes) {
  out <- NULL
  if (!is.null(prototypes$num)) out <- as.data.frame(prototypes$num)
  if (!is.null(prototypes$cat)) {
    cat_df <- as.data.frame(prototypes$cat, stringsAsFactors = FALSE)
    out <- if (is.null(out)) cat_df else cbind(out, cat_df)
  }
  out
}

estimate_lambda <- function(x_num, x_cat) {
  num_part <- 1
  if (ncol(x_num) > 0L) {
    num_part <- mean(vapply(x_num, stats::var, numeric(1), na.rm = TRUE), na.rm = TRUE)
  }
  if (ncol(x_cat) == 0L) return(0)
  gini <- function(z) {
    p <- prop.table(table(z, useNA = "no"))
    if (length(p) == 0L) return(NA_real_)
    1 - sum(p^2)
  }
  cat_part <- mean(vapply(x_cat, gini, numeric(1)), na.rm = TRUE)
  if (is.na(cat_part) || cat_part <= 0) return(1)
  num_part / cat_part
}
