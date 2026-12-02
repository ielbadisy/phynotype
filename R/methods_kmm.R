#' Validation helpers for KMM
#'
#' @param data A data frame or matrix.
#' @param params Method parameters.
#' @keywords internal
validate_kmm_params <- function(data, params) {
  k <- check_required_k(params$k)
  if (!is.data.frame(data)) {
    stop("`kmm` requires row-by-feature data.", call. = FALSE)
  }
  if (k > nrow(data)) {
    stop("`k` cannot exceed the number of observations.", call. = FALSE)
  }
}

#' Fit the KMM algorithm
#'
#' KMM is a mixed-data clustering algorithm that minimizes a weighted
#' prototype distance combining squared Euclidean distance on numeric variables
#' and mismatch counts on categorical variables:
#'
#' \deqn{
#' D(x_i, p_g) = \sum_{j \in \mathcal{N}} (x_{ij} - \mu_{gj})^2 +
#' \lambda \sum_{j \in \mathcal{C}} I(x_{ij} \neq \nu_{gj}),
#' }
#'
#' where \eqn{\lambda \ge 0} balances categorical and numeric contributions.
#'
#' @param data Mixed-type data frame.
#' @param params Method parameters.
#' @keywords internal
fit_kmm <- function(data, params) {
  fit <- kmm(
    data = data,
    k = as.integer(params$k),
    lambda = if (is.null(params$lambda)) "auto" else params$lambda,
    nstart = if (is.null(params$nstart)) 10L else as.integer(params$nstart),
    iter.max = if (is.null(params$iter.max)) 100L else as.integer(params$iter.max),
    tol = if (is.null(params$tol)) 1e-6 else params$tol,
    scale_numeric = if (is.null(params$scale_numeric)) TRUE else isTRUE(params$scale_numeric),
    center_num = if (is.null(params$center_num)) "mean" else params$center_num,
    missing = if (is.null(params$missing)) "pairwise" else params$missing,
    seed = params$seed
  )

  list(
    clusters = fit$cluster,
    n_clusters = fit$k,
    membership = NULL,
    centers = NULL,
    prototypes = .kmm_combined_prototypes(fit$prototypes_original),
    distance_info = list(metric = "kmm", lambda = fit$lambda),
    fitted_object = fit,
    extras = list(
      objective = fit$objective,
      iterations = fit$iterations,
      within_components = fit$within_components,
      lambda = fit$lambda,
      prototypes = fit$prototypes
    )
  )
}

#' Predict with KMM
#'
#' @param object A `cluster_fit` object.
#' @param new_data Mixed-type data frame.
#' @keywords internal
predict_kmm <- function(object, new_data, ...) {
  f <- object$fitted_object
  data <- as.data.frame(new_data, stringsAsFactors = FALSE)
  miss <- setdiff(object$data_info$feature_names, names(data))
  if (length(miss)) stop("`new_data` is missing variables: ", paste(miss, collapse = ", "), call. = FALSE)
  prep <- .kmm_prepare(data[object$data_info$feature_names],
                       scale_numeric = if (is.null(f$scale_numeric)) TRUE else f$scale_numeric,
                       num_center = f$num_center, num_scale = f$num_scale, factor_levels = f$factor_levels)
  lev <- lapply(prep$x_cat, levels)
  d <- .kmm_dist(.kmm_mats(prep$x_num, prep$x_cat, lev), .kmm_proto_codes(f$prototypes, lev), f$lambda,
                 f$missing)
  new_cluster_prediction(clusters = max.col(-d, ties.method = "first"), membership = NULL,
                         distances = sqrt(d), method = object$method, prediction_type = "nearest_prototype")
}

kmm <- function(data, k, lambda = "auto", nstart = 10, iter.max = 100, tol = 1e-6, scale_numeric = TRUE,
                center_num = c("mean", "median", "trimmed"), missing = c("pairwise", "fail"), seed = NULL) {
  center_num <- match.arg(center_num)
  missing <- match.arg(missing)
  data <- .kmm_check_data(data)
  prep <- .kmm_prepare(data, scale_numeric = scale_numeric)
  n <- .kmm_n(prep$x_num, prep$x_cat)
  if (k > n) stop("`k` cannot exceed the number of observations.", call. = FALSE)
  if (missing == "fail" && anyNA(data)) {
    stop("Missing values detected; use missing = 'pairwise' or handle missing values before fitting.", call. = FALSE)
  }
  lev <- lapply(prep$x_cat, levels)
  if (identical(lambda, "auto")) lambda <- estimate_lambda(prep$x_num, prep$x_cat)
  if (!is.numeric(lambda) || length(lambda) != 1L || is.na(lambda) || lambda < 0) {
    stop("`lambda` must be 'auto' or a single non-negative number.", call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)
  m <- .kmm_mats(prep$x_num, prep$x_cat, lev)
  best <- NULL
  for (s in seq_len(as.integer(nstart))) {
    fit_s <- kmm_single_start(m, n, as.integer(k), lambda, as.integer(iter.max), tol, center_num, missing)
    if (is.null(best) || fit_s$objective < best$objective) best <- fit_s
  }
  out <- c(best[c("cluster", "size")], list(k = as.integer(k), lambda = lambda), best[c("objective", "iterations")],
           list(prototypes = .kmm_proto_labels(best$prototypes, lev, prep$num_vars, prep$cat_vars),
                within_components = .kmm_within_components(m, best$cluster, best$prototypes, lambda),
                num_vars = prep$num_vars, cat_vars = prep$cat_vars,
                scale_numeric = scale_numeric, num_center = prep$num_center, num_scale = prep$num_scale,
                factor_levels = lev, center_num = center_num, missing = missing))
  out$prototypes_original <- .kmm_prototypes_original_scale(out$prototypes, prep$num_center, prep$num_scale,
                                                            scale_numeric)
  out$call <- match.call()
  class(out) <- "kmm"
  out
}

# One Lloyd-type run from k random rows. Distances and prototype updates run in C++; the random
# tie-breaking stays in max.col() so the random stream matches the original R implementation.
kmm_single_start <- function(m, n, k, lambda, iter.max, tol, center_num, missing) {
  init <- sample(seq_len(n), k)
  pr <- list(num = m$num[init, , drop = FALSE], cat = m$cat[init, , drop = FALSE])
  cluster <- rep(NA_integer_, n); old <- Inf; idx <- seq_len(n)
  for (iter in seq_len(iter.max)) {
    d <- .kmm_dist(m, pr, lambda, missing)
    dmin <- d[cbind(idx, max.col(-d, ties.method = "first"))]
    if (any(!is.finite(dmin))) stop("At least one observation has no observed distance components.", call. = FALSE)
    new <- max.col(-d, ties.method = "random")
    objective <- sum(d[cbind(idx, new)])
    empty <- which(tabulate(new, nbins = k) == 0L)
    if (length(empty)) new[order(dmin, decreasing = TRUE)[seq_along(empty)]] <- empty
    pr <- .kmm_update(m, new, k, center_num)
    if (identical(new, cluster) || abs(old - objective) < tol) {
      cluster <- new
      break
    }
    cluster <- new; old <- objective
  }
  list(cluster = cluster, size = tabulate(cluster, nbins = k), objective = objective, iterations = iter,
       prototypes = pr)
}

#' Estimate the KMM lambda weight
#'
#' @param data Mixed-type data.
#' @param scale_numeric Logical.
#' @keywords internal
lambda_kmm <- function(data, scale_numeric = TRUE) {
  prep <- .kmm_prepare(data, scale_numeric = scale_numeric)
  estimate_lambda(prep$x_num, prep$x_cat)
}

