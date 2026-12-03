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
#' By default (`model = "latent"`), KMM is the latent-class version of
#' k-prototypes: the parsimonious mixture of Biernacki et al. (2006), model
#' `[pk, Ej, L, B]` of MIXMOD, fitted by EM (`algo = "EM"`) or classification EM
#' (`algo = "CEM"`). In cluster \eqn{g}, numeric variable \eqn{j} is
#' \eqn{N(\mu_{gj}, \sigma_j^2)}, with the variance common to clusters, and
#' categorical variable \eqn{j} equals the cluster mode \eqn{\nu_{gj}} with
#' probability \eqn{1 - \varepsilon_j} and each of its \eqn{L_j - 1} other
#' levels with probability \eqn{\varepsilon_j / (L_j - 1)}; the proportions
#' \eqn{\pi_g} are free. Classification EM of this model is k-prototypes with
#' learned weights \eqn{1/\sigma_j^2} and
#' \eqn{\log\{(1 - \varepsilon_j)(L_j - 1)/\varepsilon_j\}}. Missing values
#' (assumed missing at random) drop out of each observation's likelihood, the
#' exact marginal likelihood under conditional independence; a row with no
#' observed value gets the proportions as posterior. By default
#' (`transform = "yj"`), each standardised continuous variable (at least 10
#' distinct observed values) enters through a Yeo-Johnson transform estimated
#' once on the whole sample (parameter in \eqn{[-1, 2]}) and held fixed; the
#' likelihood includes its Jacobian. Without it, a Gaussian mixture spends
#' components on the tails of skewed variables. `transform = "yj_em"`
#' re-estimates the parameters at every M-step (generalised EM); it fits skewed
#' clusters as well but makes partitions of real data less reproducible, since
#' cluster-dependent transforms create competing optima. `"none"` fits the plain
#' model.
#' Starts are k-means++ seedings. The fit returns posterior probabilities, parameters,
#' log-likelihood, BIC and ICL.
#'
#' The distance versions (`model = "adaptive"` or `"fixed"`) minimize a weighted
#' prototype distance combining squared Euclidean distance on numeric variables
#' and mismatch counts on categorical variables:
#'
#' \deqn{
#' D(x_i, p_g) = \sum_{j \in \mathcal{N}} (x_{ij} - \mu_{gj})^2 +
#' \lambda \sum_{j \in \mathcal{C}} I(x_{ij} \neq \nu_{gj}),
#' }
#'
#' where \eqn{\lambda \ge 0} balances categorical and numeric contributions.
#' With adaptive weights (the default), each numeric term and each categorical
#' mismatch is further multiplied by a per-variable weight
#' \eqn{w_j = \{T_j / (W_j + 0.25 T_j)\}^{1/2}}, where \eqn{T_j} is the total
#' and \eqn{W_j} the pooled within-cluster dispersion of variable \eqn{j}
#' (variance, or Gini impurity for categorical variables), updated at every
#' iteration; starts are compared by \eqn{\sum_j \log\{(W_j + 0.25 T_j) / T_j\}}.
#'
#' @references Biernacki, C., Celeux, G., Govaert, G. and Langrognet, F. (2006).
#'   Model-based cluster and discriminant analysis with the MIXMOD software.
#'   Computational Statistics and Data Analysis, 51(2), 587-600.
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
    seed = params$seed,
    model = if (is.null(params$model)) "latent" else params$model,
    algo = if (is.null(params$algo)) "EM" else params$algo,
    engine = if (is.null(params$engine)) "cpp" else params$engine
  )

  list(
    clusters = fit$cluster,
    n_clusters = fit$k,
    membership = fit$posterior,
    centers = NULL,
    prototypes = .kmm_combined_prototypes(fit$prototypes_original),
    distance_info = list(metric = "kmm", lambda = fit$lambda),
    fitted_object = fit,
    extras = list(
      objective = fit$objective,
      iterations = fit$iterations,
      within_components = fit$within_components,
      lambda = fit$lambda,
      prototypes = fit$prototypes,
      loglik = fit$loglik, bic = fit$bic, icl = fit$icl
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
  m <- .kmm_mats(prep$x_num, prep$x_cat, lev)
  if (identical(f$model, "latent")) {
    th <- f$parameters
    xn <- if (is.null(th$yj)) m$num else .kmm_yj_mat(m$num, th$yj)
    post <- .kmm_latent_post_cpp(xn, m$cat, m$nlev, m$n, th$mu, th$s2, th$modes, th$eps, th$pi)
    colnames(post) <- paste0("cluster_", seq_len(f$k))
    return(new_cluster_prediction(clusters = max.col(post, ties.method = "first"), membership = post,
                                  distances = NULL, method = object$method, prediction_type = "posterior"))
  }
  pr <- .kmm_proto_codes(f$prototypes, lev)
  d <- if (identical(f$engine, "cpp")) {
    .kmm_wdist_cpp(m$num, m$cat, pr$num, pr$cat, m$n, f$k, f$weights$num, f$weights$cat)
  } else .kmm_dist(m, pr, f$lambda, f$missing)
  new_cluster_prediction(clusters = max.col(-d, ties.method = "first"), membership = NULL,
                         distances = sqrt(d), method = object$method, prediction_type = "nearest_prototype")
}

kmm <- function(data, k, lambda = "auto", nstart = 10, iter.max = 100, tol = 1e-6, scale_numeric = TRUE,
                center_num = c("mean", "median", "trimmed"), missing = c("pairwise", "fail"), seed = NULL,
                model = c("latent", "adaptive", "fixed"), algo = c("EM", "CEM"), transform = c("yj", "yj_em", "none"),
                engine = c("cpp", "r")) {
  center_num <- match.arg(center_num)
  missing <- match.arg(missing)
  model <- match.arg(model); algo <- match.arg(algo); transform <- match.arg(transform); engine <- match.arg(engine)
  # the R engine (the implementation of phynotype <= 0.6.4) and median/trimmed centres use the fixed distance
  if (center_num != "mean") engine <- "r"
  if (engine == "r") model <- "fixed"
  if (model == "latent") {
    scale_numeric <- TRUE  # EM starts from unit variances; the likelihood is reported on the original scale
    if (base::missing(iter.max)) iter.max <- 500
    if (base::missing(tol)) tol <- 1e-10
  }
  data <- .kmm_check_data(data)
  # distance models: rows with no observed value have no distance; fit without them, then give them the
  # largest cluster (the latent model gives such rows the mixing proportions)
  empty <- rowSums(!is.na(data)) == 0
  if (model != "latent" && any(empty) && !all(empty)) {
    f <- kmm(data[!empty, , drop = FALSE], k, lambda = lambda, nstart = nstart, iter.max = iter.max, tol = tol,
             scale_numeric = scale_numeric, center_num = center_num, missing = missing, seed = seed, model = model,
             engine = engine)
    cl <- integer(nrow(data)); cl[!empty] <- f$cluster; cl[empty] <- which.max(f$size)
    f$cluster <- cl; f$size <- tabulate(cl, nbins = k); f$call <- match.call()
    return(f)
  }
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
  base <- list(k = as.integer(k), num_vars = prep$num_vars, cat_vars = prep$cat_vars, scale_numeric = scale_numeric,
               num_center = prep$num_center, num_scale = prep$num_scale, factor_levels = lev,
               center_num = center_num, missing = missing, engine = engine, model = model)
  if (model == "latent") {
    out <- c(.kmm_latent(m, n, as.integer(k), as.integer(nstart), algo, as.integer(iter.max), tol, prep, lev, lambda,
                         transform), base)
  } else {
    w <- list(num = rep(1, length(prep$num_vars)), cat = rep(lambda, length(lev)))
    if (engine == "cpp") {
      best <- .kmm_fit_cpp(m$num, m$cat, m$nlev, w$cat, n, as.integer(k), as.integer(nstart), as.integer(iter.max),
                           tol, model == "adaptive", KMM_SHRINK, KMM_POWER)
      best$size <- tabulate(best$cluster, nbins = k)
      if (model == "adaptive") w <- best$weights
    } else {
      best <- NULL
      for (s in seq_len(as.integer(nstart))) {
        fit_s <- kmm_single_start(m, n, as.integer(k), lambda, as.integer(iter.max), tol, center_num, missing)
        if (is.null(best) || fit_s$objective < best$objective) best <- fit_s
      }
    }
    out <- c(best[c("cluster", "size")], list(lambda = lambda), best[c("objective", "iterations")],
             list(prototypes = .kmm_proto_labels(best$prototypes, lev, prep$num_vars, prep$cat_vars),
                  within_components = .kmm_within_components(m, best$cluster, best$prototypes, lambda),
                  weights = list(num = stats::setNames(w$num, prep$num_vars), cat = stats::setNames(w$cat, prep$cat_vars))),
             base)
  }
  out$prototypes_original <- .kmm_prototypes_original_scale(out$prototypes, prep$num_center, prep$num_scale,
                                                            scale_numeric, out$parameters$yj)
  out$call <- match.call()
  class(out) <- "kmm"
  out
}

# k-means++ seeds with the fixed KMM distance: first row at random, each next row with probability
# proportional to its distance to the nearest seed; distinct, spread-out seeds keep EM from starting
# with identical components (which it cannot separate)
.kmm_pp_rows <- function(m, n, k, lambda) {
  r <- sample.int(n, 1L); dmin <- rep(Inf, n)
  while (length(r) < k) {
    s <- r[length(r)]
    d <- .kmm_dist(m, list(num = m$num[s, , drop = FALSE], cat = m$cat[s, , drop = FALSE]), lambda)[, 1]
    dmin <- pmin(dmin, d); w <- ifelse(is.finite(dmin), dmin, 0); w[r] <- 0
    r <- c(r, if (sum(w) > 0) sample.int(n, 1L, prob = w) else sample(setdiff(seq_len(n), r), 1L))
  }
  r
}

# Latent KMM fit: EM (or classification EM) of the MIXMOD model [pk, eps_j, lambda B] from nstart
# k-means++ seedings. Log-likelihood on the original numeric scale (Jacobian of the standardisation added);
# BIC and ICL count (k - 1) proportions, k p means, p variances and q dispersions.
.kmm_latent <- function(m, n, k, nstart, algo, iter.max, tol, prep, lev, lambda, transform) {
  p <- ncol(m$num); q <- ncol(m$cat); sc <- prep$num_scale
  if (p == 0) transform <- "none"
  # transformed variables: continuous ones (at least KMM_YJ_MIN distinct observed values); with "yj" the
  # parameter is estimated once on the whole sample and held fixed (cluster-dependent parameters make the
  # likelihood multimodal and the partitions unstable); "yj_em" re-estimates it at every M-step
  tr <- transform != "none" & apply(m$num, 2, function(z) length(unique(z[!is.na(z)]))) >= KMM_YJ_MIN
  lam0 <- rep(1, p)
  if (transform == "yj") lam0[tr] <- apply(m$num[, tr, drop = FALSE], 2, .kmm_yj_marginal, range = KMM_YJ_RANGE)
  if (transform == "yj_em") lam0[tr] <- apply(m$num[, tr, drop = FALSE], 2, .kmm_yj_marginal)
  mt <- if (any(tr)) replace(m, "num", list(.kmm_yj_mat(m$num, lam0))) else m
  init <- matrix(t(replicate(nstart, .kmm_pp_rows(mt, n, k, lambda))) - 1L, nstart)
  r <- if (transform == "yj_em") .kmm_latent_cpp(m$num, m$cat, m$nlev, n, k, init, algo == "CEM", iter.max, tol, lam0, TRUE)
       else .kmm_latent_cpp(mt$num, m$cat, m$nlev, n, k, init, algo == "CEM", iter.max, tol, lam0, FALSE)
  if (transform == "yj") {  # Jacobian of the fixed transform, so the likelihood is on the data scale
    r$loglik <- r$loglik + sum(vapply(which(tr), function(j) {
      z <- m$num[, j]; (lam0[j] - 1) * sum(sign(z) * log1p(abs(z)), na.rm = TRUE) }, 0))
    r$lambda <- lam0
  }
  if (transform == "yj_em") r$lambda[!tr] <- 1
  transform <- any(tr)
  ll <- r$loglik - if (p) sum(colSums(!is.na(m$num)) * log(sc)) else 0
  npar <- (k - 1) + k * p + p + q + sum(tr)
  t <- r$posterior; ent <- -sum(t[t > 0] * log(t[t > 0]))
  cl <- max.col(t, ties.method = "first")
  dimnames(t) <- list(NULL, paste0("cluster_", seq_len(k)))
  list(cluster = cl, size = tabulate(cl, nbins = k), lambda = NA_real_, objective = -ll, iterations = r$iterations,
       prototypes = .kmm_proto_labels(list(num = r$mu, cat = r$modes), lev, prep$num_vars, prep$cat_vars),
       within_components = NULL, posterior = t, algo = algo,
       parameters = list(pi = r$pi, mu = r$mu, s2 = r$s2, modes = r$modes, eps = stats::setNames(r$eps, prep$cat_vars),
                         sigma2 = stats::setNames(if (transform) r$s2 else r$s2 * sc^2, prep$num_vars),
                         yj = if (transform) stats::setNames(r$lambda, prep$num_vars)),
       loglik = ll, npar = npar, bic = -2 * ll + npar * log(n), icl = -2 * ll + npar * log(n) + 2 * ent)
}

# Adaptive weights: [total / (pooled within + KMM_SHRINK x total)]^KMM_POWER per variable, so a weight is at
# most (1 / KMM_SHRINK)^KMM_POWER = 2 times its base. Chosen on the kmm-bench pilot (2026-12-02).
KMM_SHRINK <- 0.25
KMM_YJ_MIN <- 10            # fewer distinct observed values: variable left untransformed
KMM_YJ_RANGE <- c(-1, 2)    # range of the fixed (marginal) Yeo-Johnson parameter
KMM_POWER <- 0.5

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


# Yeo-Johnson transform (vectorised) and its inverse; columns of a matrix with one parameter each
.kmm_yj <- function(z, l) {
  y <- z; pos <- !is.na(z) & z >= 0; neg <- !is.na(z) & z < 0
  y[pos] <- if (abs(l) < 1e-8) log1p(z[pos]) else ((z[pos] + 1)^l - 1) / l
  y[neg] <- if (abs(l - 2) < 1e-8) -log1p(-z[neg]) else -((1 - z[neg])^(2 - l) - 1) / (2 - l)
  y
}
.kmm_yj_inv <- function(y, l) {
  z <- y; pos <- !is.na(y) & y >= 0; neg <- !is.na(y) & y < 0
  z[pos] <- if (abs(l) < 1e-8) expm1(y[pos]) else (l * y[pos] + 1)^(1 / l) - 1
  z[neg] <- if (abs(l - 2) < 1e-8) -expm1(-y[neg]) else 1 - (1 - (2 - l) * y[neg])^(1 / (2 - l))
  z
}
.kmm_yj_mat <- function(x, l) { x[] <- vapply(seq_len(ncol(x)), function(j) .kmm_yj(x[, j], l[j]), x[, 1]); x }
# marginal maximum-likelihood transform parameter of one standardised variable (normal after transform)
.kmm_yj_marginal <- function(z, range = c(-2, 4)) {
  z <- z[!is.na(z)]; sj <- sum(sign(z) * log1p(abs(z)))
  stats::optimize(function(l) 0.5 * length(z) * log(mean((.kmm_yj(z, l) - mean(.kmm_yj(z, l)))^2)) - (l - 1) * sj,
                  range)$minimum
}
