#' One entry point for interpreting a clustering
#'
#' Runs one of the interpretation tools, chosen by the question it answers.
#' Each result has its own `print()` and `plot()` methods; the underlying
#' functions stay available and take the same arguments.
#'
#' | `type` | Question | Function |
#' |---|---|---|
#' | `"map"` | What single change would move an observation to another cluster? | [ceterisparibus()] |
#' | `"switch"` | How far is each observation from another cluster? | [switchpoints()] |
#' | `"lime"` | Which features pull an observation into its cluster? | [limeexplain()] |
#' | `"certainty"` | How close is each observation to a border? | [certainty()] |
#' | `"importance"` | Which features does the clustering rule rely on? | [featureimportance()] |
#' | `"uncertainty"` | How sure are we of each cluster and allocation, with another sample? | [uncertainty()] |
#'
#' @param object A `cluster_fit` from [cluster()] (or, for `type = "uncertainty"`,
#'   a `metacluster_fit` from [metacluster()]).
#' @param new_data Observations to explain. Required for `"map"`, `"switch"`,
#'   and `"lime"`; optional for `"certainty"` (default: the training data);
#'   not used by `"importance"` and `"uncertainty"`, which describe the whole fit.
#' @param type The question to answer; see the table.
#' @param ... Further arguments for the underlying function, such as `n_boot`
#'   or `seed`.
#'
#' @return The result of the underlying function.
#'
#' @export
#'
#' @examples
#' fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
#' cp <- interpret(fit, iris[51, 1:4])
#' plot(cp)
#' plot(interpret(fit, type = "certainty"))
#' imp <- interpret(fit, type = "importance", n_repeats = 3, seed = 1)
#' plot(imp)
interpret <- function(object, new_data = NULL,
                      type = c("map", "switch", "lime", "certainty", "importance", "uncertainty"), ...) {
  type <- match.arg(type)
  if (type %in% c("map", "switch", "lime") && is.null(new_data)) {
    stop("`new_data` is required for `type = \"", type, "\"`: the observations to explain.", call. = FALSE)
  }
  if (type %in% c("importance", "uncertainty") && !is.null(new_data)) {
    stop("`type = \"", type, "\"` describes the whole fit; leave `new_data` out.", call. = FALSE)
  }
  switch(type,
    map = ceterisparibus(object, new_data, ...),
    switch = switchpoints(object, new_data, ...),
    lime = limeexplain(object, new_data, ...),
    certainty = certainty(object, new_data, ...),
    importance = featureimportance(object, ...),
    uncertainty = uncertainty(object, ...)
  )
}
