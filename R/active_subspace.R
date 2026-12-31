#' Estimate an active subspace.
#'
#' Estimates the active subspace of the likelihood with respect to one vector
#' variable \eqn{\theta} (Constantine, Kent and Bui-Thanh, 2016): the leading
#' eigenvectors of
#' \deqn{\hat{C} = \sum_m w_m \nabla \log l(\theta_m) \nabla \log l(\theta_m)^T,}
#' where \eqn{l} is the product of the likelihood factors (all factors except
#' the priors, unless \code{index} is given) and the points \eqn{\theta_m}
#' are given or drawn from the prior. The directions in which the gradient of
#' the log-likelihood varies most are the active directions; the rest are
#' inactive.
#'
#' @param recipe A compiled ilike recipe, or the name of an ilike file.
#' @param variable The name of the variable (a vector) whose active subspace is estimated.
#' @param points (optional) A matrix with one row per point, giving the elements of \code{variable} (in R's column-major order for a matrix variable). Default: \code{draws} points from the prior.
#' @param parameters (optional) A named list with the values of the other variables at every point (used only with \code{points}).
#' @param weights (optional) Non-negative weights of the points, e.g. the weights of SMC particles. Default: equal weights.
#' @param draws (optional) The number of prior draws when \code{points} is not given (default 1000).
#' @param k (optional) The dimension of the active subspace: a whole number, or a number in (0, 1), the smallest dimension whose eigenvalues account for this fraction of the trace of \eqn{\hat{C}} (default 0.9).
#' @param index (optional) The factors whose gradients are used, numbered from 1 (default: all factors except the priors).
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param algorithm (optional) For a recipe with several algorithm sections: the name of one.
#' @param seed (optional) The seed for the prior draws (and for gradients estimated by simulation).
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A list with \code{values} (the eigenvalues of \eqn{\hat{C}}, decreasing), \code{vectors} (the eigenvectors, one per column, each with its largest element positive), \code{k}, \code{A} (the first \code{k} eigenvectors: the active directions), \code{B} (the others: the inactive directions), \code{C} (\eqn{\hat{C}}), \code{points} and \code{gradients} (one row per point).
#' @export
active_subspace = function(recipe,
                           variable,
                           points = NULL,
                           parameters = list(),
                           weights = NULL,
                           draws = 1000,
                           k = 0.9,
                           index = NULL,
                           constants = list(),
                           algorithm = NULL,
                           seed = NULL,
                           model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  if (!is.character(variable) || length(variable) != 1)
    stop("active_subspace: variable is the name of one variable.", call. = FALSE)
  if (!is.numeric(k) || length(k) != 1 || is.na(k) || k <= 0 || (k >= 1 && k != round(k)))
    stop("active_subspace: k is a whole number (the dimension) or a number in (0, 1) (a fraction of the trace).", call. = FALSE)
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  prepared = prepare_recipe(recipe, algorithm, constants)
  # (C3700) a surrogate may be in the model: it is outside the target, so the
  # default factors leave it out
  prepared$recipe$ilike_surrogates_allowed = TRUE
  if (is.null(seed))
    seed = default_seed()

  if (is.null(points))
  {
    if (!is.numeric(draws) || length(draws) != 1 || draws < 1 || draws != round(draws))
      stop("active_subspace: draws is a whole number, at least 1.", call. = FALSE)
    points = matrix(0, 0, 0)
  }
  else
  {
    if (is.data.frame(points))
      points = as.matrix(points)
    if (is.vector(points))
      points = matrix(points, nrow = 1)
    if (!is.numeric(points) || nrow(points) == 0)
      stop("active_subspace: points is a numeric matrix with one row per point.", call. = FALSE)
    storage.mode(points) = "double"
    draws = 0
  }
  evaluation_index = if (is.null(index)) integer(0) else as.integer(index)
  at = do_evaluate_gradients_at_points(prepared$recipe, prepared$constants, parameters, points,
                                       variable, evaluation_index, draws, seed)
  gradients = at$gradients
  n = nrow(gradients)
  d = ncol(gradients)

  if (is.null(weights))
    weights = rep(1 / n, n)
  else
  {
    if (!is.numeric(weights) || length(weights) != n || any(is.na(weights)) || any(weights < 0) || sum(weights) <= 0)
      stop(paste("active_subspace: weights are ", n, " non-negative numbers, not all zero (one per point).", sep = ""),
           call. = FALSE)
    weights = weights / sum(weights)
  }
  if (any(!is.finite(gradients)))
    stop("active_subspace: the gradient of the log-likelihood is not finite at some points.", call. = FALSE)

  C = crossprod(gradients, weights * gradients)
  C = (C + t(C)) / 2
  decomposition = eigen(C, symmetric = TRUE)
  values = decomposition$values
  vectors = decomposition$vectors
  # the sign of an eigenvector is arbitrary: make its largest element positive,
  # so that the same points give the same directions
  for (j in seq_len(d))
  {
    largest = which.max(abs(vectors[, j]))
    if (vectors[largest, j] < 0)
      vectors[, j] = -vectors[, j]
  }

  if (k >= 1)
  {
    if (k > d)
      stop(paste("active_subspace: k = ", k, " is larger than the dimension of ", variable, " (", d, ").", sep = ""),
           call. = FALSE)
  }
  else
  {
    total = sum(pmax(values, 0))
    if (total <= 0)
      stop("active_subspace: every gradient is zero, so the likelihood gives no direction (choose k as a whole number).",
           call. = FALSE)
    fraction = k
    k = which(cumsum(pmax(values, 0)) / total >= fraction - 1e-12)[1]
  }

  k = as.integer(k)
  list(values = values,
       vectors = vectors,
       k = k,
       A = vectors[, seq_len(k), drop = FALSE],
       B = vectors[, setdiff(seq_len(d), seq_len(k)), drop = FALSE],
       C = C,
       points = at$points,
       gradients = gradients)
}
