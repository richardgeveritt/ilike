#' A proposal fitted to the output of another algorithm
#'
#' Fits an importance proposal to the output of a cheaper or earlier run (\code{\link{MFDS}}, \code{\link{IENKI}},
#' \code{\link{MCMC}}, \code{\link{Laplace}}, or a weighted sample from \code{\link{IS}} or \code{\link{SMC_with_MCMC}}), for
#' the argument \code{proposal} of \code{\link{IS}}, \code{\link{SMC_with_MCMC}} and \code{\link{SMC_marginal}}. New points are
#' drawn from the fitted distribution and weighted by its density, so the result does not depend on how good the other run
#' was: a poor fit makes the estimates noisier, not wrong.
#'
#' The proposal is \code{(1 - prior_weight) t + prior_weight prior}: a multivariate t with \code{df} degrees of freedom, with
#' the mean and covariance (as its scale matrix) of the run's final sample, mixed with the model's prior. Both parts have
#' known densities. (The sample itself has none, so it is not the proposal.) The t is on the scale where each parameter is
#' unbounded (the log of a positive parameter, the logit of one in an interval), and its density includes the Jacobian. Its
#' heavy tails keep the weights stable. The prior part bounds the weights by the likelihood's maximum divided by
#' \code{prior_weight}, and covers what the run missed: without it, a mode that the run did not find is lost, with no sign of
#' it in the effective sample size or the Pareto diagnostic. With it, a low effective sample size shows that something was
#' missed. The attribute \code{components} of the estimate says how much of the weight came from each part.
#'
#' Give the run that uses the proposal a different \code{seed} from the run it was fitted to.
#'
#' @param fit The other run: the folder of its results (as returned by \code{MFDS}, or results_path/results_name), what
#'   \code{\link{Laplace}} returned, or a data frame from \code{load_enk_output}, \code{load_mcmc_output} or
#'   \code{load_smc_output}.
#' @param df (optional) The degrees of freedom of the t (default 5); \code{Inf} for a Gaussian.
#' @param prior_weight (optional) The proportion of the prior in the proposal, from 0 (none) to less than 1 (default 0.1).
#'   Use 0 for an improper prior, which cannot be simulated.
#' @param burn_in (optional) For MCMC output: the number of stored iterations left out at the start of each chain (default 0).
#' @param scale (optional) "auto" (default: each parameter's unbounded scale) or "none" (the model's own scale).
#' @return An object for the argument \code{proposal}, with \code{variables}, \code{df}, \code{prior_weight}, \code{mean} and
#'   \code{covariance} (of the sample on the model's scale, e.g. for \code{mvnorm_rw}), and \code{initial_values}, a function:
#'   \code{initial_values(n)} gives n starting points for \code{\link{MCMC}} (from the run's sample, chosen at random: written in a call of \code{MCMC} with a seed, the same each time; for Laplace, the mode).
#' @examples
#' \dontrun{
#' MCMC("model.ilike", results_name = "fit", seed = 1)
#' q = fit_proposal("fit", burn_in = 1000)
#' IS("model.ilike", proposal = q, number_of_importance_points = 10000, seed = 2)
#' }
#' @export
fit_proposal = function(fit, df = 5, prior_weight = 0.1, burn_in = 0, scale = "auto")
{
  if (!is.numeric(df) || length(df) != 1 || is.na(df) || df <= 0)
    stop("fit_proposal: df is a positive number, or Inf for a Gaussian.", call. = FALSE)
  if (!is.numeric(prior_weight) || length(prior_weight) != 1 || is.na(prior_weight) || prior_weight < 0 || prior_weight >= 1)
    stop("fit_proposal: prior_weight is a proportion, from 0 to less than 1.", call. = FALSE)
  if (!is.numeric(burn_in) || length(burn_in) != 1 || is.na(burn_in) || burn_in < 0 || burn_in != round(burn_in))
    stop("fit_proposal: burn_in is a whole number of stored iterations.", call. = FALSE)
  if (!is.character(scale) || length(scale) != 1 || !(scale %in% c("auto", "none")))
    stop("fit_proposal: scale is \"auto\" or \"none\".", call. = FALSE)
  common = list(df = df, prior_weight = prior_weight, scale = scale)

  # Laplace: its Gaussian on the scale it used
  if (is.list(fit) && !is.data.frame(fit) && !is.null(fit$mode_transformed) && !is.null(fit$covariance_transformed))
  {
    if (identical(fit$scale, "section"))
      stop("fit_proposal: this Laplace approximation used its section's transform = ...; run Laplace with transform = \"auto\" or \"none\".", call. = FALSE)
    if (!missing(scale) && (scale != (if (isTRUE(fit$transformed)) "auto" else "none")))
      stop("fit_proposal: the scale of a Laplace approximation is the one it was made on (Laplace(..., transform = )).", call. = FALSE)
    common$scale = if (isTRUE(fit$transformed)) "auto" else "none"
    return(structure(c(list(variables = fit$variables, source = "Laplace", mean = unlist(lapply(fit$mode[fit$variables], as.numeric), use.names = FALSE),
                            covariance = fit$covariance, sizes = lengths(fit$mode[fit$variables]), fitted_mean = matrix(fit$mode_transformed, ncol = 1), fitted_covariance = as.matrix(fit$covariance_transformed),
                            initial_values = function(n) rep(list(fit$mode), n)), common), class = "ilike_fitted_proposal"))
  }

  source = "a sample"
  if (is.character(fit) && length(fit) == 1)
  {
    folder = as.character(fit)
    if (!dir.exists(folder))
      stop(paste0("fit_proposal: there is no folder ", folder, "."), call. = FALSE)
    if (dir.exists(file.path(folder, "ilike_enk")))
    {
      refuse_own_transform(folder)
      source = "an ensemble"
      fit = load_enk_output(folder)
    }
    else if (is_mcmc_results(folder))
    {
      source = "MCMC"
      fit = load_mcmc_output(folder)
    }
    else
    {
      source = "a weighted sample"
      fit = load_smc_output(folder)
    }
  }
  if (!is.data.frame(fit) || !all(c("ParameterName", "Dimension", "Value") %in% names(fit)))
    stop("fit_proposal: fit is a folder of results, the value of Laplace(), or a data frame from load_enk_output, load_mcmc_output or ",
         "load_smc_output (in the long format).", call. = FALSE)
  # the last target (an ensemble's or an SMC's), one row a point
  if ("Target" %in% names(fit))
    fit = fit[fit$Target == max(fit$Target), , drop = FALSE]
  point = intersect(c("Chain", "Iteration", "Particle"), names(fit))
  if (burn_in > 0)
  {
    if (!("Iteration" %in% names(fit)))
      stop("fit_proposal: burn_in is for MCMC output.", call. = FALSE)
    kept = sort(unique(fit$Iteration))
    if (burn_in >= length(kept))
      stop("fit_proposal: burn_in leaves no iterations.", call. = FALSE)
    fit = fit[fit$Iteration > kept[burn_in], , drop = FALSE]
  }
  # (the label of a mixture proposal is not a parameter)
  names_found = unique(as.character(fit$ParameterName))
  key = do.call(paste, c(lapply(point, function(p) fit[[p]]), sep = "\r"))
  points = unique(key)
  blocks = list()
  for (name in names_found)
  {
    rows = as.character(fit$ParameterName) == name
    dimensions = sort(unique(fit$Dimension[rows]))
    m = matrix(NA_real_, length(points), length(dimensions))
    m[cbind(match(key[rows], points), match(fit$Dimension[rows], dimensions))] = fit$Value[rows]
    blocks[[name]] = m
  }
  weights = NULL
  if ("LogWeight" %in% names(fit))
  {
    lw = fit$LogWeight[match(points, key)]
    weights = exp(lw - max(lw))
    weights = weights/sum(weights)
  }
  structure(c(list(variables = names_found, source = source, blocks = blocks, weights = weights), common), class = "ilike_fitted_proposal") |>
    finish_fitted_proposal(names_found)
}

# the parts that depend on which variables are the model's (all of the
# sample's until a model is given: see fitted_proposal_entry)
finish_fitted_proposal = function(x, variables)
{
  draws = do.call(cbind, x$blocks[variables])
  if (anyNA(draws))
    stop("fit_proposal: some points have no value for some parameters.", call. = FALSE)
  w = if (is.null(x$weights)) rep(1/nrow(draws), nrow(draws)) else x$weights
  x$variables = variables
  x$mean = colSums(draws*w)
  centred = sweep(draws, 2, x$mean)
  x$covariance = if (nrow(draws) > 1) crossprod(centred*sqrt(w))/(1 - sum(w^2)) else matrix(NA_real_, ncol(draws), ncol(draws))
  x$draws = draws
  blocks = x$blocks[variables]
  x$initial_values = function(n)
    lapply(sample.int(nrow(draws), n, replace = n > nrow(draws), prob = w), function(i) lapply(blocks, function(b) b[i, ]))
  x
}

# the entry of a recipe's algorithm that make_fitted_proposal (recipe_mcmc.cpp)
# reads. compiled: the recipe, whose parameters the proposal must cover
fitted_proposal_entry = function(x, compiled)
{
  model = as.character(compiled$laplace$variables)
  if (length(model) == 0)
    stop("proposal: a fitted proposal needs a model whose parameters have distributions.", call. = FALSE)
  missing = setdiff(model, x$variables)
  if (length(missing) > 0)
    stop(paste0("proposal: the fitted proposal has no ", paste(missing, collapse = ", "), ", which the model has: was it fitted to a run of this model?"), call. = FALSE)
  node = list(variables = model, df = if (is.finite(x$df)) x$df else 0, prior_weight = x$prior_weight, scale = x$scale)
  if (!is.null(x$fitted_mean))
  {
    if (!identical(model, x$variables))
      stop("proposal: this Laplace approximation has other parameters than the model.", call. = FALSE)
    node$mean = x$fitted_mean
    node$covariance = x$fitted_covariance
  }
  else
  {
    x = finish_fitted_proposal(x, model)
    if (nrow(x$draws) <= ncol(x$draws))
      stop(paste0("proposal: ", nrow(x$draws), " points are too few to fit a proposal of ", ncol(x$draws), " parameter values."), call. = FALSE)
    if (all(x$draws == round(x$draws)))
      stop("proposal: the parameters look discrete, for which a t proposal has no use.", call. = FALSE)
    node$draws = x$draws
    if (!is.null(x$weights))
      node$weights = matrix(x$weights, ncol = 1)
  }
  # (C2600) the parameters' shapes come from a draw of the prior, which a flat one does not have
  if (length(compiled$flat_priors) > 0)
  {
    if (x$prior_weight > 0)
      stop(paste0("proposal: the prior of ", paste(compiled$flat_priors, collapse = ", "), " is flat, so it cannot be a part of the proposal: ",
                  "use fit_proposal(..., prior_weight = 0)."), call. = FALSE)
    node$sizes = if (is.null(x$blocks)) x$sizes[model] else vapply(x$blocks[model], ncol, numeric(1))
    node$sizes = as.numeric(node$sizes)
  }
  list(list(is_fitted = node))
}

# whether a folder of results was written by MCMC (which records its burn-in)
is_mcmc_results = function(folder)
{
  path = padded_output_file(folder)
  if (path == "")
    return(FALSE)
  h5f = hdf5r::H5File$new(path, mode = "r")
  on.exit(try(h5f$close_all(), silent = TRUE), add = TRUE)
  "mcmc_burn_in" %in% hdf5r::h5attr_names(h5f)
}

# MFDS with transform = cpp::f: its prior statements describe the Gaussian
# before the transformation, so the file means another model elsewhere

refuse_own_transform = function(folder)
{
  path = file.path(folder, "ilike_enk", "output.h5")
  own = file.exists(file.path(folder, "own_transform")) # (how earlier versions mark it)
  if (!own && file.exists(path))
  {
    h5f = hdf5r::H5File$new(path, mode = "r")
    on.exit(try(h5f$close_all(), silent = TRUE), add = TRUE)
    own = "mfds_own_transform" %in% hdf5r::h5attr_names(h5f)
  }
  if (own)
    stop("fit_proposal: this MFDS run used transform = cpp::f, with which the file's prior is that of the Gaussian before the ",
         "transformation, so the same file means another model to IS, SMC and MCMC. Write the transformation as a deterministic node ",
         "(u ~ norm(0, 1), theta <- exp(u)) instead.", call. = FALSE)
}

#' @export
print.ilike_fitted_proposal = function(x, ...)
{
  cat("A proposal fitted to ", x$source, if (!is.null(x$draws)) paste0(" (", nrow(x$draws), " points)"), "\n", sep = "")
  cat("  ", if (is.finite(x$df)) paste0("a t with ", x$df, " degrees of freedom") else "a Gaussian",
      if (x$scale == "auto") ", on the parameters' unbounded scales", if (x$prior_weight > 0) paste0("; ", 100*x$prior_weight, "% of the points from the prior"), "\n", sep = "")
  sizes = if (is.null(x$blocks)) NULL else vapply(x$blocks[x$variables], ncol, 1L)
  labels = if (is.null(sizes)) seq_along(x$mean) else unlist(Map(function(v, k) if (k == 1) v else paste0(v, "[", seq_len(k), "]"), x$variables, sizes))
  print(data.frame(mean = as.numeric(x$mean), sd = sqrt(diag(as.matrix(x$covariance))), row.names = make.unique(as.character(labels))))
  invisible(x)
}
