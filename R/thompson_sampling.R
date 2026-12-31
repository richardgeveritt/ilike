# (dev/algorithms/generalised-bayes.md RL3) posterior draws from an SMC run, a
# prequential model's forecasts from R, and Thompson sampling over draws

#' Equal-weight draws from the final generation of an SMC run.
#'
#' Resamples the particles of the last target's last MCMC step (systematic resampling, with R's random number
#' generator, so \code{set.seed} makes it reproducible) to \code{n} points with equal weights.
#'
#' @param results The results directory of an SMC run (\code{SMC_with_MCMC}, \code{SMC} or \code{continue_SMC}).
#' @param n The number of draws.
#' @param results_path (optional) The path containing the results directory (default: the working directory).
#' @return A list of \code{n} points, each a named list of the parameters' values (as \code{evaluate_log} and
#'   \code{simulate_forecast} take them).
#' @export
smc_draws = function(results, n = 1, results_path = getwd())
{
  if (!is.numeric(n) || (length(n) != 1) || (n < 1) || (n != floor(n)))
    stop("smc_draws: n is the number of draws, a whole number from 1.", call. = FALSE)
  directory = if (dir.exists(results)) results else file.path(results_path, results)
  o = load_smc_output(directory)
  o = o[o$Target == max(o$Target), , drop = FALSE]
  o = o[o$Iteration == max(o$Iteration), , drop = FALSE]
  particles = unique(o$Particle)
  first = o[!duplicated(o$Particle), , drop = FALSE]
  log_w = first$LogWeight[match(particles, first$Particle)]
  w = exp(log_w - max(log_w)); w = w / sum(w)
  # systematic resampling
  u = (stats::runif(1) + seq_len(n) - 1) / n
  chosen = particles[pmin(findInterval(u, cumsum(w)) + 1, length(particles))]
  names_in_order = unique(o$ParameterName)
  point = function(p)
  {
    rows = o[o$Particle == p, , drop = FALSE]
    out = lapply(names_in_order, function(v) { r = rows[rows$ParameterName == v, , drop = FALSE]; r$Value[order(r$Dimension)] })
    names(out) = names_in_order
    out
  }
  points = lapply(unique(chosen), point)
  names(points) = unique(chosen)
  unname(points[as.character(chosen)])
}

#' Draw from a prequential model's one-step-ahead forecast.
#'
#' Calls the forecast of a factor \code{sbi(..., forecast = f, ...)} (a simulator drawing one row at a time) from R:
#' \code{n} draws of row \code{t} of its data variable, given the data, at each point. With the history of a sequential
#' decision problem in the data (the states so far and the actions taken, the action just chosen included), row
#' \code{t} one beyond the last state forecasts the next state; it also gives posterior predictive forecasts of any
#' prequential model.
#'
#' @param recipe A compiled ilike recipe, or an ilike file.
#' @param parameters One point (a named list of the parameters' values), or a list of points such as \code{smc_draws}
#'   gives.
#' @param t The row forecast (numbered from 1); the forecast reads the rows before it.
#' @param data (optional) A named list of data variables replacing the recipe's (default: the recipe's data).
#' @param n (optional) The number of draws at each point (default 1).
#' @param factor (optional) The factor, by name or number from 1 (default: the only factor with a forecast).
#' @param seed (optional) The seed for the random number generator.
#' @return For one point, an \code{n} x d matrix (one draw of the row per row); for a list of points, a list of them.
#' @export
simulate_forecast = function(recipe, parameters, t, data = NULL, n = 1, factor = NULL, seed = NULL)
{
  if (is.character(recipe))
    recipe = compile(recipe)
  forecasts = which(sapply(recipe$factor, function(f) is.list(f) && !is.null(f$forecast_simulate)))
  if (is.null(factor))
  {
    if (length(forecasts) != 1)
      stop(paste("simulate_forecast: the recipe has ", length(forecasts), " factors with a forecast drawn one row at a time; ",
                 "name one with factor = ...", sep = ""), call. = FALSE)
    factor = forecasts
  }
  else if (is.character(factor))
  {
    number = match(factor, recipe$factor_names)
    if (is.na(number))
      stop(paste("simulate_forecast: the recipe has no factor called ", factor, ".", sep = ""), call. = FALSE)
    factor = number
  }
  if (!(factor %in% forecasts))
    stop(paste("simulate_forecast: factor ", factor, " is not a scoring rule of forecasts drawn one row at a time ",
               "(sbi(..., forecast = f, ...)).", sep = ""), call. = FALSE)
  if (!is.numeric(t) || (length(t) != 1) || (t < 1) || (t != floor(t)))
    stop("simulate_forecast: t is the row forecast, a whole number from 1.", call. = FALSE)
  if (!is.numeric(n) || (length(n) != 1) || (n < 1) || (n != floor(n)))
    stop("simulate_forecast: n is the number of draws, a whole number from 1.", call. = FALSE)
  one = is.list(parameters) && !is.null(names(parameters)) && all(names(parameters) != "")
  points = if (one) list(parameters) else parameters
  # (a recipe in the ilike language is prepared as for a run; its algorithm does not change the factors)
  algorithm = if (identical(recipe$language, "ilike") && length(recipe$algorithms) > 0) names(recipe$algorithms)[1] else NULL
  recipe = prepare_recipe(recipe, algorithm, list())$recipe
  if (!is.null(data))
    recipe$data_override = data
  if (is.null(seed))
    seed = default_seed()
  out = do_simulate_forecast(recipe, as.integer(factor), points, as.integer(t), as.integer(n), seed)
  if (one) out[[1]] else out
}

#' Thompson sampling, and expected Thompson sampling, from an SMC posterior.
#'
#' Takes \code{n} equal-weight draws from the final generation of an SMC run (\code{smc_draws}), calls \code{q} at each
#' and averages the values it returns. \code{q(parameters, ...)} returns one value per action (for instance the action
#' values of a policy found by value iteration on the model at those parameters). With \code{n = 1} this is Thompson
#' sampling: the action best for one posterior draw. With \code{n > 1} it is expected Thompson sampling: the action
#' best on average over \code{n} draws. Playing the action, adding the new data and continuing the run
#' (\code{continue_SMC}) is left to the caller.
#'
#' @param results The results directory of an SMC run.
#' @param q A function of a point (a named list of the parameters' values) and \code{...}, returning a numeric vector,
#'   one value per action (named, if the actions have names).
#' @param n (optional) The number of posterior draws (default 1).
#' @param ... Further arguments to \code{q} (for instance the current state).
#' @param results_path (optional) The path containing the results directory (default: the working directory).
#' @return A list: \code{action}, the index (or name) of the action with the largest average value; \code{values}, the
#'   average values; \code{draws}, the points used.
#' @export
thompson_sampling = function(results, q, n = 1, ..., results_path = getwd())
{
  if (!is.function(q))
    stop("thompson_sampling: q is a function of a point (and ...) returning one value per action.", call. = FALSE)
  draws = smc_draws(results, n, results_path = results_path)
  values = lapply(draws, function(p) q(p, ...))
  sizes = sapply(values, length)
  if (any(sizes != sizes[1]) || (sizes[1] < 1) || !all(sapply(values, is.numeric)))
    stop("thompson_sampling: q must return a numeric vector with one value per action, the same length at every point.",
         call. = FALSE)
  average = Reduce(`+`, values) / length(values)
  names(average) = names(values[[1]])
  best = which.max(average)
  list(action = if (is.null(names(average))) unname(best) else names(average)[best], values = average, draws = draws)
}
