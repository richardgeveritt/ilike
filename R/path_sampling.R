#' Path sampling for the log evidence
#'
#' The log evidence, log Z, by path sampling (thermodynamic integration).
#' Along the path p(theta) p(y | theta)^lambda, lambda from 0 (the prior) to 1
#' (the posterior), log Z is the integral over lambda of the expectation of
#' log p(y | theta) under the tempered posterior. Three ways to estimate it:
#'
#' method = "unbiased" (the default): an unbiased estimate of log Z (Rischard,
#' Jacob and Pillai 2018, arXiv 1810.01382, section 3.1). Each pair of coupled
#' chains draws its own lambda from a density q on [0, 1], runs unbiased MCMC
#' with the likelihood raised to that power, and gives an unbiased estimate of
#' that expectation; divided by q(lambda) it is an unbiased estimate of log Z
#' (SMC and importance sampling are unbiased for Z, not log Z). The estimate is
#' the average over pairs, with its standard error from their spread.
#'
#' method = "mcmc": power posteriors (Friel and Pettitt 2008). One MCMC chain
#' at each power of grid (default (0, 1/20, ..., 1)^5, which puts most powers
#' near 0, where the expectation changes fastest), all in one MCMC run with
#' the section's termination; the expectation at each power is the chain's
#' average after its first share discard; log Z by the trapezoidal rule over
#' the grid. Consistent as the chains lengthen and the grid refines, but not
#' unbiased, and with no standard error (attribute per_power: each power's
#' expectation).
#'
#' method = "smc": one SMC run along the section's annealing schedule, with
#' its path-sampling estimate (SMC_with_MCMC with estimator = "path": the
#' trapezoidal rule over the schedule, Zhou, Johansen and Aston 2016); the
#' section is an SMC section.
#'
#' The recipe's algorithm section gives the moves and the path: an annealing
#' sequence, sequence = annealing(power, [0, 1], factors = [...]), names the
#' factors raised to the power (its schedule is not used). They must be exact
#' (not estimates: the expectation of the log of an estimate is not the log
#' likelihood). The section's estimator = unbiased(burn_in = k, length = l,
#' lag = L) gives the settings of each pair, as for unbiased_MCMC.
#'
#' Along a model parameter that the factors read (sequence = parameter(s,
#' [...], factors = [...]), e.g. the noise s of y[i] ~ norm(mu, s)), the
#' estimate is log z(s_K) - log z(s_1), z(s) the evidence with s held at that
#' value: the integral over s of the expectation of the derivative in s of the
#' factors that read s (from the gradient), by the trapezoidal rule, with draws
#' from one MCMC run at each value of grid (method = "mcmc", default the
#' sequence's values; no move may change s) or from the generations of one SMC
#' run along the sequence (method = "smc"). The attributes per_value (each
#' value's expectation) and curve (log z at each value over log z at the
#' first) give the curve. bridge_sampling with bridge = "path" gives the same
#' curve without the trapezoidal rule's error. With method = "unbiased" (a
#' section with estimator = unbiased(...)), each pair holds its own s, drawn
#' from q on the interval of the sequence's values (uniform, or with powers =
#' "tuned" from a pilot at each value of grid, default the sequence's values),
#' and the average over pairs of H/q(s), with the sign of s_K - s_1, is
#' unbiased for log z(s_K) - log z(s_1); per_pair gives each pair's Value, H
#' and Density. Its variance depends on the estimator's settings: a burn_in
#' and lag long enough for the chains to meet (a few times the meeting time)
#' keeps each pair's H from having heavy tails.
#'
#' With powers = "uniform", q is uniform on [0, 1]. With powers = "tuned", a
#' pilot runs pilot_pairs pairs at each power of grid, and q is proportional to
#' the square root of the mean square of the pairs' estimates at each power
#' (interpolated linearly between them), the choice that minimises the
#' estimate's variance (section 3.4); the pilot's cost is added, and its pairs
#' are not used in the estimate. The chains start from independent draws from
#' the prior (so the prior must be one that can be simulated), unless
#' initial_values gives one starting value for every chain.
#'
#' @param recipe A compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param method (optional) "unbiased" (the default), "mcmc" or "smc".
#' @param pairs With method = "unbiased": the number of pairs (each with its own power).
#' @param powers (optional) "uniform" (the default) or "tuned".
#' @param grid (optional) With method = "unbiased" and powers = "tuned": the powers of the pilot (default 0, 0.1, ..., 1); with method = "mcmc": the powers of the chains (default (0, 1/20, ..., 1)^5).
#' @param discard (optional) With method = "mcmc": the share of each chain discarded before averaging (default 0.1).
#' @param pilot_pairs (optional) With powers = "tuned": the pairs of the pilot at each power of grid (default 20).
#' @param initial_values (optional) One starting value for every chain (a list of one named list); without it, independent draws from the prior.
#' @param level (optional) The confidence level of the interval (default 0.95).
#' @param seed (optional) The seed.
#' @param algorithm (optional) The name of the algorithm section.
#' @param ... Other arguments of unbiased_MCMC, MCMC or SMC_with_MCMC (by method: burn_in, length, lag, parallel, model_parameter_list, ...); not results_name or initial_values.
#' @return A data frame with one row: Estimate (of log Z), StandardError, Lower, Upper and Pairs (NA where the method gives none), with the attribute method; with method = "unbiased", the attribute per_pair (a data frame with each pair's Power, its estimate H of the expected log likelihood there, and its Density q(Power)), and with powers = "tuned" the attribute pilot; with method = "mcmc", per_power; along a parameter, per_value and curve.
#' @export
path_sampling <- function(recipe, method = "unbiased", pairs = 1000, powers = "uniform", grid = NULL, pilot_pairs = 20,
                          discard = 0.1, initial_values = NULL, level = 0.95, seed = 1, algorithm = NULL, ...)
{
  extra = list(...)
  if (!(is.character(method) && (base::length(method) == 1) && (method %in% c("unbiased", "mcmc", "smc"))))
    stop("path_sampling: method is \"unbiased\", \"mcmc\" or \"smc\".", call. = FALSE)
  # (path-sampling.md PS-6) a path along a model parameter: sequence =
  # parameter(s, [...], factors = [...])
  if (is.character(recipe))
    recipe = compile(recipe)
  model_parameters = if (is.null(extra$model_parameter_list)) list() else extra$model_parameter_list
  prepared = prepare_recipe(recipe, algorithm, model_parameters)
  sequences = get_smc_sequences(prepared$recipe, prepared$model_parameter_list)
  if (!is.null(sequences) && (base::length(sequences$sequences) == 1) &&
      identical(as.character(sequences$sequences[[1]]$builtin), "parameter"))
  {
    if (method == "unbiased")
      return(path_sampling_parameter_unbiased(recipe, prepared, sequences, pairs, powers, grid, pilot_pairs, initial_values, level,
                                              seed, algorithm, extra))
    return(path_sampling_parameter(recipe, prepared, sequences, method, grid, discard, initial_values, seed, algorithm, extra))
  }
  if (method == "smc")
  {
    # one annealing SMC run, its path-sampling estimate (Zhou, Johansen and
    # Aston: the trapezoidal rule over its schedule)
    value = do.call(SMC_with_MCMC, c(list(recipe, estimator = "path", seed = seed, algorithm = algorithm), extra))
    result = data.frame(Estimate = as.numeric(value), StandardError = NA_real_, Lower = NA_real_, Upper = NA_real_, Pairs = NA_integer_)
    attr(result, "method") = "smc"
    return(result)
  }
  if (is.null(grid))
    grid = if (method == "mcmc") (0:20/20)^5 else seq(0, 1, by = 0.1)
  taken = intersect(names(extra), c("results_name", "results_path", "write_factor_output", "workers", "budget", "store"))
  if (base::length(taken) > 0)
    stop("path_sampling: ", paste(taken, collapse = ", "), " is set by path_sampling.", call. = FALSE)
  if (!(is.character(powers) && (base::length(powers) == 1) && (powers %in% c("uniform", "tuned"))))
    stop("path_sampling: powers is \"uniform\" or \"tuned\".", call. = FALSE)
  if ((base::length(pairs) != 1) || !is.numeric(pairs) || (pairs < 2) || (pairs != round(pairs)))
    stop("path_sampling: pairs is a whole number, 2 or more.", call. = FALSE)
  annealing = sequences
  if (is.null(annealing) || (base::length(annealing$sequences) != 1) ||
      !(as.character(annealing$sequences[[1]]$builtin) %in% c("annealing", "tempering")))
    stop("path_sampling: the algorithm section gives the path with one sequence = annealing(power, [0, 1], factors = [...]) ",
         "or parameter(s, [...], factors = [...]).", call. = FALSE)
  power_name = as.character(annealing$sequences[[1]]$arguments[[1]])
  if (method == "mcmc")
    return(path_sampling_mcmc(recipe, prepared, annealing, power_name, grid, discard, initial_values, seed, algorithm, extra))
  has_seed = exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (has_seed)
    saved = get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (has_seed) assign(".Random.seed", saved, envir = globalenv()) else
            if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()), add = TRUE)
  set.seed(seed)
  # one run of unbiased MCMC with pair p at power lambda[p]: each pair's
  # estimate H of the expected log likelihood (of the annealed factors,
  # untempered, as their outputs write it)
  run = function(lambda, run_seed)
  {
    n = base::length(lambda)
    if (is.null(initial_values))
    {
      draws = rate_prior_draws(path_sampling_prior_recipe(prepared$recipe), 2*n, run_seed, prepared$model_parameter_list)
      starts = lapply(seq_len(2*n), function(i) { s = draws[[i]]; s[[power_name]] = lambda[(i + 1) %/% 2]; s })
    }
    else
    {
      if (base::length(initial_values) != 1)
        stop("path_sampling: initial_values is one starting value for every chain.", call. = FALSE)
      starts = lapply(seq_len(2*n), function(i) { s = initial_values[[1]]; s[[power_name]] = lambda[(i + 1) %/% 2]; s })
    }
    r = prepared$recipe
    r$algorithms = NULL
    r = c(r, list())
    folder = tempfile("ilike_path_")
    on.exit(unlink(folder, recursive = TRUE), add = TRUE)
    chosen = recipe
    chosen$ilike_starts_are_draws = is.null(initial_values)
    suppressMessages(do.call(unbiased_MCMC, c(list(chosen, results_name = basename(folder), results_path = dirname(folder), pairs = n,
                                  write_factor_output = TRUE, initial_values = starts, seed = run_seed, algorithm = algorithm),
                             extra)))
    path_sampling_estimates(folder, n, path_sampling_from(prepared$recipe))
  }
  lambda_density = function(l) rep(1, base::length(l))
  draw_lambda = function(n) stats::runif(n)
  pilot = NULL
  if (powers == "tuned")
  {
    if (!is.numeric(grid) || (base::length(grid) < 2) || any(grid < 0) || any(grid > 1) || is.unsorted(grid, strictly = TRUE))
      stop("path_sampling: grid is increasing powers in [0, 1], at least two.", call. = FALSE)
    H = run(rep(grid, each = pilot_pairs), seed + 1)
    second = as.numeric(tapply(H^2, rep(seq_along(grid), each = pilot_pairs), mean))
    height = sqrt(second)
    if ((grid[1] > 0) || (grid[base::length(grid)] < 1))
      stop("path_sampling: with powers = \"tuned\", grid runs from 0 to 1.", call. = FALSE)
    tuned = path_density(grid, height)
    lambda_density = tuned$density
    draw_lambda = tuned$draw
    pilot = data.frame(Power = grid, RootMeanSquare = height)
  }
  lambda = draw_lambda(pairs)
  H = run(lambda, seed)
  q = lambda_density(lambda)
  values = H/q
  estimate = mean(values)
  se = stats::sd(values)/sqrt(pairs)
  z = stats::qnorm(1 - (1 - level)/2)
  result = data.frame(Estimate = estimate, StandardError = se, Lower = estimate - z*se, Upper = estimate + z*se, Pairs = pairs)
  attr(result, "per_pair") = data.frame(Power = lambda, H = H, Density = q)
  attr(result, "method") = "unbiased"
  if (!is.null(pilot))
    attr(result, "pilot") = pilot
  result
}

# (UM-28) each pair's estimate of the expected log likelihood of the annealed
# factors, from a run's folder: the factors' untempered values (their files
# factorK_annealed_exact.h5 in generation 2 of the MCMC output, every stored
# state of every chain, chain by chain, its first included) weighted by the
# states' weights
path_sampling_estimates <- function(folder, P, from = numeric(0))
{
  output = load_unbiased_mcmc_output(folder, nonzero = FALSE)
  # one row per state: the internal power variable's rows
  rows = output$ParameterName == "ilike_unbiased_power"
  states = output[rows, , drop = FALSE]
  chain = 2L*states$Pair - ifelse(states$Chain == "X", 1L, 0L)
  position = states$Time + 1L
  states_per_chain = as.integer(tapply(position, factor(chain, levels = seq_len(2L*P)), max))
  offsets = c(0L, cumsum(states_per_chain))
  index = offsets[chain] + position
  total = path_sampling_factor_values(file.path(folder, "ilike_smc", "iteration2"), from)
  if (base::length(total) != sum(states_per_chain))
    stop("path_sampling: the factor values written do not match the chains' states.", call. = FALSE)
  contributions = states$Weight*total[index]
  H = as.numeric(tapply(contributions, factor(states$Pair, levels = seq_len(P)), sum))
  H[is.na(H)] = 0
  H
}

# (path-sampling.md PS-2) path sampling with MCMC (power posteriors, Friel and
# Pettitt 2008): one MCMC run at each power of the grid, the section's annealed
# factors held at that power for the whole run; E_lambda[log p(y | theta)] the
# run's average of the factors' untempered log likelihood after its first
# `discard` share; log Z by the trapezoidal rule over the grid. Consistent as
# the runs lengthen and the grid refines, not unbiased.
path_sampling_mcmc <- function(recipe, prepared, annealing, power_name, grid, discard, initial_values, seed, algorithm, extra)
{
  values = path_mcmc_runs(recipe, prepared, annealing, power_name, grid, discard, initial_values, seed, algorithm, extra,
                          "path_sampling")
  J = base::length(grid)
  expectation = vapply(values, mean, numeric(1))
  estimate = sum(diff(grid)*(expectation[-1] + expectation[-J])/2)
  result = data.frame(Estimate = estimate, StandardError = NA_real_, Lower = NA_real_, Upper = NA_real_, Pairs = NA_integer_)
  attr(result, "per_power") = data.frame(Power = grid, Expectation = expectation)
  attr(result, "method") = "mcmc"
  result
}

# (path-sampling.md PS-2, PS-5) one MCMC run at each power of the grid, the
# section's annealed factors held at that power: a list with each run's U
# (the factors annealed in less those annealed out) at its states after its
# first share `discard`
path_mcmc_runs <- function(recipe, prepared, annealing, power_name, grid, discard, initial_values, seed, algorithm, extra, who)
{
  if (!is.numeric(grid) || (base::length(grid) < 2) || (grid[1] != 0) || (grid[base::length(grid)] != 1) ||
      is.unsorted(grid, strictly = TRUE))
    stop(who, ": grid is increasing powers from 0 to 1.", call. = FALSE)
  if ((base::length(discard) != 1) || !is.numeric(discard) || !(discard >= 0) || !(discard < 1))
    stop(who, ": discard is a share of each run in [0, 1).", call. = FALSE)
  J = base::length(grid)
  if (is.null(initial_values))
    starts = rate_prior_draws(path_sampling_prior_recipe(prepared$recipe), J, seed + 7, prepared$model_parameter_list)
  else
  {
    if (base::length(initial_values) != 1)
      stop(who, ": initial_values is one starting value for every chain.", call. = FALSE)
    starts = rep(initial_values, J)
  }
  starts = lapply(starts, function(s) { s[[power_name]] = NULL; s })
  held = recipe
  held$ilike_held_annealing = annealing
  lapply(seq_len(J), function(j) {
    held$ilike_held_constant_power = grid[j]
    folder = tempfile("ilike_path_")
    on.exit(unlink(folder, recursive = TRUE), add = TRUE)
    suppressMessages(do.call(MCMC, c(list(held, results_name = basename(folder), results_path = dirname(folder), number_of_chains = 1,
                         write_factor_output = TRUE, initial_values = starts[j], seed = seed + j, algorithm = algorithm), extra)))
    values = path_sampling_factor_values(file.path(folder, "ilike_smc", "iteration2"), path_sampling_from(prepared$recipe))
    values[seq_along(values) > floor(discard*base::length(values))]
  })
}

# (path-sampling.md PS-2) U = d/dlambda log q at each stored point of a folder
# of factor outputs: the untempered log values of the factors annealed in
# (raised to lambda) less those annealed out (from = [...], raised to
# 1 - lambda), a geometric path between the two
path_sampling_factor_values <- function(directory, from = numeric(0))
{
  files = list.files(directory, pattern = "^factor[0-9]+_annealed.*[.]h5$")
  exact = files[grepl("^factor[0-9]+_annealed_exact\\.h5$", files)]
  if ((base::length(exact) == 0) || (base::length(exact) != base::length(files)))
    stop("path_sampling: the annealed factors must be exact (an estimated likelihood's expected log is not its log likelihood).",
         call. = FALSE)
  total = 0
  for (f in exact)
  {
    number = as.numeric(sub("^factor([0-9]+)_annealed_exact\\.h5$", "\\1", f))
    h5 = hdf5r::H5File$new(file.path(directory, f), mode = "r")
    values = as.numeric(h5[["log_likelihood"]]$read())
    h5$close_all()
    total = total + (if (number %in% from) -values else values)
  }
  total
}

# (path-sampling.md PS-2) the factors annealed out (from = [...]) of the
# section's annealing, numbered from 1
path_sampling_from <- function(recipe)
{
  # (the language writes annealing(..., from = [...]) as the section's entry annealing_from)
  from = recipe$annealing_from
  if (is.null(from)) numeric(0) else as.numeric(unlist(from))
}

# (path-sampling.md PS-2) the recipe for the prior draws that start the
# chains: without the section's sequence (its method entries and from list),
# which importance sampling would read as its own
path_sampling_prior_recipe <- function(recipe)
{
  recipe$method = NULL
  recipe$annealing_from = NULL
  recipe
}

# (path-sampling.md PS-6) path sampling along a model parameter s that the
# factors read (Gelman and Meng 1998, section 2.3): log z(s_K) - log z(s_1) is
# the integral over s of E_s[d/ds log q(theta | s)], the expectation under the
# posterior at s. The derivative is the gradient of the factors that depend on
# s (factors = [...]; all without it) with respect to s, at each draw; the
# expectation at each value is the average over the draws of one MCMC run held
# there (method = "mcmc", the values of grid, default the sequence's) or over
# one SMC generation along the sequence (method = "smc", weighted); the
# integral by the trapezoidal rule. The draws are the bridges' (bridge_sampling
# with bridge = "path"), shared code.
path_sampling_parameter <- function(recipe, prepared, sequences, method, grid, discard, initial_values, seed, algorithm, extra)
{
  variable = as.character(sequences$sequences[[1]]$arguments[[1]])
  factors = sequences$sequences[[1]]$arguments$factors
  index = if (is.null(factors)) integer(0) else as.integer(factors)
  model_parameter_list = if (is.null(extra$model_parameter_list)) list() else extra$model_parameter_list
  others = extra[setdiff(names(extra), "model_parameter_list")]
  if (method == "mcmc")
  {
    if (is.null(grid))
      grid = as.numeric(sequences$sequences[[1]]$arguments[[2]])
    points = path_parameter_mcmc_runs(recipe, prepared, variable, grid, discard, initial_values, seed, algorithm,
                                      c(others, list(model_parameter_list = model_parameter_list)), "path_sampling")
    values = grid
    log_weights = lapply(points, function(p) rep(0, base::length(p)))
  }
  else
  {
    run = path_smc_run(recipe, algorithm, variable, seed, model_parameter_list, others, factor_output = FALSE)
    on.exit(unlink(run$folder, recursive = TRUE), add = TRUE)
    values = run$values
    points = run$points
    log_weights = run$log_weights
  }
  if (any(!is.finite(values)) || (base::length(values) < 2))
    stop("path_sampling: the path needs at least two finite values of ", variable, ".", call. = FALSE)
  gradient = function(point, value)
  {
    point[[variable]] = value
    sum(do_evaluate_gradient_log(prepared$recipe, prepared$model_parameter_list, point, variable, index, seed))
  }
  path_check_exact(prepared, points[[1]][[1]], variable, values[1], if (base::length(index) == 0) matrix(0, 0, 0) else matrix(index),
                   seed, "path_sampling")
  expectation = vapply(seq_along(values), function(l) {
    w = exp(log_weights[[l]] - max(log_weights[[l]]))
    sum(w*vapply(points[[l]], gradient, numeric(1), value = values[l]))/sum(w)
  }, numeric(1))
  K = base::length(values)
  pieces = diff(values)*(expectation[-1] + expectation[-K])/2
  result = data.frame(Estimate = sum(pieces), StandardError = NA_real_, Lower = NA_real_, Upper = NA_real_, Pairs = NA_integer_)
  attr(result, "per_value") = data.frame(Value = values, Expectation = expectation)
  attr(result, "curve") = data.frame(Value = values, LogRatio = c(0, cumsum(pieces)))
  attr(result, "method") = method
  result
}

# (UM-28, PS-10) q for powers = "tuned": piecewise linear through (grid,
# height) on [min(grid), max(grid)], normalised; its density, and draws from it
# by inverting its distribution function in each piece
path_density <- function(grid, height)
{
  o = order(grid)
  grid = grid[o]
  height = height[o]
  widths = diff(grid)
  areas = widths*(height[-1] + height[-base::length(height)])/2
  total = sum(areas)
  if (!(total > 0))
    stop("path_sampling: the pilot's estimates are all 0, so the tuned density is not defined.", call. = FALSE)
  list(density = function(l) stats::approx(grid, height, l)$y/total,
       draw = function(n) vapply(stats::runif(n), function(u) {
         target = u*total
         k = min(which(cumsum(areas) >= target))
         before = if (k > 1) sum(areas[seq_len(k - 1)]) else 0
         a = height[k]; b = height[k + 1]; w = widths[k]; need = target - before
         # the area from grid[k] to grid[k] + x is a x + (b - a) x^2/(2 w): solve for x
         slope = (b - a)/w
         x = if (abs(slope) < 1e-12) need/a else (-a + sqrt(max(0, a*a + 2*slope*need)))/slope
         grid[k] + min(max(x, 0), w)
       }, numeric(1)))
}

# (path-sampling.md PS-10) the unbiased method along a model parameter s
# (Rischard, Jacob and Pillai's estimator, on the interval of s): each pair of
# coupled chains holds its own s, drawn from a density q on the interval of
# the sequence's values; the pair's unbiased estimate H of E_s[d/ds log q(theta
# | s)] (the derivative of the factors that read s, from their gradient, at
# its states, weighted as unbiased_estimate weights them) divided by q(s) is
# unbiased for log z(s_K) - log z(s_1), with the sign of s_K - s_1
path_sampling_parameter_unbiased <- function(recipe, prepared, sequences, pairs, powers, grid, pilot_pairs, initial_values, level,
                                             seed, algorithm, extra)
{
  if (!(is.character(powers) && (base::length(powers) == 1) && (powers %in% c("uniform", "tuned"))))
    stop("path_sampling: powers is \"uniform\" or \"tuned\".", call. = FALSE)
  if ((base::length(pairs) != 1) || !is.numeric(pairs) || (pairs < 2) || (pairs != round(pairs)))
    stop("path_sampling: pairs is a whole number, 2 or more.", call. = FALSE)
  taken = intersect(names(extra), c("results_name", "results_path", "write_factor_output", "workers", "budget", "store"))
  if (base::length(taken) > 0)
    stop("path_sampling: ", paste(taken, collapse = ", "), " is set by path_sampling.", call. = FALSE)
  variable = as.character(sequences$sequences[[1]]$arguments[[1]])
  values = as.numeric(sequences$sequences[[1]]$arguments[[2]])
  factors = sequences$sequences[[1]]$arguments$factors
  index = if (is.null(factors)) integer(0) else as.integer(factors)
  first = values[1]
  last = values[base::length(values)]
  lower = min(values)
  upper = max(values)
  if (!(upper > lower))
    stop("path_sampling: the sequence's values of ", variable, " must span an interval.", call. = FALSE)
  direction = sign(last - first)
  gradient = function(point, value)
  {
    point[[variable]] = value
    sum(do_evaluate_gradient_log(prepared$recipe, prepared$model_parameter_list, point, variable, index, seed))
  }
  has_seed = exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (has_seed)
    saved = get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (has_seed) assign(".Random.seed", saved, envir = globalenv()) else
            if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()), add = TRUE)
  set.seed(seed)
  # one run of unbiased MCMC with pair p holding s[p]: each pair's estimate H
  run = function(s, run_seed)
  {
    n = base::length(s)
    if (is.null(initial_values))
    {
      # (from the prior; a prior that reads s is drawn at the first value)
      draws = rate_prior_draws(path_sampling_prior_recipe(prepared$recipe), 2*n, run_seed, prepared$model_parameter_list,
                               fixed_parameter_list = stats::setNames(list(first), variable))
      starts = lapply(seq_len(2*n), function(i) { v = draws[[i]]; v[[variable]] = s[(i + 1) %/% 2]; v })
    }
    else
    {
      if (base::length(initial_values) != 1)
        stop("path_sampling: initial_values is one starting value for every chain.", call. = FALSE)
      starts = lapply(seq_len(2*n), function(i) { v = initial_values[[1]]; v[[variable]] = s[(i + 1) %/% 2]; v })
    }
    folder = tempfile("ilike_path_")
    on.exit(unlink(folder, recursive = TRUE), add = TRUE)
    chosen = recipe
    chosen$ilike_starts_are_draws = is.null(initial_values)
    suppressMessages(do.call(unbiased_MCMC, c(list(chosen, results_name = basename(folder), results_path = dirname(folder), pairs = n,
                                                   initial_values = starts, seed = run_seed, algorithm = algorithm), extra)))
    output = load_unbiased_mcmc_output(folder)
    held = output[output$ParameterName == variable, , drop = FALSE]
    if (any(abs(held$Value - s[held$Pair]) > 1e-12*max(1, abs(s[held$Pair]))))
      stop("path_sampling: a move of the section changes ", variable, "; along a parameter path it must stay at each pair's value.",
           call. = FALSE)
    states = output[output$ParameterName != variable, , drop = FALSE]
    key = paste(states$Pair, states$Chain, states$Time, sep = ":")
    first_rows = states[key == key[1], , drop = FALSE]
    path_check_exact(prepared, lapply(split(first_rows$Value, first_rows$ParameterName), as.numeric), variable, s[first_rows$Pair[1]],
                     if (base::length(index) == 0) matrix(0, 0, 0) else matrix(index), seed, "path_sampling")
    H = numeric(n)
    for (rows in split(seq_len(nrow(states)), factor(key, levels = unique(key))))
    {
      part = states[rows, , drop = FALSE]
      p = part$Pair[1]
      point = lapply(split(part$Value[order(part$ParameterName, part$Dimension)],
                           part$ParameterName[order(part$ParameterName, part$Dimension)]), as.numeric)
      H[p] = H[p] + part$Weight[1]*gradient(point, s[p])
    }
    H
  }
  density = function(v) rep(1/(upper - lower), base::length(v))
  draw = function(n) stats::runif(n, lower, upper)
  pilot = NULL
  if (powers == "tuned")
  {
    if (is.null(grid))
      grid = sort(unique(values))
    if (!is.numeric(grid) || (base::length(grid) < 2) || (min(grid) > lower) || (max(grid) < upper))
      stop("path_sampling: with powers = \"tuned\", grid covers the interval of ", variable, " (its values from ", lower, " to ",
           upper, "), at least two values.", call. = FALSE)
    grid = sort(grid)
    H = run(rep(grid, each = pilot_pairs), seed + 1)
    height = sqrt(as.numeric(tapply(H^2, rep(seq_along(grid), each = pilot_pairs), mean)))
    tuned = path_density(grid, height)
    density = tuned$density
    draw = tuned$draw
    pilot = data.frame(Value = grid, RootMeanSquare = height)
  }
  s = draw(pairs)
  H = run(s, seed)
  q = density(s)
  values_over = direction*H/q
  estimate = mean(values_over)
  se = stats::sd(values_over)/sqrt(pairs)
  z = stats::qnorm(1 - (1 - level)/2)
  result = data.frame(Estimate = estimate, StandardError = se, Lower = estimate - z*se, Upper = estimate + z*se, Pairs = pairs)
  attr(result, "per_pair") = data.frame(Value = s, H = H, Density = q)
  attr(result, "method") = "unbiased"
  if (!is.null(pilot))
    attr(result, "pilot") = pilot
  result
}
