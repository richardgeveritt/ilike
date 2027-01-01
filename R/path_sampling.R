#' Path sampling for the log evidence
#'
#' The log evidence, log Z, by path sampling (thermodynamic integration).
#' Along the path p(theta) p(y | theta)^lambda, lambda from 0 (the prior) to 1
#' (the posterior), log Z is the integral over lambda of the expectation of
#' log p(y | theta) under the tempered posterior. Three ways to estimate it:
#'
#' method = "unbiased" (the default): an unbiased estimate of log Z (Rischard,
#' Jacob and Pillai 2018, arXiv 1810.01382, section 3.1). Each pair of coupled
#' chains draws its own lambda from a density q on `[0, 1]`, runs unbiased MCMC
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
#' sequence, `sequence = annealing(power, [0, 1], factors = [...])`, names the
#' factors raised to the power (its schedule is not used). They must be exact
#' (not estimates: the expectation of the log of an estimate is not the log
#' likelihood). The section's estimator = unbiased(burn_in = k, length = l,
#' lag = L) gives the settings of each pair, as for unbiased_MCMC.
#'
#' Along a model parameter that the factors read (`sequence = parameter(s,
#' [...], factors = [...])`, e.g. the noise s of `y[i] ~ norm(mu, s)`), the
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
#' method = "tempering": simulated tempering, one MCMC chain over theta and
#' the point of the path (the powers of grid, default (0, 1/20, ..., 1)^5, or
#' the values of a model parameter s, default the sequence's). The chain is the
#' section's moves on theta, at the current point, and a random walk between
#' neighbouring points, with a pseudo-prior c on the points (log z at each,
#' from bridges on a pilot of a share pilot of the section's iterations) so
#' that the chain visits them evenly. The estimate of log z at each point over
#' log z at the first is Rao-Blackwellised: c_k - c_1 + log mean p(k | theta) -
#' log mean p(1 | theta) over the stored states, p(k | theta) proportional to
#' q_k(theta) exp(-c_k); its standard error from batch means. The attributes
#' curve, visits (each point's visits), pseudo_prior and bridges_estimate
#' (bridges between neighbouring points from the draws at each, when each
#' point is visited 20 times or more) go with it. One run replaces the K runs
#' of method = "mcmc", but the chain must cross the whole path: check visits.
#' With rounds = R (an argument in ...), R - 1 short runs (pilot of the
#' section's iterations each) first refine the pseudo-prior, each one's
#' Rao-Blackwellised curve becoming the next one's c; every run has c fixed,
#' so each is a plain MCMC chain.
#'
#' With powers = "uniform", q is uniform on `[0, 1]`. With powers = "tuned", a
#' pilot runs pilot_pairs pairs at each power of grid, and q is proportional to
#' the square root of the mean square of the pairs' estimates at each power
#' (interpolated linearly between them), the choice that minimises the
#' estimate's variance (section 3.4); the pilot's cost is added, and its pairs
#' are not used in the estimate. The chains start from independent draws from
#' the prior (so the prior must be one that can be simulated), unless
#' initial_values gives one starting value for every chain.
#'
#' @param recipe A compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param method (optional) "unbiased" (the default), "mcmc", "smc" or "tempering".
#' @param pairs With method = "unbiased": the number of pairs (each with its own power).
#' @param powers (optional) "uniform" (the default) or "tuned".
#' @param grid (optional) With method = "unbiased" and powers = "tuned": the powers of the pilot (default 0, 0.1, ..., 1); with method = "mcmc": the powers of the chains (default (0, 1/20, ..., 1)^5).
#' @param discard (optional) With method = "mcmc": the share of each chain discarded before averaging (default 0.1).
#' @param pilot_pairs (optional) With powers = "tuned": the pairs of the pilot at each power of grid (default 20).
#' @param initial_values (optional) One starting value for every chain (a list of one named list); without it, independent draws from the prior.
#' @param level (optional) The confidence level of the interval (default 0.95).
#' @param seed (optional) The seed.
#' @param pilot (optional) With method = "tempering": the share of the section's iterations for the pilot that sets the pseudo-prior (default 0.2).
#' @param algorithm (optional) The name of the algorithm section.
#' @param ... Other arguments of unbiased_MCMC, MCMC or SMC_with_MCMC (by method: burn_in, length, lag, parallel, constants, ...); not results_name or initial_values.
#' @return A data frame with one row: Estimate (of log Z), StandardError, Lower, Upper and Pairs (NA where the method gives none), with the attribute method; with method = "unbiased", the attribute per_pair (a data frame with each pair's Power, its estimate H of the expected log likelihood there, and its Density q(Power)), and with powers = "tuned" the attribute pilot; with method = "mcmc", per_power; along a parameter, per_value and curve.
#' @export
path_sampling <- function(recipe, method = "unbiased", pairs = 1000, powers = "uniform", grid = NULL, pilot_pairs = 20,
                          discard = 0.1, initial_values = NULL, level = 0.95, seed = 1, algorithm = NULL, pilot = 0.2, ...)
{
  extra = list(...)
  plan = path_sampling_plan(environment())
  prepared = plan$prepared
  sequences = plan$sequences
  watch_odes(ode_models(prepared$recipe), environment())
  # (PS-12) one joint chain over theta and the point of the path
  if (method == "tempering")
    return(path_sampling_tempering(recipe, prepared, sequences, grid, pilot, discard, initial_values, seed, algorithm,
                                   extra[setdiff(names(extra), "rounds")], if (is.null(extra$rounds)) 1 else extra$rounds))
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
    # (of the ratio of the path's two ends, as the other methods: without the
    # evidence of its start)
    result = data.frame(Estimate = as.numeric(value) - attr(value, "log_evidence_start"), StandardError = NA_real_, Lower = NA_real_, Upper = NA_real_, Pairs = NA_integer_)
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
    refuse_without_path()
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
      draws = rate_prior_draws(path_sampling_prior_recipe(prepared$recipe), 2*n, run_seed, prepared$constants)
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
    # (the draws of the main run follow from the pilot's seed, whether or not the
    # pilot, whose model may draw in R, has set R's generator itself)
    if (!draws_in_r(recipe))
      set.seed(r_seed(seed + 1))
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
    starts = rate_prior_draws(path_sampling_prior_recipe(prepared$recipe), J, seed + 7, prepared$constants)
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
  constants = if (is.null(extra$constants)) list() else extra$constants
  others = extra[setdiff(names(extra), "constants")]
  if (method == "mcmc")
  {
    if (is.null(grid))
      grid = as.numeric(sequences$sequences[[1]]$arguments[[2]])
    points = path_parameter_mcmc_runs(recipe, prepared, variable, grid, discard, initial_values, seed, algorithm,
                                      c(others, list(constants = constants)), "path_sampling")
    values = grid
    log_weights = lapply(points, function(p) rep(0, base::length(p)))
  }
  else
  {
    run = path_smc_run(recipe, algorithm, variable, seed, constants, others, factor_output = FALSE)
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
    sum(do_evaluate_gradient_log(prepared$recipe, prepared$constants, point, variable, index, seed))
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
  attr(result, "cdf") = path_cdf(attr(result, "curve")) # (PS-14)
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
    sum(do_evaluate_gradient_log(prepared$recipe, prepared$constants, point, variable, index, seed))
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
      draws = rate_prior_draws(path_sampling_prior_recipe(prepared$recipe), 2*n, run_seed, prepared$constants,
                               held_values = stats::setNames(list(first), variable))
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
    # (the draws of the main run follow from the pilot's seed, whether or not the
    # pilot, whose model may draw in R, has set R's generator itself)
    if (!draws_in_r(recipe))
      set.seed(r_seed(seed + 1))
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

# (path-sampling.md PS-12) simulated tempering: one MCMC chain over (theta,
# k), k indexing the points lambda_1 < ... < lambda_K of the path (powers of an
# annealing path, or values of a model parameter s), with target
# q_(lambda_k)(theta) exp(-c_k). It is the section's own moves on theta (the
# annealed factors read the power from the particle, as unbiased MCMC holds
# it; along a parameter the factors read s) and a random walk on k between
# neighbouring points (grid_rw), with the pseudo-prior c a prior on the grid
# (grid) from a pilot's bridges. The estimate is Rao-Blackwellised: with
# p(k | theta) proportional to q_(lambda_k)(theta) exp(-c_k) at every stored
# state, log z_k - log z_1 = c_k - c_1 + log mean p(k | theta) - log mean
# p(1 | theta); and bridges between neighbouring points from the draws at
# each, as a second estimate.
path_sampling_tempering <- function(recipe, prepared, sequences, grid, pilot, discard, initial_values, seed, algorithm, extra,
                                    rounds = 1)
{
  if (is.null(sequences) || (base::length(sequences$sequences) != 1) ||
      !(as.character(sequences$sequences[[1]]$builtin) %in% c("annealing", "tempering", "parameter")))
    stop("path_sampling: the algorithm section gives the path with one sequence = annealing(power, ..., factors = [...]) ",
         "or parameter(s, [...], factors = [...]).", call. = FALSE)
  if ((base::length(discard) != 1) || !is.numeric(discard) || !(discard >= 0) || !(discard < 1))
    stop("path_sampling: discard is a share of the run in [0, 1).", call. = FALSE)
  if (is.null(algorithm))
    algorithm = if (base::length(recipe$algorithms) == 1) names(recipe$algorithms) else
      stop("path_sampling: name the algorithm section (algorithm = ...).", call. = FALSE)
  annealed = (as.character(sequences$sequences[[1]]$builtin) != "parameter")
  constants = if (is.null(extra$constants)) list() else extra$constants
  others = extra[setdiff(names(extra), "constants")]
  if (is.null(grid))
    grid = if (annealed) (0:20/20)^5 else as.numeric(sequences$sequences[[1]]$arguments[[2]])
  if (!is.numeric(grid) || (base::length(grid) < 2) || any(!is.finite(grid)) || any(diff(grid) == 0))
    stop("path_sampling: grid is the points of the path (at least two, finite, no two neighbours equal).", call. = FALSE)
  if (annealed && ((grid[1] != 0) || (grid[base::length(grid)] != 1) || is.unsorted(grid, strictly = TRUE)))
    stop("path_sampling: along an annealing path, grid is increasing powers from 0 to 1.", call. = FALSE)
  K = base::length(grid)
  variable = as.character(sequences$sequences[[1]]$arguments[[1]])
  # the pseudo-prior: log z at each point (over the first) from a pilot's bridges
  short = shorten_iterations(recipe, algorithm, pilot, "path_sampling with method = \"tempering\"")
  pilot_run = bridge_sampling_path(short, algorithm, "mcmc", grid, discard, initial_values, seed + 1000, 1e-10, 1000,
                                   constants, others)
  c_k = attr(pilot_run, "curve")$LogRatio
  # (PS-16) rounds: the pseudo-prior refined by short runs of the joint chain
  # (each with c fixed, so each is a plain MCMC chain), c replaced by each
  # one's Rao-Blackwellised curve; the estimate is from the last, full run
  run_joint = function(recipe, c_k, seed)
  {
    # the joint chain's recipe: the point's variable (the power, under a name of
    # its own as unbiased MCMC holds it, or s), its pseudo-prior, and its move
    joint = recipe
    if (annealed)
    {
      point = "ilike_tempering_power"
      held = sequences
      held$sequences[[1]]$arguments[[1]] = point
      joint$ilike_held_annealing = held
    }
    else
      point = variable
    joint$factor[[base::length(joint$factor) + 1]] = list(prior = list(type = "grid", variables = point,
                                                                         parameters = list(as.numeric(grid), as.numeric(-c_k))))
    moves = joint$algorithms[[algorithm]]
    moves$m_proposal[[base::length(moves$m_proposal) + 1]] = list(m_proposal = list(type = "grid_rw", variables = point,
                                                                                    parameters = list(as.numeric(grid))))
    moves$order_of_mcmc = c(moves$order_of_mcmc, 3)
    moves$ilike_tempering_move = TRUE # (with weights = [...], the engine gives this move half of the iterations)
    joint$algorithms[[algorithm]] = moves
    # the start: theta from the prior (at the first point), k = 1
    if (is.null(initial_values))
    {
      fixed = if (annealed) list() else stats::setNames(list(grid[1]), variable)
      start = rate_prior_draws(path_sampling_prior_recipe(prepared$recipe), 1, seed + 7, prepared$constants,
                               held_values = fixed)[[1]]
    }
    else
    {
      if (base::length(initial_values) != 1)
        stop("path_sampling: initial_values is one starting value.", call. = FALSE)
      start = initial_values[[1]]
    }
    start[[variable]] = NULL
    start[[point]] = grid[1]
    folder = tempfile("ilike_tempering_")
    on.exit(unlink(folder, recursive = TRUE), add = TRUE)
    suppressMessages(do.call(MCMC, c(list(joint, results_name = basename(folder), results_path = dirname(folder), number_of_chains = 1,
                                          write_factor_output = annealed, initial_values = list(start), seed = seed,
                                          algorithm = algorithm, constants = constants), others)))
    samples = load_mcmc_output(folder)
    iterations = sort(unique(samples$Iteration))
    keep = iterations > floor(discard*base::length(iterations))
    visited = samples$Value[samples$ParameterName == point][order(samples$Iteration[samples$ParameterName == point])]
    # each stored state's log q at every point, less what does not depend on it
    if (annealed)
    {
      U = path_sampling_factor_values(file.path(folder, "ilike_smc", "iteration2"), path_sampling_from(prepared$recipe))
      if (base::length(U) != base::length(iterations))
        stop("path_sampling: the factor values written do not match the chain's states.", call. = FALSE)
      L = outer(U, grid)
    }
    else
    {
      factors = sequences$sequences[[1]]$arguments$factors
      index = if (is.null(factors)) matrix(0, 0, 0) else matrix(as.numeric(factors))
      evaluate_prepared = bridge_log_density(recipe, algorithm, constants, seed, index)
      points = path_points(samples[samples$ParameterName != point, , drop = FALSE])
      path_check_exact(prepared, points[[1]], variable, grid[1], index, seed, "path_sampling")
      L = t(vapply(points, function(p) vapply(grid, function(v) { p[[variable]] = v; evaluate_prepared(p) }, numeric(1)), numeric(K)))
    }
    L = L[keep, , drop = FALSE]
    visited = visited[keep]
    # p(k | theta) at each state
    logits = sweep(L, 2, c_k, "-")
    logits = logits - apply(logits, 1, max)
    p = exp(logits)
    p = p/rowSums(p)
    m = colMeans(p)
    if (any(m <= 0))
      stop("path_sampling: a point of the path has no weight at any state; use more points, or a longer run.", call. = FALSE)
    curve = c_k - c_k[1] + log(m) - log(m[1])
    # its standard error at the last point, by batch means of the linearised terms
    h = p[, K]/m[K] - p[, 1]/m[1]
    n = base::length(h)
    size = max(1L, floor(sqrt(n)))
    batches = floor(n/size)
    se = NA_real_
    if (batches >= 2)
    {
      means = vapply(seq_len(batches), function(b) mean(h[(b - 1)*size + seq_len(size)]), numeric(1))
      se = sqrt(stats::var(means)/batches)
    }
    # the bridges from the draws at each point (a second estimate), when every
    # point is visited at least 20 times
    at = match(vapply(visited, function(v) which.min(abs(grid - v)), integer(1)), seq_len(K))
    counts = tabulate(at, nbins = K)
    bridge_estimate = NA_real_
    bridge_result = NULL
    if (all(counts >= 20))
    {
      forward = lapply(seq_len(K), function(l) if (l < K) L[at == l, l + 1] - L[at == l, l] else NULL)
      backward = lapply(seq_len(K), function(l) if (l > 1) L[at == l, l] - L[at == l, l - 1] else NULL)
      effective = function(l, x)
      {
        nx = base::length(x)
        sz = max(1L, floor(sqrt(nx)))
        nb = floor(nx/sz)
        if ((nb < 2) || !(stats::var(x) > 0))
          return(nx)
        mm = vapply(seq_len(nb), function(b) mean(x[(b - 1)*sz + seq_len(sz)]), numeric(1))
        min(nx, stats::var(x)/(stats::var(mm)/nb))
      }
      chain = bridge_chain(grid, forward, backward, lapply(counts, function(n) rep(0, n)), effective, 1e-10, 1000)
      bridge_estimate = sum(chain$bridges$LogRatio)
      # (PS-13) the bridges' own result, for bridge_sampling(sampler = "tempering")
      bridge_result = data.frame(Estimate = bridge_estimate, StandardError = sqrt(sum(chain$relative_by)),
                                 Iterations = sum(chain$bridges$Iterations), Draws = sum(counts))
      attr(bridge_result, "bridges") = chain$bridges
      attr(bridge_result, "curve") = data.frame(Value = grid, LogRatio = c(0, cumsum(chain$bridges$LogRatio)),
                                                StandardError = c(0, sqrt(cumsum(chain$relative_by))))
    }
    result = data.frame(Estimate = curve[K], StandardError = se, Lower = NA_real_, Upper = NA_real_, Pairs = NA_integer_)
    attr(result, "curve") = data.frame(Value = grid, LogRatio = curve)
    if (!annealed)
      attr(result, "cdf") = path_cdf(attr(result, "curve")) # (PS-14)
    attr(result, "visits") = data.frame(Value = grid, Visits = counts)
    attr(result, "pseudo_prior") = data.frame(Value = grid, c = c_k)
    attr(result, "bridges_estimate") = bridge_estimate
    attr(result, "bridges_result") = bridge_result
    attr(result, "method") = "tempering"
    result
  }
  if ((base::length(rounds) != 1) || !is.numeric(rounds) || (rounds < 1) || (rounds != round(rounds)))
    stop("path_sampling: rounds is a whole number, 1 or more.", call. = FALSE)
  refined = 0L
  for (r in seq_len(rounds - 1))
  {
    round_result = run_joint(short, c_k, seed + 2000 + r)
    c_k = attr(round_result, "curve")$LogRatio
    refined = refined + 1L
  }
  result = run_joint(recipe, c_k, seed)
  attr(result, "rounds") = rounds
  result
}

# What path_sampling() is asked for: its arguments (frame: its environment) checked, the recipe compiled
# (left in frame), the section and its sequences. described: what write_algorithm() writes out
path_sampling_plan <- function(frame)
{
  method = frame$method
  if (!(is.character(method) && (base::length(method) == 1) && (method %in% c("unbiased", "mcmc", "smc", "tempering"))))
    stop("path_sampling: method is \"unbiased\", \"mcmc\", \"smc\" or \"tempering\".", call. = FALSE)
  # (path-sampling.md PS-6) a path along a model parameter: sequence =
  # parameter(s, [...], factors = [...])
  if (is.character(frame$recipe))
    frame$recipe = compile(frame$recipe)
  extra = eval(quote(list(...)), frame)
  prepared = prepare_recipe(frame$recipe, frame$algorithm, if (is.null(extra$constants)) list() else extra$constants)
  sequences = get_smc_sequences(prepared$recipe, prepared$constants)
  described = function()
  {
    if (base::length(sequences$sequences) != 1)
      refuse_without_path()
    along_parameter = identical(as.character(sequences$sequences[[1]]$builtin), "parameter")
    c(list(name = "path_sampling", settings = prepared$settings, recipe = prepared$recipe, constants = prepared$constants, sequences = sequences,
           rounds = if (is.null(extra$rounds)) 1 else extra$rounds,
           grid = if (is.null(frame$grid) && !along_parameter) (if (method == "unbiased") seq(0, 1, by = 0.1) else (0:20/20)^5) else frame$grid,
           inner_calls = path_inner_calls(frame$recipe, sequences, method, frame$algorithm, frame$seed, frame$initial_values, frame$pairs,
                                          extra[setdiff(names(extra), "rounds")], method == "smc")),
      mget(c("algorithm", "method", "pairs", "powers", "pilot_pairs", "discard", "initial_values", "level", "seed", "pilot"), envir = frame))
  }
  list(prepared = prepared, sequences = sequences, described = described)
}

refuse_without_path <- function()
  stop("path_sampling: the algorithm section gives the path with one sequence = annealing(power, [0, 1], factors = [...]) ",
       "or parameter(s, [...], factors = [...]).", call. = FALSE)

# for write_algorithm(): the call of the sampler that path_sampling() or bridge_sampling() runs, at one point of the
# path. sampler: "mcmc" or "tempering" (a chain with the point held), "unbiased" (pairs) or "smc"; by_path: the
# estimate of the evidence that an annealing SMC run returns is the one by path sampling
path_inner_calls <- function(recipe, sequences, sampler, algorithm, seed, initial_values, pairs, extra, by_path)
{
  sequence = sequences$sequences[[1]]
  annealed = !identical(as.character(sequence$builtin), "parameter")
  common = c(list(recipe = recipe, seed = seed), if (!is.null(algorithm)) list(algorithm = algorithm), extra)
  if (sampler == "smc")
    return(list(list(name = "SMC_with_MCMC", call = c(list(SMC_with_MCMC), common, if (annealed && by_path) list(estimator = "path")))))
  if (sampler == "unbiased")
  {
    common$recipe$ilike_starts_are_draws = TRUE
    start = if (base::length(initial_values) > 0) initial_values[[1]] else list()
    start[[as.character(sequence$arguments[[1]])]] = if (annealed) 1 else as.numeric(sequence$arguments[[2]])[1]
    return(list(list(name = "unbiased_MCMC", call = c(list(unbiased_MCMC), common, list(pairs = pairs, initial_values = rep(list(start), 2*pairs))))))
  }
  if (annealed)
  {
    common$recipe$ilike_held_annealing = sequences
    common$recipe$ilike_held_constant_power = 1
  }
  list(list(name = "MCMC", call = c(list(MCMC), common, list(number_of_chains = 1))))
}
