#' Bridge sampling for the log evidence
#'
#' The log evidence, log Z, by bridge sampling (Meng and Wong 1996; Gelman and
#' Meng 1998, section 3.2): from draws of the posterior p(theta | y) =
#' q1(theta)/Z, with q1 = p(theta) p(y | theta), and draws of a proposal density
#' g with a known normalising constant, the ratio Z of the two normalising
#' constants by Meng and Wong's optimal iterative estimator
#' r = `[(1/n_g) sum_g l/(s_1 l + s_g r)] / [(1/n_1) sum_1 1/(s_1 l + s_g r)]`,
#' l = q1/g, iterated to convergence from r = 1 (on the log scale). Each
#' iterate is a consistent estimate; the limit has the smallest asymptotic
#' error for independent draws. The proposal is a normal with the mean and
#' covariance of one half of the posterior draws, and the other half enter
#' the estimator (as in Overstall and Forster 2010 and Gronau et al. 2017), so
#' that the proposal does not depend on the draws it is compared with.
#'
#' The posterior draws come from MCMC: give samples (the output of
#' load_mcmc_output) or let bridge_sampling run the recipe's algorithm section
#' (an MCMC section, with a termination). The log posterior is evaluated at
#' every draw (evaluate_log). The parameters must be real numbers (scalars or
#' vectors); discrete and matrix-valued parameters are refused.
#'
#' A parameter with a bounded support (from its prior: gamma, lnorm, exp,
#' invgamma, the half distributions, chisq and weibull, positive; beta,
#' between 0 and 1; unif(a, b) and tnorm with bounds given as numbers) is
#' mapped to the real line first, as transform = auto maps it for moves (log
#' with one bound, logit with two), and the estimator works there, with the
#' posterior's density times the map's Jacobian, whose normalising constant is
#' the same Z (Gronau et al. 2017, section 4). A normal fits the mapped draws
#' far better than the bounded ones. Set transform = FALSE to work on the
#' parameters' own scale (the normal then puts some draws outside the support,
#' which only lowers the estimate's precision). Simplex, covariance and
#' correlation parameters are refused. So is a model in which the parameters
#' change a normalising constant that is not known, or is estimated
#' (normaliser = sav(...)): the density of each draw needs its exact value. (A
#' path, below, is refused only if it changes the factors of that distribution.)
#' For the same reason a likelihood that is an estimate is refused: by a
#' particle or ensemble Kalman filter, from simulated data (sbi), or an
#' integral by is(...) or smc(...). Along a path only the factors that it
#' changes have to be exact.
#'
#' The standard error is that of the estimate of log Z from Fruhwirth-Schnatter
#' (2004), with the variance of the posterior draws' term from batch means (the
#' draws are an MCMC run's, so correlated); the proposal's draws are
#' independent.
#'
#' @param recipe A compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param algorithm (optional) The name of the algorithm section (an MCMC section, for the posterior draws, or the section the recipe evaluates with).
#' @param samples (optional) The posterior draws: the output of load_mcmc_output (after any burn-in). Without it, bridge_sampling runs MCMC on the section.
#' @param burn_in (optional) Without samples: the share of the MCMC run left out (default 0.1).
#' @param seed (optional) The seed of the MCMC run and the proposal's draws (default 1).
#' @param tolerance (optional) The iteration stops when log r changes by less than this (default 1e-10).
#' @param max_iterations (optional) The most iterations (default 1000).
#' With bridge = "path", the bridges are along the algorithm section's
#' annealing path instead (Meng and Wong's multiple bridges; Gelman and Meng
#' 1998, eq. 37, of which path sampling is the limit): the section's
#' `sequence = annealing(power, ..., factors = [...])` (with `from = [...]` for a
#' path between two models, the estimate then the log ratio of their
#' evidences) gives the path, and draws at each power come from one MCMC run
#' per power of grid (sampler = "mcmc", default grid (j/20)^5, the section an
#' MCMC section) or from the generations of one annealing SMC run of the
#' section (sampler = "smc", an SMC section). Between neighbouring powers the
#' log ratio of the two densities at a draw is the difference of the powers
#' times U (the log likelihood of the factors annealed in less that of those
#' annealed out), so each bridge needs only the draws' U, read from the runs'
#' factor outputs (the factors must be exact). log Z is the sum of the
#' bridges' log ratios. Each bridge's shares and error use the effective
#' sizes of its two sets of draws: the weights' for SMC, a batch-means
#' estimate for each MCMC run. With MCMC the estimate has a small bias that
#' shrinks as the runs lengthen (the ratio estimator's, of order one over the
#' effective number of draws, summed over the bridges); with SMC the reported
#' error treats the generations as independent, which they are not, and is
#' too small (repeated runs give the real spread). This needs no normal
#' approximation, so it suits posteriors far from normal.
#'
#' With grid = "tuned", a pilot run on the default points (a share pilot of
#' the section's iterations) measures each bridge's spread of log ratios, its
#' length along the path; the same number of points is then placed so that
#' every bridge has the same length (the thermodynamic length, which makes
#' the bridges' variances alike), and the estimate is from a full run on them
#' (attributes pilot and grid). With bridge = "path", the attribute
#' path_sampling gives path sampling's estimate from the same draws (the
#' expectation at each point of the derivative of log q along the path, in
#' the attribute per_point, by the trapezoidal rule), for comparison.
#'
#' Along a model parameter, the attribute cdf gives Gelman and Meng's (1998,
#' (16)-(17)) estimate of the cdf of s read as having density z(s): the
#' posterior cdf of s under a uniform prior on the interval of its values (the
#' trapezoidal rule on exp(log z) at the path's values). path_sampling's
#' results along a parameter carry it too.
#'
#' The path can also run along a model parameter that the factors read, with
#' `sequence = parameter(s, [...], factors = [...])` in the section (for
#' example the noise s of `y[i] ~ norm(mu, s)`; factors names those that read
#' s). The estimate is then log z(s_K) - log z(s_1), z(s) the evidence with s
#' held at that value (a marginal likelihood as a function of s). The draws at
#' each value come from one MCMC run held there (sampler = "mcmc", grid
#' default the sequence's values; no move may change s) or from the
#' generations of one SMC run along the sequence (sampler = "smc"); each
#' bridge's log ratios are the differences of the named factors evaluated at
#' the two values of s at each draw. The attribute curve gives log z at each
#' value over log z at the first (for an annealing path, over z at power 0),
#' with its standard error.
#'
#' @param transform (optional) If TRUE (the default), bounded parameters are mapped to the real line (above).
#' @param bridge (optional) "normal" (the default: a normal fitted to the posterior draws) or "path" (bridges along the section's annealing path).
#' @param sampler (optional) With bridge = "path": "mcmc" (one MCMC run per power of grid, the default), "smc" (one annealing SMC run) or "tempering" (one simulated tempering chain, as path_sampling(method = "tempering"), its draws grouped by the point visited; each point needs 20 visits; its Rao-Blackwellised estimate in the attribute rao_blackwellised, which is to be preferred: the bridges' standard error understates their error, the draws at a point not being contiguous).
#' @param grid (optional) With bridge = "path" and sampler = "mcmc": the powers (default (0, 1/20, ..., 1)^5), or along a parameter its values (default the sequence's); or "tuned": as many points, placed from a pilot run (below).
#' @param pilot (optional) With grid = "tuned": the share of the section's iterations for the pilot run (default 0.2).
#' @param discard (optional) With bridge = "path" and sampler = "mcmc": the share of each run left out (default 0.1).
#' @param initial_values (optional) With bridge = "path" and sampler = "mcmc": one starting value for every run (default: independent draws from the prior). With bridge = "normal" and no samples: the starting values of its MCMC run, as in \code{\link{MCMC}}.
#' @param ... With bridge = "path": other arguments of MCMC or SMC_with_MCMC.
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A data frame with one row: Estimate (of log Z), StandardError, Iterations, Draws (the posterior draws in the estimator, as many as the proposal's), with the attributes proposal (its mean and covariance) and transforms. With bridge = "path", Draws counts every point's, the attribute bridges gives each bridge's powers or values (From, To), LogRatio and Iterations, and the attribute curve each point's Value, LogRatio (log z there over log z at the first point) and StandardError.
#' @export
bridge_sampling <- function(recipe, algorithm = NULL, samples = NULL, burn_in = 0.1, seed = 1, tolerance = 1e-10,
                            max_iterations = 1000, transform = TRUE, constants = list(), bridge = "normal",
                            sampler = "mcmc", grid = NULL, discard = 0.1, initial_values = NULL, pilot = 0.2, ..., model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  plan = bridge_sampling_plan(environment())
  watch_odes(ode_models(plan$recipe), environment())
  if (bridge == "path")
  {
    if (identical(grid, "tuned"))
      return(bridge_sampling_tuned(recipe, algorithm, sampler, discard, initial_values, seed, tolerance, max_iterations,
                                   constants, list(...), pilot))
    return(bridge_sampling_path(recipe, algorithm, sampler, grid, discard, initial_values, seed, tolerance, max_iterations,
                                constants, list(...)))
  }
  if ((base::length(burn_in) != 1) || !is.numeric(burn_in) || !(burn_in >= 0) || !(burn_in < 1))
    stop("bridge_sampling: burn_in is a share of the run in [0, 1).", call. = FALSE)
  has_seed = exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (has_seed)
    saved = get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (has_seed) assign(".Random.seed", saved, envir = globalenv()) else
            if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()), add = TRUE)
  if (is.null(samples))
  {
    folder = tempfile("ilike_bridge_")
    on.exit(unlink(folder, recursive = TRUE), add = TRUE)
    run = list(recipe, algorithm = algorithm, results_name = basename(folder), results_path = dirname(folder), constants = constants, seed = seed)
    if (!is.null(initial_values))
      run$initial_values = initial_values
    suppressMessages(do.call(MCMC, run))
    samples = load_mcmc_output(folder)
    keep = samples$Iteration > floor(burn_in*max(samples$Iteration))
    samples = samples[keep, , drop = FALSE]
  }
  if (!is.data.frame(samples) || !all(c("Chain", "Iteration", "ParameterName", "Dimension", "Value") %in% names(samples)))
    stop("bridge_sampling: samples is the output of load_mcmc_output.", call. = FALSE)
  # the draws as rows of a matrix, the columns each variable's elements
  samples = samples[order(samples$Chain, samples$Iteration, samples$ParameterName, samples$Dimension), , drop = FALSE]
  columns = unique(paste(samples$ParameterName, samples$Dimension, sep = "\r"))
  draws = tapply(samples$Value, list(factor(paste(samples$Chain, samples$Iteration, sep = ":"),
                                            levels = unique(paste(samples$Chain, samples$Iteration, sep = ":"))),
                                     factor(paste(samples$ParameterName, samples$Dimension, sep = "\r"), levels = columns)), sum)
  if (any(is.na(draws)))
    stop("bridge_sampling: every draw must give every element of every variable.", call. = FALSE)
  names_of = sub("\r.*$", "", columns)
  dimensions = as.integer(sub("^.*\r", "", columns))
  variables = unique(names_of)
  declarations = recipe$declarations
  for (v in variables)
  {
    d = declarations[[v]]
    if (!is.null(d) && !is.null(d$type) && (d$type %in% c("int", "matrix")))
      stop("bridge_sampling: ", v, " is ", if (d$type == "int") "discrete" else "a matrix", "; the normal proposal needs real ",
           "scalars or vectors.", call. = FALSE)
  }
  N = nrow(draws)
  if (N < 20)
    stop("bridge_sampling: at least 20 posterior draws are needed.", call. = FALSE)
  # (path-sampling.md PS-4) each column's map to the real line, x = T(z), from
  # its variable's support: kind (none, log, logit, upper) and bounds
  supports = if (isTRUE(transform)) recipe$variable_supports else NULL
  kinds = rep("none", base::length(columns))
  lower = rep(0, base::length(columns))
  upper = rep(1, base::length(columns))
  for (v in variables)
  {
    support = supports[[v]]
    if (is.null(support))
      next
    kind = as.character(support$kind)
    if (kind == "simplex_rows")
      stop("bridge_sampling: ", v, " is a matrix whose rows are probabilities; the normal proposal needs real scalars or vectors.", call. = FALSE)
    if (kind %in% c("simplex", "cov", "corr", "ordered"))
      stop("bridge_sampling: ", v, " is ", if (kind == "ordered") "an " else "a ", kind, " parameter; the normal proposal needs real scalars or vectors.", call. = FALSE)
    columns_v = names_of == v
    kinds[columns_v] = switch(kind, log = "lower", lower = "lower", upper = "upper", logit = "logit", "none")
    lower[columns_v] = as.numeric(support$lower)
    upper[columns_v] = as.numeric(support$upper)
  }
  # z from x, x from z, and log |dx/dz| at x
  to_real = function(x)
  {
    z = x
    for (k in seq_len(ncol(x)))
      z[, k] = switch(kinds[k], none = x[, k], lower = log(x[, k] - lower[k]), upper = log(upper[k] - x[, k]),
                      logit = stats::qlogis((x[, k] - lower[k])/(upper[k] - lower[k])))
    z
  }
  from_real = function(z)
  {
    x = z
    for (k in seq_len(ncol(z)))
      x[, k] = switch(kinds[k], none = z[, k], lower = lower[k] + exp(z[, k]), upper = upper[k] - exp(z[, k]),
                      logit = lower[k] + (upper[k] - lower[k])*stats::plogis(z[, k]))
    x
  }
  log_jacobian = function(z)
  {
    total = numeric(nrow(z))
    for (k in seq_len(ncol(z)))
      total = total + switch(kinds[k], none = 0, lower = z[, k], upper = z[, k],
                             logit = log(upper[k] - lower[k]) + stats::plogis(z[, k], log.p = TRUE) +
                                     stats::plogis(-z[, k], log.p = TRUE))
    total
  }
  draws_x = draws
  draws = to_real(draws_x)
  if (!all(is.finite(draws)))
    stop("bridge_sampling: a posterior draw is on the edge of its support (its value on the real line is not finite).",
         call. = FALSE)
  set.seed(seed)
  fit = seq_len(N) %% 2 == 1
  fit_draws = draws[fit, , drop = FALSE]
  used = draws[!fit, , drop = FALSE]
  mean_g = colMeans(fit_draws)
  covariance = stats::cov(fit_draws)
  chol_g = tryCatch(chol(covariance), error = function(e)
    stop("bridge_sampling: the posterior draws' covariance is singular (a variable that does not move?).", call. = FALSE))
  n = nrow(used)
  d = ncol(draws)
  proposal = matrix(stats::rnorm(n*d), n, d) %*% chol_g + matrix(mean_g, n, d, byrow = TRUE)
  log_g = function(x)
  {
    z = backsolve(chol_g, t(x - matrix(mean_g, nrow(x), d, byrow = TRUE)), transpose = TRUE)
    -0.5*colSums(z*z) - sum(log(diag(chol_g))) - 0.5*d*log(2*pi)
  }
  point_of = function(row)
  {
    point = lapply(variables, function(v) row[names_of == v][order(dimensions[names_of == v])])
    names(point) = variables
    point
  }
  # (the recipe prepared once: evaluate_log prepares it at each call, which
  # was most of the time of an evaluation)
  evaluate_prepared = bridge_log_density(recipe, algorithm, constants, seed)
  # the posterior's unnormalised log density on the real line: at x = T(z),
  # plus log |dx/dz|
  log_q1 = function(z)
  {
    x = from_real(z)
    values = vapply(seq_len(nrow(x)), function(i) evaluate_prepared(point_of(x[i, ])), numeric(1))
    # (a point outside the support: its density is 0, whatever the
    # evaluation returns there)
    values[is.nan(values)] = -Inf
    values + log_jacobian(z)
  }
  # l = q1/g at the posterior draws (l1) and at the proposal's (lg), on the log scale
  log_l1 = log_q1(used) - log_g(used)
  log_lg = log_q1(proposal) - log_g(proposal)
  s1 = 0.5
  sg = 0.5
  # Meng and Wong's iteration for log r, with a shift for stability
  shift = stats::median(log_l1)
  l1 = exp(log_l1 - shift)
  lg = exp(log_lg - shift)
  r = 1
  iterations = 0
  for (k in seq_len(max_iterations))
  {
    numerator = mean(lg/(s1*lg + sg*r))
    denominator = mean(1/(s1*l1 + sg*r))
    r_new = numerator/denominator
    iterations = k
    converged = abs(log(r_new) - log(r)) < tolerance
    r = r_new
    if (converged)
      break
  }
  log_z = log(r) + shift
  # Fruhwirth-Schnatter (2004): the relative mean squared error of r, from
  # the variances of the two means; the proposal's draws are independent, the
  # posterior's are an MCMC run's, whose mean's variance is taken by batch
  # means (about sqrt(n) batches of consecutive draws)
  f_g = lg/(s1*lg + sg*r)
  f_1 = 1/(s1*l1 + sg*r)
  size = max(1L, floor(sqrt(n)))
  batches = floor(n/size)
  batch_means = vapply(seq_len(batches), function(b) mean(f_1[(b - 1)*size + seq_len(size)]), numeric(1))
  variance_1 = if (batches > 1) stats::var(batch_means)/batches else stats::var(f_1)/n
  relative = stats::var(f_g)/(n*mean(f_g)^2) + variance_1/mean(f_1)^2
  result = data.frame(Estimate = log_z, StandardError = sqrt(relative), Iterations = iterations, Draws = n)
  attr(result, "proposal") = list(mean = mean_g, covariance = covariance)
  attr(result, "transforms") = stats::setNames(kinds, sub("\r", "[", paste0(columns, "]")))
  result
}

refuse_without_bridge_path <- function()
  stop("bridge_sampling: with bridge = \"path\", the algorithm section gives the path with one sequence = annealing(power, ..., ",
       "factors = [...]) or parameter(s, [...], factors = [...]).", call. = FALSE)

# What bridge_sampling() is asked for: as path_sampling_plan(). recipe: the section's
bridge_sampling_plan <- function(frame)
{
  if (is.character(frame$recipe))
    frame$recipe = compile(frame$recipe)
  recipe = frame$recipe
  if (!is.list(recipe))
    stop("bridge_sampling: recipe is a compiled ilike recipe or the name of an ilike file.", call. = FALSE)
  warn_flat_evidence(recipe, "bridge_sampling")
  bridge = frame$bridge
  if (!(is.character(bridge) && (base::length(bridge) == 1) && (bridge %in% c("normal", "path"))))
    stop("bridge_sampling: bridge is \"normal\" or \"path\".", call. = FALSE)
  prepared = prepare_recipe(recipe, frame$algorithm, frame$constants)
  path = if (bridge == "path") get_smc_sequences(prepared$recipe, prepared$constants) else NULL
  bridge_refuse_constants(prepared$recipe, if (bridge == "path") path$sequences else NULL)
  if (bridge == "normal")
    bridge_refuse_estimates(prepared$recipe)
  described = function()
  {
    if ((bridge == "path") && (base::length(path$sequences) != 1))
      refuse_without_bridge_path()
    extra = eval(quote(list(...)), frame)
    c(list(name = "bridge_sampling", settings = prepared$settings, recipe = prepared$recipe, constants = prepared$constants, sequences = path,
           samples_given = !is.null(frame$samples), rounds = if (is.null(extra$rounds)) 1 else extra$rounds,
           inner_calls = if (bridge == "path") path_inner_calls(recipe, path, frame$sampler, frame$algorithm, frame$seed, frame$initial_values, 0,
                                                                c(extra[setdiff(names(extra), "rounds")], list(constants = frame$constants)), FALSE)
                         else if (is.null(frame$samples)) list(list(name = "MCMC", call = c(list(MCMC, recipe = recipe, constants = frame$constants, seed = frame$seed), if (!is.null(frame$algorithm)) list(algorithm = frame$algorithm),
                                                                                            if (!is.null(frame$initial_values)) list(initial_values = frame$initial_values))))),
      mget(c("algorithm", "bridge", "sampler", "burn_in", "seed", "tolerance", "max_iterations", "transform", "grid", "discard", "initial_values", "pilot"), envir = frame))
  }
  list(recipe = prepared$recipe, described = described)
}


# (path-sampling.md PS-5, PS-6) bridges along the section's path (Gelman and
# Meng 1998, (37); Meng and Wong 1996): draws at each point of the path, from
# one MCMC run per point or from the generations of one SMC run along it; each
# bridge needs, at the draws on both sides, the log ratio of the neighbouring
# unnormalised densities, and log z(last)/z(first) is the sum of the bridges'
# log ratios.
# - annealing(power, ...): the log ratio at a draw is (lambda_(l+1) -
#   lambda_l) U, U the factors annealed in less those annealed out, read from
#   the runs' factor outputs; a first power above 0 or a last below 1 is
#   closed with the exact identities z(lambda_1)/z(0) = 1/E_lambda_1[exp(-
#   lambda_1 U)] and z(1)/z(lambda_K) = E_lambda_K[exp((1 - lambda_K) U)].
# - parameter(s, values, factors = [...]): a model parameter s that the
#   factors read (a marginal likelihood as a function of s); the log ratio at
#   a draw is the difference of the factors that depend on s (all, without
#   factors) evaluated at the two values of s.
bridge_sampling_path <- function(recipe, algorithm, sampler, grid, discard, initial_values, seed, tolerance, max_iterations,
                                 constants, extra)
{
  if (!(is.character(sampler) && (base::length(sampler) == 1) && (sampler %in% c("mcmc", "smc", "tempering"))))
    stop("bridge_sampling: sampler is \"mcmc\", \"smc\" or \"tempering\".", call. = FALSE)
  prepared = prepare_recipe(recipe, algorithm, constants)
  sequences = get_smc_sequences(prepared$recipe, prepared$constants)
  # (path-sampling.md PS-13) the draws of one simulated tempering chain
  # (path_sampling(method = "tempering")), grouped by the point visited
  if (sampler == "tempering")
  {
    joint = path_sampling_tempering(recipe, prepared, sequences, grid, if (is.null(extra$pilot)) 0.2 else extra$pilot, discard,
                                    initial_values, seed, algorithm,
                                    c(extra[setdiff(names(extra), c("pilot", "rounds"))], list(constants = constants)),
                                    if (is.null(extra$rounds)) 1 else extra$rounds)
    result = attr(joint, "bridges_result")
    if (is.null(result))
      stop("bridge_sampling: with sampler = \"tempering\", every point of the path needs 20 visits or more (visits: ",
           paste(attr(joint, "visits")$Visits, collapse = ", "), "); run the chain longer, or use fewer points.", call. = FALSE)
    attr(result, "sampler") = "tempering"
    if (identical(as.character(sequences$sequences[[1]]$builtin), "parameter"))
      attr(result, "cdf") = path_cdf(attr(result, "curve")) # (PS-14)
    attr(result, "rao_blackwellised") = joint[, c("Estimate", "StandardError")]
    attr(result, "visits") = attr(joint, "visits")
    return(result)
  }
  kind = if (is.null(sequences) || (base::length(sequences$sequences) != 1)) "" else as.character(sequences$sequences[[1]]$builtin)
  if (!(kind %in% c("annealing", "tempering", "parameter")))
    refuse_without_bridge_path()
  annealed = (kind != "parameter")
  variable = as.character(sequences$sequences[[1]]$arguments[[1]])
  if (annealed)
  {
    from = path_sampling_from(prepared$recipe)
    if (sampler == "mcmc")
    {
      if (is.null(grid))
        grid = (0:20/20)^5
      U = path_mcmc_runs(recipe, prepared, sequences, variable, grid, discard, initial_values, seed, algorithm,
                         c(extra, list(constants = constants)), "bridge_sampling")
      values = grid
      log_weights = NULL
    }
    else
    {
      run = path_smc_run(recipe, algorithm, variable, seed, constants, extra, factor_output = TRUE)
      on.exit(unlink(run$folder, recursive = TRUE), add = TRUE)
      values = run$values
      U = lapply(run$targets, function(k)
        path_sampling_factor_values(file.path(run$folder, "ilike_smc", paste0("iteration", k)), from))
      log_weights = run$log_weights
      for (k in seq_along(U))
        if (base::length(U[[k]]) != base::length(log_weights[[k]]))
          stop("bridge_sampling: the factor values written do not match the SMC run's particles.", call. = FALSE)
    }
    if (any(!is.finite(values)) || is.unsorted(values, strictly = TRUE))
      stop("bridge_sampling: the powers of the path are not increasing.", call. = FALSE)
    K = base::length(values)
    forward = lapply(seq_len(K), function(l) if (l < K) (values[l + 1] - values[l])*U[[l]] else NULL)
    backward = lapply(seq_len(K), function(l) if (l > 1) (values[l] - values[l - 1])*U[[l]] else NULL)
    draws = lengths(U)
  }
  else
  {
    # the factors that depend on s (1-based, as evaluate_log takes them)
    factors = sequences$sequences[[1]]$arguments$factors
    index = if (is.null(factors)) matrix(0, 0, 0) else matrix(as.numeric(factors))
    evaluate_prepared = bridge_log_density(recipe, algorithm, constants, seed, index)
    log_q = function(point, value)
    {
      point[[variable]] = value
      evaluate_prepared(point)
    }
    # (PS-9) the derivative in s of the factors that read s, at a draw
    gradient_index = if (is.null(factors)) integer(0) else as.integer(factors)
    gradient_at = function(point, value)
    {
      point[[variable]] = value
      sum(do_evaluate_gradient_log(prepared$recipe, prepared$constants, point, variable, gradient_index, seed))
    }
    if (sampler == "mcmc")
    {
      if (is.null(grid))
        grid = as.numeric(sequences$sequences[[1]]$arguments[[2]])
      points = path_parameter_mcmc_runs(recipe, prepared, variable, grid, discard, initial_values, seed, algorithm,
                                        c(extra, list(constants = constants)))
      values = grid
      log_weights = NULL
    }
    else
    {
      run = path_smc_run(recipe, algorithm, variable, seed, constants, extra, factor_output = FALSE)
      on.exit(unlink(run$folder, recursive = TRUE), add = TRUE)
      values = run$values
      points = run$points
      log_weights = run$log_weights
    }
    if (any(!is.finite(values)) || any(diff(values) == 0))
      stop("bridge_sampling: the values of ", variable, " along the path must be finite, with no two neighbours equal.", call. = FALSE)
    K = base::length(values)
    path_check_exact(prepared, points[[1]][[1]], variable, values[1], index, seed, "bridge_sampling")
    # each draw's log density at its own value and its neighbours'
    own = lapply(seq_len(K), function(l) vapply(points[[l]], log_q, numeric(1), value = values[l]))
    forward = lapply(seq_len(K), function(l)
      if (l < K) vapply(points[[l]], log_q, numeric(1), value = values[l + 1]) - own[[l]] else NULL)
    backward = lapply(seq_len(K), function(l)
      if (l > 1) own[[l]] - vapply(points[[l]], log_q, numeric(1), value = values[l - 1]) else NULL)
    draws = lengths(points)
  }
  if (K < 2)
    stop("bridge_sampling: the path needs at least two points.", call. = FALSE)
  if (is.null(log_weights))
    log_weights = lapply(draws, function(n) rep(0, n))
  normalised = function(lw) { w = exp(lw - max(lw)); w/sum(w) }
  # (the logs added before their exponentials: a weight can underflow where exp(x) is large)
  log_mean = function(lw, x)
  {
    used = lw > -Inf
    log_sum = function(v) max(v) + log(sum(exp(v - max(v))))
    log_sum(lw[used] + x[used]) - log_sum(lw[used])
  }
  # the effective size of a run's draws for a log ratio: the weights' (SMC);
  # for an MCMC run's correlated draws, from batch means of the values
  effective = function(l, x)
  {
    if (sampler == "smc")
      return(1/sum(normalised(log_weights[[l]])^2))
    n = base::length(x)
    size = max(1L, floor(sqrt(n)))
    batches = floor(n/size)
    if ((batches < 2) || !(stats::var(x) > 0))
      return(n)
    means = vapply(seq_len(batches), function(b) mean(x[(b - 1)*size + seq_len(size)]), numeric(1))
    min(n, stats::var(x)/(stats::var(means)/batches))
  }
  # the ends of an annealing path (above)
  start = 0
  total = 0
  if (annealed && (values[1] > 0))
    start = -log_mean(log_weights[[1]], -values[1]*U[[1]])
  if (annealed && (values[K] < 1))
    total = total + log_mean(log_weights[[K]], (1 - values[K])*U[[K]])
  total = total + start
  chain = bridge_chain(values, forward, backward, log_weights, effective, tolerance, max_iterations)
  bridges = chain$bridges
  relative_by = chain$relative_by
  relative = sum(relative_by)
  total = total + sum(bridges$LogRatio)
  # (PS-9) path sampling from the same draws: the expectation at each point of
  # d/d lambda log q (U for an annealing path; the derivative in s of the
  # factors that read s, from their gradient, for a parameter path), the
  # trapezoidal rule over the points, and (annealing) the same end identities
  if (annealed)
    slope = lapply(seq_len(K), function(l) U[[l]])
  else
    slope = lapply(seq_len(K), function(l) vapply(points[[l]], gradient_at, numeric(1), value = values[l]))
  expectation = vapply(seq_len(K), function(l) sum(normalised(log_weights[[l]])*slope[[l]]), numeric(1))
  path_estimate = (total - sum(bridges$LogRatio)) + sum(diff(values)*(expectation[-1] + expectation[-K])/2)
  result = data.frame(Estimate = total, StandardError = sqrt(relative), Iterations = sum(bridges$Iterations), Draws = sum(draws))
  attr(result, "bridges") = bridges
  # log z at each point of the path over log z at the first (for an annealing
  # path, over z(0): from the first point's identity when it is above 0)
  attr(result, "curve") = data.frame(Value = values, LogRatio = start + c(0, cumsum(bridges$LogRatio)),
                                     StandardError = c(0, sqrt(cumsum(relative_by))))
  attr(result, "sampler") = sampler
  if (!annealed)
    attr(result, "cdf") = path_cdf(attr(result, "curve")) # (PS-14)
  attr(result, "path_sampling") = data.frame(Estimate = path_estimate)
  attr(result, "per_point") = data.frame(Value = values, Expectation = expectation)
  result
}

# (path-sampling.md PS-9) grid = "tuned": a pilot run (a share pilot of the
# section's iterations) on the default points measures each bridge's spread
# of log ratios, its length along the path; the new points, as many, divide
# the path into stretches of equal length (the thermodynamic length: the
# bridges' variances, which grow with the square of that length, are then
# alike), and the estimate is from a full run on them. MCMC runs only (an SMC
# run places its targets itself, with target = cess(...)).
bridge_sampling_tuned <- function(recipe, algorithm, sampler, discard, initial_values, seed, tolerance, max_iterations,
                                  constants, extra, pilot)
{
  if (sampler != "mcmc")
    stop("bridge_sampling: grid = \"tuned\" is for sampler = \"mcmc\" (an SMC run places its targets itself, with target = cess(...)).",
         call. = FALSE)
  if ((base::length(pilot) != 1) || !is.numeric(pilot) || !(pilot > 0) || !(pilot <= 1))
    stop("bridge_sampling: pilot is the share of the section's iterations for the pilot run, in (0, 1].", call. = FALSE)
  if (is.character(recipe))
    recipe = compile(recipe)
  if (is.null(algorithm))
    algorithm = if (base::length(recipe$algorithms) == 1) names(recipe$algorithms) else
      stop("bridge_sampling: name the algorithm section (algorithm = ...).", call. = FALSE)
  short = shorten_iterations(recipe, algorithm, pilot, "bridge_sampling: grid = \"tuned\"")
  first = bridge_sampling_path(short, algorithm, sampler, NULL, discard, initial_values, seed + 1000, tolerance, max_iterations,
                               constants, extra)
  bridges = attr(first, "bridges")
  values = c(bridges$From, bridges$To[nrow(bridges)])
  length_of = pmax(bridges$Spread, 1e-12*max(bridges$Spread, 1e-300))
  along = c(0, cumsum(length_of))
  grid = stats::approx(along, values, seq(0, along[base::length(along)], length.out = base::length(values)))$y
  grid[1] = values[1]
  grid[base::length(grid)] = values[base::length(values)]
  result = bridge_sampling_path(recipe, algorithm, sampler, grid, discard, initial_values, seed, tolerance, max_iterations,
                                constants, extra)
  attr(result, "pilot") = data.frame(Value = values, Length = c(0, cumsum(length_of)))
  attr(result, "grid") = grid
  result
}

# (PS-5, PS-6) one SMC run of the section along its sequence, in a folder the
# caller removes: each target's value of the sequence variable, its
# particles' log weights and (for a parameter path) its particles' points
path_smc_run <- function(recipe, algorithm, variable, seed, constants, extra, factor_output)
{
  folder = tempfile("ilike_bridge_")
  suppressMessages(do.call(SMC_with_MCMC, c(list(recipe, algorithm = algorithm, results_name = basename(folder),
                                                 results_path = dirname(folder), write_factor_output = factor_output,
                                                 seed = seed, constants = constants), extra)))
  output = load_smc_output(folder, ggsmc = FALSE, as.mcmc = FALSE)
  output = output[output$ParameterName != variable, , drop = FALSE]
  first = output[output$ParameterName == output$ParameterName[1] & output$Dimension == output$Dimension[1], , drop = FALSE]
  targets = sort(unique(first$Target))
  pattern = paste0("^(.*;)?", variable, "=([^;]*);.*$")
  values = vapply(targets, function(k) as.numeric(sub(pattern, "\\2", first$TargetParameters[first$Target == k][1])), numeric(1))
  log_weights = lapply(targets, function(k) {
    rows = first[first$Target == k, , drop = FALSE]
    rows$LogWeight[order(rows$Particle)]
  })
  points = NULL
  if (!factor_output)
    points = lapply(targets, function(k) {
      rows = output[output$Target == k, , drop = FALSE]
      path_points(data.frame(Chain = 1, Iteration = rows$Particle, ParameterName = rows$ParameterName,
                             Dimension = rows$Dimension, Value = rows$Value))
    })
  list(folder = folder, targets = targets, values = values, log_weights = log_weights, points = points)
}

# (PS-6) one MCMC run at each value of grid with the model parameter variable
# held there (no move changes it): each run's draws after its first share
# discard, as points (lists of the other variables)
path_parameter_mcmc_runs <- function(recipe, prepared, variable, grid, discard, initial_values, seed, algorithm, extra,
                                     who = "bridge_sampling")
{
  if (!is.numeric(grid) || (base::length(grid) < 2))
    stop(who, ": grid is the values of ", variable, " along the path (at least two).", call. = FALSE)
  if ((base::length(discard) != 1) || !is.numeric(discard) || !(discard >= 0) || !(discard < 1))
    stop(who, ": discard is a share of each run in [0, 1).", call. = FALSE)
  J = base::length(grid)
  if (is.null(initial_values))
    # (the factors read the parameter: held at the first value for the
    # prior's draws, which do not depend on it)
    starts = rate_prior_draws(path_sampling_prior_recipe(prepared$recipe), J, seed + 7, prepared$constants,
                              held_values = stats::setNames(list(grid[1]), variable))
  else
  {
    if (base::length(initial_values) != 1)
      stop(who, ": initial_values is one starting value for every chain.", call. = FALSE)
    starts = rep(initial_values, J)
  }
  lapply(seq_len(J), function(j) {
    start = starts[[j]]
    start[[variable]] = grid[j]
    folder = tempfile("ilike_path_")
    on.exit(unlink(folder, recursive = TRUE), add = TRUE)
    suppressMessages(do.call(MCMC, c(list(recipe, results_name = basename(folder), results_path = dirname(folder), number_of_chains = 1,
                                          initial_values = list(start), seed = seed + j, algorithm = algorithm), extra)))
    samples = load_mcmc_output(folder)
    if (any((samples$ParameterName == variable) & (samples$Value != grid[j])))
      stop(who, ": a move of the section changes ", variable, "; along a parameter path it must stay at each value.",
           call. = FALSE)
    samples = samples[(samples$ParameterName != variable) & (samples$Iteration > floor(discard*max(samples$Iteration))), , drop = FALSE]
    path_points(samples)
  })
}

# (PS-6) draws in the long form of load_mcmc_output as a list of points (each
# a named list of the variables' values)
path_points <- function(samples)
{
  samples = samples[order(samples$Chain, samples$Iteration, samples$ParameterName, samples$Dimension), , drop = FALSE]
  key = paste(samples$Chain, samples$Iteration, sep = ":")
  lapply(split(samples, factor(key, levels = unique(key))), function(rows) {
    variables = unique(rows$ParameterName)
    point = lapply(variables, function(v) rows$Value[rows$ParameterName == v])
    names(point) = variables
    point
  })
}

# the log density of the recipe's model (the factors of index, numbered from
# 1; all by default) at a point, as evaluate_log gives it, with the recipe
# prepared once
bridge_log_density <- function(recipe, algorithm, constants, seed, index = matrix(0, 0, 0))
{
  prepared = prepare_recipe(recipe, algorithm, constants)
  function(point)
    as.numeric(suppressMessages(do_evaluate_log(prepared$recipe, prepared$constants, list(), point, index, "", seed)))
}

# whether a factor's value is an estimate, made with random numbers: from
# simulated data, a particle or ensemble Kalman filter, points or an SMC
# sampler for an integral (not with as = ..., where the points are
# parameters), a coin, or for a normalising constant
factor_is_estimated <- function(f)
{
  if (!is.list(f))
    return(FALSE)
  inner = f$algorithmic_likelihood
  (!is.null(f$sbi_likelihood) && is.null(f$bernoulli_factory)) || !is.null(f$bernoulli_factory$points) || !is.null(f$multifidelity) || !is.null(f$unnormalised_normaliser) ||
    (!is.null(inner) && !(inner$type %in% c("kf", "ssm", "forward", "laplace")) && is.null(inner$parameters$as))
}

# (C3620) the normal bridge evaluates the whole target at each draw: a factor
# that is an estimate would be made again there, and the bridge's identity is
# for a function of the point. (Along a path only the annealed factors are
# evaluated, and those have to be exact already.)
bridge_refuse_estimates <- function(recipe)
{
  estimated = which(vapply(recipe$factor, function(f) factor_is_estimated(f) && is.null(f$surrogate), logical(1)))
  if (base::length(estimated) > 0)
    stop("bridge_sampling: the factor", if (base::length(estimated) > 1) "s " else " ", paste(recipe$factor_names[estimated], collapse = ", "),
         if (base::length(estimated) > 1) " are estimates, whose values change" else " is an estimate, whose value changes",
         " with the random numbers, and the bridge needs the exact density of each draw, so the estimate of the evidence would be wrong. ",
         "IS() and SMC() estimate the evidence with such factors.", call. = FALSE)
  invisible(NULL)
}

# (C3610) the bridges evaluate the target at the draws. Where a parameter of an
# unnormalised distribution's constant varies, the target has 1/Z, which is not
# known (its value would be left out) or is an estimate, made again at each
# evaluation (the bridge's identity is for a function of the point). A path is
# refused only if it changes that distribution's factors: elsewhere the
# constant is the same in both densities of a bridge, at any draw.
bridge_refuse_constants <- function(recipe, sequences = NULL)
{
  estimated = unlist(lapply(recipe$factor, function(f) if (is.list(f)) f$unnormalised_normaliser$variable))
  varying = as.character(unlist(recipe$unnormalised_parameters))
  # (those written as a block have an inner model instead of an entry; [[ ]]: $ would take a longer name)
  engines = recipe[["unnormalised_engines"]]
  for (field in c(recipe[["unnormalised"]], lapply(names(engines), function(x) list(variable = x, normaliser = engines[[x]]$normaliser))))
  {
    x = as.character(field$variable)
    parameters = as.character(unlist(field$normaliser))
    is_estimated = x %in% estimated
    if (base::length(sequences) == 0)
      affected = is_estimated || any(parameters %in% varying)
    else
      affected = any(vapply(sequences, function(s)
      {
        moved = identical(as.character(s$builtin), "parameter") && (as.character(s$arguments[[1]]) %in% parameters)
        listed = if (is.null(s$arguments$factors)) seq_along(recipe$factor) else as.integer(s$arguments$factors)
        own = recipe$factor_names[listed] %in% c(x, paste0(x, c("_potential", "_normaliser")))
        any(own) && (moved || is_estimated || any(parameters %in% varying))
      }, logical(1)))
    if (affected)
      stop("bridge_sampling: the normalising constant of the distribution of ", x, ", which depends on ", paste(parameters, collapse = ", "), ", is ",
           if (is_estimated) "estimated (normaliser = ...), and the bridge needs the exact density of each draw" else "not known, and the density of each draw needs it",
           ", so the estimate of the evidence would be wrong. ", if (is_estimated) "IS() and SMC() estimate the evidence with it."
           else paste0("Estimate the constant, ", x, " ~ ...(..., normaliser = sav(points = M, at = ..., normalise = smc())), and use IS() or SMC()."), call. = FALSE)
  }
  invisible(NULL)
}

# (path-sampling.md PS-11) the factors that read s must be exact along a
# parameter path: the log of an estimate is biased, and an estimate's draws
# do not follow s. Checked at one draw: the factors' value with two seeds.
path_check_exact <- function(prepared, point, variable, value, index, seed, who)
{
  point[[variable]] = value
  one = as.numeric(suppressMessages(do_evaluate_log(prepared$recipe, prepared$constants, list(), point, index, "", seed)))
  two = as.numeric(suppressMessages(do_evaluate_log(prepared$recipe, prepared$constants, list(), point, index, "", seed + 7919)))
  if (is.finite(one) && is.finite(two) && !isTRUE(all.equal(one, two)))
    stop(who, ": along a parameter path the factors that read ", variable, " must be exact; one is an estimate (its value ",
         "changes with the random numbers), and the log of an estimate is biased.", call. = FALSE)
  invisible(NULL)
}

# (PS-5, PS-12) Meng and Wong's bridges between neighbouring points of a path,
# from each point's draws (log weights) and the log ratios of neighbouring
# densities at them (forward: at point l, log q_(l+1) - log q_l; backward: at
# point l, log q_l - log q_(l-1)); effective(l, x) is the effective size of
# point l's draws for the values x. Each bridge's log ratio, its
# Fruhwirth-Schnatter relative error and its spread (its length along the
# path)
bridge_chain <- function(values, forward, backward, log_weights, effective, tolerance, max_iterations)
{
  K = base::length(values)
  normalised = function(lw) { w = exp(lw - max(lw)); w/sum(w) }
  relative_by = numeric(K - 1)
  bridges = data.frame(From = numeric(0), To = numeric(0), LogRatio = numeric(0), Iterations = integer(0), Spread = numeric(0))
  for (l in seq_len(K - 1))
  {
    w0 = normalised(log_weights[[l]])
    w1 = normalised(log_weights[[l + 1]])
    log_l0 = forward[[l]]
    log_l1 = backward[[l + 1]]
    n0 = effective(l, log_l0)
    n1 = effective(l + 1, log_l1)
    s0 = n0/(n0 + n1)
    s1 = n1/(n0 + n1)
    shift = stats::median(c(log_l0, log_l1))
    l0 = exp(log_l0 - shift)
    l1 = exp(log_l1 - shift)
    r = 1
    iterations = 0
    for (k in seq_len(max_iterations))
    {
      r_new = sum(w0*l0/(s1*l0 + s0*r))/sum(w1/(s1*l1 + s0*r))
      iterations = k
      converged = abs(log(r_new) - log(r)) < tolerance
      r = r_new
      if (!is.finite(r) || converged)
        break
    }
    if (!is.finite(r) || !(r > 0))
      stop("bridge_sampling: the bridge from ", signif(values[l], 4), " to ", signif(values[l + 1], 4),
           " failed (no overlap between the draws): use more points along the path.", call. = FALSE)
    # Fruhwirth-Schnatter's relative error of the bridge, from the weighted
    # variances and effective sizes of the two means
    f0 = l0/(s1*l0 + s0*r)
    f1 = 1/(s1*l1 + s0*r)
    m0 = sum(w0*f0)
    m1 = sum(w1*f1)
    relative_by[l] = sum(w0*(f0 - m0)^2)/(n0*m0^2) + sum(w1*(f1 - m1)^2)/(n1*m1^2)
    # (PS-9) the spread of the log ratio at the draws on both sides: the
    # bridge's length along the path, for grid = "tuned"
    spread = sqrt((sum(w0*(log_l0 - sum(w0*log_l0))^2) + sum(w1*(log_l1 - sum(w1*log_l1))^2))/2)
    bridges[l, ] = list(values[l], values[l + 1], log(r) + shift, iterations, spread)
  }
  list(bridges = bridges, relative_by = relative_by)
}

# (PS-9, PS-12) a pilot's recipe: the section's termination = iterations(n)
# cut to a share (at least 50)
shorten_iterations <- function(recipe, algorithm, share, who)
{
  short = recipe
  found = FALSE
  for (k in seq_along(short$algorithms[[algorithm]]$method))
  {
    m = short$algorithms[[algorithm]]$method[[k]]
    if (!is.null(m$mcmc_termination) && identical(m$mcmc_termination$type, "iterations"))
    {
      n = as.numeric(m$mcmc_termination$parameters[[1]])
      short$algorithms[[algorithm]]$method[[k]]$mcmc_termination$parameters[[1]] = max(50, ceiling(share*n))
      found = TRUE
    }
  }
  if (!found)
    stop(who, " needs the section's termination = iterations(n).", call. = FALSE)
  short
}

# (path-sampling.md PS-14; Gelman and Meng 1998, (16)-(17)) along a model
# parameter s, z(s) (the evidence with s held) read as an unnormalised
# density of s: G(a), its integral from the smallest value of s to a, by the
# trapezoidal rule on exp(log z) at the path's values (in increasing order),
# and F(a) = G(a)/G(largest), the posterior cdf of s under a uniform prior on
# the interval of its values
path_cdf <- function(curve)
{
  o = order(curve$Value)
  value = curve$Value[o]
  log_z = curve$LogRatio[o]
  z = exp(log_z - max(log_z))
  G = c(0, cumsum(diff(value)*(z[-1] + z[-base::length(z)])/2))
  data.frame(Value = value, Probability = G/G[base::length(G)])
}

# (path-sampling.md PS-15) a sequence = parameter(s, values, factors = [...])
# whose list leaves out a factor that reads s gives the wrong targets (that
# factor keeps its first value along the sequence). compile() warns for
# factors written from model statements, whose reads it knows; this checks
# every factor, at one draw from the prior (at the first value of s): each
# factor not listed is evaluated at the first and last values of s, and a
# warning names any whose value changes. Quietly skipped when the prior cannot
# be drawn from or the factors cannot be evaluated one by one.
check_sequence_factors <- function(recipe, sequences, constants, seed, who)
{
  if (is.null(sequences) || (base::length(sequences$sequences) != 1) ||
      !identical(as.character(sequences$sequences[[1]]$builtin), "parameter"))
    return(invisible(NULL))
  listed = sequences$sequences[[1]]$arguments$factors
  if (is.null(listed) || !is.list(recipe$factor))
    return(invisible(NULL))
  variable = as.character(sequences$sequences[[1]]$arguments[[1]])
  values = as.numeric(sequences$sequences[[1]]$arguments[[2]])
  values = values[is.finite(values)]
  if (base::length(values) < 2)
    return(invisible(NULL))
  others = setdiff(seq_along(recipe$factor), as.numeric(listed))
  if (base::length(others) == 0)
    return(invisible(NULL))
  if (is.null(seed))
    seed = 1
  # (R's random state as it was: the check must not change a seeded run)
  has_seed = exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (has_seed)
    saved = get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (has_seed) assign(".Random.seed", saved, envir = globalenv()) else
            if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()), add = TRUE)
  point = tryCatch(rate_prior_draws(path_sampling_prior_recipe(recipe), 1, seed, constants,
                                    held_values = stats::setNames(list(values[1]), variable))[[1]],
                   error = function(e) NULL)
  if (is.null(point))
    return(invisible(NULL))
  changed = character(0)
  for (k in others)
  {
    at = function(v) {
      point[[variable]] = v
      tryCatch(as.numeric(suppressMessages(do_evaluate_log(recipe, constants, list(), point, matrix(k), "", seed))),
               error = function(e) NA_real_)
    }
    one = at(values[1])
    two = at(values[base::length(values)])
    if (is.finite(one) && is.finite(two) && !isTRUE(all.equal(one, two)))
      changed = c(changed, if (!is.null(recipe$factor_names)) recipe$factor_names[k] else as.character(k))
  }
  if (base::length(changed) > 0)
    warning(who, ": factor ", paste(changed, collapse = ", "), " changes with ", variable, " but is not in sequence = parameter(",
            variable, ", ..., factors = [...]), so its change is left out of the weights and the targets are not the model at each value ",
            "of ", variable, ". Add it to factors, or leave factors out.", call. = FALSE)
  invisible(NULL)
}
