# Calibration of the learning rate of a generalised posterior (GB2,
# dev/algorithms/generalised-bayes.md GB-2).

#' Choose the learning rate of a generalised posterior.
#'
#' A generalised (Gibbs) posterior is \eqn{\pi(\theta) \exp\{-w L(\theta)\}}, with a loss \eqn{L} in place of the
#' log likelihood (a factor written with \code{loss(…)}, a scoring rule \code{sbi(energy_score(…), …)}, or a
#' likelihood with \code{rate = w}). The learning rate \eqn{w} sets the posterior's spread. This function proposes a
#' value of \eqn{w} for the factor \code{factor}, by one of the rules of Bissiri, Holmes and Walker (2016), without
#' running the posterior:
#' \describe{
#' \item{\code{method = "reference"}}{The loss's changes between parameter values are matched with a reference
#' factor's: \eqn{w} is the median, over pairs \eqn{(\theta, \theta')} drawn from the prior, of
#' \eqn{\{L_{ref}(\theta) - L_{ref}(\theta')\} / \{L(\theta) - L(\theta')\}}, where \eqn{-L_{ref}} is the log of the
#' reference factor (e.g. a likelihood, or a synthetic likelihood), so that the two posteriors have about the same
#' scale (as Pacchiardi, Khoo and Dutta do to compare scoring rules).}
#' \item{\code{method = "unit_information"}}{The expected loss of one observation is matched with the prior's
#' information: \eqn{w = E_\pi[\log\{\pi(\hat\theta_\pi) / \pi(\theta)\}] \big/ \{L(\hat\theta) / (n - p)\}}, with
#' \eqn{\hat\theta_\pi} the prior's mode, \eqn{\hat\theta} the loss's minimiser, \eqn{n} the number of observations and
#' \eqn{p} the number of parameters. It assumes the loss of each observation is 0 at its own minimum over
#' \eqn{\theta} (as for \eqn{|y - \theta|} or \eqn{(y - \theta)^2}); a flat prior gives no information, and is refused.}
#' \item{\code{method = "information"}}{The information matching of Lyddon, Holmes and Walker (2019): the trace of the
#' generalised posterior's asymptotic precision, \eqn{w J}, is matched with that of the loss-likelihood bootstrap's,
#' \eqn{J I^{-1} J}: \eqn{w = \mathrm{tr}(J I^{-1} J^T) / \mathrm{tr}(J)}, with \eqn{J = n^{-1} \sum_i \nabla^2
#' \ell_i(\hat\theta)} and \eqn{I = n^{-1} \sum_i \nabla \ell_i(\hat\theta) \nabla \ell_i(\hat\theta)^T} at the loss's
#' minimiser, \eqn{\ell_i} the loss of observation \eqn{i}. For a loss written as model statements, each term is one
#' observation's loss; for a loss written as a function or a scoring rule, give the data (\code{data}): the factor is
#' evaluated at one row at a time (its data must not have sizes compiled into the model). The derivatives are by
#' central differences (\code{step}); for an estimated loss (evaluated with common random numbers), a larger step
#' than the default smooths over the estimate's kinks.}
#' \item{\code{method = "coverage"}}{The general posterior calibration of Syring and Martin (2019): \eqn{w} is the rate
#' at which the posterior's credible regions of level \code{level} have that coverage. For each of \code{bootstraps}
#' resamples of the data's rows (\code{data}, drawn with replacement), the posteriors at every rate in \code{rates} come
#' from one run of the SMC section \code{algorithm} (which anneals the loss alone, as for \code{\link{tune_rate}}); a
#' rate's coverage is the share of resamples whose credible region contains the loss's minimiser on the whole data.
#' The region is the posterior's ellipsoid: the points whose Mahalanobis distance from the posterior mean (with the
#' posterior covariance) is within the \code{level} quantile of the particles' own distances. The coverage falls as the
#' rate grows, and \eqn{w} is where it crosses \code{level}, by linear interpolation in \eqn{\log w} between the rates
#' (in place of the paper's stochastic approximation, which needs a new run per step). Each rate's coverage is an
#' estimate from \code{bootstraps} resamples.}
#' }
#' The factor's value at \eqn{\theta} is taken to be \eqn{-w_0 L(\theta)}, where \eqn{w_0} is the rate it was compiled
#' with (\code{current_rate}). An estimated loss (a scoring rule) is evaluated with new simulations at each point for
#' \code{"reference"}, and with the same seed at every point (common random numbers, a fixed function of
#' \eqn{\theta}) for the minimisations of \code{"unit_information"}.
#'
#' A predictively oriented factor, \code{pro(lik, copies = m, rate = w)}, is calibrated on its diagonal, where all
#' copies are equal: there its target is the \eqn{m}-th power of the generalised posterior at rate \eqn{w/m}, so the
#' rule gives that posterior's rate \eqn{w_G} (returned as \code{gibbs_rate}) and the proposed rate is \eqn{m w_G}
#' (the scale of Bayes when \eqn{w_G = 1}, as for the log score with its own likelihood as reference). The points are
#' one copy's parameters, the factor's own rate is read from the recipe (\code{current_rate} is not used), and the
#' prior factor, which holds every copy's prior, is divided by \eqn{m}. \code{"coverage"} is refused for it: a
#' predictively oriented posterior is meant not to concentrate on one parameter value.
#'
#' @param recipe A compiled ilike recipe (in the ilike language), or the name of an ilike file.
#' @param factor The loss factor: its name in the model (e.g. \code{"score"}) or its number (from 1).
#' @param method \code{"reference"}, \code{"unit_information"}, \code{"information"} or \code{"coverage"}.
#' @param reference (\code{"reference"} only) The reference factor: its name or number, in \code{reference_recipe}.
#' @param reference_recipe (optional) The recipe holding the reference factor (default: \code{recipe}); it must have
#' the same parameters.
#' @param current_rate (optional) The rate the loss factor was compiled with (default 1; for a \code{pro(…)} factor, read from the recipe).
#' @param pairs (optional) The number of pairs of prior draws (\code{"reference"}) or of prior draws
#' (\code{"unit_information"}); default 200.
#' @param observations (\code{"unit_information"} only) The number of observations \eqn{n}.
#' @param data (\code{"information"}, for a loss not written as model statements, and \code{"coverage"}) The data, a
#' named list of the data variables with one observation per row (vectors are columns).
#' @param algorithm (\code{"coverage"}) The name of an SMC section annealing the loss alone.
#' @param rates (\code{"coverage"}) The rates at which the coverage is estimated (positive; a grid wide enough for the
#' coverage to cross \code{level}).
#' @param level (optional, \code{"coverage"}) The credible regions' level, \eqn{1 - \alpha} (default 0.95).
#' @param bootstraps (optional, \code{"coverage"}) The number of bootstrap resamples (default 100).
#' @param step (optional, \code{"information"}) The central differences' step, relative to \code{max(1, |x|)}
#' (default \code{1e-4}).
#' @param minimiser (optional, \code{"unit_information"}, \code{"information"} and \code{"coverage"}) The loss's minimiser, a named list (e.g. from
#' \code{\link{maximise}} on the loss factor); by default it is found with \code{optim}.
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param seed (optional) The seed of the random numbers (default 1).
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A list: \code{rate}, the proposed learning rate; \code{method}; and, for \code{"reference"},
#' \code{ratios} (one per pair); for \code{"unit_information"}, \code{prior_information} (the numerator),
#' \code{unit_loss} (the denominator), \code{prior_mode} and \code{minimiser}; for \code{"information"}, \code{J},
#' \code{I}, \code{observations} and \code{minimiser}; for \code{"coverage"}, \code{coverage} (a data frame of the rates
#' and their estimated coverages), \code{level} and \code{minimiser}.
#' @export
calibrate_rate = function(recipe,
                          factor,
                          method = c("reference", "unit_information", "information", "coverage"),
                          reference = NULL,
                          reference_recipe = NULL,
                          current_rate = 1,
                          pairs = 200,
                          observations = NULL,
                          minimiser = NULL,
                          data = NULL,
                          step = 1e-4,
                          algorithm = NULL,
                          rates = NULL,
                          level = 0.95,
                          bootstraps = 100,
                          constants = list(),
                          seed = 1,
                          model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  method = match.arg(method)
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  if (!is.numeric(current_rate) || length(current_rate) != 1 || !(current_rate > 0))
    stop("calibrate_rate: current_rate is the positive rate the loss factor was compiled with.", call. = FALSE)
  number = rate_factor_number(recipe, factor, "factor")
  rate_covariates_given(recipe, number, data, "calibrate_rate", "data")
  draws = rate_prior_draws(recipe, if (method == "reference") 2 * pairs else pairs, seed, constants)
  # (GB13) a pro(…) factor is calibrated on its diagonal, all copies equal: there its target is the m-th power of
  # the generalised posterior at rate w/m, so the rules give that posterior's rate w_G and pro's rate is m w_G. The
  # points are one copy's (theta), expanded to the copies for each evaluation.
  pro = rate_pro_info(recipe, number)
  if (!is.null(pro))
  {
    if (method == "coverage")
      stop("calibrate_rate(method = \"coverage\") is not for a pro(...) factor: a predictively oriented posterior is meant not to ",
           "concentrate on one parameter value, which coverage calibration assumes. Use \"reference\", \"unit_information\", ",
           "\"information\", or tune_rate.", call. = FALSE)
    # (generalised-bayes.md GB-12; owner, 2026-12-20: "Keep, with a warning") the rules are for Gibbs posteriors of one
    # parameter value; on PrO they are applied on the diagonal, where they have no stated meaning in the PrO papers
    warning(paste("calibrate_rate: factor ", number, " is a predictively oriented posterior (pro(...)). The rules of calibrate_rate ",
                  "are for generalised posteriors of one parameter value; here they are applied where all the copies are equal, ",
                  "which the PrO papers give no grounds for. tune_rate, which chooses the rate by how well the posterior ",
                  "predicts held-out data, is the principled choice for a PrO rate.", sep = ""), call. = FALSE)
    current_rate = pro$rate
    draws = lapply(draws, rate_pro_first_copy, pro)
  }
  # (the recipe prepared once: its algorithm section's settings are not an evaluation's)
  prepare = function(r) {
    r$algorithms = list()
    out = prepare_recipe(r, NULL, constants)
    copied = rate_pro_info(r, NULL)
    out$expand = if (is.null(copied)) identity else function(point) rate_pro_diagonal(point, copied)
    out
  }
  prepared = prepare(recipe)
  value = function(r, point, index, s) as.numeric(do_evaluate_log(r$recipe, r$constants, list(), r$expand(point), index, "", s))
  result = rate_calibrate_method(method, recipe, number, draws, prepared, prepare, value, reference, reference_recipe,
                                 current_rate, pairs, observations, minimiser, data, step, algorithm, rates, level,
                                 bootstraps, constants, seed, if (is.null(pro)) 1 else pro$copies)
  if (!is.null(pro))
  {
    result$gibbs_rate = result$rate
    result$rate = pro$copies * result$rate
    result$copies = pro$copies
  }
  result
}

# (GB13) the rules of calibrate_rate for one method (points are one copy's for a pro factor; prior_copies divides
# the prior factor, which holds every copy's prior)
rate_calibrate_method = function(method, recipe, number, draws, prepared, prepare, value, reference, reference_recipe,
                                 current_rate, pairs, observations, minimiser, data, step, algorithm, rates, level,
                                 bootstraps, constants, seed, prior_copies)
{
  if (method == "reference")
  {
    if (is.null(reference))
      stop("calibrate_rate(method = \"reference\"): give the reference factor (reference = \"lik\").", call. = FALSE)
    if (is.null(reference_recipe))
      reference_recipe = recipe
    else if (is.character(reference_recipe))
      reference_recipe = compile(filenames = reference_recipe, constants = constants)
    reference_number = rate_factor_number(reference_recipe, reference, "reference")
    reference_prepared = prepare(reference_recipe)
    ratios = numeric(pairs)
    for (k in seq_len(pairs))
    {
      a = draws[[2 * k - 1]]; b = draws[[2 * k]]
      s = seed + 4 * k
      loss_change = value(prepared, a, number, s) - value(prepared, b, number, s + 1)
      reference_change = value(reference_prepared, a, reference_number, s + 2) - value(reference_prepared, b, reference_number, s + 3)
      ratios[k] = reference_change / loss_change
    }
    usable = ratios[is.finite(ratios)]
    if (length(usable) == 0)
      stop("calibrate_rate: the loss does not change between the prior draws, so no rate can be matched.", call. = FALSE)
    return(list(rate = current_rate * stats::median(usable), method = method, ratios = ratios))
  }

  template = draws[[1]]
  p = length(unlist(template))
  # the loss, at a fixed seed (common random numbers: an estimated loss is a fixed function of theta)
  loss = function(point) -value(prepared, point, number, seed) / current_rate
  find_minimiser = function() {
    losses = sapply(draws, loss)
    start = unlist(draws[[which.min(losses)]])
    found = stats::optim(start, function(x) { v = loss(rate_unflatten(x, template)); if (is.finite(v)) v else 1e300 },
                         method = if (p == 1) "BFGS" else "Nelder-Mead")
    rate_unflatten(found$par, template)
  }
  if (method == "coverage")
  {
    if (is.null(data) || !is.list(data) || is.null(names(data)))
      stop("calibrate_rate(method = \"coverage\"): give the data to resample, one observation per row (data = list(y = y)).",
           call. = FALSE)
    if (is.null(rates) || !is.numeric(rates) || length(rates) < 2 || any(!(rates > 0)))
      stop("calibrate_rate(method = \"coverage\"): give two or more positive rates (rates = c(0.1, 0.3, 1, 3)).", call. = FALSE)
    if (!is.numeric(level) || length(level) != 1 || !(level > 0 && level < 1))
      stop("calibrate_rate(method = \"coverage\"): level is between 0 and 1.", call. = FALSE)
    rates = sort(unique(rates))
    path = rate_path_recipe(recipe, algorithm, number, rates, current_rate, "calibrate_rate")
    # the minimiser on the whole data, as given
    prepared$recipe$data_override = data
    if (is.null(minimiser))
      minimiser = find_minimiser()
    centre = unlist(minimiser)
    n = NROW(data[[1]])
    inside = matrix(FALSE, bootstraps, length(rates))
    # (the resamples by R's generator, seeded here; the caller's state is put back)
    saved = if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (!is.null(saved)) assign(".Random.seed", saved, envir = globalenv()), add = TRUE)
    for (b in seq_len(bootstraps))
    {
      set.seed(seed + b)
      rows = sample.int(n, n, replace = TRUE)
      resampled = path$recipe
      resampled$data_override = lapply(data, function(v) if (is.matrix(v)) v[rows, , drop = FALSE] else v[rows])
      posteriors = rate_path_run(resampled, algorithm, path, rates, constants, seed + b, "calibrate_rate")
      for (j in seq_along(rates))
        inside[b, j] = rate_in_region(posteriors[[j]], centre, level)
    }
    coverage = colMeans(inside)
    above = which(coverage >= level)
    below = which(coverage < level)
    if (length(below) == 0)
    {
      warning("calibrate_rate(method = \"coverage\"): the coverage is at least the level at every rate: try larger rates.",
              call. = FALSE)
      rate = max(rates)
    }
    else if (length(above) == 0)
    {
      warning("calibrate_rate(method = \"coverage\"): the coverage is below the level at every rate: try smaller rates.",
              call. = FALSE)
      rate = min(rates)
    }
    else
    {
      # the first rate whose coverage is below the level after one at or above it
      crossings = which(coverage[-1] < level & coverage[-length(rates)] >= level) + 1
      j = if (length(crossings) > 0) crossings[1] else max(2, min(below))
      lower = log(rates[j - 1]); upper = log(rates[j])
      rate = exp(lower + (coverage[j - 1] - level) / (coverage[j - 1] - coverage[j]) * (upper - lower))
    }
    return(list(rate = rate, method = method, coverage = data.frame(rate = rates, coverage = coverage), level = level,
                minimiser = minimiser))
  }
  if (method == "information")
  {
    if (is.null(minimiser))
      minimiser = find_minimiser()
    return(rate_information(prepared, number, minimiser, template, data, step, current_rate, seed))
  }

  # unit information
  if (is.null(observations) || !is.numeric(observations) || length(observations) != 1 || observations < 1)
    stop("calibrate_rate(method = \"unit_information\"): give the number of observations (observations = n).", call. = FALSE)
  priors = rate_prior_numbers(recipe)
  if (length(priors) == 0)
    stop("calibrate_rate(method = \"unit_information\"): the model has no prior factor.", call. = FALSE)
  if (observations <= p)
    stop("calibrate_rate(method = \"unit_information\"): it needs more observations than parameters (n - p > 0).", call. = FALSE)
  log_prior = sapply(draws, function(point) value(prepared, point, priors, seed)) / prior_copies
  # the prior's mode: optimised from the best draw
  objective = function(x) {
    v = value(prepared, rate_unflatten(x, template), priors, seed) / prior_copies
    if (is.finite(v)) -v else 1e300
  }
  start = unlist(draws[[which.max(log_prior)]])
  found = stats::optim(start, objective, method = if (p == 1) "BFGS" else "Nelder-Mead")
  mode_log_prior = max(-found$value, max(log_prior))
  prior_mode = if (-found$value >= max(log_prior)) rate_unflatten(found$par, template) else draws[[which.max(log_prior)]]
  prior_information = mean(mode_log_prior - log_prior)
  if (!(prior_information > 1e-12))
    stop("calibrate_rate(method = \"unit_information\"): the prior is flat (its log density does not change over its draws), ",
         "so it has no information to match; choose another method.", call. = FALSE)
  if (is.null(minimiser))
    minimiser = find_minimiser()
  unit_loss = loss(minimiser) / (observations - p)
  if (!(unit_loss > 0))
    stop("calibrate_rate(method = \"unit_information\"): the loss at its minimiser is not positive, so the rule does not apply.", call. = FALSE)
  list(rate = prior_information / unit_loss, method = method, prior_information = prior_information,
       unit_loss = unit_loss, prior_mode = prior_mode, minimiser = minimiser)
}

# (GB2c) Lyddon, Holmes and Walker's information matching at the minimiser:
# w = tr(J I^-1 J') / tr(J), J the mean Hessian and I the mean outer product of
# the gradients of the observations' losses, by central differences
rate_information = function(prepared, number, minimiser, template, data, step, current_rate, seed)
{
  # the observations' losses at a point: the plate's terms, or the factor at one data row at a time
  terms_at = function(point) {
    point = if (is.null(prepared$expand)) point else prepared$expand(point) # (GB13: a pro factor's diagonal)
    terms = do_evaluate_terms(prepared$recipe, prepared$constants, point, number, seed)
    if (length(terms) > 0)
      return(-terms / current_rate)
    if (is.null(data))
      stop("calibrate_rate(method = \"information\"): the loss is not written as model statements, so give its data, one ",
           "observation per row (data = list(y = y)), to evaluate it at one observation at a time.", call. = FALSE)
    -rate_factor_at_rows(prepared, number, list(point), data, seed, "calibrate_rate(method = \"information\")")[1, ] / current_rate
  }
  x = unlist(minimiser)
  p = length(x)
  h = step * pmax(1, abs(x))
  at = function(shift) rate_unflatten(x + shift, template)
  centre = terms_at(at(rep(0, p)))
  n = length(centre)
  if (n <= p)
    stop("calibrate_rate(method = \"information\"): it needs more observations than parameters.", call. = FALSE)
  # each observation's gradient (n x p), and the Hessian of their sum
  G = matrix(0, n, p)
  plus = vector("list", p); minus = vector("list", p)
  for (k in seq_len(p))
  {
    e = rep(0, p); e[k] = h[k]
    plus[[k]] = terms_at(at(e)); minus[[k]] = terms_at(at(-e))
    G[, k] = (plus[[k]] - minus[[k]]) / (2 * h[k])
  }
  total = sum(centre)
  H = matrix(0, p, p)
  for (k in seq_len(p))
  {
    H[k, k] = (sum(plus[[k]]) - 2 * total + sum(minus[[k]])) / h[k]^2
    for (l in seq_len(k - 1))
    {
      e = rep(0, p); e[k] = h[k]; f = rep(0, p); f[l] = h[l]
      H[k, l] = H[l, k] = (sum(terms_at(at(e + f))) - sum(terms_at(at(e - f))) -
                           sum(terms_at(at(-e + f))) + sum(terms_at(at(-e - f)))) / (4 * h[k] * h[l])
    }
  }
  J = H / n
  I = crossprod(G) / n
  if (!(sum(diag(J)) > 0))
    stop("calibrate_rate(method = \"information\"): the loss's curvature at the minimiser is not positive (is it a minimum?).",
         call. = FALSE)
  inverse = tryCatch(solve(I), error = function(e)
    stop("calibrate_rate(method = \"information\"): the observations' gradients are degenerate (I is singular).", call. = FALSE))
  list(rate = sum(diag(J %*% inverse %*% t(J))) / sum(diag(J)), method = "information", J = J, I = I,
       observations = n, minimiser = minimiser)
}

# (GB2d) whether point lies in the weighted posterior's credible ellipsoid of
# the given level: Mahalanobis distance from the posterior mean (posterior
# covariance) within the level quantile of the particles' own distances
rate_in_region = function(posterior, point, level)
{
  w = exp(posterior$log_weights); w = w / sum(w)
  X = do.call(rbind, lapply(posterior$points, unlist))
  m = colSums(X * w)
  centred = sweep(X, 2, m)
  S = crossprod(centred * sqrt(w))
  inverse = tryCatch(solve(S), error = function(e) MASS_ginv(S))
  d = rowSums((centred %*% inverse) * centred)
  o = order(d)
  threshold = d[o][which(cumsum(w[o]) >= level)[1]]
  x = point - m
  as.numeric(t(x) %*% inverse %*% x) <= threshold
}

# a pseudo-inverse, for a degenerate posterior covariance
MASS_ginv = function(S)
{
  e = eigen(S, symmetric = TRUE)
  keep = e$values > max(e$values) * 1e-12
  e$vectors[, keep, drop = FALSE] %*% (t(e$vectors[, keep, drop = FALSE]) / e$values[keep])
}

# a factor's number (from 1), from its name or number
# (generalised-bayes.md GB-19 S3b2) a factor with covariates (sbi(..., covariates = x)) simulates at them, so data
# given for it (test or training rows, rows to divide into folds or to resample) carries the covariates' rows with
# the responses'
rate_covariates_given = function(recipe, number, data, who, what)
{
  covariates = if (is.list(recipe$factor[[number]])) recipe$factor[[number]]$sbi_covariates else NULL
  if (is.null(data) || is.null(covariates))
    return(invisible(NULL))
  covariates = strsplit(covariates, ";", fixed = TRUE)[[1]]
  missing = setdiff(covariates, names(data))
  if (length(missing) > 0)
    stop(paste(who, ": the factor simulates its data at its covariates (", paste(covariates, collapse = ", "), "), so ", what,
               " gives their rows with the responses' (", what, " = list(..., ", missing[1], " = ...)); missing: ",
               paste(missing, collapse = ", "), ".", sep = ""), call. = FALSE)
  invisible(NULL)
}

# who: the function the user called, for the messages
rate_factor_number = function(recipe, factor, what, who = "calibrate_rate")
{
  names = recipe$factor_names
  if (is.numeric(factor))
  {
    if (length(factor) != 1 || factor < 1 || factor > length(recipe$factor))
      stop(paste(who, ": ", what, " is a factor's number, from 1 to ", length(recipe$factor), ".", sep = ""), call. = FALSE)
    return(as.integer(factor))
  }
  if (is.null(names))
    stop(paste(who, ": this recipe has no factor names (compile it again with this version of ilike), ",
               "so give the ", what, " by its number.", sep = ""), call. = FALSE)
  number = match(factor, names)
  if (is.na(number))
    stop(paste(who, ": no factor called ", factor, " (the factors are ",
               paste(names[names != ""], collapse = ", "), ").", sep = ""), call. = FALSE)
  number
}

# the prior factors' numbers (from 1)
rate_prior_numbers = function(recipe)
{
  which(sapply(recipe$factor, function(f) is.list(f) && any(grepl("prior", names(f)))))
}

# draws from the prior, by importance sampling with the prior as proposal: a
# list of points (named lists)
rate_prior_draws = function(recipe, n, seed, constants, held_values = list())
{
  recipe$held_values = held_values # (joined to each draw, for a prior or factors that read them)
  recipe$algorithms = list() # (the prior's draws, whatever the recipe's sections)
  folder = tempfile("ilike_rate_")
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  suppressMessages(utils::capture.output(
    IS(recipe, results_path = dirname(folder), results_name = basename(folder), number_of_importance_points = n,
       constants = constants, seed = seed, progress = FALSE)))
  output = load_smc_output(folder)
  output = output[output$Iteration == max(output$Iteration), ]
  lapply(split(output, output$Particle), function(particle) {
    point = lapply(split(particle, factor(particle$ParameterName, levels = unique(particle$ParameterName))),
                   function(v) v$Value[order(v$Dimension)])
    point
  })
}

# (GB13) a pro(…) factor's copies (number), its copied variables and its rate; with number NULL, the recipe's pro
# factor if it has one; NULL if not a pro factor
rate_pro_info = function(recipe, number)
{
  numbers = if (is.null(number)) seq_along(recipe$factor) else number
  for (k in numbers)
  {
    f = recipe$factor[[k]]
    if (is.list(f) && !is.null(f$pro_copies))
      return(list(copies = as.integer(f$pro_copies), variables = as.character(unlist(f$pro_variables)), rate = as.numeric(f$pro_rate)))
  }
  NULL
}

# (GB13) one copy (the first) of a point whose copied variables hold one row per copy (stored by columns)
rate_pro_first_copy = function(point, pro)
{
  for (v in intersect(pro$variables, names(point)))
  {
    values = as.numeric(point[[v]])
    d = length(values) / pro$copies
    point[[v]] = values[seq(1, by = pro$copies, length.out = d)]
  }
  point
}

# (GB13) the point with every copy equal to the one copy given (one row per copy)
rate_pro_diagonal = function(point, pro)
{
  for (v in intersect(pro$variables, names(point)))
  {
    one = as.numeric(point[[v]])
    point[[v]] = if (length(one) == 1) rep(one, pro$copies) else matrix(rep(one, each = pro$copies), nrow = pro$copies)
  }
  point
}

# a point from a vector, in the shape of a template point
rate_unflatten = function(x, template)
{
  out = template
  at = 0
  for (name in names(template))
  {
    k = length(template[[name]])
    out[[name]] = unname(x[at + seq_len(k)])
    at = at + k
  }
  out
}

#' Tune the learning rate of a generalised posterior by its predictions.
#'
#' For each candidate learning rate \eqn{w}, the posterior \eqn{\pi_w(\theta) \propto \pi(\theta) \exp\{-w L(\theta)\}}
#' is found on training data, and its posterior predictive, the mixture \eqn{\sum_k W_k P_{\theta_k}} of the model
#' over the weighted particles, is scored on held-out test data; the best rate has the smallest score. One run of
#' SMC finds every posterior: the algorithm section \code{algorithm} anneals the loss factor alone
#' (\code{sequence = annealing(power, …, factors = [g])}), and its schedule is replaced by \eqn{0} and the rates, so
#' that each rate is one of its targets. The SMC's own settings (moves, particles, adaptive targets) are used.
#'
#' The score is \code{"factor"}, the loss factor's own scoring rule (a factor \code{sbi(energy_score(…) |
#' kernel_score(…) | mmd(…), …)}): the sum over the test observations of the score of the predictive, from
#' \code{points} simulations at each particle pooled with the particles' weights (for \code{mmd}, \eqn{n} times the
#' squared MMD between the predictive and the test observations); or \code{"log"}, for a loss that is minus a log
#' likelihood (a likelihood with \code{rate = w}, or the log score): minus the log predictive density of the test
#' observations, \eqn{-\sum_i \log \sum_k W_k p(y_i \mid \theta_k)}, with \eqn{\log p(y_i \mid \theta)} the loss
#' factor's value at one test observation divided by \code{current_rate} (so the factor's data must not have sizes
#' compiled into the model: a function reading the data's length, not a loop to a constant; a likelihood written as statements must loop over its data's size, \code{for (i in 1:length(y))}, which is read at run time). For a \code{pro(…)} factor the predictive of each particle is the mixture over its copies, so \code{score = "factor"} with a \code{pro} scoring rule tunes the rate of a predictively oriented posterior. Each score is a Monte Carlo estimate: compare rates by more than its error (\code{repeats > 1} runs the
#' whole tuning again with other seeds and reports the scores' standard deviation).
#'
#' @param recipe A compiled ilike recipe (in the ilike language), or the name of an ilike file.
#' @param factor The loss factor: its name in the model or its number (from 1).
#' @param rates The candidate learning rates (positive).
#' @param test The test data: a named list with the data variables (one observation per row; vectors are columns).
#'   Not given with \code{folds}.
#' @param algorithm The name of an SMC section annealing the loss factor alone.
#' @param train (optional) The training data, in the same form (default: the model's data).
#' @param score (optional) \code{"factor"} (default) or \code{"log"}.
#' @param points (optional) The simulations per particle for \code{score = "factor"} (default 100).
#' @param current_rate (optional) The rate the loss factor was compiled with (default 1; for a \code{pro(…)} factor, read from the recipe).
#' @param repeats (optional) The number of runs (default 1).
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param seed (optional) The seed of the random numbers (default 1).
#' @param folds (optional) K: K-fold cross-validation. The rows of \code{data} are divided into K folds (at random, unless \code{split} says otherwise);
#'   each fold is the test data of a run on the other folds, and each rate's score is the sum over the folds (the
#'   predictive score of every observation, each predicted by a posterior that did not see it). With it, give
#'   \code{data}, not \code{test} or \code{train}. The result also has \code{folds} (each fold's table) and
#'   \code{assignment} (each row's fold). \code{split} chooses how the rows are divided.
#' @param data (with \code{folds}) The data to divide: a named list of the data variables, one observation per row.
#' @param split (with \code{folds}) How the rows are divided: \code{"random"} (default; for exchangeable data);
#'   \code{"contiguous"}, K blocks of consecutive rows in their order, each scored by a posterior fitted to the other
#'   blocks (blocked cross-validation, for data whose dependence is short-ranged); or \code{"forward"}, the same
#'   blocks, each from the second on scored by a posterior fitted to the blocks before it only (forecasting the
#'   next block from the past, for time series), so that \code{folds} has K - 1 tables, for blocks 2 to K. The
#'   test rows are scored as the model scores them alone, given the parameters: for a time series, write the past a
#'   row depends on into the row (lagged values as data, e.g. \code{data = list(y = y[-1], x = y[-n])}).
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A list: \code{scores}, a data frame with a row per rate (\code{rate}, \code{score}, its standard deviation
#' \code{score_sd} over the repeats, \code{khat}, the Pareto shape of the weights of the first run's particles at that
#' rate (each rate's posterior is the run's particles reweighted to it, before that rate's moves; above 0.7 that
#' reweighting is unreliable: add rates in between, or more particles), and each parameter's posterior mean and standard deviation, \code{mean_theta},
#' \code{sd_theta}, … for the first run); \code{rate}, the rate with the smallest mean score; and \code{posteriors},
#' for each rate, the first run's particles (\code{points}, a list of named lists) and their normalised
#' \code{log_weights}.
#' @export
tune_rate = function(recipe,
                     factor,
                     rates,
                     test = NULL,
                     algorithm,
                     train = NULL,
                     score = c("factor", "log"),
                     points = 100,
                     current_rate = 1,
                     repeats = 1,
                     constants = list(),
                     seed = 1,
                     folds = NULL,
                     data = NULL,
                     split = c("random", "contiguous", "forward"),
                     model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  score = match.arg(score)
  if (is.null(folds) && !missing(split))
    stop("tune_rate: split chooses how folds = K divides the data; give folds as well.", call. = FALSE)
  split = match.arg(split)
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  if (!is.numeric(rates) || length(rates) < 1 || any(!(rates > 0)))
    stop("tune_rate: rates are positive numbers.", call. = FALSE)
  # (GB14) K-fold cross-validation: each fold of data's rows is the test data of a posterior fitted to the others,
  # and a rate's score is the sum of its folds' scores
  if (!is.null(folds))
  {
    if (!is.null(test) || !is.null(train))
      stop("tune_rate: with folds = K, give the data to divide (data = list(y = ...)), not test or train.", call. = FALSE)
    if (!is.list(data) || is.null(names(data)) || any(names(data) == ""))
      stop("tune_rate: with folds = K, data is a named list of the data's variables, one observation per row.", call. = FALSE)
    n = NROW(data[[1]])
    if (any(sapply(data, NROW) != n))
      stop("tune_rate: the variables of data have different numbers of rows.", call. = FALSE)
    rate_covariates_given(recipe, rate_factor_number(recipe, factor, "factor", "tune_rate"), data, "tune_rate", "data")
    if (!is.numeric(folds) || (length(folds) != 1) || (folds < 2) || (folds > n) || (folds != round(folds)))
      stop(paste("tune_rate: folds is a whole number from 2 to the number of observations (", n, ").", sep = ""), call. = FALSE)
    assignment = rate_fold_assignment(n, folds, split, seed)
    rows_of = function(v, rows) if (is.matrix(v)) v[rows, , drop = FALSE] else v[rows]
    # forward: block k is predicted from blocks 1 to k - 1 only, so the first block is never a test
    tested = if (split == "forward") seq_len(folds)[-1] else seq_len(folds)
    per_fold = vector("list", length(tested))
    for (j in seq_along(tested))
    {
      k = tested[j]
      held = which(assignment == k)
      fitted = if (split == "forward") which(assignment < k) else which(assignment != k)
      per_fold[[j]] = tune_rate(recipe, factor, rates, test = lapply(data, rows_of, held), algorithm = algorithm,
                                train = lapply(data, rows_of, fitted), score = score, points = points, current_rate = current_rate,
                                repeats = repeats, constants = constants, seed = seed + 1000 * k)$scores
    }
    total = Reduce(`+`, lapply(per_fold, function(t) t$score))
    spread = if (repeats > 1) sqrt(Reduce(`+`, lapply(per_fold, function(t) t$score_sd^2))) else NA_real_
    table = data.frame(rate = per_fold[[1]]$rate, score = total, score_sd = spread)
    return(list(scores = table, rate = table$rate[which.min(table$score)], folds = per_fold, assignment = assignment))
  }
  if (!is.list(test) || is.null(names(test)) || any(names(test) == ""))
    stop("tune_rate: test is a named list of the test data's variables (e.g. test = list(y = c(...))).", call. = FALSE)
  rates = sort(unique(rates))
  number = rate_factor_number(recipe, factor, "factor", "tune_rate")
  rate_covariates_given(recipe, number, test, "tune_rate", "test")
  rate_covariates_given(recipe, number, train, "tune_rate", "train")
  # (GB13) a pro(…) factor's own rate is the recipe's (its default, copies, is not 1)
  pro = rate_pro_info(recipe, number)
  if (!is.null(pro))
    current_rate = pro$rate
  path = rate_path_recipe(recipe, algorithm, number, rates, current_rate, "tune_rate")
  recipe = path$recipe
  if (!is.null(train))
    recipe$data_override = train
  run_one = function(run_seed) rate_path_run(recipe, algorithm, path, rates, constants, run_seed, "tune_rate")
  prepared = prepare_recipe(recipe, algorithm, constants)
  score_one = function(posterior, run_seed)
  {
    if (score == "factor")
      return(do_predictive_score(prepared$recipe, prepared$constants, unname(posterior$points),
                                 posterior$log_weights, number, points, test, run_seed))
    values = rate_factor_at_rows(prepared, number, posterior$points, test, run_seed, "tune_rate: score = \"log\"") / current_rate
    total = 0
    for (i in seq_len(ncol(values)))
    {
      a = posterior$log_weights + values[, i]
      total = total - (max(a) + log(sum(exp(a - max(a)))))
    }
    total
  }
  scores = matrix(NA, length(rates), repeats)
  first = NULL
  for (r in seq_len(repeats))
  {
    posteriors = run_one(seed + 1000 * (r - 1))
    if (r == 1)
      first = posteriors
    for (j in seq_along(rates))
      scores[j, r] = score_one(posteriors[[j]], seed + 1000 * (r - 1) + j)
  }
  table = data.frame(rate = rates, score = rowMeans(scores),
                     score_sd = if (repeats > 1) apply(scores, 1, stats::sd) else NA_real_,
                     khat = vapply(first, function(p) if (is.null(p$khat)) NA_real_ else p$khat, numeric(1)))
  for (j in seq_along(rates))
  {
    w = exp(first[[j]]$log_weights)
    values = do.call(rbind, lapply(first[[j]]$points, unlist))
    m = colSums(values * w)
    s = sqrt(colSums(sweep(values, 2, m)^2 * w))
    for (k in seq_along(m))
    {
      table[j, paste("mean", names(m)[k], sep = "_")] = m[k]
      table[j, paste("sd", names(m)[k], sep = "_")] = s[k]
    }
  }
  list(scores = table, rate = rates[which.min(table$score)], posteriors = first)
}

# (GB20 stage 1; from tune_rate's log score, GB12) a factor's value at each point (the result's rows) with one row of
# data at a time (its columns): data_override holds that row. A likelihood written as statements follows the row only
# if its loop runs over the data's size (length(y)), read at run time; a loop to a number or a constant fails here.
# Shared by tune_rate (score = "log"), calibrate_rate (method = "information") and leave_out.
rate_factor_at_rows = function(prepared, number, points, data, seed, who)
{
  n = NROW(data[[1]])
  out = matrix(0, length(points), n)
  for (i in seq_len(n))
  {
    one = prepared$recipe
    one$data_override = lapply(data, function(v) if (is.matrix(v)) v[i, , drop = FALSE] else v[i])
    out[, i] = tryCatch(vapply(points, function(p) do_evaluate_log(one, prepared$constants, list(), p, number, "", seed),
                               numeric(1)),
                        error = function(e) {
                          if (grepl("outside the variable|same size", conditionMessage(e)))
                            stop(paste(who, " evaluates the factor at one observation at a time, so a ",
                                       "likelihood written as statements must loop over the data's size, for (i in 1:length(y)), ",
                                       "not over a number or a constant, and its size must not be fixed elsewhere in the model (",
                                       conditionMessage(e), ")", sep = ""), call. = FALSE)
                          stop(e)
                        })
  }
  out
}

# (GB14, GB20 stage 1) each of n rows' fold, from 1 to folds: random, folds of (nearly) equal size in a random order
# (R's generator, seeded here; the caller's state is put back); contiguous and forward, K blocks of consecutive rows,
# of sizes differing by at most one, in the rows' order. Shared by tune_rate and leave_out.
rate_fold_assignment = function(n, folds, split, seed)
{
  if (split != "random")
    return(ceiling(seq_len(n) * folds / n))
  saved = if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (!is.null(saved)) assign(".Random.seed", saved, envir = globalenv()), add = TRUE)
  set.seed(seed)
  sample(rep(seq_len(folds), length.out = n))
}

# (GB2b, GB2d) the SMC section `algorithm`, which anneals the loss factor
# `number` alone, with its schedule replaced by 0 and rates / current_rate,
# so that each rate is one of its targets
rate_path_recipe = function(recipe, algorithm, number, rates, current_rate, who)
{
  section = recipe$algorithms[[algorithm]]
  if (is.null(algorithm) || is.null(section))
    stop(paste(who, ": no algorithm section called ", algorithm, ".", sep = ""), call. = FALSE)
  at = which(sapply(section$method, function(m) is.list(m) && !is.null(m$smc_sequence) &&
                                                  identical(m$smc_sequence$type, "annealing")))
  if (length(at) != 1)
    stop(paste(who, ": the section anneals the loss factor: sequence = annealing(power, [0, 1], factors = [g]).", sep = ""),
         call. = FALSE)
  sequence = section$method[[at]]$smc_sequence
  annealed = sequence$parameters$factors
  if (is.null(annealed) || !identical(as.integer(annealed), as.integer(number)))
    stop(paste(who, ": the section's annealing must raise the loss factor alone to the power: factors = [",
               if (!is.null(recipe$factor_names)) recipe$factor_names[number] else number, "].", sep = ""), call. = FALSE)
  powers = rates / current_rate
  recipe$algorithms[[algorithm]]$method[[at]]$smc_sequence$parameters[[1]] = c(0, powers)
  list(recipe = recipe, variable = sequence$variables, powers = powers)
}

# one SMC run through the rates: for each rate, its weighted particles
# (points, a list of named lists, and normalised log_weights)
rate_path_run = function(recipe, algorithm, path, rates, constants, run_seed, who)
{
  folder = tempfile("ilike_rates_")
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  suppressMessages(utils::capture.output(
    SMC_with_MCMC(recipe, algorithm = algorithm, results_path = dirname(folder), results_name = basename(folder),
                  constants = constants, seed = run_seed, progress = FALSE)))
  output = load_smc_output(folder)
  power = as.numeric(sub(paste("^.*", path$variable, "=([^;]*);.*$", sep = ""), "\\1", output$TargetParameters))
  lapply(seq_along(path$powers), function(j) {
    targets = unique(output$Target[abs(power - path$powers[j]) <= 1e-9 * max(1, path$powers[j])])
    if (length(targets) == 0)
      stop(paste(who, ": the SMC did not reach the rate ", rates[j], ".", sep = ""), call. = FALSE)
    rows = output[output$Target == max(targets), ]
    # (each particle's final state, with its weight: the last stored
    # iteration of its move)
    rows = rows[rows$Iteration == max(rows$Iteration), ]
    particles = split(rows, rows$Particle)
    log_weights = sapply(particles, function(p) p$LogWeight[1])
    log_weights = log_weights - max(log_weights)
    log_weights = log_weights - log(sum(exp(log_weights)))
    # (GB20-4) the k-hat of this target's weights, as the output records it (of the raw weights when smoothed)
    khat = if ("ParetoK" %in% names(rows)) as.numeric(rows$ParetoK[1]) else NA_real_
    list(points = lapply(particles, rate_point), log_weights = unname(log_weights), khat = khat)
  })
}

# a particle's point (a named list), from its rows of an SMC output
rate_point = function(particle)
{
  lapply(split(particle, factor(particle$ParameterName, levels = unique(particle$ParameterName))),
         function(v) v$Value[order(v$Dimension)])
}
