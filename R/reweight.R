# Reusing a weighted sample for a nearby posterior by importance weighting, with k-hat saying where that can be
# trusted (dev/algorithms/generalised-bayes.md GB-20). An R layer over the shared pieces: a factor's value at a point
# (do_evaluate_log, do_evaluate_terms), its value one data row at a time (rate_factor_at_rows, shared with tune_rate),
# the folds of tune_rate (rate_fold_assignment), and the Pareto fits of the SMC samplers (do_weighted_pareto_k_hat,
# do_pareto_smooth_log_weights).

#' Reuse a posterior sample for a nearby posterior, and say whether that can be trusted
#'
#' A sample of a posterior \eqn{\pi_0} (from \code{\link{MCMC}}, \code{\link{IS}} or an SMC) can stand for a nearby
#' posterior \eqn{\pi_1} without a new run: each point's weight is multiplied by \eqn{\pi_1(\theta) / \pi_0(\theta)},
#' known up to a constant from the model's factors. This answers, from one run, how the posterior changes when a
#' factor's learning rate changes, when the prior is raised to a power (a check of how much the conclusions depend on
#' the prior), or when observations are added. The reweighting is reliable only when \eqn{\pi_1} is close enough to
#' \eqn{\pi_0}; for each case the result gives the Pareto shape \eqn{\hat k} of the weights (Vehtari et al., Pareto
#' smoothed importance sampling) and their effective sample size. A case is marked unreliable, and its posterior
#' should be found by a new run instead, when \eqn{\hat k} is above \eqn{\min(0.7, 1 - 1/\log_{10} S)}, with
#' \eqn{S} the number of distinct points (the weights' tail is too heavy), or when the effective sample size is below
#' \code{min_ess}. The second catches weights that are bounded but concentrated on a few points, as when a likelihood
#' is raised to a much larger power: their \eqn{\hat k} is small, but few points carry the estimate.
#'
#' The cases (\code{change}):
#' \describe{
#' \item{\code{list(rate = c(...))}, with \code{factor}}{The factor's learning rate becomes each of the rates: the
#' factor's log value, which carries its current rate \eqn{w_0}, is multiplied by \eqn{w / w_0}. For a likelihood with
#' \code{rate y = w}, a \code{pro(...)} factor or a loss.}
#' \item{\code{list(prior_power = c(...))}}{The prior is raised to each power \eqn{\alpha}.}
#' \item{\code{list(add = list(y = ...))}, with \code{factor}}{The observations given (named as the factor's data) are
#' added: the factor is evaluated on them alone and added. A likelihood written as statements must loop over its
#' data's size, \code{for (i in 1:length(y))}.}
#' \item{a function}{Of a point (a named list), returning \eqn{\log \pi_1(\theta) - \log \pi_0(\theta)} up to a
#' constant.}
#' }
#' The sample's own weights are kept (an SMC's final generation, or an importance sampler's points), and \eqn{\hat k}
#' is fitted to the change's weights weighted by them; a Markov chain's repeated points are counted once, with their
#' multiplicity as weight. With \code{smoothing = "pareto"} the new weights are Pareto smoothed before the estimates,
#' and \eqn{\hat k} is still that of the raw weights; in tests it changed the estimates little, and it cannot make an
#' unreliable case reliable.
#'
#' @param sample The sample: the folder of an MCMC, IS or SMC run's output (for an MCMC run, a folder written by
#'   a version that records the run's burn-in, from December 2026; for an older one, its loaded output), or its
#'   output as loaded by
#'   \code{\link{load_mcmc_output}} or \code{\link{load_smc_output}} (in the long format). For an SMC, the points of its
#'   last target.
#' @param recipe The compiled ilike recipe the sample was drawn from, or the name of its ilike file.
#' @param change The change, as above.
#' @param factor (with \code{rate} and \code{add}) The factor: its name in the model or its number (from 1).
#' @param smoothing (optional) \code{"none"} (default) or \code{"pareto"}.
#' @param current_rate (optional, with \code{rate}) The factor's current rate (default: as compiled, for a factor
#'   with a rate; otherwise 1).
#' @param min_ess (optional) The smallest effective sample size of the new weights for a reliable case (default 100).
#' @param burn_in (optional) For a Markov chain, the number of stored iterations to drop from each chain (default 0).
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param seed (optional) The seed of the random numbers, for a scoring rule computed by simulation (default 1). A factor that is an estimate of a
#'   likelihood (a filter, ABC, a synthetic likelihood, a variable integrated out by simulation) is refused, except with \code{prior_power}.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A list: \code{cases}, a data frame with a row per case (\code{case}, \code{khat}, \code{ess}, the effective
#'   sample size of the new weights, \code{reliable}, and each parameter's weighted mean and standard deviation,
#'   \code{mean_theta}, \code{sd_theta}, ...); \code{log_weights}, a matrix with a column per case of the new
#'   normalised log weights (smoothed, with \code{smoothing = "pareto"}); and \code{points}, the sample's points.
#' @export
reweight = function(sample,
                    recipe,
                    change,
                    factor = NULL,
                    smoothing = c("none", "pareto"),
                    current_rate = NULL,
                    min_ess = 100,
                    burn_in = 0,
                    constants = list(),
                    seed = 1,
                    model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  smoothing = match.arg(smoothing)
  who = "reweight"
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  drawn = reweight_points(sample, burn_in, who)
  prepared = reweight_prepare(recipe, constants)
  value_at = function(r, index) vapply(drawn$points, function(p) do_evaluate_log(r, prepared$constants, list(), p, index,
                                                                                 "", seed), numeric(1))
  if (is.function(change))
  {
    d = vapply(drawn$points, function(p) { v = change(p)
      if (!is.numeric(v) || length(v) != 1) stop("reweight: the function of change returns one number at each point.", call. = FALSE)
      v }, numeric(1))
    deltas = matrix(d, ncol = 1)
    labels = "function"
  }
  else
  {
    if (!is.list(change) || length(change) != 1 || !(names(change) %in% c("rate", "prior_power", "add")))
      stop("reweight: change is list(rate = ...), list(prior_power = ...), list(add = list(y = ...)) or a function of a point.",
           call. = FALSE)
    kind = names(change)
    if (kind == "prior_power")
    {
      alpha = change$prior_power
      if (!is.numeric(alpha) || length(alpha) < 1 || any(!is.finite(alpha)))
        stop("reweight: prior_power is a vector of numbers.", call. = FALSE)
      priors = rate_prior_numbers(recipe)
      if (length(priors) == 0)
        stop("reweight: the model has no prior factor.", call. = FALSE)
      prior = value_at(prepared$recipe, priors)
      deltas = sapply(alpha, function(a) (a - 1) * prior)
      labels = paste("prior_power", alpha, sep = " = ")
    }
    else
    {
      if (is.null(factor))
        stop(paste("reweight: change = list(", kind, " = ...) needs the factor (factor = \"name\").", sep = ""), call. = FALSE)
      number = rate_factor_number(recipe, factor, "factor", "reweight")
      reweight_refuse_estimate(recipe, number, "reweight")
      if (kind == "rate")
      {
        rates = change$rate
        if (!is.numeric(rates) || length(rates) < 1 || any(!(rates > 0)) || any(!is.finite(rates)))
          stop("reweight: rates are positive numbers.", call. = FALSE)
        w0 = reweight_current_rate(recipe, number, current_rate)
        g = value_at(prepared$recipe, number)
        deltas = sapply(rates, function(w) (w / w0 - 1) * g)
        labels = paste("rate", rates, sep = " = ")
      }
      else
      {
        add = change$add
        if (!is.list(add) || is.null(names(add)) || any(names(add) == ""))
          stop("reweight: add is a named list of the new observations (add = list(y = c(...))).", call. = FALSE)
        one = prepared$recipe
        one$data_override = add
        d = tryCatch(value_at(one, number), error = function(e) {
          if (grepl("outside the variable|same size", conditionMessage(e)))
            stop(paste("reweight: change = list(add = ...) evaluates the factor on the new observations alone, so a likelihood ",
                       "written as statements must loop over the data's size, for (i in 1:length(y)), not over a number or a ",
                       "constant (", conditionMessage(e), ")", sep = ""), call. = FALSE)
          stop(e)
        })
        deltas = matrix(d, ncol = 1)
        labels = "add"
      }
    }
  }
  deltas = matrix(deltas, nrow = length(drawn$points))
  core = reweight_core(drawn, deltas, smoothing, min_ess)
  cases = data.frame(case = labels, khat = core$khat, ess = core$ess, reliable = core$reliable, stringsAsFactors = FALSE)
  values = do.call(rbind, lapply(drawn$points, unlist))
  for (j in seq_along(labels))
  {
    w = exp(core$log_weights[, j])
    m = colSums(values * w)
    s = sqrt(colSums(sweep(values, 2, m)^2 * w))
    for (k in seq_along(m))
    {
      cases[j, paste("mean", names(m)[k], sep = "_")] = m[k]
      cases[j, paste("sd", names(m)[k], sep = "_")] = s[k]
    }
  }
  colnames(core$log_weights) = labels
  list(cases = cases, log_weights = core$log_weights, points = drawn$points)
}

#' Leave-one-out and K-fold predictive accuracy from one posterior sample
#'
#' How well the model predicts observations it has not seen, without refitting it: for each observation \eqn{i}, the
#' sample of the posterior given all the data is reweighted to the posterior without \eqn{i} (each point's weight
#' divided by its likelihood of \eqn{y_i}), and the result is the log predictive density
#' \eqn{\log \sum_s W^{(-i)}_s p(y_i \mid \theta_s)}. Their sum, \code{elpd}, compares models, or learning rates; it is
#' minus \code{\link{tune_rate}}'s log score on the same split. With \code{folds = K} a fold of rows is left out at a
#' time, and a fold's value is the sum of its rows' log predictive densities (each given the posterior without the
#' fold), as in \code{tune_rate}.
#'
#' Each row or fold has the Pareto shape \eqn{\hat k} of its weights and their effective sample size, as in
#' \code{\link{reweight}}: with \eqn{\hat k} above \eqn{\min(0.7, 1 - 1/\log_{10} S)}, or the effective sample
#' size below \code{min_ess}, the reweighting is unreliable, and that observation's value should come from a run
#' without it. A large \eqn{\hat k} also says that the posterior depends strongly on that observation (an outlier,
#' or a point of high leverage). For a likelihood with a learning rate \eqn{w} (\code{rate y = w}), the posterior
#' without \eqn{i} drops the term \eqn{w \log p(y_i \mid \theta)}, and the predictive density is the model's,
#' \eqn{p(y_i \mid \theta)}. For a \code{pro(...)} factor, \eqn{p(y_i \mid \theta)} is the mixture over the copies.
#'
#' @param sample The sample: the folder of an MCMC, IS or SMC run's output, or its loaded output, as for
#'   \code{\link{reweight}}.
#' @param recipe The compiled ilike recipe the sample was drawn from, or the name of its ilike file.
#' @param factor The likelihood factor: its name in the model or its number (from 1).
#' @param data (optional) The observations, a named list of the factor's data variables, one observation per row.
#'   Needed for a factor not written as model statements (a function, say), which is then evaluated at one row at a
#'   time; a likelihood written as statements, or a \code{pro(...)} factor of one, is split into its terms without it.
#' @param folds (optional) K: leave out a fold of rows at a time instead of one row.
#' @param split (optional, with \code{folds}) \code{"random"} (default) or \code{"contiguous"} (K blocks of
#'   consecutive rows), as in \code{tune_rate}. Forecasting each block from the past alone (\code{"forward"}) needs a
#'   posterior that has not seen the future: use \code{tune_rate(..., split = "forward")}.
#' @param smoothing (optional) \code{"none"} (default) or \code{"pareto"}.
#' @param current_rate (optional) The factor's rate (default: as compiled, for a factor with a rate; otherwise 1).
#' @param min_ess (optional) The smallest effective sample size of a reliable reweighting (default 100).
#' @param burn_in (optional) For a Markov chain, the number of stored iterations to drop from each chain (default 0).
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param seed (optional) The seed of the folds and of a scoring rule computed by simulation (default 1). A factor that is an estimate of a
#'   likelihood is refused.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A list: \code{pointwise}, a data frame with a row per observation (or fold): \code{row} (or \code{fold}),
#'   \code{elpd}, \code{khat}, \code{ess} and \code{reliable}; \code{elpd}, their sum; \code{unreliable}, the rows (or
#'   folds) whose reweighting is unreliable; and, with \code{folds}, \code{assignment} (each row's fold).
#' @export
leave_out = function(sample,
                     recipe,
                     factor,
                     data = NULL,
                     folds = NULL,
                     split = c("random", "contiguous", "forward"),
                     smoothing = c("none", "pareto"),
                     current_rate = NULL,
                     min_ess = 100,
                     burn_in = 0,
                     constants = list(),
                     seed = 1,
                     model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  smoothing = match.arg(smoothing)
  if (is.null(folds) && !missing(split))
    stop("leave_out: split chooses how folds = K divides the data; give folds as well.", call. = FALSE)
  split = match.arg(split)
  if (split == "forward")
    stop(paste("leave_out: split = \"forward\" predicts each block from the past alone, but the sample's posterior has seen ",
               "the whole data. Use tune_rate(..., folds = K, split = \"forward\"), which fits a posterior to each past.", sep = ""),
         call. = FALSE)
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  number = rate_factor_number(recipe, factor, "factor", "leave_out")
  reweight_refuse_estimate(recipe, number, "leave_out")
  drawn = reweight_points(sample, burn_in, "leave_out")
  prepared = reweight_prepare(recipe, constants)
  w0 = reweight_current_rate(recipe, number, current_rate)
  # each point's term of each observation in the posterior (S x n), carrying the factor's rate
  if (is.null(data))
  {
    terms = lapply(drawn$points, function(p) do_evaluate_terms(prepared$recipe, prepared$constants, p, number, seed))
    if (length(terms[[1]]) == 0)
      stop(paste("leave_out: the factor is not written as model statements, so give its observations, one per row ",
                 "(data = list(y = y)), to evaluate it at one observation at a time.", sep = ""), call. = FALSE)
    terms = do.call(rbind, terms)
  }
  else
  {
    if (!is.list(data) || is.null(names(data)) || any(names(data) == ""))
      stop("leave_out: data is a named list of the factor's data variables, one observation per row.", call. = FALSE)
    if (any(sapply(data, NROW) != NROW(data[[1]])))
      stop("leave_out: the variables of data have different numbers of rows.", call. = FALSE)
    terms = rate_factor_at_rows(prepared, number, drawn$points, data, seed, "leave_out")
  }
  terms = matrix(terms, nrow = length(drawn$points))
  n = ncol(terms)
  log_density = terms / w0
  if (is.null(folds))
  {
    groups = as.list(seq_len(n))
    assignment = NULL
  }
  else
  {
    if (!is.numeric(folds) || (length(folds) != 1) || (folds < 2) || (folds > n) || (folds != round(folds)))
      stop(paste("leave_out: folds is a whole number from 2 to the number of observations (", n, ").", sep = ""), call. = FALSE)
    assignment = rate_fold_assignment(n, folds, split, seed)
    groups = lapply(seq_len(folds), function(k) which(assignment == k))
  }
  deltas = sapply(groups, function(rows) -rowSums(terms[, rows, drop = FALSE]))
  deltas = matrix(deltas, nrow = length(drawn$points))
  core = reweight_core(drawn, deltas, smoothing, min_ess)
  elpd = vapply(seq_along(groups), function(j) sum(vapply(groups[[j]], function(i) {
    a = core$log_weights[, j] + log_density[, i]
    max(a) + log(sum(exp(a - max(a))))
  }, numeric(1))), numeric(1))
  pointwise = data.frame(seq_along(groups), elpd, core$khat, core$ess, core$reliable)
  names(pointwise) = c(if (is.null(folds)) "row" else "fold", "elpd", "khat", "ess", "reliable")
  out = list(pointwise = pointwise, elpd = sum(elpd), unreliable = which(!core$reliable))
  if (!is.null(folds))
    out$assignment = assignment
  out
}

# (GB20) a sample's points (named lists) and normalised log weights: an SMC's or importance sampler's points at its
# last target, with their weights (as tune_rate reads a target), or a Markov chain's points after the burn-in, equally
# weighted
reweight_points = function(sample, burn_in, who)
{
  if (is.character(sample))
  {
    if (length(sample) != 1 || !dir.exists(sample))
      stop(paste(who, ": sample is the folder of a run's output, or its loaded output.", sep = ""), call. = FALSE)
    sample = if (reweight_is_mcmc_folder(sample)) load_mcmc_output(sample) else load_smc_output(sample)
  }
  if (!is.data.frame(sample) || !all(c("ParameterName", "Dimension", "Value") %in% names(sample)))
    stop(paste(who, ": sample is a run's output in the long format (as load_mcmc_output or load_smc_output give it, ",
               "without wide = TRUE), or the folder of the output.", sep = ""), call. = FALSE)
  if ("Sign" %in% names(sample))
    stop(paste(who, ": the sample has signed weights (a factor estimate could be negative), which cannot be reweighted here.",
               sep = ""), call. = FALSE)
  if (all(c("Target", "LogWeight", "Particle", "Iteration") %in% names(sample)))
  {
    rows = sample[sample$Target == max(sample$Target), , drop = FALSE]
    rows = rows[rows$Iteration == max(rows$Iteration), , drop = FALSE]
    particles = split(rows, rows$Particle)
    log_weights = vapply(particles, function(p) p$LogWeight[1], numeric(1))
  }
  else if (all(c("Chain", "Iteration") %in% names(sample)))
  {
    rows = sample[sample$Iteration > burn_in, , drop = FALSE]
    if (nrow(rows) == 0)
      stop(paste(who, ": no points after the burn-in.", sep = ""), call. = FALSE)
    particles = split(rows, list(rows$Chain, rows$Iteration), drop = TRUE)
    log_weights = rep(0, length(particles))
  }
  else
    stop(paste(who, ": the sample is neither a Markov chain (columns Chain and Iteration) nor weighted points (columns ",
               "Target, Particle and LogWeight).", sep = ""), call. = FALSE)
  if (!any(is.finite(log_weights)))
    stop(paste(who, ": every point of the sample has weight zero.", sep = ""), call. = FALSE)
  log_weights = log_weights - max(log_weights)
  log_weights = log_weights - log(sum(exp(log_weights)))
  list(points = unname(lapply(particles, rate_point)), log_weights = unname(log_weights))
}

# (GB20) whether a folder holds an MCMC run's output: MCMC records its burn-in and thinning in the file (C420)
reweight_is_mcmc_folder = function(folder)
{
  path = padded_output_file(folder)
  if (path == "")
    return(FALSE)
  h5f = hdf5r::H5File$new(path, mode = "r")
  on.exit(try(h5f$close_all(), silent = TRUE), add = TRUE)
  "mcmc_burn_in" %in% hdf5r::h5attr_names(h5f)
}

# (GB20) the recipe prepared for evaluations (its algorithm sections' settings are not an evaluation's)
reweight_prepare = function(recipe, constants)
{
  recipe$algorithms = list()
  prepare_recipe(recipe, NULL, constants)
}

# (GB20) a factor's current rate: given, or a pro(...) factor's, or a likelihood's (rate y = w), or 1
reweight_current_rate = function(recipe, number, current_rate)
{
  if (!is.null(current_rate))
  {
    if (!is.numeric(current_rate) || length(current_rate) != 1 || !(current_rate > 0))
      stop("current_rate is a positive number.", call. = FALSE)
    return(current_rate)
  }
  pro = rate_pro_info(recipe, number)
  if (!is.null(pro))
    return(pro$rate)
  scale = recipe$factor[[number]]$likelihood_scale
  if (is.numeric(scale) && length(scale) == 1 && scale > 0)
    return(as.numeric(scale))
  1
}

# (GB20) the sample's weights times exp(delta), for each column of deltas: the new normalised log weights (smoothed
# if asked), the raw weights' k-hat, the effective sample size and whether the reweighting is reliable. k-hat is the
# fit of the CESS-weighted SMC criterion (C1033): of the change's weights, each distinct point weighted by its own
# weight in the sample (a chain's repeated points pooled, so that their ties do not distort the fit). k-hat alone
# misses weights that are bounded but concentrated (a likelihood to a much larger power: k-hat below 0, effective
# sample size a few points), so the effective sample size of the raw weights must also reach min_ess.
reweight_core = function(drawn, deltas, smoothing, min_ess)
{
  base = drawn$log_weights
  keys = vapply(drawn$points, function(p) paste(format(unlist(p), digits = 17), collapse = ","), "")
  group = match(keys, unique(keys))
  live = is.finite(base)
  distinct = length(unique(group[live]))
  threshold = if (distinct >= 10) min(0.7, 1 - 1 / log10(distinct)) else -Inf
  khat = ess = numeric(ncol(deltas))
  reliable = logical(ncol(deltas))
  log_weights = matrix(-Inf, length(base), ncol(deltas))
  for (j in seq_len(ncol(deltas)))
  {
    d = deltas[, j]
    if (any(is.nan(d) | (d == Inf)))
      stop("the change is not finite at some points (NaN or +Inf).", call. = FALSE)
    lw = base + d
    if (!any(is.finite(lw)))
      stop("the change gives every point weight zero.", call. = FALSE)
    lw = lw - max(lw)
    lw = lw - log(sum(exp(lw)))
    raw_ess = 1 / sum(exp(2 * lw))
    # k-hat over the distinct points with weight
    use = live & is.finite(d)
    pooled = tapply(base[use], group[use], function(v) max(v) + log(sum(exp(v - max(v)))))
    at = match(as.integer(names(pooled)), group)
    values = d[at]
    if (length(values) < 2 || (max(values) - min(values)) < 1e-12 * max(1, abs(max(values))))
    {
      khat[j] = NA_real_
      reliable[j] = raw_ess >= min_ess
    }
    else
    {
      khat[j] = do_weighted_pareto_k_hat(values, as.numeric(pooled))
      reliable[j] = !is.nan(khat[j]) && (khat[j] < threshold) && (raw_ess >= min_ess)
    }
    if (smoothing == "pareto")
    {
      finite = is.finite(lw)
      lw[finite] = as.numeric(do_pareto_smooth_log_weights(lw[finite]))
      lw = lw - max(lw)
      lw = lw - log(sum(exp(lw)))
    }
    log_weights[, j] = lw
    ess[j] = 1 / sum(exp(2 * lw))
  }
  list(log_weights = log_weights, khat = khat, ess = ess, reliable = reliable)
}

# reweight() (its rate and add) and leave_out() evaluate the factor again at each
# point, with the same random numbers at all of them. For an estimated likelihood
# those errors do not average out over the points, and a wrong posterior was
# called reliable: refused. A scoring rule's error falls as its simulations
# increase (with 1000, under a tenth of a posterior standard deviation in the
# mean; with 10, up to more than one): kept, and said.
reweight_refuse_estimate = function(recipe, number, who)
{
  f = recipe$factor[[number]]
  if (!factor_is_estimated(f))
    return(invisible(NULL))
  name = if (!is.null(recipe$factor_names)) recipe$factor_names[number] else number
  if (!is.null(f$sbi_likelihood) && (f$sbi_likelihood$type %in% c("energy_score", "kernel_score", "mmd")))
  {
    message(who, ": the factor ", name, " is computed by simulation, again at each point, so the result has an error that falls as the simulations ",
            "increase. Check it with another seed; if the two differ, use more simulations.")
    return(invisible(NULL))
  }
  stop(who, ": the factor ", name, " is an estimate of a likelihood. It would be estimated again at each point with the same random numbers, whose errors do ",
       "not average out, so the reweighted posterior would be wrong. Make a new run with the change instead.", call. = FALSE)
}
