#' The variability of an estimated likelihood at one point
#'
#' Estimates a model's target (or some of its factors) at one point several times, each with a new seed, and reports how much the estimates vary. Use it to choose the size of an estimated factor for pseudo-marginal MCMC (PMMH): the particles of a particle filter (pf), the members of an ensemble Kalman filter (enkf), the simulations of a synthetic likelihood (sl), or the points of any other factor whose value is estimated. A chain mixes poorly when the estimate is very variable (a lucky high estimate is hard to leave), and each estimate costs more when the factor is larger. Two rules are offered, at a representative point, for example near the posterior mean. By default, following Sherlock (2024), choose the size so that the relative variance of the estimate, var(Z) / E(Z)^2, is about 1.5 (\code{criterion = "relative_variance"}). The older rule (Doucet, Pitt, Deligiannidis and Kohn, 2015; Sherlock, Thiery, Roberts and Rosenthal, 2015) asks for a standard deviation of the log estimate of about 1.2 (\code{criterion = "log_sd"}). For estimates whose log is close to normal the two agree; where they disagree, as when the estimate has a heavy right tail that the log hides, the relative variance is the safer guide.
#'
#' The variance of the log estimate is roughly inversely proportional to the size of the factor (number of particles, members or simulations), so multiplying the size by \code{scale} brings the criterion to about \code{target}: \code{scale} is log(1 + relative_variance) / log(1 + target) for the relative variance (exact when the log estimate is normal), and (sd / target)^2 for the standard deviation of the log. A large relative variance cannot be measured from a modest number of replicates: it comes from rare large estimates that the replicates seldom contain, so the sample relative variance falls far short of it (with 200 replicates and a variance of the log of 5, it is typically 3 to 9, where the lognormal value is about 150). So for the relative variance, \code{scale} uses the larger of log(1 + relative_variance) and the variance of the log estimates; the two agree near the target, where the relative variance decides. Check the result by running again at the new size. A warning is given when the largest estimate holds more than a fifth of the total of all of them: the relative variance then rests on a few estimates and is uncertain. If more replicates do not settle it, the estimate may have heavy tails (an infinite relative variance, whatever the size of the factor), and a chain using it can behave badly even when the variance of the log estimate looks moderate; correlated estimates (\code{correlated = ...}) or a better proposal in the filter may help. For a synthetic likelihood, whose estimate is not unbiased, the same rule is a reasonable guide.
#'
#' @param recipe A compiled ilike recipe, or the name of an ilike file.
#' @param parameters A named list: the point at which to estimate.
#' @param replicates (optional) The number of estimates (default 100).
#' @param index (optional) The factors to estimate, numbered from 1 (default: all factors; the factors that are not estimated multiply every estimate by the same value, and do not change its relative variance).
#' @param criterion (optional) What \code{scale} aims at: \code{"relative_variance"} (default), the relative variance of the estimate, or \code{"log_sd"}, the standard deviation of the log estimate.
#' @param target (optional) The value of the criterion aimed at, for \code{scale} (default 1.5 for the relative variance, 1.2 for the standard deviation of the log).
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param algorithm (optional) For a recipe with several algorithm sections: the name of one.
#' @param seed (optional) The first seed: the estimates use \code{seed}, \code{seed + 1}, and so on.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A list with \code{log_estimates} (the log of each estimate); \code{relative_variance}, the sample variance of the estimates over the square of their sample mean; \code{sd}, the standard deviation of the log estimates; \code{scale}, the factor by which to multiply the size of the estimated factor to bring the criterion to about \code{target} (NA when every estimate is the same, as when no factor is estimated, or, for the standard deviation of the log, when an estimate is 0); \code{criterion} and \code{target}, as used; and \code{largest_share}, the largest estimate's share of the total.
#' @export
estimate_variability = function(recipe,
                                parameters,
                                replicates = 100,
                                index = matrix(0, 0, 0),
                                criterion = c("relative_variance", "log_sd"),
                                target = NULL,
                                constants = list(),
                                algorithm = NULL,
                                seed = NULL,
                                model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  if (!is.numeric(replicates) || (length(replicates) != 1) || (replicates < 2) || (replicates != round(replicates)))
    stop("estimate_variability: replicates is a whole number, at least 2.", call. = FALSE)
  criterion = match.arg(criterion)
  if (is.null(target))
    target = if (criterion == "relative_variance") 1.5 else 1.2
  if (!is.numeric(target) || (length(target) != 1) || !(target > 0))
    stop("estimate_variability: target is a positive number.", call. = FALSE)
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  if (is.null(seed))
    seed = default_seed()
  estimate = function(k) as.numeric(evaluate_log(recipe, parameters = parameters, index = index,
                                                 constants = constants,
                                                 algorithm = algorithm, seed = seed + k))
  # the first estimate shows the model's notes; the rest would repeat them
  log_estimates = estimate(0)
  log_estimates = c(log_estimates, suppressMessages(vapply(seq_len(replicates - 1), estimate, numeric(1))))
  if (any(is.na(log_estimates) | (log_estimates == Inf)))
    stop("estimate_variability: some log estimates are NaN or infinite.", call. = FALSE)
  if (all(log_estimates == -Inf))
    stop("estimate_variability: every estimate is 0; the point may be outside the support, or the factor too small to estimate it.", call. = FALSE)
  # on the scale of the largest estimate, so that nothing overflows
  w = exp(log_estimates - max(log_estimates))
  relative_variance = stats::var(w) / mean(w)^2
  largest_share = max(w) / sum(w)
  if (any(w == 0))
    warning("estimate_variability: ", sum(w == 0), " of the ", replicates, " estimates are 0.", call. = FALSE)
  if (largest_share > 0.2)
    warning("estimate_variability: the largest of the ", replicates, " estimates is ", round(100 * largest_share),
            "% of their total, so the relative variance is uncertain. Use more replicates or a larger factor; if this persists, ",
            "the estimate may have heavy tails, which makes pseudo-marginal MCMC unreliable (correlated estimates or a better ",
            "proposal may help).", call. = FALSE)
  # an estimate of 0 makes the log's standard deviation infinite
  sd = if (any(w == 0)) Inf else stats::sd(log_estimates)
  scale = if (relative_variance == 0) NA_real_
          # the sample relative variance falls far short of a large one, which
          # the variance of the log still measures
          else if (criterion == "relative_variance") max(log(1 + relative_variance), if (is.finite(sd)) sd^2 else 0) / log(1 + target)
          else if (is.finite(sd)) (sd / target)^2
          else NA_real_
  list(log_estimates = log_estimates,
       relative_variance = relative_variance,
       sd = sd,
       scale = scale,
       largest_share = largest_share,
       criterion = criterion,
       target = target)
}
