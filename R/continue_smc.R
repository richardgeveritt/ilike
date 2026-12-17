# Continuing an SMC over the data when new observations arrive (RL2 of the RL
# design, dev/algorithms/generalised-bayes.md; future.md "Continuing an SMC when
# new data arrive"; owner 2026-12-16: built in the generalised-Bayes session
# after run-time loop sizes, engine.md item 17 S2-a).

#' Continue an SMC run over the data when new observations arrive.
#'
#' A run of \code{\link{SMC_with_MCMC}} whose sequence takes in the data in the given order
#' (\code{sequence = data(fraction, …, order = given)}) has ended with the posterior given the data so far. When
#' new observations arrive, \code{continue_SMC} carries on from its final generation instead of starting again: the
#' new rows are appended to the data, and an SMC over the data starts where the stored run ended (the old data's
#' share of all the data) and takes in the new rows with the same section's moves and settings. Its estimate is of
#' \eqn{\log p(y_{\mathrm{new}} \mid y_{\mathrm{old}})}; the total log evidence, the stored run's plus it, is an
#' attribute.
#'
#' The stored final generation is resampled to equal weights (systematic resampling, \code{number_of_particles}
#' particles), and each particle is evaluated once at the stored run's last target. The likelihood must loop over
#' its data's size (\code{for (i in 1:length(y))}), which is read when the model runs; a model that fixes the data's
#' size when compiling is refused. A prequential scoring rule continues exactly: each particle's estimates of the old
#' rows' terms are written with the stored run and put back, and only the new rows are forecast (its share of the
#' data is counted in terms, from its \code{from}). Other factors that are estimated (simulation-based likelihoods,
#' filters) are refused, since a particle's estimate is part of its state and is not kept with the stored run. Continuations can be
#' chained: each writes, beside its results, the data it used and the total log evidence, which the next one reads.
#'
#' @param results The results directory of the run to continue (an \code{SMC_with_MCMC} run, or an earlier
#'   continuation).
#' @param data The new observations: a named list with the new rows of each data variable that grows (one
#'   observation per row; vectors are columns), appended to the data of the run continued. Every variable given
#'   must grow by the same share.
#' @param recipe The compiled recipe (or file) of the run continued.
#' @param results_name,results_path Where the continuation's results go: a new directory, needed (the run continued
#'   is left unchanged, and a later continuation reads this one).
#' @param algorithm (optional) The SMC section (default: the recipe's only one).
#' @param schedule (optional) The fractions of all the data for the sequence's fixed points, the first being the
#'   old data's share (default: that share, then the section's own points beyond it).
#' @param number_of_particles (optional) The number of particles (default: the stored run's).
#' @param model_parameter_list (optional) Values for the constants of the model.
#' @param seed (optional) The seed of the random numbers.
#' @param ... Other arguments of \code{\link{SMC_with_MCMC}}.
#' @return The estimate of \eqn{\log p(y_{\mathrm{new}} \mid y_{\mathrm{old}})}, with attributes
#'   \code{log_evidence} (the total, the stored run's plus the estimate), \code{start} (the old data's share) and
#'   \code{continued} (the directory continued).
#' @export
continue_SMC = function(results,
                        data,
                        recipe,
                        results_name = "",
                        results_path = getwd(),
                        algorithm = NULL,
                        schedule = NULL,
                        number_of_particles = NULL,
                        model_parameter_list = list(),
                        seed = NULL,
                        ...)
{
  if (is.character(recipe))
    recipe = compile(filenames = recipe, model_parameter_list = model_parameter_list)
  if (!is.list(data) || is.null(names(data)) || any(names(data) == ""))
    stop("continue_SMC: data is a named list of the new rows of the data variables (e.g. data = list(y = c(...))).", call. = FALSE)
  if (!is.character(results_name) || (length(results_name) != 1) || (results_name == ""))
    stop("continue_SMC: give results_name, the new directory of the continuation's results (the run continued is not changed).",
         call. = FALSE)
  if (!dir.exists(results))
    stop(paste("continue_SMC: no results directory ", results, ".", sep = ""), call. = FALSE)
  # estimated factors are refused: a particle's estimate is part of its state, not kept with the stored run
  estimated = c("sbi_likelihood", "algorithmic_likelihood", "unnormalised_normaliser", "bernoulli_factory")
  # (a prequential scoring rule continues exactly: its terms' estimates are kept with the stored run)
  prequential = which(sapply(recipe$factor, function(f) is.list(f) && !is.null(f$forecast_simulate)))
  for (k in setdiff(seq_along(recipe$factor), prequential))
    if (is.list(recipe$factor[[k]]) && any(estimated %in% names(recipe$factor[[k]])))
      stop(paste("continue_SMC: factor ", k, if (!is.null(recipe$factor_names)) paste(" (", recipe$factor_names[k], ")", sep = ""),
                 " is estimated, and a particle's estimate is not kept with the stored run, so it cannot be continued yet.",
                 sep = ""), call. = FALSE)
  # the SMC section, over the data in the given order
  if (is.null(algorithm))
  {
    if (length(recipe$algorithms) != 1)
      stop("continue_SMC: name the SMC section (algorithm = \"...\").", call. = FALSE)
    algorithm = names(recipe$algorithms)[1]
  }
  section = recipe$algorithms[[algorithm]]
  if (is.null(section))
    stop(paste("continue_SMC: no algorithm section called ", algorithm, ".", sep = ""), call. = FALSE)
  at = which(sapply(section$method, function(m) is.list(m) && !is.null(m$smc_sequence) && identical(m$smc_sequence$type, "data")))
  if ((length(at) != 1) || !identical(section$method[[at]]$smc_sequence$parameters$order, "given"))
    stop("continue_SMC: the section is an SMC over the data in the given order (sequence = data(fraction, ..., order = given)).",
         call. = FALSE)
  # the data continued, and the new data
  previous = file.path(results, "ilike_continuation.rds")
  stored = if (file.exists(previous)) readRDS(previous) else NULL
  old = if (!is.null(stored)) stored$data else {
    prepared = prepare_recipe(recipe, NULL, model_parameter_list)
    do_get_data(prepared$recipe)
  }
  combined = old
  shares = numeric(0)
  for (v in names(data))
  {
    if (is.null(old[[v]]))
      stop(paste("continue_SMC: ", v, " is not a data variable of the run continued.", sep = ""), call. = FALSE)
    before = as.matrix(old[[v]])
    rows = as.matrix(data[[v]])
    if (ncol(before) != ncol(rows))
      rows = matrix(as.numeric(data[[v]]), ncol = ncol(before), byrow = TRUE)
    combined[[v]] = rbind(before, rows)
    shares = c(shares, nrow(before) / nrow(combined[[v]]))
  }
  if (any(abs(shares - shares[1]) > 1e-12))
    stop("continue_SMC: the data variables given grow by different shares, so one fraction of the data cannot mark where the run ended.",
         call. = FALSE)
  start = shares[1]
  # a prequential factor's terms are its rows from `from` on, so its share of terms differs from the rows'
  if (length(prequential) > 0)
  {
    v = names(data)[1]
    n_old = nrow(as.matrix(old[[v]])); n_new = nrow(combined[[v]])
    term_shares = sapply(prequential, function(k) {
      from = as.numeric(recipe$factor[[k]]$forecast_from)
      (n_old - from + 1) / (n_new - from + 1)
    })
    others = setdiff(seq_along(recipe$factor), c(prequential, rate_prior_numbers(recipe)))
    if (any(abs(term_shares - term_shares[1]) > 1e-12) || ((length(others) > 0) && (abs(term_shares[1] - start) > 1e-12)))
      stop("continue_SMC: the prequential factors and the other likelihood factors take in different shares of their terms, so one ",
           "fraction of the data cannot mark where the run ended.", call. = FALSE)
    start = term_shares[1]
  }
  points = section$method[[at]]$smc_sequence$parameters[[1]]
  if (is.null(schedule))
    schedule = c(start, points[points > start + 1e-12])
  if ((abs(schedule[1] - start) > 1e-12) || any(diff(schedule) <= 0) || (max(schedule) != 1))
    stop(paste("continue_SMC: the schedule starts at the old data's share (", format(start), "), increases, and ends at 1.", sep = ""),
         call. = FALSE)
  recipe$algorithms[[algorithm]]$method[[at]]$smc_sequence$parameters[[1]] = schedule
  # the stored final generation, resampled to equal weights
  output = load_smc_output(results)
  # (the final generation: the last target, after its last MCMC step)
  last = output[output$Target == max(output$Target), ]
  last = last[last$Iteration == max(last$Iteration), ]
  particles = split(last, last$Particle)
  log_w = sapply(particles, function(p) p$LogWeight[1])
  w = exp(log_w - max(log_w)); w = w / sum(w)
  if (is.null(number_of_particles))
    number_of_particles = length(particles)
  if (!is.null(seed))
  {
    saved = if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (!is.null(saved)) assign(".Random.seed", saved, envir = globalenv()), add = TRUE)
    set.seed(seed)
  }
  u = (stats::runif(1) + seq_len(number_of_particles) - 1) / number_of_particles
  chosen = findInterval(u, c(0, cumsum(w)), rightmost.closed = TRUE)
  chosen = pmin(pmax(chosen, 1), length(particles))
  points_list = lapply(particles[chosen], function(p)
    lapply(split(p, factor(p$ParameterName, levels = unique(p$ParameterName))), function(v) v$Value[order(v$Dimension)]))
  recipe$data_override = combined
  recipe$continue_particles = unname(points_list)
  # (a prequential factor) the old rows' term estimates of the particles chosen, from the final generation's file
  if (length(prequential) > 0)
  {
    iterations = list.files(file.path(results, "ilike_smc"), pattern = "^iteration[0-9]+$")
    final = iterations[which.max(as.integer(sub("iteration", "", iterations)))]
    recipe$continue_terms = lapply(prequential, function(k) {
      file = file.path(results, "ilike_smc", final, paste0("factor", k, "_density"), "output.h5")
      if (!file.exists(file))
        stop(paste("continue_SMC: the stored run did not write factor ", k, "'s output (write_factor_output = TRUE is needed to ",
                   "continue a prequential factor).", sep = ""), call. = FALSE)
      h = hdf5r::H5File$new(file, mode = "r")
      on.exit(h$close_all())
      if (!("term_losses" %in% names(h)))
        stop(paste("continue_SMC: the stored run did not keep factor ", k, "'s prequential terms (it was run with an earlier ",
                   "version of ilike, or its generations were kept compactly).", sep = ""), call. = FALSE)
      # (hdf5r reads the rows-by-terms dataset as terms by rows)
      terms = t(h[["term_losses"]]$read())
      # one row per particle and MCMC step at the final generation, each particle's steps together: its last is its state
      steps = nrow(terms) / length(particles)
      if ((steps < 1) || (steps != round(steps)))
        stop(paste("continue_SMC: factor ", k, "'s stored terms have ", nrow(terms), " rows for ", length(particles), " particles.", sep = ""),
             call. = FALSE)
      final_rows = terms[steps * seq_along(particles), , drop = FALSE]
      if (any(!is.finite(final_rows)))
        stop(paste("continue_SMC: factor ", k, "'s stored terms are not all computed (the run continued must have taken in all its ",
                   "data).", sep = ""), call. = FALSE)
      list(factor = k, values = final_rows[match(as.integer(names(particles))[chosen], as.integer(names(particles))), , drop = FALSE])
    })
  }
  # the stored run's total log evidence
  stored_total = if (!is.null(stored)) stored$log_evidence else {
    file = file.path(results, "ilike_smc", "output.h5")
    h = hdf5r::H5File$new(file, mode = "r")
    on.exit(h$close_all(), add = TRUE)
    values = h[["log_likelihood"]]$read()
    values[length(values)]
  }
  increment = SMC_with_MCMC(recipe, results_name = results_name, results_path = results_path,
                            number_of_particles = number_of_particles, model_parameter_list = model_parameter_list,
                            algorithm = algorithm, seed = seed, ...)
  total = stored_total + as.numeric(increment)
  saveRDS(list(data = combined, log_evidence = total, continued = results),
          file.path(results_path, results_name, "ilike_continuation.rds"))
  out = as.numeric(increment)
  attr(out, "log_evidence") = total
  attr(out, "start") = start
  attr(out, "continued") = results
  out
}
