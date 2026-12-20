# Continuing an SMC over the data when new observations arrive (RL2 of the RL
# design, dev/algorithms/generalised-bayes.md; future.md "Continuing an SMC when
# new data arrive"; owner 2026-12-16: built in the generalised-Bayes session
# after run-time loop sizes, engine.md item 17 S2-a).

# (C1080) the data of a run over the data (sequence = data(...)), as continue_SMC checks them: each numeric
# variable's rows, and two sums that change with its values and their order
data_record = function(data)
{
  numeric = data[sapply(data, is.numeric)]
  lapply(numeric, function(v) { v = as.matrix(v); c(rows = nrow(v), sum = sum(v), weighted = sum(v * seq_along(v))) })
}

# (SMC_with_MCMC calls it with its prepared recipe: the chosen section's settings are among the recipe's methods)
write_data_record = function(recipe, results_directory)
{
  # (results_directory is the prefix of the results' files, inside the directory)
  over_data = any(sapply(recipe$method, function(m) is.list(m) && is.list(m$smc_sequence) && identical(m$smc_sequence$type, "data")))
  directory = dirname(results_directory)
  if (!over_data || !dir.exists(directory))
    return(invisible(NULL))
  tryCatch(saveRDS(data_record(do_get_data(recipe)), file.path(directory, "ilike_data_record.rds")),
           error = function(e) NULL)
  invisible(NULL)
}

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
#' data is counted in terms, from its \code{from}). A filter that the data sequence takes in one observation at a
#' time (SMC\eqn{^2}: \code{pf(...)}, \code{kf(...)}, \code{enkf(...)} or \code{forward(...)} in \code{data(fraction, ..., factors = [...])})
#' continues exactly too: each particle's filter at the stored run's end (a particle filter's particles and weights,
#' an ensemble Kalman filter's members, a Kalman filter's mean and covariance, with its estimate) is read back. The filter's \code{ssm(..., last_index = ...)} is raised by the number of new
#' rows, each row being one observation, and a hidden Markov model's \code{forward(...)}, which keeps nothing between
#' steps, needs only that. A particle filter with the exchange step starts from the stored run's
#' last number of particles. The ensemble Kalman filter's exchange step, a filter that keeps a path among the
#' parameters (\code{path = x}) and a state-space model written as model statements whose number of times is fixed
#' when compiling are refused (a hidden Markov model written with loops to the data's size,
#' \code{for (t in 2:length(y))}, continues); a last index written \code{length(y) - 1} is read from the data. A simulation-based likelihood
#' (\code{sbi(...)} with \code{sl}, \code{energy_score}, \code{kernel_score}, \code{mmd}, with or without \code{pro},
#' or the ABC kernels \code{euclidean_uniform_abc}, \code{lp_uniform_abc}, \code{gaussian_abc}, in the data sequence
#' or outside it) continues exactly when its estimator was given \code{store_output = TRUE}: the run continued then wrote
#' each final particle's simulations (and a generator's noise), and each particle's estimate is made again from them,
#' so that it is the stored run's. With \code{store_output = FALSE} (the default) only the estimates are written, and
#' the factor is refused. A kernel score's or MMD's bandwidth must be given (\code{bandwidth = ...}): the default, the
#' median distance between observations, changes with new rows. For an MMD, whose term in the observations only is
#' that of all the data, the stored total log evidence is moved to the new data's term. Other estimated factors
#' (debiased estimates, \code{is(...)} likelihoods, \code{normaliser = sav(...)}) are refused. A sequence that takes in only filters needs no \code{order = given}: a filter takes in its
#' observations in time order. The recipe must have the stored run's data: a run over the data keeps a record of
#' them (each variable's rows and two sums), and a recipe with other data, or the same rows in another order, is
#' refused. Continuations can be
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
#'   old data's share (default: that share, then the section's own points beyond it; with a filter, each new
#'   observation in turn).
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
  # (smc2.md CF) a particle, Kalman or ensemble Kalman filter continues exactly too: each particle's filter at the
  # stored run's end is read back (a Kalman filter: its mean and covariance)
  filter_type = function(f) if (is.list(f) && is.list(f$algorithmic_likelihood)) tolower(as.character(f$algorithmic_likelihood$type)) else ""
  # (a hidden Markov model's forward(inner) keeps nothing between steps: it is evaluated afresh at the observations
  # taken in, so it needs only its time line raised)
  filters = which(sapply(recipe$factor, filter_type) %in% c("pf", "kf", "enkf", "forward"))
  for (k in filters)
  {
    settings = recipe$factor[[k]]$algorithmic_likelihood$parameters
    # (a model written as statements: continued when its time line is read from the data, for (t in 2:length(y)))
    model_methods = recipe$factor[[k]]$algorithmic_likelihood$model$method
    runtime_line = any(sapply(model_methods, function(x) is.list(x) && !is.null(x$ssm) && !is.null(x$last_index_size)))
    if (!is.null(settings$series) && !runtime_line)
      stop(paste("continue_SMC: factor ", k, " is a state-space model written as model statements whose number of times is ",
                 "fixed when compiling: write its loops over the data's size (for (t in 2:length(y)) for the transition, and ",
                 "for (t in 1:length(y)) for the measurement), so that it is read from the data.", sep = ""), call. = FALSE)
    if (!is.null(settings$path))
      stop(paste("continue_SMC: factor ", k, " keeps a path of its states among the parameters (path = ", settings$path, "), whose ",
                 "length is fixed, so it cannot be continued.", sep = ""), call. = FALSE)
  }
  # (generalised-bayes.md GB-16) a simulation-based likelihood continues exactly when its estimator keeps its
  # simulations (store_output = TRUE): each particle's estimate is made again from its simulations at the stored
  # run's end, so the continuation starts from the stored run's state
  sbi_type = function(f) if (is.list(f) && is.list(f$sbi_likelihood)) tolower(as.character(f$sbi_likelihood$type)) else ""
  abc_kinds = c("euclidean_uniform_abc", "lp_uniform_abc", "gaussian_abc")
  simulated = setdiff(which(sapply(recipe$factor, sbi_type) %in% c("sl", "energy_score", "kernel_score", "mmd", abc_kinds)), prequential)
  # (generalised-bayes.md GB-19 S3) with covariates a simulation is a whole data set, so the stored ones do not cover new rows
  for (k in which(sapply(recipe$factor, function(f) is.list(f) && !is.null(f$sbi_covariates))))
    stop(paste("continue_SMC: factor ", k, if (!is.null(recipe$factor_names)) paste(" (", recipe$factor_names[k], ")", sep = ""),
               " simulates whole data sets at its covariates (sbi(..., covariates = ...)), and its stored simulations do not ",
               "cover the new rows: it cannot be continued yet.", sep = ""), call. = FALSE)
  for (k in simulated)
  {
    if (!isTRUE(as.logical(recipe$factor[[k]]$sbi_likelihood$parameters$store_output)))
      stop(paste("continue_SMC: factor ", k, if (!is.null(recipe$factor_names)) paste(" (", recipe$factor_names[k], ")", sep = ""),
                 " is a simulation-based likelihood that did not keep its simulations: set store_output = TRUE in its ",
                 "estimator (e.g. ", sbi_type(recipe$factor[[k]]), "(..., store_output = TRUE)) and run again, so that each ",
                 "particle's estimate can be made again from them.", sep = ""), call. = FALSE)
    # (a kernel score's or MMD's bandwidth is by default the median distance between the observations, which moves
    # when rows are added, so the stored run's target would not be the continuation's at the old rows)
    bandwidth = recipe$factor[[k]]$sbi_likelihood$parameters$bandwidth
    if ((sbi_type(recipe$factor[[k]]) %in% c("kernel_score", "mmd")) && (is.null(bandwidth) || !(as.numeric(bandwidth) > 0)))
      stop(paste("continue_SMC: factor ", k, "'s kernel bandwidth is the median distance between the observations, which ",
                 "changes when rows are added: give it (bandwidth = ...) in the run continued and in the continuation.",
                 sep = ""), call. = FALSE)
    if (!is.null(recipe$factor[[k]]$sbi_likelihood$parameters$debias) || !is.null(recipe$factor[[k]]$debias))
      stop(paste("continue_SMC: factor ", k, " is a debiased simulation-based likelihood (debias = ...), which cannot be ",
                 "continued.", sep = ""), call. = FALSE)
  }
  for (k in setdiff(seq_along(recipe$factor), c(prequential, filters, simulated)))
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
  if (length(at) != 1)
    stop("continue_SMC: the section is an SMC over the data in the given order (sequence = data(fraction, ..., order = given)).",
         call. = FALSE)
  # the factors the sequence takes in (all likelihood factors when it names none); a filter takes in its
  # observations in time order whatever the sequence's order, so order = given is needed only for the others
  taken = section$method[[at]]$smc_sequence$parameters$factors
  if (is.null(taken))
    taken = setdiff(seq_along(recipe$factor), rate_prior_numbers(recipe))
  for (k in setdiff(filters, taken))
    stop(paste("continue_SMC: factor ", k, " is a filter that the data sequence does not take in (its factors = [...]), so it ",
               "cannot be continued.", sep = ""), call. = FALSE)
  if (!all(taken %in% filters) && !identical(section$method[[at]]$smc_sequence$parameters$order, "given"))
    stop("continue_SMC: the section is an SMC over the data in the given order (sequence = data(fraction, ..., order = given)).",
         call. = FALSE)
  # the data continued, and the new data
  previous = file.path(results, "ilike_continuation.rds")
  stored = if (file.exists(previous)) readRDS(previous) else NULL
  old = if (!is.null(stored)) stored$data else {
    prepared = prepare_recipe(recipe, algorithm, model_parameter_list)
    do_get_data(prepared$recipe)
  }
  # (C1080) the recipe's data must be those the stored run took in (a run written before this check has no record)
  record_file = file.path(results, "ilike_data_record.rds")
  if (is.null(stored) && file.exists(record_file))
  {
    kept = readRDS(record_file)
    now = data_record(old)
    for (v in names(kept))
    {
      same = !is.null(now[[v]]) && (now[[v]][["rows"]] == kept[[v]][["rows"]]) &&
        isTRUE(all.equal(unname(now[[v]][c("sum", "weighted")]), unname(kept[[v]][c("sum", "weighted")]), tolerance = 1e-10))
      if (!same)
        stop(paste("continue_SMC: the recipe's data are not those of the run continued (", v, " had ", kept[[v]][["rows"]],
                   " rows there, and has ", if (is.null(now[[v]])) 0 else now[[v]][["rows"]], " rows in the recipe, or other ",
                   "values): give the recipe the run was made with.", sep = ""), call. = FALSE)
    }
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
  # (smc2.md CF) a filter's last time index is part of its model (ssm(..., last_index = L)): raised by the new rows,
  # one observation per row, as the data sequence counts them
  for (k in filters)
  {
    model = recipe$factor[[k]]$algorithmic_likelihood$model
    m = which(sapply(model$method, function(x) is.list(x) && !is.null(x$ssm)))
    if (length(m) != 1)
      stop(paste("continue_SMC: factor ", k, "'s filter has no ssm(...) time line.", sep = ""), call. = FALSE)
    # (a last index written as the data's size, length(y) - 1, is read from the data: nothing to raise)
    if (!is.null(model$method[[m]]$last_index_size))
      next
    times = model$method[[m]]$ssm$parameters
    # (ssm's arguments, by name or by position)
    formals = c("index", "first_index", "last_index", "time", "initial_time", "time_difference", "time_step", "predictions_per_update")
    given = if (is.null(names(times))) rep("", length(times)) else names(times)
    given[given == ""] = setdiff(formals, given)[seq_len(sum(given == ""))]
    at_first = which(given == "first_index"); at_last = which(given == "last_index")
    first_index = if (length(at_first) == 1) times[[at_first]] else 0
    last_index = if (length(at_last) == 1) times[[at_last]] else NA
    n_old = nrow(as.matrix(old[[names(data)[1]]]))
    added = nrow(as.matrix(combined[[names(data)[1]]])) - n_old
    if (!is.numeric(last_index) || !is.numeric(first_index) || is.na(last_index) || (last_index - first_index + 1 != n_old))
      stop(paste("continue_SMC: factor ", k, "'s filter has ", last_index - first_index + 1, " observations (from ",
                 "first_index to last_index), and the run continued had ", n_old, " rows of data; a filter is continued when each ",
                 "row is one observation.", sep = ""), call. = FALSE)
    recipe$factor[[k]]$algorithmic_likelihood$model$method[[m]]$ssm$parameters[[at_last]] = last_index + added
  }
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
  {
    schedule = c(start, points[points > start + 1e-12])
    # (smc2.md CF) a filter takes in at most one observation per step: the new observations one at a time
    if (length(filters) > 0)
      schedule = (nrow(as.matrix(old[[names(data)[1]]])):nrow(as.matrix(combined[[names(data)[1]]]))) /
        nrow(as.matrix(combined[[names(data)[1]]]))
  }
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
  # (smc2.md CF) each filter factor's filters at the stored run's end, for the particles chosen
  if (length(filters) > 0)
  {
    iterations = list.files(file.path(results, "ilike_smc"), pattern = "^iteration[0-9]+$")
    final = iterations[which.max(as.integer(sub("iteration", "", iterations)))]
    n_old = nrow(as.matrix(old[[names(data)[1]]]))
    which_chosen = match(as.integer(names(particles))[chosen], as.integer(names(particles)))
    recipe$continue_filters = lapply(setdiff(filters, which(sapply(recipe$factor, filter_type) == "forward")), function(k) {
      type = filter_type(recipe$factor[[k]])
      folder = file.path(results, "ilike_smc", final, paste0("factor", k, switch(type, pf = "_smc", kf = "_kf", "_enk")))
      file = file.path(folder, "output.h5")
      # (a Kalman filter: its posterior mean and covariance after the committed observations, if the stored run kept
      # them; if not, it is run again through the old rows)
      if (type == "kf")
      {
        rerun = list(factor = k, points = matrix(0, 0, 0), log_weights = numeric(0), log_likelihoods = numeric(0), committed = n_old)
        if (!file.exists(file))
          return(rerun)
        h = hdf5r::H5File$new(file, mode = "r")
        on.exit(h$close_all())
        if (!("posterior" %in% names(h)))
          return(rerun)
        d = hdf5r::h5attr(h, "packed_state_size")
        states = h[["posterior"]]$read()
        if (is.null(dim(states)))
          states = matrix(states, nrow = d + d^2)
        else if (nrow(states) != d + d^2)
          states = t(states)
        steps = h[["committed_steps"]]$read()[which_chosen]
        if ((ncol(states) != length(particles)) || (length(unique(steps)) != 1) || !(steps[1] %in% c(n_old - 1, n_old)))
          stop(paste("continue_SMC: factor ", k, "'s stored Kalman filters are not one for each point at the run's last observation.",
                     sep = ""), call. = FALSE)
        return(list(factor = k, points = states[, which_chosen, drop = FALSE], log_weights = numeric(0),
                    log_likelihoods = h[["log_likelihood"]]$read()[which_chosen],
                    committed_log_likelihoods = h[["committed_log_likelihood"]]$read()[which_chosen], committed = steps[1]))
      }
      if (!file.exists(file))
        stop(paste("continue_SMC: the stored run did not write factor ", k, "'s filters (write_factor_output = TRUE is needed to ",
                   "continue a filter).", sep = ""), call. = FALSE)
      h = hdf5r::H5File$new(file, mode = "r")
      on.exit(h$close_all())
      if (!("log_likelihood" %in% names(h)) || !("iteration" %in% names(h)) || ((type == "enkf") && !("committed_steps" %in% names(h))))
        stop(paste("continue_SMC: the stored run did not keep factor ", k, "'s filters (it was run with an earlier version of ",
                   "ilike).", sep = ""), call. = FALSE)
      estimates = h[["log_likelihood"]]$read()
      if (length(estimates) != length(particles))
        stop(paste("continue_SMC: factor ", k, "'s stored filters are for ", length(estimates), " points, and the final generation ",
                   "has ", length(particles), ".", sep = ""), call. = FALSE)
      group = h[["iteration"]]
      latest = group[[as.character(max(as.integer(names(group))))]]
      points = latest[["vector_points"]]$read()
      # (one column per filter particle; hdf5r may give the points as rows)
      d = if (type == "enkf") hdf5r::h5attr(h, "packed_state_size") else sum(hdf5r::h5attr(h, "variable_sizes"))
      if (is.null(dim(points)))
        points = matrix(points, nrow = d)
      else if (nrow(points) != d)
        points = t(points)
      N = ncol(points) / length(particles)
      if ((N < 1) || (N != round(N)) || (nrow(points) != d))
        stop(paste("continue_SMC: factor ", k, "'s stored filters do not have the same number of particles for each point.", sep = ""),
             call. = FALSE)
      log_weights = if ("unnormalised_log_weights" %in% names(latest)) latest[["unnormalised_log_weights"]]$read() else rep(0, ncol(points))
      columns = as.vector(sapply(which_chosen, function(i) (i - 1) * N + seq_len(N)))
      item = list(factor = k, points = points[, columns, drop = FALSE], log_weights = log_weights[columns],
                  log_likelihoods = estimates[which_chosen], committed = n_old)
      if (type == "enkf")
      {
        # (the observations each stored ensemble committed: the last, or one fewer when the last was only weighted)
        steps = h[["committed_steps"]]$read()[which_chosen]
        if ((length(unique(steps)) != 1) || !(steps[1] %in% c(n_old - 1, n_old)))
          stop(paste("continue_SMC: factor ", k, "'s stored ensembles did not end at the run's last observation.", sep = ""), call. = FALSE)
        item$committed = steps[1]
        item$committed_log_likelihoods = h[["committed_log_likelihood"]]$read()[which_chosen]
      }
      item
    })
  }
  # (GB-16) each simulation-based factor's simulations at the stored run's end, for the particles chosen
  if (length(simulated) > 0)
  {
    iterations = list.files(file.path(results, "ilike_smc"), pattern = "^iteration[0-9]+$")
    final = iterations[which.max(as.integer(sub("iteration", "", iterations)))]
    recipe$continue_simulations = lapply(simulated, function(k) {
      # (an ABC likelihood's records are in its importance sampler's folder)
      kind = if (sbi_type(recipe$factor[[k]]) %in% abc_kinds) "smc" else "density"
      folder = list.files(file.path(results, "ilike_smc", final), pattern = paste0("^factor", k, "_(annealed_)?", kind, "$"))
      file = if (length(folder) == 1) file.path(results, "ilike_smc", final, folder, "output.h5") else ""
      if (!file.exists(file))
        stop(paste("continue_SMC: the stored run did not write factor ", k, "'s output (write_factor_output = TRUE is needed to ",
                   "continue a simulation-based likelihood).", sep = ""), call. = FALSE)
      h = hdf5r::H5File$new(file, mode = "r")
      on.exit(h$close_all())
      if (!("simulations" %in% names(h)))
        stop(paste("continue_SMC: the stored run did not keep factor ", k, "'s simulations (it was run with store_output = FALSE, ",
                   "or with an earlier version of ilike).", sep = ""), call. = FALSE)
      m = hdf5r::h5attr(h, "simulation_rows")
      values = h[["log_likelihood"]]$read()
      # (hdf5r reads the records-by-numbers datasets as numbers by records)
      simulations = t(h[["simulations"]]$read())
      if (is.null(dim(simulations)) || (nrow(simulations) != length(values)))
        simulations = matrix(simulations, nrow = length(values), byrow = TRUE)
      noise = if ("noise" %in% names(h)) t(h[["noise"]]$read()) else NULL
      if (!is.null(noise) && (is.null(dim(noise)) || (nrow(noise) != length(values))))
        noise = matrix(noise, nrow = length(values), byrow = TRUE)
      # one record per particle and MCMC step at the final generation, each particle's steps together: its last
      # is its state (as for the prequential terms)
      steps = length(values) / length(particles)
      if ((steps < 1) || (steps != round(steps)))
        stop(paste("continue_SMC: factor ", k, "'s stored simulations have ", length(values), " records for ", length(particles),
                   " particles.", sep = ""), call. = FALSE)
      rows = steps * seq_along(particles)
      chosen_rows = rows[match(as.integer(names(particles))[chosen], as.integer(names(particles)))]
      item = list(factor = k, simulations = simulations[chosen_rows, , drop = FALSE], rows = as.integer(m))
      # (the variables' sizes in one simulation: the continuation's first generation draws none to learn them from)
      if ("simulation_variable_sizes" %in% hdf5r::list.attributes(h))
        item$variable_sizes = as.numeric(hdf5r::h5attr(h, "simulation_variable_sizes"))
      if (!is.null(noise))
        item$noise = noise[chosen_rows, , drop = FALSE]
      item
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
  # (GB-16) an MMD's term in the observations only is that of all the data, so with the new rows each restored
  # estimate's value at the old rows differs from the stored run's by one constant (computed by the continuation):
  # the stored total is moved by it, so that the total uses the new data's constant throughout, as one run over
  # all of it
  for (item in recipe$continue_simulations)
    if (sbi_type(recipe$factor[[item$factor]]) == "mmd")
    {
      shifts = attr(increment, "restored_shifts")
      if (!is.null(shifts) && !is.na(shifts[as.character(item$factor)]))
        total = total + shifts[[as.character(item$factor)]]
    }
  saveRDS(list(data = combined, log_evidence = total, continued = results),
          file.path(results_path, results_name, "ilike_continuation.rds"))
  out = as.numeric(increment)
  attr(out, "log_evidence") = total
  attr(out, "start") = start
  attr(out, "continued") = results
  out
}
