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
#' steps, needs only that. A particle or ensemble Kalman filter with the exchange step starts from the
#' stored run's last number of particles or members. A filter that keeps a path among the
#' parameters (\code{path = x}) and a state-space model written as model statements whose number of times is fixed
#' when compiling are refused (a hidden Markov model written with loops to the data's size,
#' \code{for (t in 2:length(y))}, continues); a last index written \code{length(y) - 1} is read from the data. A simulation-based likelihood
#' (\code{sbi(...)} with \code{sl}, \code{energy_score}, \code{kernel_score}, \code{mmd}, with or without \code{pro},
#' or the ABC kernels \code{euclidean_uniform_abc}, \code{lp_uniform_abc}, \code{gaussian_abc}, in the data sequence
#' or outside it) continues exactly when its estimator was given \code{store_output = TRUE}: the run continued then wrote
#' each final particle's simulations (and a generator's noise), and each particle's estimate is made again from them,
#' so that it is the stored run's. With \code{store_output = FALSE} (the default) only the estimates are written,
#' which keeps the result files small: the continuation then starts from the run's previous point of the sequence
#' (where the final particles' records and the weights written with them are) and takes its last step again, each
#' particle drawing new simulations weighted by the exchange of its stored estimate for theirs. That is exact, but
#' it loses effective sample size at the restart, and \code{continue_SMC} warns of it. The continuation's own run
#' keeps its simulations unless \code{store_output = FALSE} is given here. A kernel score's or MMD's bandwidth must be given (\code{bandwidth = ...}): the default, the
#' median distance between observations, changes with new rows. For an MMD, whose term in the observations only is
#' that of all the data, the stored total log evidence is moved to the new data's term. The ABC likelihoods on
#' discrepancies (\code{wasserstein_abc}, \code{mmd_abc}), importance sampling likelihoods (\code{integrate u with
#' is(...)}, not \code{by = element}) and normalising constants' estimates (\code{normaliser = sav(...)}) outside
#' the data sequence keep only their estimates: they continue from the previous point of the sequence by the
#' exchange step, with a warning. Debiased estimates (\code{debias = ...}) are refused. A sequence that takes in only filters needs no \code{order = given}: a filter takes in its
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
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param seed (optional) The seed of the random numbers.
#' @param store_output (optional) Whether the continuation's simulation-based factors keep their final
#'   simulations (\code{store_output} of their estimators, for this run only; default TRUE), so that the
#'   continuation can itself be continued exactly. FALSE writes much smaller result files, and a later
#'   continuation then draws new simulations at its restart, losing effective sample size there.
#' @param ... Other arguments of \code{\link{SMC_with_MCMC}}.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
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
                        constants = list(),
                        seed = NULL,
                        store_output = TRUE,
                        ...,
                        model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  if (!is.logical(store_output) || (length(store_output) != 1) || is.na(store_output))
    stop("continue_SMC: store_output is TRUE or FALSE.", call. = FALSE)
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
  abc_kinds = c("euclidean_uniform_abc", "lp_uniform_abc", "gaussian_abc", "wasserstein_abc", "mmd_abc")
  simulated = setdiff(which(sapply(recipe$factor, sbi_type) %in% c("sl", "energy_score", "kernel_score", "mmd", abc_kinds)), prequential)
  # (generalised-bayes.md GB-19 S3) with covariates a simulation is a whole data set (checked below, with the sequence)
  # (GB4-M: or a simulator given the data without covariates; one drawing a row at a time is prequential, above)
  with_covariates = which(sapply(recipe$factor, function(f) is.list(f) && !is.null(f$simulate_given_data)))
  # (generalised-bayes.md GB-16b) a factor that did not keep its simulations (store_output = FALSE) is continued by
  # the exchange step. The final generation's points are the states after the moves at the previous target, and
  # their records hold each particle's estimate there; with the weights they had there (before the final
  # reweighting, written with the generation), they are a sample of that target. The continuation starts there,
  # takes the stored run's last step again, and each particle draws new simulations, weighted by
  # exp(V(new) - V(stored)) at that target
  unstored = integer(0)
  # (generalised-bayes.md GB-16c) an importance sampling likelihood (integrate u with is(...)) and a normalising
  # constant's estimate (normaliser = sav(...)) keep only their estimates: they continue by the exchange step too
  algorithmic_type = function(f) if (is.list(f) && is.list(f$algorithmic_likelihood)) tolower(as.character(f$algorithmic_likelihood$type)) else ""
  exchange_only = which(sapply(recipe$factor, function(f) (algorithmic_type(f) == "is") || (is.list(f) && !is.null(f$unnormalised_normaliser))))
  for (k in exchange_only)
    if (is.list(recipe$factor[[k]]$algorithmic_likelihood) && isTRUE(as.logical(recipe$factor[[k]]$algorithmic_likelihood$parameters$keep)))
      stop(paste("continue_SMC: factor ", k, " integrates a variable with is(..., keep = true), which writes its points, ",
                 "not its estimate, so it cannot be continued yet.", sep = ""), call. = FALSE)
  for (k in exchange_only)
    if (is.list(recipe$factor[[k]]$algorithmic_likelihood) && !is.null(recipe$factor[[k]]$algorithmic_likelihood$element))
      stop(paste("continue_SMC: factor ", k, " integrates a variable element by element (is(..., by = element)), whose estimate ",
                 "is not kept, so it cannot be continued yet.", sep = ""), call. = FALSE)
  for (k in simulated)
  {
    if (!isTRUE(as.logical(recipe$factor[[k]]$sbi_likelihood$parameters$store_output)))
      unstored = c(unstored, k)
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
  unstored = c(unstored, exchange_only)
  for (k in setdiff(seq_along(recipe$factor), c(prequential, filters, simulated, exchange_only)))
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
  # (generalised-bayes.md GB-19 S3b4) a factor with covariates simulates whole data sets at them, so its stored
  # simulations are of the old rows only. Taken in by the sequence (a scoring rule), each particle draws new ones of
  # all the rows at the restart, weighted by exp(V(s') - V(s)) at the old rows (exchanged). Outside it, its data must
  # not grow, and its stored simulations are put back as without covariates.
  exchanged = intersect(with_covariates, taken)
  # (GB-16c) only outside the data sequence, where their estimate does not depend on its point
  for (k in intersect(exchange_only, taken))
    stop(paste("continue_SMC: factor ", k, " is an estimate (is(...) or normaliser = sav(...)) taken in by the data sequence, ",
               "which cannot be continued yet.", sep = ""), call. = FALSE)
  back = length(unstored) > 0
  for (k in setdiff(with_covariates, taken))
  {
    grown = if (is.null(recipe$factor[[k]]$sbi_covariates)) character(0) else
      intersect(strsplit(recipe$factor[[k]]$sbi_covariates, ";", fixed = TRUE)[[1]], names(data))
    if (length(grown) > 0)
      stop(paste("continue_SMC: factor ", k, if (!is.null(recipe$factor_names)) paste(" (", recipe$factor_names[k], ")", sep = ""),
                 " simulates whole data sets at its covariates, which grow (", paste(grown, collapse = ", "), "), and the data ",
                 "sequence does not take it in, so it cannot be continued.", sep = ""), call. = FALSE)
  }
  # the data continued, and the new data
  previous = file.path(results, "ilike_continuation.rds")
  stored = if (file.exists(previous)) readRDS(previous) else NULL
  old = if (!is.null(stored)) stored$data else {
    prepared = prepare_recipe(recipe, algorithm, constants)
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
  # (generalised-bayes.md RL1) a prequential factor's rows = r lists the rows scored: it grows by the new rows scored, not
  # at the data's share, so it is left out of the shares (its own share of terms is counted below)
  listed_rows = unique(unlist(lapply(prequential, function(k) recipe$factor[[k]]$forecast_rows)))
  if (length(setdiff(names(data), listed_rows)) == 0)
    stop("continue_SMC: give the new rows of the data, not only of the rows scored.", call. = FALSE)
  for (v in names(data))
  {
    if (is.null(old[[v]]))
      stop(paste("continue_SMC: ", v, " is not a data variable of the run continued.", sep = ""), call. = FALSE)
    before = as.matrix(old[[v]])
    rows = as.matrix(data[[v]])
    if (ncol(before) != ncol(rows))
      rows = matrix(as.numeric(data[[v]]), ncol = ncol(before), byrow = TRUE)
    combined[[v]] = rbind(before, rows)
    if (!(v %in% listed_rows))
      shares = c(shares, nrow(before) / nrow(combined[[v]]))
  }
  first_data = setdiff(names(data), listed_rows)[1]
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
    n_old = nrow(as.matrix(old[[first_data]]))
    added = nrow(as.matrix(combined[[first_data]])) - n_old
    if (!is.numeric(last_index) || !is.numeric(first_index) || is.na(last_index) || (last_index - first_index + 1 != n_old))
      stop(paste("continue_SMC: factor ", k, "'s filter has ", last_index - first_index + 1, " observations (from ",
                 "first_index to last_index), and the run continued had ", n_old, " rows of data; a filter is continued when each ",
                 "row is one observation.", sep = ""), call. = FALSE)
    recipe$factor[[k]]$algorithmic_likelihood$model$method[[m]]$ssm$parameters[[at_last]] = last_index + added
  }
  # a prequential factor's terms are its rows from `from` on (or those its rows = r lists), so its share of terms differs
  # from the rows'
  if (length(prequential) > 0)
  {
    v = first_data
    n_old = nrow(as.matrix(old[[v]])); n_new = nrow(combined[[v]])
    term_shares = sapply(prequential, function(k) {
      listed = recipe$factor[[k]]$forecast_rows
      if (!is.null(listed))
      {
        if (is.null(data[[listed]]))
          stop(paste("continue_SMC: factor ", k, " scores the rows listed in ", listed, ", so give the new rows scored in ",
                     listed, " too (numbered among all the rows, old and new).", sep = ""), call. = FALSE)
        return(length(as.numeric(old[[listed]])) / length(as.numeric(combined[[listed]])))
      }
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
      schedule = (nrow(as.matrix(old[[first_data]])):nrow(as.matrix(combined[[first_data]]))) /
        nrow(as.matrix(combined[[first_data]]))
  }
  if ((abs(schedule[1] - start) > 1e-12) || any(diff(schedule) <= 0) || (max(schedule) != 1))
    stop(paste("continue_SMC: the schedule starts at the old data's share (", format(start), "), increases, and ends at 1.", sep = ""),
         call. = FALSE)
  # the stored final generation (or, with a factor that kept no simulations, the last that moved), resampled to equal weights
  output = load_smc_output(results)
  targets = sort(unique(output$Target))
  final_target = max(targets)
  start_target = final_target
  # (GB-16b, GB-16d) where the restart is. A moved generation's records are its estimates at the target its moves
  # were made at, the previous one for the final generation: the restart goes back there, with the weights written
  # there. A filter's state is kept for the final generation only, so with a filter in the sequence the restart is
  # where the run ended, which is exact for an estimate whose value does not depend on the sequence's point (one
  # outside the sequence); one kept alone inside it, beside a filter, is refused
  final_flat = !(back && (length(filters) > 0))
  if (back && !final_flat)
    for (k in intersect(unstored, taken))
      stop(paste("continue_SMC: factor ", k, " kept only its estimates and is taken in by the data sequence, beside a filter ",
                 "whose state is kept only where the run ended: set store_output = TRUE in its estimator and run again.",
                 sep = ""), call. = FALSE)
  if (back && final_flat)
  {
    if (length(targets) < 2)
      stop(paste("continue_SMC: factor ", unstored[1], " did not keep its simulations (store_output = FALSE), and the stored ",
                 "run has no generation before its last to start from: set store_output = TRUE in its estimator and run again.",
                 sep = ""), call. = FALSE)
    start_target = targets[length(targets) - 1]
    # (the previous target's point of the sequence, as written, e.g. "fraction=0.5;", in the stored run's share of the data)
    point = as.character(output$TargetParameters[output$Target == start_target][1])
    back_fraction = suppressWarnings(as.numeric(sub(";.*$", "", sub("^[^=]*=", "", point))))
    if (!is.finite(back_fraction))
      stop(paste("continue_SMC: the stored run's point of the sequence at its last moved generation could not be read (",
                 point, ").", sep = ""), call. = FALSE)
    if (back_fraction * start < schedule[1] - 1e-12)
      schedule = c(back_fraction * start, schedule)
  }
  if (back)
    warning(paste("continue_SMC: factor ", paste(unstored, collapse = ", "), " kept only its estimates in the run continued ",
                  "(store_output = FALSE, or an is(...) or sav(...) estimate). The continuation therefore ",
                  if (final_flat) "starts from that run's previous point of the sequence and takes its last step again, each "
                  else "starts where that run ended, each ",
                  "particle drawing new simulations weighted by the exchange of its stored estimate for theirs: this is exact, ",
                  "but it loses effective sample size at the restart and does not put back the state the run ended in. With ",
                  "store_output = TRUE in an sbi estimator, the run's final simulations are written and put back exactly, at ",
                  "the cost of much larger result files; FALSE keeps them small. (The continuation's own run keeps its ",
                  "simulations unless continue_SMC(..., store_output = FALSE).)", sep = ""), call. = FALSE)
  recipe$algorithms[[algorithm]]$method[[at]]$smc_sequence$parameters[[1]] = schedule
  # (the final generation: the last target, after its last MCMC step)
  last = output[output$Target == final_target, ]
  last = last[last$Iteration == max(last$Iteration), ]
  particles = split(last, last$Particle)
  log_w = sapply(particles, function(p) p$LogWeight[1])
  if (back && final_flat)
  {
    # (GB-16b) the weights before the final reweighting: those of the points at the previous target, where their
    # records are
    h = hdf5r::H5File$new(file.path(results, "ilike_smc", "output.h5"), mode = "r")
    group = h[[paste0("iteration/", final_target)]]
    previous = if ("previous_normalised_log_weights" %in% names(group)) as.numeric(group[["previous_normalised_log_weights"]]$read()) else NULL
    h$close_all()
    if (is.null(previous) || (length(previous) != length(particles)))
      stop(paste("continue_SMC: factor ", unstored[1], " did not keep its simulations (store_output = FALSE), and the stored run ",
                 "did not write one weight before its final reweighting for each particle (it was run with an earlier version ",
                 "of ilike, or keeps several states per particle): set store_output = TRUE in its estimator and run again.",
                 sep = ""), call. = FALSE)
    log_w = previous[match(as.integer(names(particles)), unique(last$Particle))]
  }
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
    final = paste0("iteration", final_target)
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
      picked = match(as.integer(names(particles))[chosen], as.integer(names(particles)))
      item = list(factor = k, values = final_rows[picked, , drop = FALSE])
      # (generalised-bayes.md GB4-R) each particle's draw seed of the forecasts, so that the old rows' forecasts are drawn
      # again as they were (the gradient then comes from the forecasts that gave the stored terms); absent in earlier runs
      if ("row_seeds" %in% names(h))
      {
        seeds = t(h[["row_seeds"]]$read())
        if (is.null(dim(seeds)) || (nrow(seeds) != nrow(terms)))
          seeds = matrix(seeds, nrow = nrow(terms), byrow = TRUE)
        item$row_seeds = seeds[steps * seq_along(particles), , drop = FALSE][picked, , drop = FALSE]
        # (GB4-R) and the gradient of the rows each record holds wholly (NaN when not computed), so that no old row's
        # forecasts are drawn again for it
        if ("row_gradients" %in% names(h))
        {
          gradients = t(h[["row_gradients"]]$read())
          if (is.null(dim(gradients)) || (nrow(gradients) != nrow(terms)))
            gradients = matrix(gradients, nrow = nrow(terms), byrow = TRUE)
          item$row_gradients = gradients[steps * seq_along(particles), , drop = FALSE][picked, , drop = FALSE]
        }
      }
      # a row without a stored term (taken in by the stored run's last step, after its last move, or held in part
      # there) is drawn again from its particle's seed; without seeds, every old row needs its term
      if (any(!is.finite(item$values)) && (is.null(item$row_seeds) || any(!is.finite(item$row_seeds))))
        stop(paste("continue_SMC: factor ", k, "'s stored terms are not all computed, and the run kept no seeds to draw the ",
                   "missing rows' forecasts again (it was run with an earlier version of ilike).", sep = ""), call. = FALSE)
      item
    })
  }
  # (smc2.md CF) each filter factor's filters at the stored run's end, for the particles chosen
  if (length(filters) > 0)
  {
    iterations = list.files(file.path(results, "ilike_smc"), pattern = "^iteration[0-9]+$")
    final = iterations[which.max(as.integer(sub("iteration", "", iterations)))]
    n_old = nrow(as.matrix(old[[first_data]]))
    which_chosen = match(as.integer(names(particles))[chosen], as.integer(names(particles)))
    recipe$continue_filters = lapply(setdiff(filters, which(sapply(recipe$factor, filter_type) == "forward")), function(k) {
      type = filter_type(recipe$factor[[k]])
      folder = file.path(results, "ilike_smc", final, paste0("factor", k, switch(type, pf = "_smc", kf = "_kf", "_enk")))
      file = file.path(folder, "output.h5")
      # (a Kalman filter: its posterior mean and covariance after the observations taken in, if the stored run kept
      # them; if not, it is run again through the old rows)
      if (type == "kf")
      {
        rerun = list(factor = k, points = matrix(0, 0, 0), log_weights = numeric(0), log_likelihoods = numeric(0), committed = n_old)
        if (!file.exists(file))
          return(rerun)
        h = hdf5r::H5File$new(file, mode = "r")
        on.exit(h$close_all())
        # ("posterior": runs stored by earlier versions)
        if (!any(c("posterior", "committed_steps") %in% names(h)))
          return(rerun)
        d = hdf5r::h5attr(h, "packed_state_size")
        if ("posterior" %in% names(h))
          states = h[["posterior"]]$read()
        else
        {
          group = h[["iteration/1"]]
          states = rbind(matrix(as.numeric(group[["vector_points"]]$read()), nrow = d),
                         matrix(as.numeric(group[["posterior_covariances"]]$read()), nrow = d^2))
        }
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
        # (the observations each stored ensemble was updated by: the last, or, in runs stored by earlier versions, one fewer
        # when the last was only weighted; not whole when the run ended with a share of an observation)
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
  if (length(c(simulated, exchange_only)) > 0)
  {
    iterations = list.files(file.path(results, "ilike_smc"), pattern = "^iteration[0-9]+$")
    final = paste0("iteration", final_target)
    recipe$continue_simulations = lapply(c(simulated, exchange_only), function(k) {
      # (an ABC likelihood's records are in its importance sampler's folder, as are an is(...) likelihood's; a
      # normalising constant's estimates in its own)
      kind = if ((sbi_type(recipe$factor[[k]]) %in% abc_kinds) || (algorithmic_type(recipe$factor[[k]]) == "is")) "smc"
             else if (!is.null(recipe$factor[[k]]$unnormalised_normaliser)) "normaliser" else "density"
      folder = list.files(file.path(results, "ilike_smc", final), pattern = paste0("^factor", k, "_(annealed_)?", kind, "$"))
      file = if (length(folder) == 1) file.path(results, "ilike_smc", final, folder, "output.h5") else ""
      if (!file.exists(file))
        stop(paste("continue_SMC: the stored run did not write factor ", k, "'s output (write_factor_output = TRUE is needed to ",
                   "continue a simulation-based likelihood).", sep = ""), call. = FALSE)
      h = hdf5r::H5File$new(file, mode = "r")
      on.exit(h$close_all())
      # (GB-16b) each chosen particle's estimate at the previous target (the final generation's records), the
      # reference of the exchange step (no simulations are put back)
      if (back)
      {
        values = h[["log_likelihood"]]$read()
        steps = length(values) / length(particles)
        if ((steps < 1) || (steps != round(steps)))
          stop(paste("continue_SMC: factor ", k, "'s stored estimates have ", length(values), " records for ", length(particles),
                     " particles.", sep = ""), call. = FALSE)
        rows = steps * seq_along(particles)
        chosen_rows = rows[match(as.integer(names(particles))[chosen], as.integer(names(particles)))]
        return(list(factor = k, simulations = matrix(0, 0, 0), rows = 0L, exchange = TRUE, reference = values[chosen_rows]))
      }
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
      if (k %in% exchanged)
        item$exchange = TRUE
      item
    })
  }
  # the stored run's total log evidence
  file = file.path(results, "ilike_smc", "output.h5")
  h = hdf5r::H5File$new(file, mode = "r")
  evidence = h[["log_likelihood"]]$read()
  h$close_all()
  stored_total = if (!is.null(stored)) stored$log_evidence else evidence[length(evidence)]
  # (GB-16b) up to the start generation only: the continuation takes the stored run's last step again
  if (start_target != final_target)
    stored_total = stored_total - (evidence[final_target] - evidence[start_target])
  # the continuation's own run: its simulation-based factors keep their final simulations (store_output, TRUE by
  # default), so that it can itself be continued exactly
  for (k in simulated)
    if (is.list(recipe$factor[[k]]$sbi_likelihood$parameters))
      recipe$factor[[k]]$sbi_likelihood$parameters$store_output = store_output
  increment = SMC_with_MCMC(recipe, results_name = results_name, results_path = results_path,
                            number_of_particles = number_of_particles, constants = constants,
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
