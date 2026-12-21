#' Unbiased MCMC with coupled chains
#'
#' Runs pairs of coupled MCMC chains with a lag, from which unbiased estimates
#' of posterior expectations are made (Jacob, O'Leary and Atchade 2020;
#' Atchade and Jacob 2024). Each pair has two chains X and Y that move by the
#' algorithm's moves. X first moves alone for \code{lag} steps; then the pair
#' moves jointly, with coupled proposals and a common uniform in the accept
#' step, until X at time t equals Y at time t - lag (the meeting time tau);
#' then X moves alone until time \code{length}. From one pair,
#' \deqn{H = \frac{1}{l - k + 1}\sum_{t = k}^{l} h(X_t) + \sum_{t = k + L}^{\tau - 1} v_t \{h(X_t) - h(Y_{t - L})\}}
#' has expectation equal to the posterior expectation of h, whatever the
#' starting points; the average over independent pairs is consistent as the
#' number of pairs grows, with a standard error from the pairs' spread.
#'
#' The pairs are independent, so they can run in parallel. Every pair must be
#' run to the end: keeping only the pairs that finish first would bias the
#' estimate.
#'
#' Instead of a number of pairs, a budget can be given (Glynn and Heidelberger
#' 1990, 1991; Jacob, O'Leary and Atchade 2020, section 3.3): each of
#' \code{workers} workers runs pairs one after another and keeps those that
#' end within the budget, and always its first pair, even past it. The
#' estimate is then the average over workers of each worker's average, which
#' is unbiased; averaging all the kept pairs together would not be. The budget
#' is a cost (the steps of one chain's kernel, a coupled step counting as
#' two, as in Cost), so the run is reproducible from its seed.
#'
#' The moves are metropolis, metropolis_hastings, independent_mh, nuts,
#' exchange and averaged moves, gibbs moves and moves on elements,
#' conditional_smc on a state-space path, or sweeps of them, with proposals
#' that can be coupled: random walks
#' (reflection-maximal coupling by default), Langevin (MALA) proposals,
#' Barker, uniform and mirror proposals and proposals written with a density
#' (maximal coupling), independent proposals (one draw for both chains), and
#' hmc and nuts (common random numbers: a common momentum, Heng and Jacob
#' 2019). Common random numbers bring the chains close but cannot make them
#' meet, so with hmc or nuts the algorithm needs a move that can, such as a
#' random walk with small steps in a random sweep (weights) or a sweep.
#' The coupling of a move can be chosen with its coupling argument
#' (coupling = reflection, maximal, maximal(eta = e) or common; for
#' hmc(..., sampling = multinomial), w2 couples its chosen point by optimal
#' transport instead of maximally). Likelihoods
#' that are estimates (an inner particle filter or importance sampler, a
#' simulator) are given the same random numbers in both chains, so that the
#' chains can meet (Middleton et al. 2020). Gibbs moves and moves on
#' elements are coupled element by element: each element's two draws (over
#' its states, from its normal, gamma, inverse gamma or beta conditional, or
#' a random-walk step) come from a maximal coupling of the two chains' laws.
#' conditional_smc is coupled as coupled conditional particle filters (Jacob,
#' Lindsten and Schon 2020; with backward sampling, Lee, Singh and Vihola
#' 2020): both filters use the same random numbers, and their ancestors,
#' final particle and backward draws come from maximal couplings. With
#' resampling_scheme = multinomial each ancestor is coupled maximally; with
#' stratified (the default), systematic or residual resampling the two
#' filters' resampling uses the same uniforms, and the ancestors after the
#' reference are put in one random order shared by the two chains (a valid
#' conditional particle filter in its own right).
#' Moves that adapt, unadjusted moves, gibbs moves with free labels, locally
#' balanced moves, moves on elements limited by a model indicator, moves whose
#' step makes a new state (multiple try, latent variables, jumps), other kinds
#' of moves, proposals on a
#' transformed scale (except with coupling = common) and estimates whose
#' random numbers the coupling cannot reach are refused, with the reason.
#'
#' Choosing the settings: run a few hundred pairs with lag = 1, burn_in = 0
#' and length = 0 (meeting times only); then set burn_in to a large quantile
#' (e.g. 99\%) of tau - lag, lag = burn_in and length = 10 * burn_in.
#'
#' In an algorithm section of a file in the ilike language, the setting
#' \code{estimator = unbiased(burn_in = k, length = l, lag = L)} and
#' \code{pairs = n} give the defaults of these arguments.
#'
#' @param recipe A compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param results_name The name of the directory to which results are written. Needed to load the chains afterwards (load_unbiased_mcmc_output); without it, only the meeting times are returned.
#' @param results_path (optional) The path in which the results folder will be created (current working directory is the default).
#' @param pairs The number of pairs of chains.
#' @param burn_in The burn-in k (0 or more): the average starts at time k.
#' @param length The length l (at least burn_in): the average ends at time l (each X chain is run to time max(l, tau)).
#' @param lag The lag L (at least 1) between the two chains of a pair.
#' @param workers (optional) With budget: the number of workers, each running pairs until its budget is spent.
#' @param budget (optional) With workers: each worker's budget, a total cost (steps of one chain's kernel, a coupled step counting as two). A pair that would end past it is stopped and left out, except a worker's first pair, which is always kept. Not with pairs or cap.
#' @param cap (optional) A cap T on each pair's meeting time (at least length, and more than lag): a pair whose chains have not met by time T stops there, without a meeting time. No cap by default. A run with pairs stopped at the cap gives no unbiased estimate: load_unbiased_mcmc_output and unbiased_estimate refuse it unless asked for the truncated, biased estimate (capped = "truncate").
#' @param initial_values (optional) A list of initial values: one (every chain starts there), or one per chain (two per pair: X then Y of each pair). If not given, each chain starts at an independent draw from the recipe's is_proposal, or from the prior if it has none.
#' @param parallel (optional) If TRUE, chunks of grain_size pairs run in parallel threads; the results are those of the sequential run with the same seed and grain_size.
#' @param grain_size (optional) The number of pairs run together, each chunk with its own random-number stream (default 1).
#' @param store (optional) The names of the variables to write (default NULL: every variable).
#' @param write_factor_output (optional) If TRUE, write each point's factor outputs; FALSE (the default) writes only the points.
#' @param model_parameter_list (optional) A list containing parameters for the model.
#' @param algorithm_parameter_list (optional) A list containing named parameters for the algorithm.
#' @param external_packages (optional) A vector of names of other R packages the functions rely on.
#' @param julia_bin_dir (optional) The directory containing the Julia bin file - only needed if Julia functions are used.
#' @param julia_required_libraries (optional) Vector of strings, each of which is a Julia packge that will be installed and loaded.
#' @param verify_cpp_function_types (optional) If TRUE, check the types of the parameters of user-defined .cpp functions.
#' @param keep_temporary_recipe_code (optional) If TRUE, the .cpp file generated for compilation is left in the working directory.
#' @param seed (optional) The seed for the random number generator.
#' @param progress (optional) If TRUE, show a progress bar while the algorithm runs.
#' @param algorithm (optional) For a recipe in the ilike language: the name of the algorithm section to run.
#' @return (invisibly) A data frame with one row per pair: Pair, MeetingTime (tau; NA for a pair stopped at the cap), Met (FALSE for such a pair) and Cost (the number of steps of one chain's kernel, counting a coupled step as two), with attributes burn_in, length, lag and cap. With a budget, also Worker, Round (the pair's place in its worker's sequence) and Kept (whether it counts), with attributes budget and workers; a pair stopped because it would have ended past its worker's budget has MeetingTime NA and Kept FALSE.
#' @export
unbiased_MCMC = function(recipe,
                         results_name = "",
                         results_path = getwd(),
                         pairs = 1,
                         burn_in = 0,
                         length = NULL,
                         lag = 1,
                         cap = NULL,
                         workers = NULL,
                         budget = NULL,
                         initial_values = list(),
                         parallel = FALSE,
                         grain_size = 1,
                         store = NULL,
                         write_factor_output = FALSE,
                         model_parameter_list = list(),
                         algorithm_parameter_list = list(),
                         external_packages = c(),
                         julia_bin_dir = "",
                         julia_required_libraries = c(),
                         verify_cpp_function_types = FALSE,
                         keep_temporary_recipe_code = FALSE,
                         seed = NULL,
                         progress = getOption("ilike.progress", interactive()),
                         algorithm = NULL)
{
  if (is.character(recipe))
    recipe = compile(filenames = recipe,
                     model_parameter_list = model_parameter_list,
                     external_packages = external_packages,
                     julia_bin_dir = julia_bin_dir,
                     julia_required_libraries = julia_required_libraries,
                     verify_cpp_function_types = verify_cpp_function_types,
                     keep_temporary_recipe_code = keep_temporary_recipe_code)
  else if (!is.list(recipe))
    stop("recipe must be a compiled ilike recipe, the filename of an ilike file, or a vector of filenames of ilike files.", call. = FALSE)

  prepared = prepare_recipe(recipe, algorithm, model_parameter_list)
  recipe = prepared$recipe
  model_parameter_list = prepared$model_parameter_list
  given = names(match.call())[-1]
  # estimator = unbiased(burn_in = k, length = l, lag = L) in the section
  settings = prepared$settings
  estimator = settings$estimator
  settings$estimator = NULL
  if (!is.null(estimator) && !(is.list(estimator) && identical(estimator$type, "unbiased")))
    stop("unbiased_MCMC: the section's estimator is not unbiased(burn_in = k, length = l, lag = L).", call. = FALSE)
  if (!is.null(estimator))
  {
    for (key in c("burn_in", "length", "lag", "cap"))
      if (!is.null(estimator[[key]]) && !(key %in% given))
        assign(key, estimator[[key]])
  }
  apply_algorithm_settings(settings, given, environment(), names(formals(sys.function())))

  whole = function(x, name, lowest)
  {
    if ((base::length(x) != 1) || !is.numeric(x) || is.na(x) || (x < lowest) || (x != round(x)))
      stop(paste0("unbiased_MCMC: ", name, " is a whole number, ", lowest, " or more."), call. = FALSE)
    as.integer(x)
  }
  pairs = whole(pairs, "pairs", 1)
  burn_in = whole(burn_in, "burn_in", 0)
  if (is.null(length))
    length = burn_in
  length = whole(length, "length", 0)
  lag = whole(lag, "lag", 1)
  if (length < burn_in)
    stop("unbiased_MCMC: length is at least burn_in.", call. = FALSE)
  if (!is.null(cap))
  {
    cap = whole(cap, "cap", 1)
    if ((cap < length) || (cap <= lag))
      stop("unbiased_MCMC: cap is at least length and more than lag.", call. = FALSE)
  }
  # a budget: each of `workers` workers runs pairs one after another until
  # their cost reaches the budget (Glynn and Heidelberger)
  if (!is.null(budget) || !is.null(workers))
  {
    if (is.null(budget) || is.null(workers))
      stop("unbiased_MCMC: budget and workers go together: each worker runs pairs until their total cost reaches the budget.",
           call. = FALSE)
    if ((base::length(budget) != 1) || !is.numeric(budget) || is.na(budget) || (budget <= 0))
      stop("unbiased_MCMC: budget is a positive number (a total cost: steps of one chain's kernel, a coupled step counting as two).",
           call. = FALSE)
    workers = whole(workers, "workers", 1)
    # (a budget in the call overrides pairs from the file; pairs and a budget
    # from the same place are refused)
    if (("pairs" %in% given) || (!is.null(settings$pairs) && !("budget" %in% given)))
      stop("unbiased_MCMC: with a budget the number of pairs is not fixed: give pairs, or budget and workers, not both.", call. = FALSE)
    if (!is.null(cap))
      stop("unbiased_MCMC: a cap cannot go with a budget (a pair that would end past its worker's budget is stopped and left out ",
           "already): remove the cap.", call. = FALSE)
    if (base::length(initial_values) > 1)
      stop("unbiased_MCMC: with a budget the number of pairs is not known in advance, so initial_values is one initial value ",
           "(for every chain).", call. = FALSE)
  }

  if (!is.null(get_method(recipe, "mcmc_termination")))
    stop("unbiased_MCMC: the algorithm has a termination, which unbiased MCMC does not use (each pair runs until its chains meet, ",
         "and to time length): remove it, or give the estimator's settings with estimator = unbiased(burn_in = ..., length = ..., lag = ...).",
         call. = FALSE)
  for (kind in c("saem", "pgd"))
    if (!is.null(recipe[[kind]]))
      stop("unbiased_MCMC: this algorithm has ", kind, "(...), which unbiased MCMC does not run.", call. = FALSE)

  recipe = prepare_parallel(recipe, parallel)
  recipe$show_progress = isTRUE(progress)
  recipe$progress_counts_iterations = TRUE
  recipe$write_factor_output = write_factor_output
  recipe = set_stored_variables(recipe, store)
  recipe$check_factor_index = FALSE
  recipe$ilike_bernoulli_factory_allowed = TRUE
  recipe$ilike_surrogates_allowed = TRUE
  recipe$mcmc_thin = 1L
  recipe$mcmc_burn_in = 0L

  if ((base::length(initial_values) > 0) && is.null(budget))
  {
    if (base::length(initial_values) == 1)
      initial_values = rep(initial_values, 2*pairs)
    else if (base::length(initial_values) != 2*pairs)
      stop("unbiased_MCMC: initial_values has one initial value (for every chain) or one per chain (two per pair).", call. = FALSE)
    check_initial_values(initial_values, recipe$declarations, model_parameter_list)
  }

  if (!is.null(budget) && (base::length(initial_values) == 1))
    check_initial_values(initial_values, recipe$declarations, model_parameter_list)
  if (!results_name == "")
    results_directory = make_results_directory(results_name, results_path)
  else
    results_directory = ""
  if (is.null(seed))
    seed = ilike_rdtsc()
  set.seed(r_seed(seed))

  mcmc_weights_method = get_method(recipe, "mcmc_weights")
  if (is.null(mcmc_weights_method))
    mcmc_weights_method = list()
  # (not used by the pairs, which have their own stopping rule)
  mcmc_termination_method = list(method = "iterations", values = list("1"))

  if ((results_directory != "") && is.null(budget))
  {
    on.exit(write_mcmc_settings(results_directory, 0, 1), add = TRUE)
    on.exit(write_padded_variables(recipe, results_directory), add = TRUE)
    on.exit(write_reparameterisation(recipe, results_directory), add = TRUE)
  }

  # the model's random variables that no move changes (from the file; none
  # when not known): a pair whose chains start apart in one is refused
  unmoved = character(0)
  if (!is.null(recipe$unmoved_variables))
    unmoved = as.character(unlist(recipe$unmoved_variables))
  # moves whose proposal the user wrote, without changes = [...]: the check is off
  if (!is.null(recipe$unknown_changes))
  {
    unknown = unique(as.character(unlist(recipe$unknown_changes)))
    message("unbiased_MCMC: move", if (base::length(unknown) > 1) "s " else " ", paste(unknown, collapse = ", "),
            " do", if (base::length(unknown) > 1) "" else "es", " not say which variables ",
            if (base::length(unknown) > 1) "they change" else "it changes",
            ", so variables that no move changes are not checked (a pair whose chains start apart in one never meets). ",
            "To check them, give such a move changes = [...], e.g. metropolis(cpp::f, changes = [theta]).")
  }

  if (!is.null(budget))
    return(invisible(unbiased_mcmc_budget(recipe, model_parameter_list, algorithm_parameter_list, initial_values,
                                          mcmc_termination_method, mcmc_weights_method, burn_in, length, lag, unmoved,
                                          workers, budget, parallel, grain_size, results_directory, seed)))

  tau = do_unbiased_mcmc(recipe,
                         model_parameter_list,
                         algorithm_parameter_list,
                         initial_values,
                         mcmc_termination_method,
                         mcmc_weights_method,
                         pairs,
                         length,
                         lag,
                         unmoved,
                         if (is.null(cap)) 0L else cap,
                         parallel,
                         grain_size,
                         results_directory,
                         seed)

  result = data.frame(Pair = seq_along(tau),
                      MeetingTime = as.integer(tau),
                      Met = !is.na(tau),
                      Cost = unbiased_cost(as.integer(tau), length, lag, cap))
  attr(result, "burn_in") = burn_in
  attr(result, "length") = length
  attr(result, "lag") = lag
  attr(result, "cap") = cap
  if (results_directory != "")
    utils::write.csv(data.frame(result, BurnIn = burn_in, Length = length, Lag = lag, Cap = if (is.null(cap)) NA_integer_ else cap),
                     file.path(dirname(results_directory), "unbiased_mcmc.csv"), row.names = FALSE)
  if (any(is.na(tau)))
    warning(paste0("unbiased_MCMC: ", sum(is.na(tau)), " of ", base::length(tau), " pairs did not meet by the cap (", cap,
                   "), so the run gives no unbiased estimate. Rerun with a larger cap, or other settings; ",
                   "load_unbiased_mcmc_output(..., capped = \"truncate\") gives a biased estimate."), call. = FALSE)
  invisible(result)
}

# (dev/algorithms/unbiased-mcmc.md UM-22) unbiased MCMC under a budget
# (Glynn and Heidelberger 1990, 1991; Jacob, O'Leary and Atchade 2020,
# section 3.3). Each worker runs pairs one after another; N_p(t) is the
# number it finishes with total cost at most the budget t, and its estimate
# is the average of its first max(1, N_p(t)) pairs: its first pair is always
# kept, even past the budget, and that makes the worker's average unbiased.
# The pairs run in rounds: round r runs the r-th pair of every worker still
# able to afford one, each round with its own seed (spaced far apart), so
# every worker's pairs are independent copies of one pair. From round 2 on
# a round is capped where the richest worker's budget would end: a pair
# that has not met by then would end past its worker's budget and is left
# out anyway, and the cap does not change the pairs that meet before it.
unbiased_mcmc_budget <- function(recipe, model_parameter_list, algorithm_parameter_list, initial_values, mcmc_termination_method,
                                 mcmc_weights_method, burn_in, length, lag, unmoved, workers, budget, parallel, grain_size,
                                 results_directory, seed)
{
  base = if (results_directory != "") dirname(results_directory) else ""
  # the largest end time a pair can have with cost at most rem
  max_end = function(rem)
    ifelse(rem >= 2*length - lag, floor((rem + lag)/2), floor(rem + lag - length))
  cost = numeric(workers)
  active = rep(TRUE, workers)
  rows = list()
  round = 0L
  while (any(active))
  {
    round = round + 1L
    who = which(active)
    n = base::length(who)
    round_cap = 0L
    if (round > 1L)
      round_cap = as.integer(max(max_end(budget - cost[who]) + 1, length, lag + 1))
    round_directory = ""
    if (base != "")
    {
      round_folder = file.path(base, paste0("round_", round))
      dir.create(round_folder)
      round_directory = file.path(round_folder, "ilike")
    }
    starts = if (base::length(initial_values) == 1) rep(initial_values, 2*n) else list()
    tau = do_unbiased_mcmc(recipe, model_parameter_list, algorithm_parameter_list, starts, mcmc_termination_method,
                           mcmc_weights_method, n, length, lag, unmoved, round_cap, parallel, grain_size, round_directory,
                           seed + (round - 1)*2^36)
    if (round_directory != "")
    {
      write_mcmc_settings(round_directory, 0, 1)
      write_padded_variables(recipe, round_directory)
      write_reparameterisation(recipe, round_directory)
    }
    tau = as.integer(tau)
    pair_cost = unbiased_cost(tau, length, lag, if (round_cap > 0L) round_cap else NULL)
    # a worker's first pair is always kept; a later one if it ends within the budget
    kept = (round == 1L) | (!is.na(tau) & (cost[who] + pair_cost <= budget))
    rows[[round]] = data.frame(Worker = who, Round = round, RoundPair = seq_len(n), MeetingTime = tau, Met = !is.na(tau),
                               Cost = pair_cost, Kept = kept)
    cost[who] = cost[who] + pair_cost
    active[who] = kept & (cost[who] + unbiased_cost(lag, length, lag, NULL) <= budget)
  }
  result = do.call(rbind, rows)
  result = data.frame(Pair = seq_len(nrow(result)), result)
  attr(result, "burn_in") = burn_in
  attr(result, "length") = length
  attr(result, "lag") = lag
  attr(result, "budget") = budget
  attr(result, "workers") = workers
  if (base != "")
    utils::write.csv(data.frame(result, BurnIn = burn_in, Length = length, Lag = lag, Cap = NA_integer_, Budget = budget,
                                Workers = workers),
                     file.path(base, "unbiased_mcmc.csv"), row.names = FALSE)
  result
}

# The cost of each pair: the number of steps of one chain's kernel, a coupled
# step counted as two; a pair stopped at the cap (tau NA) ran to the cap.
unbiased_cost <- function(tau, l, L, cap)
{
  end = tau
  if (any(is.na(tau)))
    end[is.na(tau)] = cap
  as.integer(L + 2*(end - L) + pmax(0, l - end))
}

# The settings and meeting times of a run of unbiased_MCMC (a run written
# before the cap existed has every pair met and no cap).
read_unbiased_mcmc_info <- function(results_directory)
{
  path = file.path(results_directory, "unbiased_mcmc.csv")
  if (!file.exists(path))
    stop(paste0("No unbiased MCMC run was found in ", results_directory, " (no unbiased_mcmc.csv): load it with the folder unbiased_MCMC wrote."),
         call. = FALSE)
  info = utils::read.csv(path)
  if (is.null(info$Met))
    info$Met = !is.na(info$MeetingTime)
  if (is.null(info$Cap))
    info$Cap = NA_integer_
  info
}

# The meeting times to weight by: with capped = "truncate", a pair stopped at
# the cap is treated as met there (biased); otherwise such a pair is refused.
unbiased_weighting_times <- function(tau, cap, capped, caller)
{
  capped = match.arg(capped, c("refuse", "truncate"))
  missing = which(is.na(tau))
  if (base::length(missing) == 0)
    return(tau)
  if (capped == "refuse")
    stop(paste0(caller, ": pair", if (base::length(missing) > 1) "s " else " ", paste(missing, collapse = ", "),
                " did not meet by the cap, so there is no unbiased estimate. Rerun with a larger cap, or give capped = \"truncate\" ",
                "for the truncated estimate (each such pair treated as met at the cap), which is biased."), call. = FALSE)
  warning(paste0(caller, ": pair", if (base::length(missing) > 1) "s " else " ", paste(missing, collapse = ", "),
                 " did not meet by the cap; they are treated as met at the cap (", cap, "), so the estimate is biased."), call. = FALSE)
  tau[missing] = cap
  tau
}

# The weights of the signed measure of one pair (Atchade & Jacob 2024,
# section 2.4): for X's states at times t, and Y's at times s.
unbiased_weights_x <- function(t, tau, k, l, L)
{
  v = function(t) (floor((t - k)/L) - ceiling(pmax(L, t - l)/L) + 1)/(l - k + 1)
  w = ifelse((t >= k) & (t <= l), 1/(l - k + 1), 0)
  correct = (t >= k + L) & (t <= tau - 1)
  w[correct] = w[correct] + v(t[correct])
  w
}

unbiased_weights_y <- function(s, tau, k, l, L)
{
  v = function(t) (floor((t - k)/L) - ceiling(pmax(L, t - l)/L) + 1)/(l - k + 1)
  w = rep(0, base::length(s))
  correct = (s >= k) & (s + L <= tau - 1)
  w[correct] = -v(s[correct] + L)
  w
}

#' Load the output of unbiased MCMC
#'
#' Reads the chains written by unbiased_MCMC as the atoms of the unbiased
#' signed measure: each stored state of each chain with its weight. For one
#' pair the weights sum to one; some are negative (those of the bias
#' correction). The sum over a pair's atoms of Weight times h(Value) is the
#' unbiased estimate H of that pair (see unbiased_estimate).
#'
#' @param results_directory The folder unbiased_MCMC wrote (its results_name, in its results_path).
#' @param nonzero (optional) If TRUE (the default), keep only the atoms whose weight is not zero (the states before the burn-in, and the states of Y beyond the bias correction, have weight zero).
#' @param capped (optional) What to do when some pairs did not meet by the cap of unbiased_MCMC: "refuse" (the default: there is no unbiased estimate) or "truncate" (weight each such pair as if it met at the cap; the estimate is then biased, and a warning says so).
#' @return A data frame with columns Pair, Chain ("X" or "Y"), Time (0 is the starting state), Weight, ParameterName, Dimension and Value, with attributes burn_in, length, lag, cap, meeting_times (NA for a pair stopped at the cap) and truncated (TRUE when such pairs were weighted as met at the cap).
#' @export
load_unbiased_mcmc_output <- function(results_directory, nonzero = TRUE, capped = "refuse")
{
  info = read_unbiased_mcmc_info(results_directory)
  if (!is.null(info$Budget) && !is.na(info$Budget[1]))
    return(load_unbiased_mcmc_budget_output(results_directory, info, nonzero))
  k = info$BurnIn[1]
  l = info$Length[1]
  L = info$Lag[1]
  cap = info$Cap[1]
  weighting = unbiased_weighting_times(info$MeetingTime, cap, capped, "load_unbiased_mcmc_output")
  output = load_mcmc_output(results_directory)
  chain = as.integer(output$Chain)
  pair = (chain + 1L) %/% 2L
  is_x = (chain %% 2L) == 1L
  time = as.integer(output$Iteration) - 1L
  tau = weighting[pair]
  weight = numeric(nrow(output))
  weight[is_x] = unbiased_weights_x(time[is_x], tau[is_x], k, l, L)
  weight[!is_x] = unbiased_weights_y(time[!is_x], tau[!is_x], k, l, L)
  result = data.frame(Pair = pair,
                      Chain = ifelse(is_x, "X", "Y"),
                      Time = time,
                      Weight = weight,
                      ParameterName = output$ParameterName,
                      Dimension = output$Dimension,
                      Value = output$Value,
                      stringsAsFactors = FALSE)
  if (nonzero)
    result = result[result$Weight != 0, , drop = FALSE]
  rownames(result) = NULL
  attr(result, "burn_in") = k
  attr(result, "length") = l
  attr(result, "lag") = L
  attr(result, "cap") = if (is.na(cap)) NULL else cap
  attr(result, "meeting_times") = info$MeetingTime
  attr(result, "truncated") = any(is.na(info$MeetingTime))
  attr(result, "nonzero") = nonzero
  result
}

# (UM-22) a run under a budget: the kept pairs of every round, numbered 1, 2,
# ... in the order of unbiased_mcmc.csv, with each one's worker
load_unbiased_mcmc_budget_output <- function(results_directory, info, nonzero)
{
  k = info$BurnIn[1]
  l = info$Length[1]
  L = info$Lag[1]
  kept = info[info$Kept, , drop = FALSE]
  parts = list()
  # (UM-24) every round has the same recipe: when round 1's file has no
  # padded or reparameterised variables, the later rounds open only their
  # output (their chains have no burn-in or thinning to read)
  rounds = sort(unique(kept$Round))
  extras = TRUE
  first_file = padded_output_file(file.path(results_directory, "round_1"))
  if (first_file != "")
  {
    h5f = hdf5r::H5File$new(first_file, mode = "r")
    extras = any(c("padded_variables", "reparameterised_names") %in% hdf5r::h5attr_names(h5f))
    h5f$close_all()
  }
  ilike_loading$no_reparameterisation = NULL
  on.exit(ilike_loading$no_reparameterisation <- NULL, add = TRUE)
  for (r in rounds)
  {
    folder = file.path(results_directory, paste0("round_", r))
    if ((r == 1) || extras)
      output = load_mcmc_output(folder)
    else
    {
      ilike_loading$no_reparameterisation = TRUE
      output = load_smc_output(results_directory = folder, ggmcmc = FALSE, ggsmc = FALSE, ilike.output = TRUE, as.mcmc = TRUE)
      ilike_loading$no_reparameterisation = NULL
    }
    chain = as.integer(output$Chain)
    round_pair = (chain + 1L) %/% 2L
    in_round = kept[kept$Round == r, , drop = FALSE]
    pair = match(round_pair, in_round$RoundPair)
    rows = !is.na(pair)
    output = output[rows, , drop = FALSE]
    chain = chain[rows]
    pair = match(in_round$Pair[pair[rows]], kept$Pair)
    is_x = (chain %% 2L) == 1L
    time = as.integer(output$Iteration) - 1L
    tau = kept$MeetingTime[pair]
    weight = numeric(nrow(output))
    weight[is_x] = unbiased_weights_x(time[is_x], tau[is_x], k, l, L)
    weight[!is_x] = unbiased_weights_y(time[!is_x], tau[!is_x], k, l, L)
    parts[[base::length(parts) + 1]] = data.frame(Pair = pair, Chain = ifelse(is_x, "X", "Y"), Time = time, Weight = weight,
                                                  ParameterName = output$ParameterName, Dimension = output$Dimension,
                                                  Value = output$Value, stringsAsFactors = FALSE)
  }
  result = do.call(rbind, parts)
  result = result[order(result$Pair), , drop = FALSE]
  if (nonzero)
    result = result[result$Weight != 0, , drop = FALSE]
  rownames(result) = NULL
  attr(result, "burn_in") = k
  attr(result, "length") = l
  attr(result, "lag") = L
  attr(result, "meeting_times") = kept$MeetingTime
  attr(result, "truncated") = FALSE
  attr(result, "nonzero") = nonzero
  attr(result, "worker") = kept$Worker
  attr(result, "cost") = kept$Cost
  attr(result, "workers") = info$Workers[1]
  attr(result, "budget") = info$Budget[1]
  result
}

#' Unbiased estimates from unbiased MCMC
#'
#' The unbiased estimate of the posterior expectation of a function of the
#' parameters, from the output of load_unbiased_mcmc_output: each pair's
#' estimate H (the sum over its stored states of the state's Weight times the
#' function's value there), their mean, its standard error (the pairs'
#' standard deviation over the square root of their number) and a confidence
#' interval from the central limit theorem over pairs. With several pairs the
#' interval is valid as their number grows.
#'
#' The function is either h of one element of one variable (give parameter,
#' and dimension), or, with parameter left out, h of the whole state: then h
#' takes a named list with one entry per stored variable (its values in the
#' order of their Dimension; a matrix's elements column by column) and returns
#' one number, e.g. `h = function(s) s$a * s$b[2]`, or
#' `h = function(s) as.numeric(all(s$theta > 0))` for a probability.
#'
#' @param output The output of load_unbiased_mcmc_output (or the folder unbiased_MCMC wrote).
#' @param parameter (optional) The name of the variable. Leave it out to give h as a function of the whole state.
#' @param dimension (optional) The element of the variable (default 1).
#' @param h (optional) With parameter: a function applied to the element's values (default: the identity, giving the posterior mean); it must act elementwise on a vector. Without parameter: a function of a state (a named list of the stored variables) returning one number.
#' @param level (optional) The confidence level of the interval (default 0.95).
#' @param capped (optional) When output is a folder: as in load_unbiased_mcmc_output, "refuse" (the default) or "truncate" for a run with pairs stopped at the cap.
#' @return A data frame with one row: Estimate, StandardError, Lower, Upper and Pairs, with attributes per_pair (each pair's H) and truncated (TRUE for the biased, truncated estimate). For a run with a budget, the estimate is the average over workers of each worker's average of its kept pairs, the standard error comes from the workers' spread, the data frame also has Workers and StandardErrorLargeBudget, and the attribute per_worker holds each worker's average. StandardError (from the workers' spread, which gives the interval) suits many workers; StandardErrorLargeBudget (from the pairs' spread and mean cost) suits few workers with budgets large compared with a pair's cost.
#' @export
unbiased_estimate <- function(output, parameter = NULL, dimension = 1, h = identity, level = 0.95, capped = "refuse")
{
  if (is.character(output) && (base::length(output) == 1))
    output = load_unbiased_mcmc_output(output, capped = capped)
  meeting_times = attr(output, "meeting_times")
  if (is.null(meeting_times) || !all(c("Pair", "Chain", "Time", "Weight", "ParameterName", "Dimension", "Value") %in% names(output)))
    stop("unbiased_estimate: give the output of load_unbiased_mcmc_output.", call. = FALSE)
  P = base::length(meeting_times)
  if (!is.null(parameter))
  {
    rows = (output$ParameterName == parameter) & (output$Dimension == dimension)
    if (!any(rows))
      stop(paste0("unbiased_estimate: the output has no element ", dimension, " of ", parameter, "."), call. = FALSE)
    contributions = output$Weight[rows]*h(output$Value[rows])
    pairs = output$Pair[rows]
  }
  else
  {
    if (!is.function(h) || identical(h, identity))
      stop("unbiased_estimate: give parameter (a variable's name), or h as a function of the whole state, e.g. h = function(s) s$a * s$b.",
           call. = FALSE)
    if (!missing(dimension))
      stop("unbiased_estimate: dimension goes with parameter; with h a function of the whole state, h picks the elements.", call. = FALSE)
    state = unbiased_states(output)
    values = vapply(state$states, function(s) {
      v = h(s)
      if ((base::length(v) != 1) || !is.numeric(v) && !is.logical(v))
        stop("unbiased_estimate: h(state) returns one number.", call. = FALSE)
      as.numeric(v)
    }, numeric(1))
    contributions = state$weight*values
    pairs = state$pair
  }
  H = as.numeric(tapply(contributions, factor(pairs, levels = seq_len(P)), sum))
  H[is.na(H)] = 0
  worker = attr(output, "worker")
  if (!is.null(worker))
  {
    # (a run under a budget) each worker's average of its kept pairs, then
    # their average: unbiased; the standard error from the workers' spread
    W = attr(output, "workers")
    per_worker = as.numeric(tapply(H, factor(worker, levels = seq_len(W)), mean))
    estimate = mean(per_worker)
    se = if (W > 1) stats::sd(per_worker)/sqrt(W) else NA_real_
    # (UM-23) the standard error for a fixed number of workers as the budget t
    # grows (Glynn and Heidelberger 1991; Jacob, O'Leary and Atchade 2020,
    # section 3.3): sigma_2^2 = (mean over workers of their mean cost) times
    # (mean over workers of their mean of H^2, less the estimate squared),
    # and the standard error sigma_2/sqrt(W t)
    cost = attr(output, "cost")
    se_budget = NA_real_
    if (!is.null(cost))
    {
      by_worker = factor(worker, levels = seq_len(W))
      mean_cost = mean(as.numeric(tapply(cost, by_worker, mean)))
      second_moment = mean(as.numeric(tapply(H^2, by_worker, mean)))
      se_budget = sqrt(max(0, mean_cost*(second_moment - estimate^2))/(W*attr(output, "budget")))
    }
  }
  else
  {
    estimate = mean(H)
    se = if (P > 1) stats::sd(H)/sqrt(P) else NA_real_
  }
  z = stats::qnorm(1 - (1 - level)/2)
  result = data.frame(Estimate = estimate, StandardError = se, Lower = estimate - z*se, Upper = estimate + z*se, Pairs = P)
  if (!is.null(worker))
  {
    result$Workers = attr(output, "workers")
    result$StandardErrorLargeBudget = se_budget
    attr(result, "per_worker") = per_worker
  }
  attr(result, "per_pair") = H
  attr(result, "truncated") = isTRUE(attr(output, "truncated"))
  result
}

# The stored states of a loaded unbiased MCMC output, one per (pair, chain,
# time): each a named list of the variables (values by Dimension), with the
# state's weight and pair. When every state stores the same elements (the usual
# case) the values are cut from one matrix; otherwise state by state.
unbiased_states <- function(output)
{
  o = order(output$Pair, output$Chain, output$Time, output$ParameterName, output$Dimension)
  output = output[o, , drop = FALSE]
  key = paste(output$Pair, output$Chain, output$Time, sep = ":")
  first = !duplicated(key)
  n = sum(first)
  per_state = base::length(key)/n
  layout = paste(output$ParameterName, output$Dimension)
  same = (per_state == round(per_state)) && all(rle(key)$lengths == per_state) &&
         all(matrix(layout, nrow = per_state) == layout[seq_len(per_state)])
  if (same)
  {
    M = matrix(output$Value, nrow = n, ncol = per_state, byrow = TRUE)
    names_one = output$ParameterName[seq_len(per_state)]
    columns = split(seq_len(per_state), factor(names_one, levels = unique(names_one)))
    states = lapply(seq_len(n), function(i) lapply(columns, function(cols) M[i, cols]))
  }
  else
  {
    groups = split(seq_along(key), factor(key, levels = unique(key)))
    states = lapply(groups, function(rows) {
      split(output$Value[rows], factor(output$ParameterName[rows], levels = unique(output$ParameterName[rows])))
    })
    names(states) = NULL
  }
  list(states = states, weight = output$Weight[first], pair = output$Pair[first])
}

#' Meeting times of unbiased MCMC
#'
#' The meeting time of each pair of a run of unbiased_MCMC, and its cost.
#'
#' @param output The output of load_unbiased_mcmc_output, or the folder unbiased_MCMC wrote.
#' @return A data frame with columns Pair, MeetingTime (NA for a pair stopped at the cap), Met and Cost (the number of steps of one chain's kernel, counting a coupled step as two), with attributes burn_in, length, lag and cap. For a run with a budget, also Worker, and (from the folder) Round and Kept.
#' @export
meeting_times <- function(output)
{
  if (is.character(output) && (base::length(output) == 1))
  {
    info = read_unbiased_mcmc_info(output)
    result = info[, intersect(c("Pair", "Worker", "Round", "MeetingTime", "Met", "Cost", "Kept"), names(info))]
    attr(result, "burn_in") = info$BurnIn[1]
    attr(result, "length") = info$Length[1]
    attr(result, "lag") = info$Lag[1]
    attr(result, "cap") = if (is.na(info$Cap[1])) NULL else info$Cap[1]
    return(result)
  }
  tau = attr(output, "meeting_times")
  if (is.null(tau))
    stop("meeting_times: give the output of load_unbiased_mcmc_output, or the folder unbiased_MCMC wrote.", call. = FALSE)
  L = attr(output, "lag")
  l = attr(output, "length")
  cap = attr(output, "cap")
  result = data.frame(Pair = seq_along(tau), MeetingTime = tau, Met = !is.na(tau), Cost = unbiased_cost(tau, l, L, cap))
  if (!is.null(attr(output, "worker")))
    result = data.frame(Pair = result$Pair, Worker = attr(output, "worker"), result[, -1])
  attr(result, "burn_in") = attr(output, "burn_in")
  attr(result, "length") = l
  attr(result, "lag") = L
  attr(result, "cap") = cap
  result
}

#' Convergence bounds from unbiased MCMC's meeting times
#'
#' Upper bounds on how far the chain's distribution at time k is from the
#' posterior, from the meeting times of lagged coupled pairs (Biswas, Jacob and
#' Vanetti 2019; Atchade and Jacob 2024, section 3.1), for every k: the total
#' variation distance |pi_k - pi|_TV is at most the average over pairs of
#' max(0, ceiling((tau - L - k)/L)), and the 1-Wasserstein distance (Euclidean,
#' over the variables stored) is at most the average over pairs of the sum over
#' j >= 1 with k + jL < tau of |X_(k + jL) - Y_(k + (j - 1)L)|. Both are zero
#' from max(tau) - L on. A larger lag usually gives tighter bounds.
#'
#' The bounds are estimates from the pairs run: with a multimodal target and
#' every chain started in one mode, the chains can meet quickly in that mode
#' and the bounds can be small and wrong. Start the chains spread out.
#'
#' For a run with a budget (workers and budget in unbiased_MCMC), the bounds
#' come from each worker's first pair only: a worker's later pairs were kept
#' only when they ended within its budget, so their meeting times are not a
#' sample of the meeting time, while its first pair always ran to its end.
#'
#' @param output The folder unbiased_MCMC wrote; or the output of load_unbiased_mcmc_output (loaded with nonzero = FALSE for the Wasserstein bound); or the data frame unbiased_MCMC returns (meeting times only: the total variation bound alone).
#' @param k (optional) The times at which to give the bounds (default: 0 to max(tau) - L).
#' @return A data frame with columns k, TV (the bound, which can exceed 1), TVBound (min(1, TV)) and, when the chains are available, W1.
#' @export
coupling_bounds <- function(output, k = NULL)
{
  # (UM-22, UM-23) a run under a budget keeps a worker's later pairs only
  # when they end in time, so those meeting times are short-biased; each
  # worker's first pair is always run to its end and kept, so the bounds come
  # from those (pairs 1, ..., workers of the loaded output, in worker order;
  # round 1 of what unbiased_MCMC returns)
  first_pairs = NULL
  chains = NULL
  if (is.character(output) && (base::length(output) == 1))
  {
    chains = suppressWarnings(load_unbiased_mcmc_output(output, nonzero = FALSE, capped = "truncate"))
    tau = attr(chains, "meeting_times")
    L = attr(chains, "lag")
    first_pairs = attr(chains, "workers")
  }
  else if (is.data.frame(output) && ("MeetingTime" %in% names(output)))
  {
    tau = output$MeetingTime
    L = attr(output, "lag")
    if ("Round" %in% names(output))
      tau = tau[output$Round == 1]
  }
  else if (is.data.frame(output) && !is.null(attr(output, "meeting_times")))
  {
    tau = attr(output, "meeting_times")
    L = attr(output, "lag")
    first_pairs = attr(output, "workers")
    if (!isTRUE(attr(output, "nonzero")))
      chains = output
  }
  else
    stop("coupling_bounds: give the folder unbiased_MCMC wrote, the output of load_unbiased_mcmc_output, or what unbiased_MCMC returns.",
         call. = FALSE)
  if (!is.null(first_pairs))
  {
    tau = tau[seq_len(first_pairs)]
    if (!is.null(chains))
      chains = chains[chains$Pair <= first_pairs, , drop = FALSE]
  }
  if (is.null(L))
    stop("coupling_bounds: the lag of the run is not known.", call. = FALSE)
  if (any(is.na(tau)))
    stop("coupling_bounds: some pairs did not meet by the cap, and the bounds need every meeting time. Rerun with a larger cap.",
         call. = FALSE)
  if (is.null(k))
    k = 0:max(0, max(tau) - L)
  TV = sapply(k, function(kk) mean(pmax(0, ceiling((tau - L - kk)/L))))
  result = data.frame(k = k, TV = TV, TVBound = pmin(1, TV))
  if (!is.null(chains))
  {
    key = paste(chains$ParameterName, chains$Dimension)
    P = base::length(tau)
    # each pair's distances d_t = |X_t - Y_(t - L)|, t = L, ..., tau - 1
    distances = vector("list", P)
    for (p in seq_len(P))
    {
      d = numeric(0)
      if (tau[p] > L)
      {
        rows = chains$Pair == p
        x_rows = rows & (chains$Chain == "X") & (chains$Time >= L) & (chains$Time <= tau[p] - 1)
        y_rows = rows & (chains$Chain == "Y") & (chains$Time <= tau[p] - 1 - L)
        X = tapply(chains$Value[x_rows], list(chains$Time[x_rows], key[x_rows]), sum)
        Y = tapply(chains$Value[y_rows], list(chains$Time[y_rows] + L, key[y_rows]), sum)
        columns = intersect(colnames(X), colnames(Y))
        times = as.character(L:(tau[p] - 1))
        difference = X[times, columns, drop = FALSE] - Y[times, columns, drop = FALSE]
        d = sqrt(rowSums(difference^2, na.rm = TRUE))
      }
      distances[[p]] = d
    }
    result$W1 = sapply(k, function(kk)
      mean(sapply(seq_len(P), function(p) {
        if (tau[p] <= L)
          return(0)
        t = kk + L*seq_len(max(0, ceiling((tau[p] - kk)/L)))
        t = t[t <= tau[p] - 1]
        sum(distances[[p]][t - L + 1])
      })))
  }
  result
}

#' Choose the settings of unbiased MCMC from a pilot run
#'
#' Runs pairs of coupled chains with lag 1 to their meeting times only
#' (burn_in = length = 0; nothing is written), and suggests the settings of the
#' guideline of Atchade and Jacob (2024, section 2.5): burn_in the given
#' quantile of tau - 1 (rounded up), lag = burn_in (at least 1) and length = 10
#' burn_in. With these the estimator is nearly as efficient as MCMC.
#'
#' @param recipe A compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param pairs (optional) The number of pairs of the pilot (default 100).
#' @param quantile (optional) The quantile of tau - 1 that sets burn_in (default 0.99).
#' @param ... Other arguments of unbiased_MCMC (such as algorithm, initial_values, seed, parallel or model_parameter_list); not burn_in, length, lag or results_name.
#' @return A list: burn_in, length and lag (the suggested settings), meeting_times (the pilot's, as unbiased_MCMC returns them) and bounds (the total variation bound of the pilot, from coupling_bounds).
#' @export
tune_unbiased_MCMC <- function(recipe, pairs = 100, quantile = 0.99, ...)
{
  extra = list(...)
  taken = intersect(names(extra), c("burn_in", "length", "lag", "results_name", "results_path"))
  if (base::length(taken) > 0)
    stop(paste0("tune_unbiased_MCMC: ", paste(taken, collapse = ", "), " is set by the pilot (lag 1, burn_in and length 0, nothing written)."),
         call. = FALSE)
  if ((base::length(quantile) != 1) || !is.numeric(quantile) || !(quantile > 0) || !(quantile < 1))
    stop("tune_unbiased_MCMC: quantile is between 0 and 1.", call. = FALSE)
  pilot = do.call(unbiased_MCMC, c(list(recipe, pairs = pairs, burn_in = 0, length = 0, lag = 1), extra))
  if (any(is.na(pilot$MeetingTime)))
    stop("tune_unbiased_MCMC: some pilot pairs did not meet by the cap, so the quantile of the meeting times is not known. ",
         "Rerun with a larger cap.", call. = FALSE)
  k = as.integer(ceiling(stats::quantile(pilot$MeetingTime - 1, quantile, names = FALSE)))
  list(burn_in = k, length = 10L*k, lag = max(k, 1L), meeting_times = pilot, bounds = coupling_bounds(pilot))
}
