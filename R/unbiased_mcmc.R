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
#' exchange moves, gibbs moves and moves on elements,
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
#' (coupling = reflection, maximal, maximal(eta = e) or common;
#' reflection(accept = maximal) and maximal(accept = maximal) also couple the
#' accept decisions so that the whole step's coupling is maximal, Wang,
#' O'Leary and Jacob 2021; for
#' hmc(..., sampling = multinomial), w2 couples its chosen point by optimal
#' transport instead of maximally). For a Gaussian random walk (norm_rw,
#' mvnorm_rw), coupling = gcrn or gcrefl (Papp and Sherlock 2024) couples the
#' two proposals along the target's gradient at each chain's point, so that
#' the chains tend to accept together and contract, which the default
#' reflection-maximal coupling does poorly for targets that are much longer
#' in some directions than others, in many dimensions; once the chains are
#' within a distance d of each other (in units of the proposal's standard
#' deviations, switch = d, default 1) the reflection-maximal coupling makes
#' them meet. gcrn moves both chains the same amount along their own
#' gradients; gcrefl starts from the reflection and corrects it along the
#' gradients. They need the target's gradient (one more gradient per chain
#' and step). Likelihoods
#' that are estimates (an inner particle filter or importance sampler, a
#' simulator) are given the same random numbers in both chains, so that the
#' chains can meet (Middleton et al. 2020). Gibbs moves and moves on
#' elements are coupled element by element: each element's two draws (over
#' its states, from its normal, gamma, inverse gamma or beta conditional, or
#' a random-walk step) come from a maximal coupling of the two chains' laws;
#' with coupling = common on the move they use the same random numbers (the
#' same quantile of each chain's law), and with coupling =
#' maximal_then_common they are coupled maximally until the first element
#' whose two values differ, then by common random numbers for the rest of
#' the scan (Biswas, Bhattacharya, Jacob and Johndrow 2022). gibbs on a
#' whole vector with a normal conditional uses the same normal numbers in
#' both chains while their conditionals differ, and the maximal coupling once
#' they agree up to rounding. bps and boomerang moves (with refresh above 0)
#' are coupled at their velocity refreshments, which happen at the same times
#' in both chains: each new pair of velocities is drawn so that the chains
#' aim at the same point with positive probability, and when neither bounces
#' before the next refreshment they meet there, positions and velocities
#' (Corenflos, Sutton and Chopin 2025, Scandinavian Journal of Statistics 52,
#' 1932-1974). zig_zag is refused.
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
#' step makes a new state (multiple try, averaged and other latent-variable moves, jumps), other kinds
#' of moves, proposals on a
#' transformed scale (except with coupling = common) and estimates whose
#' random numbers the coupling cannot reach are refused, with the reason.
#'
#' Choosing the settings: run a few hundred pairs with lag = 1, burn_in = 0
#' and length = 0 (meeting times only); then set burn_in to a large quantile
#' (e.g. 99%) of tau - lag, lag = burn_in and length = 10 * burn_in.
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
#' @param tau_one (optional) If TRUE (default FALSE), for a single independent_mh or pimh move with lag 1: both chains start at independent draws from the move's proposal (for pimh, a run of the filter and a path drawn from it), and X's first step proposes Y_0, so that the chains can meet at the first step (Deligiannidis, Jacob, Khribch and Wang 2024, Algorithm 4); with a good proposal most pairs then cost one step of each chain. The variables the move draws are drawn from its proposal at the start whatever initial_values says; initial_values give the others, which should be the same in every chain.
#' @param initial_values (optional) A list of initial values: one (every chain starts there), or one per chain (two per pair: X then Y of each pair). With a section's sequence = parameter(s, ...), s is held at the value each chain starts with (both chains of a pair the same), which initial_values must give. If not given, each chain starts at an independent draw from the recipe's is_proposal, or from the prior if it has none. The estimate is unbiased only if the X and Y chains start from the same distribution, so with one value per chain the X chains' values and the Y chains' must be the same values, in any order across pairs (otherwise the run is refused): to start from draws x_1, ..., x_n of your own, start the X chain of pair p at x_p and its Y chain at another pair's draw, e.g. x_(p + 1) (x_1 for the last pair).
#' @param parallel (optional) If TRUE, chunks of grain_size pairs run in parallel threads; the results are those of the sequential run with the same seed and grain_size.
#' @param grain_size (optional) The number of pairs run together, each chunk with its own random-number stream (default 1).
#' @param store (optional) The names of the variables to write (default NULL: every variable).
#' @param write_factor_output (optional) If TRUE, write each point's factor outputs; FALSE (the default) writes only the points.
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param external_packages (optional) A vector of names of other R packages the functions rely on.
#' @param julia_bin_dir (optional) The directory containing the Julia bin file - only needed if Julia functions are used.
#' @param julia_required_libraries (optional) Vector of strings, each of which is a Julia packge that will be installed and loaded.
#' @param verify_cpp_function_types (optional) If TRUE, check the types of the parameters of user-defined .cpp functions.
#' @param keep_temporary_recipe_code (optional) If TRUE, the .cpp file generated for compilation is kept, in R's temporary folder (tempdir()), and a message gives its path.
#' @param seed (optional) The seed for the random number generator.
#' @param progress (optional) If TRUE, show a progress bar while the algorithm runs.
#' @param algorithm (optional) For a recipe in the ilike language: the name of the algorithm section to run.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param algorithm_parameter_list Replaced by \code{constants}: a call with it stops with a message.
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
                         constants = list(),
                         external_packages = c(),
                         julia_bin_dir = "",
                         julia_required_libraries = c(),
                         verify_cpp_function_types = FALSE,
                         keep_temporary_recipe_code = FALSE,
                         seed = NULL,
                         progress = getOption("ilike.progress", interactive()),
                         algorithm = NULL,
                         tau_one = FALSE,
                         model_parameter_list,
                         algorithm_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  if (is.character(recipe))
    recipe = compile(filenames = recipe,
                     constants = constants,
                     external_packages = external_packages,
                     julia_bin_dir = julia_bin_dir,
                     julia_required_libraries = julia_required_libraries,
                     verify_cpp_function_types = verify_cpp_function_types,
                     keep_temporary_recipe_code = keep_temporary_recipe_code)
  else if (!is.list(recipe))
    stop("recipe must be a compiled ilike recipe, the filename of an ilike file, or a vector of filenames of ilike files.", call. = FALSE)

  prepared = prepare_recipe(recipe, algorithm, constants)
  recipe = prepared$recipe
  constants = prepared$constants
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

  # (UM-28) an annealing sequence in the section: its factors held at each
  # chain's power, the sequence's variable given in initial_values (which no
  # move changes); any other sequence is refused
  annealing = get_smc_sequences(recipe, constants)
  # (path-sampling.md PS-10) sequence = parameter(s, ...): s held at the value
  # each pair starts with (both chains the same; no move changes it)
  if (!is.null(annealing) && (base::length(annealing$sequences) == 1) &&
      identical(as.character(annealing$sequences[[1]]$builtin), "parameter"))
  {
    s_name = as.character(annealing$sequences[[1]]$arguments[[1]])
    if ((base::length(initial_values) == 0) ||
        any(vapply(initial_values, function(v) (base::length(v[[s_name]]) == 0) || any(!is.finite(as.numeric(v[[s_name]]))), logical(1))))
      stop("unbiased_MCMC: the section's sequence = parameter(", s_name, ", ...) is held at the value each pair starts with: give ",
           s_name, " in initial_values (both chains of a pair at the same value).", call. = FALSE)
    if (base::length(initial_values) == 2*pairs)
      for (p in seq_len(pairs))
        if (!isTRUE(all.equal(as.numeric(initial_values[[2*p - 1]][[s_name]]), as.numeric(initial_values[[2*p]][[s_name]]))))
          stop("unbiased_MCMC: the two chains of pair ", p, " start at different values of ", s_name, ", which they hold (no move ",
               "changes it): give both the same value.", call. = FALSE)
    annealing = NULL
  }
  if (!is.null(annealing))
  {
    kinds = vapply(annealing$sequences, function(s) as.character(s$builtin), character(1))
    if (any(!(kinds %in% c("annealing", "tempering"))) || (base::length(kinds) != 1))
      stop("unbiased_MCMC: the section's sequence is ", paste(kinds, collapse = ", "), "; unbiased MCMC takes one annealing(power, ..., ",
           "factors = [...]) sequence, whose factors it holds at the power each chain starts with (give power in initial_values).",
           call. = FALSE)
    power_name = as.character(annealing$sequences[[1]]$arguments[[1]])
    if ((base::length(initial_values) == 0) || any(vapply(initial_values, function(v) is.null(v[[power_name]]), logical(1))))
      stop("unbiased_MCMC: the section anneals its factors (sequence = annealing(", power_name, ", ...)): give the power each chain ",
           "holds them at in initial_values (", power_name, " = ...; both chains of a pair at the same power), or use ",
           "path_sampling(), which estimates the evidence from pairs at random powers.", call. = FALSE)
    for (v in initial_values)
      if ((base::length(v[[power_name]]) != 1) || !is.numeric(v[[power_name]]) || !is.finite(v[[power_name]]) || (v[[power_name]] < 0))
        stop("unbiased_MCMC: ", power_name, " in initial_values is a power, a number 0 or more.", call. = FALSE)
    # the power under a name of its own: the chains are run by the SMC
    # machinery, whose default sequence sets a variable called power to 1 in
    # every particle (the power is not a model variable, and is not written)
    internal = "ilike_unbiased_power"
    annealing$sequences[[1]]$arguments[[1]] = internal
    initial_values = lapply(initial_values, function(v) { v[[internal]] = v[[power_name]]; v[[power_name]] = NULL; v })
    recipe$ilike_held_annealing = annealing
  }

  # (unbiased-mcmc.md UM-38; Deligiannidis, Jacob, Khribch and Wang 2024, Alg.
  # 4) tau = 1 possible: both chains start from the move's independent
  # proposal, and X's first proposal is Y_0
  if (!(is.logical(tau_one) && (base::length(tau_one) == 1) && !is.na(tau_one)))
    stop("unbiased_MCMC: tau_one is TRUE or FALSE.", call. = FALSE)
  # (the variables the move draws are drawn from its proposal at the start;
  # initial_values give the others, which should be the same in every chain)
  if (tau_one)
    recipe$ilike_tau_one = TRUE
  if (!is.null(get_method(recipe, "mcmc_termination")))
    stop("unbiased_MCMC: the algorithm has a termination, which unbiased MCMC does not use (each pair runs until its chains meet, ",
         "and to time length): remove it, or give the estimator's settings with estimator = unbiased(burn_in = ..., length = ..., lag = ...).",
         call. = FALSE)
  for (kind in c("saem", "pgd"))
    if (!is.null(recipe[[kind]]))
      stop("unbiased_MCMC: this algorithm has ", kind, "(...), which unbiased MCMC does not run.", call. = FALSE)

  recipe = ignore_smc_adapt(recipe, "unbiased_MCMC")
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
    check_initial_values(initial_values, recipe$declarations, constants)
    # (UM-28) path_sampling's starts are independent draws from the prior,
    # which the check cannot tell from chosen values
    if (!isTRUE(recipe$ilike_starts_are_draws))
      check_unbiased_starts(initial_values)
  }

  if (!is.null(budget) && (base::length(initial_values) == 1))
    check_initial_values(initial_values, recipe$declarations, constants)
  weights = get_method(recipe, "mcmc_weights")
  prepared_run("unbiased_MCMC", algorithm = algorithm, settings = prepared$settings, recipe = recipe, constants = constants, algorithm_parameters = list(),
               fixed = list(), pairs = pairs, burn_in = burn_in, length = length, lag = lag, cap = cap, workers = workers, budget = budget,
               tau_one = tau_one, initial_values = initial_values, weights = if (is.null(weights)) list() else weights, seed = seed)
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
    return(invisible(unbiased_mcmc_budget(recipe, constants, initial_values,
                                          mcmc_termination_method, mcmc_weights_method, burn_in, length, lag, unmoved,
                                          workers, budget, parallel, grain_size, results_directory, seed)))

  tau = do_unbiased_mcmc(recipe,
                         constants,
                         proposal_constants(recipe, constants),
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
unbiased_mcmc_budget <- function(recipe, constants, initial_values, mcmc_termination_method,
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
    tau = do_unbiased_mcmc(recipe, constants, proposal_constants(recipe, constants), starts, mcmc_termination_method,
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
# (UM-27.1) The X chains' starting values and the Y chains' must be the same
# values, in any order across pairs. The estimator telescopes: averaged over
# pairs, E[H] = m_k + sum_j (m_(k + jL) - m'_(k + (j - 1)L)), where m_t is the
# average over pairs of E[h(X_t)] and m'_t that of E[h(Y_t)]. With the same
# starting values m' = m, the sum telescopes to pi(h) exactly; with different
# ones it does not, and the estimate (and the coupling bounds) are biased.
check_unbiased_starts <- function(initial_values)
{
  if (base::length(initial_values) < 2)
    return(invisible(NULL))
  key = vapply(initial_values, function(v) {
    v = v[order(names(v))]
    paste(deparse(lapply(v, function(e) if (is.numeric(e)) as.numeric(e) else e), control = "digits17"), collapse = "")
  }, character(1))
  is_x = rep(c(TRUE, FALSE), base::length(key)/2)
  if (!identical(sort(key[is_x]), sort(key[!is_x])))
    stop("unbiased_MCMC: the X chains and the Y chains must start from the same values (in any order across pairs), or the ",
         "estimate is biased. Give one initial value for every chain; or, to start from draws x_1, ..., x_n of your own, start ",
         "the X chain of pair p at x_p and its Y chain at another pair's draw (e.g. x_(p + 1), and x_1 for the last pair).",
         call. = FALSE)
  invisible(NULL)
}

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
#' Two further estimates use the pairs' H as independent unbiased estimates
#' (for a run with a budget, the workers' averages):
#'
#' With method = "median_of_means", the estimate is the median of the means
#' of K = ceiling(8 log(1/(1 - level))) blocks of consecutive pairs (pairs
#' beyond a whole number of blocks are left out), which is robust to heavy
#' tails of H (Lugosi and Mendelson 2019; Deligiannidis, Jacob, Khribch and
#' Wang 2024, section 6). The interval is the estimate plus or minus
#' s sqrt(32 log(1/(1 - level))/n), with s the pairs' standard deviation and n
#' the pairs used: their bound, with the unknown standard deviation estimated.
#'
#' With g, the estimate is unbiased for g of the expectation, `g(E[f])`, for a
#' smooth function g (Wang and Wang 2022, Algorithm 1): h then returns the
#' vector f (with parameter, one element), g takes that vector and returns one
#' number, e.g. the ratio of two expectations with
#' `h = function(s) c(s$a, s$b)` and `g = function(m) m[1]/m[2]`. A fixed
#' number of groups is formed, group i of 2^N_i consecutive pairs, with N_i >= 1
#' drawn from a geometric distribution with success probability p,
#' independently of the pairs (from seed, without changing R's own random
#' numbers); pairs after the last group are left out. A group's size has a
#' heavy tail, so the groups can need more pairs than were run: the call then
#' stops and says how many are needed. The sizes depend only on seed and
#' groups, never on the run, so running that many pairs keeps the estimate
#' unbiased (do not change seed or groups after seeing the results). Each group gives one unbiased estimate W = Delta_N/p_N + g(H_1),
#' with Delta_N = g(mean of all) - (g(mean of the odd) + g(mean of the
#' even))/2 and p_N = p (1 - p)^(N - 1); the estimate is their mean, with its
#' standard error. The default p = 1 - 2^-1.5 makes a group about 4.4 pairs on
#' average. g must be
#' smooth near the expectation (differentiable with a Holder continuous
#' derivative) and H must have more than two moments; see the paper.
#'
#' With rao_blackwell = TRUE, for a path x kept by a particle filter
#' (factor = pf(inner, particles = N, path = x), with x moved by pimh(x) or
#' drawn by sample_path(x)), each stored state's h(x_t) is replaced by its
#' expectation over the state's whole filter run, the sum over its particles of
#' the weight of their ancestral path times h of their value at time t
#' (Middleton, Deligiannidis, Doucet and Jacob 2019, section 2.3). This is
#' still unbiased, and much less variable for times near the end of the series,
#' where the path drawn from a run is one of few. It needs the runs, so run
#' unbiased_MCMC with write_factor_output = TRUE and give the folder; it is for
#' a path that no other factor reads (as pimh requires).
#'
#' @param capped (optional) When output is a folder: as in load_unbiased_mcmc_output, "refuse" (the default) or "truncate" for a run with pairs stopped at the cap.
#' @param rao_blackwell (optional) If TRUE, for a path kept by a particle filter, each state's h(x_t) is replaced by its expectation over the state's filter run (give the folder, parameter and dimension; the run needs write_factor_output = TRUE). Also for a run under a budget (each round's runs; the estimate per worker, as without rao_blackwell).
#' @param method (optional) "mean" (the default) or "median_of_means".
#' @param g (optional) A function of the vector of expectations of h, returning one number: the estimate is then of `g(E[h])`.
#' @param p (optional) With g: the success probability of the geometric number of levels (default 1 - 2^-1.5).
#' @param groups (optional) With g: the number of groups (default: the number of pairs, or workers, over twice the expected size of a group, so that about half are used). Choose it before looking at the results.
#' @param seed (optional) With g: the seed of the draws of the groups' sizes (default 1).
#' @return A data frame with one row: Estimate, StandardError, Lower, Upper and Pairs, with attributes per_pair (each pair's H) and truncated (TRUE for the biased, truncated estimate). For a run with a budget, the estimate is the average over workers of each worker's average of its kept pairs, the standard error comes from the workers' spread, the data frame also has Workers and StandardErrorLargeBudget, and the attribute per_worker holds each worker's average. StandardError (from the workers' spread, which gives the interval) suits many workers; StandardErrorLargeBudget (from the pairs' spread and mean cost) suits few workers with budgets large compared with a pair's cost. With method = "median_of_means", also Blocks and Used (the pairs, or workers, in the blocks). With g, also Groups and Used, and the attribute per_group (each group's W); per_pair is then a matrix with one column per element of h.
#' @export
unbiased_estimate <- function(output, parameter = NULL, dimension = 1, h = identity, level = 0.95, capped = "refuse",
                              method = "mean", g = NULL, p = 1 - 2^-1.5, groups = NULL, seed = 1, rao_blackwell = FALSE)
{
  if (isTRUE(rao_blackwell))
  {
    if (!(is.character(output) && (base::length(output) == 1)))
      stop("unbiased_estimate: rao_blackwell = TRUE reads the particle filter's runs, so give the folder unbiased_MCMC wrote.", call. = FALSE)
    if (is.null(parameter))
      stop("unbiased_estimate: rao_blackwell = TRUE estimates h of one element of the path (give parameter and dimension).", call. = FALSE)
    if (!is.null(g) || (method != "mean"))
      stop("unbiased_estimate: rao_blackwell = TRUE goes with method = \"mean\" and no g.", call. = FALSE)
    return(unbiased_rao_blackwell_estimate(output, parameter, dimension, h, level, capped))
  }
  if (!(is.character(method) && (base::length(method) == 1) && (method %in% c("mean", "median_of_means"))))
    stop("unbiased_estimate: method is \"mean\" or \"median_of_means\".", call. = FALSE)
  if (!is.null(g))
  {
    if (!is.function(g))
      stop("unbiased_estimate: g is a function of the vector of expectations of h, returning one number.", call. = FALSE)
    if (method != "mean")
      stop("unbiased_estimate: g goes with method = \"mean\".", call. = FALSE)
    if ((base::length(p) != 1) || !is.numeric(p) || is.na(p) || !(p > 0.5) || !(p < 1))
      stop("unbiased_estimate: p is between 1/2 and 1 (above 1/2, a group's expected number of pairs is finite).", call. = FALSE)
  }
  if ((base::length(level) != 1) || !is.numeric(level) || !(level > 0) || !(level < 1))
    stop("unbiased_estimate: level is between 0 and 1.", call. = FALSE)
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
    if (is.null(g))
    {
      values = vapply(state$states, function(s) {
        v = h(s)
        if ((base::length(v) != 1) || !is.numeric(v) && !is.logical(v))
          stop("unbiased_estimate: h(state) returns one number.", call. = FALSE)
        as.numeric(v)
      }, numeric(1))
    }
    else
    {
      values = lapply(state$states, function(s) {
        v = h(s)
        if ((base::length(v) < 1) || !is.numeric(v) && !is.logical(v))
          stop("unbiased_estimate: h(state) returns a vector of numbers.", call. = FALSE)
        as.numeric(v)
      })
      lengths = vapply(values, base::length, integer(1))
      if (any(lengths != lengths[1]))
        stop("unbiased_estimate: h(state) returns a vector of the same length at every state.", call. = FALSE)
      values = matrix(unlist(values), ncol = lengths[1], byrow = TRUE)
    }
    contributions = state$weight*values
    pairs = state$pair
  }
  if (!is.null(g))
  {
    # (UM-27.5) each pair's vector H, one column per element of h
    sums = rowsum(as.matrix(contributions), pairs, reorder = TRUE)
    H = matrix(0, P, ncol(sums))
    H[as.integer(rownames(sums)), ] = sums
    return(unbiased_function_of_expectations(H, g, p, groups, seed, level, output))
  }
  H = as.numeric(tapply(contributions, factor(pairs, levels = seq_len(P)), sum))
  H[is.na(H)] = 0
  if (method == "median_of_means")
    return(unbiased_median_of_means(H, level, output))
  unbiased_mean_result(H, output, P, level)
}

# (UM-22, UM-34) the estimate from each pair's H: their average, or for a run
# under a budget the average over workers of each worker's average of its
# kept pairs, with both standard errors (shared by unbiased_estimate and its
# Rao-Blackwellised form)
unbiased_mean_result <- function(H, output, P, level)
{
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

# (UM-27.6) Middleton et al. (2019), section 2.3: the Rao-Blackwellised
# estimator. Each stored state of a chain holds a particle filter run (the
# factor's nested output: generation 2 of the MCMC output holds every stored
# state of every chain, chain by chain, its first state included, and the
# runs are written in the same order, N particles per run at each time t =
# 1, ..., T; generation 1 holds the first states again). A chain's first
# state has the path given in initial_values, not one drawn from its run;
# its value here is still the run's expectation: the estimator is unbiased
# for any function of the whole state (run and path) applied to every state
# alike, and the run's expectation of h(x_t) has the same posterior mean as
# h(x_t). The path drawn from a run is a particle's ancestral path with
# probability its final weight, so the expectation of h(x_t) given the run is
# the sum over particles j at time t of w_t^j h(x_t^j), w_t^j the final
# weights summed over j's descendants at T. Unbiasedness is kept because the
# path drawn affects nothing that follows when no factor reads it.
unbiased_rao_blackwell_estimate <- function(results_directory, parameter, dimension, h, level, capped)
{
  info = read_unbiased_mcmc_info(results_directory)
  if (!is.null(info$Budget) && !is.na(info$Budget[1]))
    return(unbiased_rao_blackwell_budget(results_directory, info, parameter, dimension, h, level))
  output = load_unbiased_mcmc_output(results_directory, nonzero = FALSE, capped = capped)
  P = base::length(attr(output, "meeting_times"))
  # the states: chain number (X of pair p is 2p - 1, Y is 2p) and position
  # in its chain (Time + 1), for the rows of the element asked for
  rows = (output$ParameterName == parameter) & (output$Dimension == dimension)
  if (!any(rows))
    stop(paste0("unbiased_estimate: the output has no element ", dimension, " of ", parameter, "."), call. = FALSE)
  chain = 2L*output$Pair[rows] - ifelse(output$Chain[rows] == "X", 1L, 0L)
  value = rao_blackwell_state_values(file.path(results_directory, "ilike_smc"), chain, output$Time[rows] + 1L,
                                     output$Value[rows], 2L*P, parameter, dimension, h)
  contributions = output$Weight[rows]*value
  H = as.numeric(tapply(contributions, factor(output$Pair[rows], levels = seq_len(P)), sum))
  H[is.na(H)] = 0
  unbiased_mean_result(H, output, P, level)
}

# (UM-34) the Rao-Blackwellised estimate under a budget: each round has its
# own folder (round_r) whose filter runs are those of every chain of the
# round, kept or not; each kept pair's H is from its round's runs, with the
# weights of the budget's loader, and the estimate is the average over
# workers of each worker's average of its kept pairs (unbiased_mean_result)
unbiased_rao_blackwell_budget <- function(results_directory, info, parameter, dimension, h, level)
{
  k = info$BurnIn[1]
  l = info$Length[1]
  L = info$Lag[1]
  kept = info[info$Kept, , drop = FALSE]
  P = nrow(kept)
  H = numeric(P)
  found = FALSE
  for (r in sort(unique(kept$Round)))
  {
    folder = file.path(results_directory, paste0("round_", r))
    all_pairs = info[info$Round == r, , drop = FALSE]
    output = load_mcmc_output(folder)
    rows = (output$ParameterName == parameter) & (output$Dimension == dimension)
    if (!any(rows))
      stop(paste0("unbiased_estimate: the output has no element ", dimension, " of ", parameter, "."), call. = FALSE)
    found = TRUE
    chain = as.integer(output$Chain[rows])
    position = as.integer(output$Iteration[rows])
    value = rao_blackwell_state_values(file.path(folder, "ilike_smc"), chain, position, output$Value[rows], 2L*nrow(all_pairs),
                                       parameter, dimension, h)
    # the kept pairs of the round, and their states' weights
    in_round = kept[kept$Round == r, , drop = FALSE]
    pair = match((chain + 1L) %/% 2L, in_round$RoundPair)
    use = !is.na(pair)
    index = match(in_round$Pair[pair[use]], kept$Pair)
    is_x = (chain[use] %% 2L) == 1L
    time = position[use] - 1L
    tau = kept$MeetingTime[index]
    weight = numeric(sum(use))
    weight[is_x] = unbiased_weights_x(time[is_x], tau[is_x], k, l, L)
    weight[!is_x] = unbiased_weights_y(time[!is_x], tau[!is_x], k, l, L)
    sums = tapply(weight*value[use], factor(index, levels = seq_len(P)), sum)
    sums[is.na(sums)] = 0
    H = H + as.numeric(sums)
  }
  if (!found)
    stop("unbiased_estimate: the run has no kept pairs.", call. = FALSE)
  shape = data.frame()
  attr(shape, "worker") = kept$Worker
  attr(shape, "workers") = info$Workers[1]
  attr(shape, "cost") = kept$Cost
  attr(shape, "budget") = info$Budget[1]
  attr(shape, "truncated") = FALSE
  unbiased_mean_result(H, shape, P, level)
}

# (UM-27.6, UM-34) the expectation of h at each state over its particle
# filter run: the states' chain numbers (1, ..., chains), positions in their
# chains (from 1) and values of the element, from the folder base_dir
# (ilike_smc) whose generation 2 holds every stored state of every chain,
# chain by chain
rao_blackwell_state_values <- function(base_dir, chain, position, element_value, chains, parameter, dimension, h)
{
  factor_dirs = list.files(file.path(base_dir, "iteration1"), pattern = "^factor[0-9]+_smc$")
  if (base::length(factor_dirs) == 0)
    stop("unbiased_estimate: rao_blackwell = TRUE needs each state's filter run: run unbiased_MCMC with write_factor_output = TRUE.",
         call. = FALSE)
  states_per_chain = as.integer(tapply(position, factor(chain, levels = seq_len(chains)), max))
  states_per_chain[is.na(states_per_chain)] = 0L
  # each state's run in generation 2: after the earlier chains' states
  offsets = c(0L, cumsum(states_per_chain))
  run_index = offsets[chain] + position
  # read the runs of each generation: one factor folder with runs whose
  # points include the element's values
  read_runs = function(file)
  {
    h5 = hdf5r::H5File$new(file, mode = "r")
    on.exit(h5$close_all(), add = TRUE)
    times = sort(as.integer(names(h5[["iteration"]])))
    points = lapply(times, function(t) as.matrix(h5[[paste0("iteration/", t, "/vector_points")]]$read()))
    ancestors = lapply(times, function(t) {
      name = paste0("iteration/", t, "/ancestor_index")
      if (h5$exists(name)) as.numeric(h5[[name]]$read()) else numeric(0)
    })
    # (the final weights, normalised below within each run: the file's
    # normalised_log_weights of a nested run are not filled in)
    final = as.numeric(h5[[paste0("iteration/", max(times), "/unnormalised_log_weights")]]$read())
    list(points = points, ancestors = ancestors, final = final)
  }
  for (factor_dir in factor_dirs)
  {
    file = file.path(base_dir, "iteration2", factor_dir, "output.h5")
    if (!file.exists(file))
      next
    run = read_runs(file)
    T_all = base::length(run$points)
    d = ncol(run$points[[1]])
    # the element asked for, as (time, state column) of a path stored with one
    # row per time, column by column
    t = ((dimension - 1L) %% T_all) + 1L
    column = ((dimension - 1L) %/% T_all) + 1L
    if (column > d)
      next
    N = nrow(run$points[[1]])/sum(states_per_chain)
    if ((N < 1) || (N != round(N)))
      next
    # each run's smoothing weights at time t, and the weighted h
    expectation = function(r)
    {
      block = (r - 1L)*N + seq_len(N)
      w = exp(run$final[block] - max(run$final[block]))
      w = w/sum(w)
      if (t < T_all)
        for (s in T_all:(t + 1L))
        {
          a = run$ancestors[[s]][block]
          w = as.numeric(tapply(w, factor(a, levels = 0:(N - 1L)), sum))
          w[is.na(w)] = 0
        }
      sum(w*h(run$points[[t]][block, column]))
    }
    value = vapply(seq_along(chain), function(i) expectation(run_index[i]), numeric(1))
    # (a check of the layout) a state's own value is a particle of its run at
    # time t, once its chain has left its starting path (from initial_values,
    # kept until the first acceptance)
    firsts = which(position == 1L)
    start_value = element_value[firsts][match(chain, chain[firsts])]
    later = which((position > 1L) & (element_value != start_value))
    check = later[seq_len(min(base::length(later), 20L))]
    ok = vapply(check, function(i) {
      block = (run_index[i] - 1L)*N + seq_len(N)
      any(abs(run$points[[t]][block, column] - element_value[i]) <= 1e-10*max(1, abs(element_value[i])))
    }, logical(1))
    if (!all(ok))
      stop("unbiased_estimate: the filter runs in ", factor_dir, " do not hold the states' values of ", parameter,
           ", so they are not this path's runs.", call. = FALSE)
    return(value)
  }
  stop("unbiased_estimate: no factor's runs hold element ", dimension, " of ", parameter, " (rao_blackwell = TRUE is for a path ",
       "kept by pf(inner, ..., path = x)).", call. = FALSE)
}

# (UM-27.5) The independent unbiased estimates of a run: each pair's H, or for
# a run under a budget each worker's average of its kept pairs (also i.i.d.
# and unbiased, Glynn and Heidelberger). H is a vector, or a matrix with one
# row per pair.
unbiased_units <- function(H, output)
{
  worker = attr(output, "worker")
  if (is.null(worker))
    return(H)
  by_worker = factor(worker, levels = seq_len(attr(output, "workers")))
  if (is.matrix(H))
  {
    sums = rowsum(H, by_worker, reorder = TRUE)
    rownames(sums) = NULL
    return(sums/as.numeric(table(by_worker)))
  }
  as.numeric(tapply(H, by_worker, mean))
}

# (UM-27.5) Median of means (Lugosi and Mendelson 2019, Theorem 2): K =
# ceiling(8 log(1/delta)) blocks with delta = 1 - level, and the interval
# their bound with the standard deviation estimated.
unbiased_median_of_means <- function(H, level, output)
{
  units = unbiased_units(H, output)
  n_all = base::length(units)
  delta = 1 - level
  K = as.integer(ceiling(8*log(1/delta)))
  m = n_all %/% K
  if (m < 1)
    stop(paste0("unbiased_estimate: median of means at level ", level, " needs at least ", K, " ",
                if (is.null(attr(output, "worker"))) "pairs" else "workers", "."), call. = FALSE)
  used = units[seq_len(K*m)]
  means = colMeans(matrix(used, nrow = m))
  estimate = stats::median(means)
  s = if (base::length(used) > 1) stats::sd(used) else NA_real_
  radius = s*sqrt(32*log(1/delta)/base::length(used))
  result = data.frame(Estimate = estimate, StandardError = s/sqrt(base::length(used)), Lower = estimate - radius,
                      Upper = estimate + radius, Pairs = base::length(H), Blocks = K, Used = base::length(used))
  if (!is.null(attr(output, "worker")))
  {
    result$Workers = attr(output, "workers")
    attr(result, "per_worker") = units
  }
  attr(result, "per_pair") = H
  attr(result, "truncated") = isTRUE(attr(output, "truncated"))
  result
}

# (UM-27.5) Wang and Wang (2022), Algorithm 1: an unbiased estimate of g(E[H])
# from independent unbiased H. A fixed number of groups is formed: their
# numbers of levels N_i >= 1 (geometric, P(N = n) = p (1 - p)^(n - 1)) are
# drawn first, from their own seed and without touching R's random numbers,
# and cut the units into consecutive groups of 2^N_i. The number of groups
# must not depend on the N_i (cutting groups until the units run out would
# favour small N_i, a bias), so when they need more units than there are the
# call stops.
unbiased_function_of_expectations <- function(H, g, p, groups, seed, level, output)
{
  units = unbiased_units(H, output)
  n_all = nrow(units)
  what = if (is.null(attr(output, "worker"))) "pairs" else "workers"
  # the expected size of a group, E[2^N] = 2p/(2p - 1)
  if (is.null(groups))
    groups = max(1L, as.integer(floor(n_all/(2*2*p/(2*p - 1)))))
  else if ((base::length(groups) != 1) || !is.numeric(groups) || is.na(groups) || (groups < 1) || (groups != round(groups)))
    stop("unbiased_estimate: groups is a whole number, 1 or more.", call. = FALSE)
  else
    groups = as.integer(groups)
  has_seed = exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (has_seed)
    saved = get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (has_seed) assign(".Random.seed", saved, envir = globalenv()) else
            if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()), add = TRUE)
  set.seed(seed)
  levels = stats::rgeom(groups, p) + 1L
  used = sum(2^levels)
  if (used > n_all)
    stop(paste0("unbiased_estimate: with seed = ", seed, " and groups = ", groups, ", the groups of the estimate of g(E[h]) need ", used,
                " ", what, ", more than the ", n_all, " run. Run at least ", used, " ", what, " (the groups' sizes come from seed and ",
                "groups alone, not from the run, so a run with more keeps them and the estimate stays unbiased), or give fewer groups."),
         call. = FALSE)
  g_of = function(m) {
    v = g(m)
    if ((base::length(v) != 1) || !is.numeric(v))
      stop("unbiased_estimate: g returns one number.", call. = FALSE)
    as.numeric(v)
  }
  W = numeric(base::length(levels))
  start = 0
  for (i in seq_along(levels))
  {
    N = levels[i]
    rows = start + seq_len(2^N)
    group = units[rows, , drop = FALSE]
    odd = group[seq(1, 2^N, by = 2), , drop = FALSE]
    even = group[seq(2, 2^N, by = 2), , drop = FALSE]
    delta = g_of(colMeans(group)) - (g_of(colMeans(odd)) + g_of(colMeans(even)))/2
    W[i] = delta/(p*(1 - p)^(N - 1)) + g_of(group[1, ])
    start = start + 2^N
  }
  G = base::length(W)
  estimate = mean(W)
  se = if (G > 1) stats::sd(W)/sqrt(G) else NA_real_
  z = stats::qnorm(1 - (1 - level)/2)
  result = data.frame(Estimate = estimate, StandardError = se, Lower = estimate - z*se, Upper = estimate + z*se,
                      Pairs = nrow(H), Groups = G, Used = as.integer(used))
  if (!is.null(attr(output, "worker")))
  {
    result$Workers = attr(output, "workers")
    attr(result, "per_worker") = units
  }
  attr(result, "per_group") = W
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
#' A second total variation bound, TVCraiuMeng, is that of Craiu and Meng
#' (2022, Theorem 2.1): with J = max(0, ceiling((tau - L - k)/L)), the sum over
#' j >= 1 of min(P(J >= j), P(J <= j)), which is never more than TV and is
#' smaller when the meeting times are spread out (poor mixing, or small k). It
#' is estimated as in their Algorithm 2, with each pair's median of J taken
#' from the other pairs.
#'
#' Each bound is an average over pairs, and comes with its Monte Carlo standard
#' error (the pairs' standard deviation over the square root of their number;
#' for TVCraiuMeng, that of the linearised estimator, an approximation).
#'
#' W2 is a bound on the 2-Wasserstein distance: each lagged pair
#' (X_(k + jL), Y_(k + (j - 1)L)) couples the chain's laws at times k + jL and
#' k + (j - 1)L, so by the triangle inequality W2(pi_k, pi) is at most the sum
#' over j >= 1 of the square root of E|X_(k + jL) - Y_(k + (j - 1)L)|^2. Each
#' expectation is the mean over the pairs, so the estimate is a little low
#' (Jensen's inequality) and consistent as the pairs grow; its standard error
#' is from the delta method. Since W1 <= W2, it bounds W1 too, though it can
#' be larger than the W1 bound (the two are different constructions).
#'
#' The Wasserstein bound is over the stored variables only (store in
#' unbiased_MCMC), for the distance chosen by metric: "euclidean" (the
#' default), "l1" (the sum of the absolute differences, under which the bound
#' covers the mean of every stored element at once), or a function of two
#' states x and y (numeric vectors of the stored elements, in the same order)
#' returning their distance.
#'
#' @param output The folder unbiased_MCMC wrote; or the output of load_unbiased_mcmc_output (loaded with nonzero = FALSE for the Wasserstein bound); or the data frame unbiased_MCMC returns (meeting times only: the total variation bounds alone).
#' @param k (optional) The times at which to give the bounds (default: 0 to max(tau) - L).
#' @param metric (optional) The distance of the Wasserstein bound: "euclidean" (the default), "l1", or a function(x, y) of two numeric vectors.
#' @return A data frame with columns k, TV (the bound, which can exceed 1), TVBound (min(1, TV)), TVStandardError, TVCraiuMeng, TVCraiuMengStandardError and, when the chains are available, W1, W1StandardError, W2 and W2StandardError.
#' @export
coupling_bounds <- function(output, k = NULL, metric = "euclidean")
{
  if (!is.function(metric) && !(is.character(metric) && (base::length(metric) == 1) && (metric %in% c("euclidean", "l1"))))
    stop("coupling_bounds: metric is \"euclidean\", \"l1\", or a function(x, y) returning the distance of two states.", call. = FALSE)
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
  P = base::length(tau)
  standard_error = function(v) if (P > 1) stats::sd(v)/sqrt(P) else NA_real_
  # J is a nondecreasing function of tau at every k, so with tau sorted once
  # every J is sorted (the bounds and their standard errors do not depend on
  # the pairs' order)
  # (one k at a time, so that only one J is held)
  sorted_tau = sort(tau)
  total_variation = vapply(k, function(kk) {
    J = pmax(0, ceiling((sorted_tau - L - kk)/L))
    b = craiu_meng_bound(J)
    c(mean(J), standard_error(J), b$estimate, standard_error(b$terms))
  }, numeric(4))
  TV = total_variation[1, ]
  result = data.frame(k = k, TV = TV, TVBound = pmin(1, TV), TVStandardError = total_variation[2, ],
                      TVCraiuMeng = total_variation[3, ], TVCraiuMengStandardError = total_variation[4, ])
  if (!is.null(chains))
  {
    key = paste(chains$ParameterName, chains$Dimension)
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
        if (is.function(metric))
          d = vapply(seq_along(times), function(i) {
            x = X[times[i], columns]
            y = Y[times[i], columns]
            keep = !is.na(x) & !is.na(y)
            v = metric(as.numeric(x[keep]), as.numeric(y[keep]))
            if ((base::length(v) != 1) || !is.numeric(v) || is.na(v) || (v < 0))
              stop("coupling_bounds: metric(x, y) returns one number, 0 or more.", call. = FALSE)
            v
          }, numeric(1))
        else if (metric == "l1")
          d = rowSums(abs(difference), na.rm = TRUE)
        else
          d = sqrt(rowSums(difference^2, na.rm = TRUE))
      }
      distances[[p]] = d
    }
    # (one k at a time, so that only one k's sums are held)
    wasserstein = vapply(k, function(kk) {
      # each pair's distances at k + jL, j = 1, 2, ... (0 from its meeting on)
      terms = lapply(seq_len(P), function(p) {
        if (tau[p] <= L)
          return(numeric(0))
        t = kk + L*seq_len(max(0, ceiling((tau[p] - kk)/L)))
        t = t[t <= tau[p] - 1]
        distances[[p]][t - L + 1]
      })
      per_pair = vapply(terms, sum, numeric(1))
      # (UM-33) W2: the j-th lagged pair (X_(k + jL), Y_(k + (j - 1)L)) is a
      # coupling of the chain's laws at k + jL and k + (j - 1)L, so by the
      # triangle inequality W2(pi_k, pi) <= sum over j of the root of
      # E|X_(k + jL) - Y_(k + (j - 1)L)|^2, each mean over the pairs (an
      # estimate a little low, by Jensen's inequality, and consistent); its
      # standard error by the delta method, from each pair's sum over j of
      # d_j^2/(2 sqrt(m_j))
      J = max(0L, vapply(terms, base::length, integer(1)))
      w2 = 0
      w2_se = NA_real_
      if (J > 0)
      {
        squares = matrix(0, P, J)
        for (p in seq_len(P))
          if (base::length(terms[[p]]) > 0)
            squares[p, seq_along(terms[[p]])] = terms[[p]]^2
        m = colMeans(squares)
        w2 = sum(sqrt(m))
        positive = m > 0
        influence = if (any(positive)) as.numeric(squares[, positive, drop = FALSE] %*% (1/(2*sqrt(m[positive])))) else rep(0, P)
        w2_se = standard_error(influence)
      }
      else if (P > 1)
        w2_se = 0
      c(mean(per_pair), standard_error(per_pair), w2, w2_se)
    }, numeric(4))
    result$W1 = wasserstein[1, ]
    result$W1StandardError = wasserstein[2, ]
    result$W2 = wasserstein[3, ]
    result$W2StandardError = wasserstein[4, ]
  }
  result
}

# (UM-27.4) Craiu and Meng's (2022) total variation bound at one k, from the
# pairs' J = max(0, ceiling((tau - L - k)/L)), sorted: their Algorithm 2, the
# estimate of E|J - m_J| + P(J > 0) - max(P(J > m_J), P(J < m_J)) (their
# (2.6)), with pair q's median m_q the floor of the median of the other pairs'
# J. Taking out the value at rank r of the sorted J leaves the median at one
# of two values, by whether r is below or above the middle. The terms are
# each pair's contribution with the max held at the side it takes (for the
# standard error); the estimate does not depend on the pairs' order.
craiu_meng_bound <- function(J)
{
  Q = base::length(J)
  if (Q < 2)
    return(list(estimate = NA_real_, terms = NA_real_))
  r = seq_len(Q)
  if (Q %% 2 == 0)
    m = ifelse(r > Q/2, J[Q/2], J[Q/2 + 1])
  else
  {
    h = (Q - 1)/2
    m = (ifelse(r > h, J[h], J[h + 1]) + ifelse(r > h + 1, J[h + 1], J[h + 2]))/2
  }
  m = floor(m)
  above = as.numeric(J > m)
  below = as.numeric(J < m)
  side = if (mean(above) >= mean(below)) above else below
  terms = abs(J - m) + as.numeric(J > 0) - side
  list(estimate = mean(terms), terms = terms)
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
#' @param ... Other arguments of unbiased_MCMC (such as algorithm, initial_values, seed, parallel or constants); not burn_in, length, lag or results_name.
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

#' A bound on the bias of an SMC sampler or importance sampler
#'
#' An upper bound on the total variation distance between the law of a point
#' drawn from the weighted sample of an SMC sampler (or a self-normalised
#' importance sampler) with N particles and the target, from the distribution
#' of its estimate of the normalising constant (Biswas, Jacob and Vanetti
#' 2019, section 4). Particle independent Metropolis-Hastings with the sampler
#' as its proposal, coupled with lag L, gives the bound
#' `E[(1 - alpha(Z))/(1 - (1 - alpha(Z))^L)]`, with `alpha(z) = E[min(1, Z*/z)]`
#' the chain's mean acceptance probability from an estimate z, Z* a new run's
#' estimate, and Z the estimate after L - 1 steps of the chain started from a
#' run. It depends only on the law of the estimate, which independent runs of
#' the sampler give: run it R times with different seeds (IS or
#' SMC_with_MCMC, whose value is the run's log estimate) and give their log
#' estimates.
#'
#' alpha is estimated from the other runs (leave one out); with lag > 1 the
#' estimate after L - 1 steps is drawn by running that chain from each run
#' with the runs as its proposals (from seed, without changing R's own random
#' numbers). The result is an average over the runs, with its standard error.
#' The bound goes to 0 as the estimate's variance does, so it is small when
#' the sampler's log evidence has a small spread over runs.
#'
#' @param log_evidence The log estimates of the normalising constant from independent runs of the sampler (at least 2).
#' @param lag (optional) The lag L (default 1); larger lags usually give tighter bounds.
#' @param seed (optional) With lag > 1: the seed of the draws of the chain (default 1).
#' @return A data frame with one row: Bound (an estimate of the bound, which can exceed 1), TVBound (min(1, Bound)), StandardError and Runs.
#' @export
smc_bias_bound <- function(log_evidence, lag = 1, seed = 1)
{
  z = as.numeric(log_evidence)
  if ((base::length(z) < 2) || any(!is.finite(z)))
    stop("smc_bias_bound: log_evidence is at least two finite log estimates, from independent runs of the sampler.", call. = FALSE)
  if ((base::length(lag) != 1) || !is.numeric(lag) || (lag < 1) || (lag != round(lag)))
    stop("smc_bias_bound: lag is a whole number, 1 or more.", call. = FALSE)
  R = base::length(z)
  # alpha at an estimate (log value a), from the runs other than `skip`
  alpha_at = function(a, skip)
  {
    others = z[-skip]
    mean(pmin(1, exp(others - a)))
  }
  start = z
  if (lag > 1)
  {
    has_seed = exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (has_seed)
      saved = get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(if (has_seed) assign(".Random.seed", saved, envir = globalenv()) else
              if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()), add = TRUE)
    set.seed(seed)
    # particle independent MH on the estimates, L - 1 steps from each run,
    # its proposals the other runs
    for (step in seq_len(lag - 1))
      for (i in seq_len(R))
      {
        proposal = z[sample(seq_len(R)[-i], 1)]
        if (log(stats::runif(1)) <= proposal - start[i])
          start[i] = proposal
      }
  }
  terms = vapply(seq_len(R), function(i) {
    a = alpha_at(start[i], i)
    (1 - a)/(1 - (1 - a)^lag)
  }, numeric(1))
  bound = mean(terms)
  data.frame(Bound = bound, TVBound = min(1, bound), StandardError = stats::sd(terms)/sqrt(R), Runs = R)
}
