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
#' (coupling = reflection, maximal, maximal(eta = e) or common). Likelihoods
#' that are estimates (an inner particle filter or importance sampler, a
#' simulator) are given the same random numbers in both chains, so that the
#' chains can meet (Middleton et al. 2020). Gibbs moves and moves on
#' elements are coupled element by element: each element's two draws (over
#' its states, from its normal, gamma, inverse gamma or beta conditional, or
#' a random-walk step) come from a maximal coupling of the two chains' laws.
#' conditional_smc is coupled as coupled conditional particle filters (Jacob,
#' Lindsten and Schon 2020; with backward sampling, Lee, Singh and Vihola
#' 2020): both filters use the same random numbers, and their ancestors,
#' final particle and backward draws come from maximal couplings; it needs
#' resampling_scheme = multinomial (or path = ancestor_sampling).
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
#' @return (invisibly) A data frame with one row per pair: Pair, MeetingTime (tau) and Cost (the number of steps of one chain's kernel, counting a coupled step as two), with attributes burn_in, length and lag.
#' @export
unbiased_MCMC = function(recipe,
                         results_name = "",
                         results_path = getwd(),
                         pairs = 1,
                         burn_in = 0,
                         length = NULL,
                         lag = 1,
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
    for (key in c("burn_in", "length", "lag"))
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

  if (base::length(initial_values) > 0)
  {
    if (base::length(initial_values) == 1)
      initial_values = rep(initial_values, 2*pairs)
    else if (base::length(initial_values) != 2*pairs)
      stop("unbiased_MCMC: initial_values has one initial value (for every chain) or one per chain (two per pair).", call. = FALSE)
    check_initial_values(initial_values, recipe$declarations, model_parameter_list)
  }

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

  if (results_directory != "")
  {
    on.exit(write_mcmc_settings(results_directory, 0, 1), add = TRUE)
    on.exit(write_padded_variables(recipe, results_directory), add = TRUE)
    on.exit(write_reparameterisation(recipe, results_directory), add = TRUE)
  }

  tau = do_unbiased_mcmc(recipe,
                         model_parameter_list,
                         algorithm_parameter_list,
                         initial_values,
                         mcmc_termination_method,
                         mcmc_weights_method,
                         pairs,
                         length,
                         lag,
                         parallel,
                         grain_size,
                         results_directory,
                         seed)

  result = data.frame(Pair = seq_along(tau),
                      MeetingTime = as.integer(tau),
                      Cost = as.integer(lag + 2*(tau - lag) + pmax(0, length - tau)))
  attr(result, "burn_in") = burn_in
  attr(result, "length") = length
  attr(result, "lag") = lag
  if (results_directory != "")
    utils::write.csv(data.frame(result, BurnIn = burn_in, Length = length, Lag = lag),
                     file.path(dirname(results_directory), "unbiased_mcmc.csv"), row.names = FALSE)
  invisible(result)
}

# The settings and meeting times of a run of unbiased_MCMC.
read_unbiased_mcmc_info <- function(results_directory)
{
  path = file.path(results_directory, "unbiased_mcmc.csv")
  if (!file.exists(path))
    stop(paste0("No unbiased MCMC run was found in ", results_directory, " (no unbiased_mcmc.csv): load it with the folder unbiased_MCMC wrote."),
         call. = FALSE)
  utils::read.csv(path)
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
#' @return A data frame with columns Pair, Chain ("X" or "Y"), Time (0 is the starting state), Weight, ParameterName, Dimension and Value, with attributes burn_in, length, lag and meeting_times.
#' @export
load_unbiased_mcmc_output <- function(results_directory, nonzero = TRUE)
{
  info = read_unbiased_mcmc_info(results_directory)
  k = info$BurnIn[1]
  l = info$Length[1]
  L = info$Lag[1]
  output = load_mcmc_output(results_directory)
  chain = as.integer(output$Chain)
  pair = (chain + 1L) %/% 2L
  is_x = (chain %% 2L) == 1L
  time = as.integer(output$Iteration) - 1L
  tau = info$MeetingTime[pair]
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
  attr(result, "meeting_times") = info$MeetingTime
  attr(result, "nonzero") = nonzero
  result
}

#' Unbiased estimates from unbiased MCMC
#'
#' The unbiased estimate of the posterior expectation of h(theta), for one
#' element of one variable, from the output of load_unbiased_mcmc_output:
#' each pair's estimate H (the sum over its atoms of Weight times h(Value)),
#' their mean, its standard error (the pairs' standard deviation over the
#' square root of their number) and a confidence interval from the central
#' limit theorem over pairs. With several pairs the interval is valid as their
#' number grows.
#'
#' @param output The output of load_unbiased_mcmc_output (or the folder unbiased_MCMC wrote).
#' @param parameter The name of the variable.
#' @param dimension (optional) The element of the variable (default 1).
#' @param h (optional) A function applied to the element's values (default: the identity, giving the posterior mean); it must act elementwise on a vector.
#' @param level (optional) The confidence level of the interval (default 0.95).
#' @return A data frame with one row: Estimate, StandardError, Lower, Upper and Pairs, with attribute per_pair (each pair's H).
#' @export
unbiased_estimate <- function(output, parameter, dimension = 1, h = identity, level = 0.95)
{
  if (is.character(output) && (base::length(output) == 1))
    output = load_unbiased_mcmc_output(output)
  meeting_times = attr(output, "meeting_times")
  if (is.null(meeting_times) || !all(c("Pair", "Weight", "ParameterName", "Dimension", "Value") %in% names(output)))
    stop("unbiased_estimate: give the output of load_unbiased_mcmc_output.", call. = FALSE)
  rows = (output$ParameterName == parameter) & (output$Dimension == dimension)
  if (!any(rows))
    stop(paste0("unbiased_estimate: the output has no element ", dimension, " of ", parameter, "."), call. = FALSE)
  P = base::length(meeting_times)
  contributions = output$Weight[rows]*h(output$Value[rows])
  H = as.numeric(tapply(contributions, factor(output$Pair[rows], levels = seq_len(P)), sum))
  H[is.na(H)] = 0
  estimate = mean(H)
  se = if (P > 1) stats::sd(H)/sqrt(P) else NA_real_
  z = stats::qnorm(1 - (1 - level)/2)
  result = data.frame(Estimate = estimate, StandardError = se, Lower = estimate - z*se, Upper = estimate + z*se, Pairs = P)
  attr(result, "per_pair") = H
  result
}

#' Meeting times of unbiased MCMC
#'
#' The meeting time of each pair of a run of unbiased_MCMC, and its cost.
#'
#' @param output The output of load_unbiased_mcmc_output, or the folder unbiased_MCMC wrote.
#' @return A data frame with columns Pair, MeetingTime and Cost (the number of steps of one chain's kernel, counting a coupled step as two), with attributes burn_in, length and lag.
#' @export
meeting_times <- function(output)
{
  if (is.character(output) && (base::length(output) == 1))
  {
    info = read_unbiased_mcmc_info(output)
    result = info[, c("Pair", "MeetingTime", "Cost")]
    attr(result, "burn_in") = info$BurnIn[1]
    attr(result, "length") = info$Length[1]
    attr(result, "lag") = info$Lag[1]
    return(result)
  }
  tau = attr(output, "meeting_times")
  if (is.null(tau))
    stop("meeting_times: give the output of load_unbiased_mcmc_output, or the folder unbiased_MCMC wrote.", call. = FALSE)
  L = attr(output, "lag")
  l = attr(output, "length")
  result = data.frame(Pair = seq_along(tau), MeetingTime = tau, Cost = L + 2*(tau - L) + pmax(0, l - tau))
  attr(result, "burn_in") = attr(output, "burn_in")
  attr(result, "length") = l
  attr(result, "lag") = L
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
#' @param output The folder unbiased_MCMC wrote; or the output of load_unbiased_mcmc_output (loaded with nonzero = FALSE for the Wasserstein bound); or the data frame unbiased_MCMC returns (meeting times only: the total variation bound alone).
#' @param k (optional) The times at which to give the bounds (default: 0 to max(tau) - L).
#' @return A data frame with columns k, TV (the bound, which can exceed 1), TVBound (min(1, TV)) and, when the chains are available, W1.
#' @export
coupling_bounds <- function(output, k = NULL)
{
  chains = NULL
  if (is.character(output) && (base::length(output) == 1))
  {
    chains = load_unbiased_mcmc_output(output, nonzero = FALSE)
    tau = attr(chains, "meeting_times")
    L = attr(chains, "lag")
  }
  else if (is.data.frame(output) && ("MeetingTime" %in% names(output)))
  {
    tau = output$MeetingTime
    L = attr(output, "lag")
  }
  else if (is.data.frame(output) && !is.null(attr(output, "meeting_times")))
  {
    tau = attr(output, "meeting_times")
    L = attr(output, "lag")
    if (!isTRUE(attr(output, "nonzero")))
      chains = output
  }
  else
    stop("coupling_bounds: give the folder unbiased_MCMC wrote, the output of load_unbiased_mcmc_output, or what unbiased_MCMC returns.",
         call. = FALSE)
  if (is.null(L))
    stop("coupling_bounds: the lag of the run is not known.", call. = FALSE)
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
  k = as.integer(ceiling(stats::quantile(pilot$MeetingTime - 1, quantile, names = FALSE)))
  list(burn_in = k, length = 10L*k, lag = max(k, 1L), meeting_times = pilot, bounds = coupling_bounds(pilot))
}
