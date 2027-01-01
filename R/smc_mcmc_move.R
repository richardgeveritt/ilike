#' SMC with an MCMC move
#'
#' @param recipe A pre-compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param results_name (optional) The name of the directory to which results will be written (default is to not write output to file).
#' @param results_path (optional) The path in which the results folder will be created (current working directory is the default).
#' @param write_factor_output (optional) If TRUE (default), write each point's factor outputs (the iterationK/factorJ_* files used to load nested output, e.g. the states of a particle filter inside particle marginal MH). FALSE writes only the points, weights and evidence.
#' @param store (optional) The names of the variables to write to the results, e.g. c("theta", "beta") (default NULL: every variable). Weights and likelihoods are always written. Also settable in an algorithm section (`store = [theta, beta]`).
#' @param number_of_particles The number of particles.
#' @param parallel (optional) If TRUE, the MCMC moves of each chunk of grain_size particles run in parallel threads (the number set by RcppParallel::setThreadOptions). The results are exactly those of the sequential run with the same seed and grain_size. Needs a model written in C++ or with ilike:: built-in functions (not R, Python or Julia), and an MCMC termination with a fixed number of iterations; factors may be estimates from particle, Kalman or ensemble Kalman filters (as in SMC2), from an inner SMC sampler (integrate u with smc(...)) or simulation-based likelihoods (sbi: synthetic likelihoods, scoring rules, forecasts), each group of chunks then using its own copy of the factor; otherwise the moves are sequential, with a warning. The simulation of the first generation and the choice of each next target run in parallel too when the moves can; resampling and writing output are sequential.
#' @param smc_iterations_to_store (optional) The number of iterations of SMC output stored in memory as the algorithm is running (cannot be fewer than 2).
#' @param write_to_file_at_each_iteration (optional) Do we write the algorithm output to file at each SMC step (TRUE/FALSE)?
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param external_packages (optional) A vector of names of other R packages the functions rely on.
#' @param julia_bin_dir (optional) The directory containing the Julia bin file - only needed if Julia functions are used.
#' @param julia_required_libraries (optional) Vector of strings, each of which is a Julia packge that will be installed and loaded.
#' @param verify_cpp_function_types (optional) If TRUE, check the types of the parameters of user-defined .cpp functions. If FALSE (default), types are not checked.
#' @param keep_temporary_recipe_code (optional) If FALSE (default), the .cpp file generated for compilation is deleted. If TRUE,
#' @param check_factor_index (optional) If TRUE, after every accepted MCMC move that has a factor index, re-evaluate the exact factors that were left out of the move (neither in its factor index nor its cut factor index) and stop if any changed value, i.e. did not cancel in the acceptance ratio. Slower; for checking a model file. Default FALSE.
#' @param waste_free_chains (optional) If greater than 0 (M), run waste-free SMC (Dau and Chopin, 2022): at every step M particles are resampled and each is run as an MCMC chain of number_of_particles/M states (itself and number_of_particles/M - 1 moves, whatever mcmc_termination says), and all the states form the next generation. Must divide number_of_particles. Needs a move that does not adapt and mcmc_termination ilike::iterations (it is available with estimated factors, as in SMC2, since version 0.0.3.0). Default 0: standard SMC.
#' @param initial_points (optional) If greater than 0 (A), the first generation is made from A points drawn from the importance proposal, each copied number_of_particles/A times (Everitt and Rowinska's delayed-acceptance ABC-SMC): the factors are evaluated at A points instead of number_of_particles. Only for models whose factors are expensive: the copies make the first population's effective sample size at most A, and the moves must spread them out. Must divide number_of_particles. Default 0: number_of_particles independent points.
#' @param move_only_after_resampling (optional) If TRUE, the particles are moved only at the steps where they are resampled (as in SMC^2, Chopin, Jacob and Papaspiliopoulos, 2013); at the other steps they go to the next target unmoved. Default FALSE: moved at every step.
#' @param seed (optional) The seed for the random number generator.
#' @param progress (optional) If TRUE, show a progress bar (cli) while the algorithm runs. Default getOption("ilike.progress", interactive()): shown in interactive sessions only.
#' @param grain_size (optional) The number of particles moved together (default 64). With waste_free_chains, the number of chains moved together; when grain_size is not given, that is 64 divided by the length of the chains (number_of_particles/waste_free_chains), rounded up, so that a chunk is still about 64 particles (before version 0.0.243.2 it was 64 chains, which ran up to 64 chains in one chunk and so on one thread). Each chunk of particles has its own random-number stream, determined by the seed and the chunk's position, so results depend on the seed and on grain_size when there are more particles than grain_size (and will not depend on whether the run is parallel).
#' @param algorithm (optional) For a recipe in the ilike language: the name of the algorithm section to run (needed when the recipe has several). The section may also hold lines and run-time settings of other algorithms, which this one passes over; a setting that no algorithm has (a misspelt name) stops with a message.
#' @param record_schedule (optional) If TRUE, the result has the attributes "schedule" (the sequence variable's value at the start and after each step: with an adaptive target, the values chosen, which another run can use as a fixed schedule, e.g. sequence = annealing(power, betas) with betas given in constants), "cess" (each step's conditional ESS) and "barrier" (an estimate of the global barrier, the sum over steps of sqrt(log N - log CESS)). Default FALSE. Also settable in an algorithm section (record_schedule = true).
#' @param proposal (optional) The importance proposal of the first generation, written as in an algorithm section, e.g. `"mixture([norm(theta, -4, 1), norm(theta, 4, 1)])"`. It replaces the section's proposal. Needs the recipe given as its file(s), not compiled. Or the object of \code{\link{fit_proposal}}, a proposal fitted to another run (the recipe may then be compiled).
#' @param weighting (optional) Only "invariant" (the default): SMC with MCMC moves weights each particle at its point before the move, assuming the moves leave the current target invariant. \code{\link{SMC}} runs the other weightings. Set in a section with weighting = invariant.
#' @param estimator (optional) The estimator of the evidence: "product" (default; the product of the steps' mean incremental weights), "path" (path sampling, Zhou, Johansen & Aston: the trapezoidal rule over the annealing schedule of the expected log likelihood) or "corrected_path" (the same with its variance correction). The names are shared with \code{\link{IENKI}}. With a path estimator the value is its estimate, with the product estimate as the attribute "log_evidence_product", and as "log_evidence_start" the part of it that is the evidence of the path's start, the target at the first value of the schedule (0 when that is the prior; not 0 with a likelihood factor that is not annealed). Set in a section with estimator = path.
#' @param rounds (optional) The number of rounds (Syed, Bouchard-Cote, Chern and Doucet 2026, Journal of the Royal Statistical Society Series B): round 1 is the section as written; each later round is SMC on a fixed schedule, with round_growth times as many steps as the previous round, the schedule's points placed so that each step loses the same share of the effective sample size (equal steps of the estimated barrier), as measured by the previous round's conditional effective sample sizes. The moves of each round from the second are tuned on the previous round's particles, so that each round's estimate of the evidence is unbiased. The value is the last round's estimate, with the attributes "rounds" (each round's number of steps, log evidence and barrier), "schedules" (each round's schedule) and "log_evidence_adaptive" (round 1's estimate). Needs one annealing(…) or parameter(…) sequence; not available with moves that adapt within each step (adapt = …), the esjd or score_fit tuning, subspaces, transformations, or waste-free SMC. With results_name, the last round is written to the results directory and the earlier ones to its subfolders round_1, round_2, …. Default 1: one run. Also settable in an algorithm section (rounds = 4).
#' @param round_growth (optional) With rounds: the factor by which each round's number of steps exceeds the previous round's (rounded up). Default 2. Also settable in an algorithm section.
#' @param unbiased (optional) With sequence = nested_sampling(...): run the adaptive nested sampler, then nested sampling on its levels (fixed), whose estimate of the evidence is unbiased (Salomone et al.); the adaptive run's estimate is the attribute "log_evidence_adaptive". Default FALSE.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param algorithm_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param fixed_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return Estimate of the marginal likelihood. With sequence = models(k, …) (SMC with transformations), the last model's estimate, with an attribute "models": a data frame with each model's k, log_evidence (the estimate of log p(y | k)) and probability (its posterior probability under k's categorical prior, normalised over the models visited). With sequence = nested_sampling(...), the nested-sampling estimate of the log evidence, with attributes "nested_sample" (the weighted posterior sample: see \code{\link{nested_sampling_weights}}), "levels" (the levels) and "log_prior_mass" (the log prior mass above the last level). With proposal = mixture(…), an attribute "components": each component's count of particles in the last generation and their share of its normalised weight (by the component each particle was first drawn from) and its contribution to the log evidence. Also the attributes "relative_variance", an estimate from this single run of the variance of the evidence estimate divided by the evidence squared (Lee and Whiteley, 2018), valid when the particles are resampled multinomially (resampling_scheme = multinomial) and NA, with a note, when another scheme resampled them (it is then much too small); "distinct_ancestors", the number of distinct initial particles the final particles descend from (when it is 1 the estimate is 1 whatever the run); and, where it applies, "variance_note".
#' @export
SMC_with_MCMC = function(recipe,
                         results_name = "",
                         results_path = getwd(),
                         write_factor_output = TRUE,
                         store = NULL,
                         number_of_particles,
                         parallel = FALSE,
                         smc_iterations_to_store = 2,
                         write_to_file_at_each_iteration = TRUE,
                         constants = list(),
                         external_packages = c(),
                         julia_bin_dir="",
                         julia_required_libraries=c(),
                         verify_cpp_function_types=FALSE,
                         keep_temporary_recipe_code=FALSE,
                         seed = NULL,
                         grain_size = 64,
                         check_factor_index = FALSE,
                         waste_free_chains = 0,
                         initial_points = 0,
                         move_only_after_resampling = FALSE,
                         progress = getOption("ilike.progress", interactive()),
                         algorithm = NULL,
                         unbiased = FALSE,
                         estimator = "product",
                         weighting = NULL,
                         proposal = NULL,
                         record_schedule = FALSE,
                         rounds = 1,
                         round_growth = 2,
                         model_parameter_list,
                         algorithm_parameter_list,
                         fixed_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))

  # (dev/algorithms/smc.md MIS-2) a proposal given here replaces the section's
  if (!is.null(proposal))
    recipe = with_proposal_override(recipe, algorithm, proposal,
                                    function(files) compile(filenames = files,
                                                            constants = constants,
                                                            external_packages = external_packages,
                                                            julia_bin_dir = julia_bin_dir,
                                                            julia_required_libraries = julia_required_libraries,
                                                            verify_cpp_function_types = verify_cpp_function_types,
                                                            keep_temporary_recipe_code = keep_temporary_recipe_code))
  recipe = compiled_recipe(recipe, constants, external_packages = external_packages, julia_bin_dir = julia_bin_dir,
                           julia_required_libraries = julia_required_libraries, verify_cpp_function_types = verify_cpp_function_types,
                           keep_temporary_recipe_code = keep_temporary_recipe_code)
  run = prepare_run("SMC_with_MCMC", recipe, algorithm, options_given(match.call(), environment(), but = "proposal"),
                    check = function(run) check_run_sequence(run, algorithm, constants, "SMC_with_MCMC"))
  if (run$results_directory != "")
    on.exit({
      write_reparameterisation(run$recipe, run$results_directory) # (a reparameterised model's own variable, added when loading)
      write_padded_variables(run$recipe, run$results_directory) # (the variables padded to a model indicator, for load_smc_output)
      if (isTRUE(run$over_data))
        write_data_record(run$recipe, run$results_directory) # (which continue_SMC checks the recipe's data against)
    }, add = TRUE)
  if (is.null(run$several_runs))
    return(run_prepared(run$run))
  if (isTRUE(run$several_runs$unbiased)) nested_sampling_twice(run) else smc_rounds(run)
}

# (path-sampling.md PS-15) a parameter sequence's factors = [...] that leaves out a factor reading s:
# checked at one draw (also for factors whose reads the compiler does not know, such as C++ functions)
check_run_sequence = function(run, algorithm, constants, who)
{
  if (is.null(run$sequence_to_check))
    return(invisible(NULL))
  prepared = suppressWarnings(prepare_recipe(run$recipe, algorithm, constants, transform_allowed = TRUE, enk_likelihood_allowed = TRUE))
  check_sequence_factors(prepared$recipe, run$sequence_to_check, prepared$constants, run$seed, who)
  set_model_state(run) # (the check has run the model)
}

# (NS, dev/algorithms/smc.md V4) unbiased = TRUE with sequence = nested_sampling(...): the adaptive run
# (ANS-SMC), then NS-SMC on its levels (fixed, no adaptive target, no termination but the levels' end),
# whose evidence estimate is unbiased (arXiv-1805.03924, remark 2)
nested_sampling_twice = function(run)
{
  several = run$several_runs
  if (!identical(as.numeric(several$rounds), 1))
    stop("SMC_with_MCMC: unbiased = TRUE (nested sampling) and rounds are not available together.", call. = FALSE)
  sequence = several$sequence
  nested = which(vapply(sequence$sequences, function(s) identical(s$builtin, "nested_sampling"), logical(1)))
  if (length(nested) != 1)
    stop("SMC_with_MCMC: unbiased = TRUE is for a section with sequence = nested_sampling(...).", call. = FALSE)
  adaptive = run_prepared(run$run, NULL, FALSE)
  arguments = sequence$sequences[[nested]]$arguments
  start = if ((length(arguments) >= 2) && is.numeric(arguments[[2]])) arguments[[2]][1] else -1e6
  fixed = list(arguments[[1]], c(start, attr(adaptive, "levels")))
  names(fixed) = c(if (is.null(names(arguments))) "" else names(arguments)[1], "")
  sequence$sequences[[nested]]$arguments = fixed
  result = run_prepared(run$run, list(sequence = sequence, target = list(method = "positive"), smc_termination = list(), add_to_seed = 1))
  attr(result, "log_evidence_adaptive") = as.numeric(adaptive)
  result
}

# (dev/algorithms/smc.md OA2b) The schedule of T steps at equal increments
# of the estimated barrier: Lambda(t) = sum over the steps up to t of
# sqrt(log N - log CESS), the steps' values interpolated monotonely against
# it. A schedule starting at Inf (an ABC tolerance) keeps Inf and its first
# finite point, and places T - 1 steps after that point. The end points are
# kept exactly.
optimise_schedule = function(schedule, cess, n, steps)
{
  if (length(cess) != length(schedule) - 1)
    stop("optimise_schedule: the schedule needs one more point than there are conditional effective sample sizes.", call. = FALSE)
  barrier = c(0, cumsum(sqrt(pmax(log(n) - log(cess), 0))))
  if (is.infinite(schedule[1]))
  {
    s = schedule[-1]
    l = barrier[-1]
    if (length(s) == 1)
      return(c(Inf, rep(s, steps)))
    x = stats::splinefun(l, s, method = "monoH.FC")(seq(l[1], l[length(l)], length.out = steps))
    x[1] = s[1]
    x[steps] = s[length(s)]
    return(c(Inf, x))
  }
  x = stats::splinefun(barrier, schedule, method = "monoH.FC")(seq(0, barrier[length(barrier)], length.out = steps + 1))
  x[1] = schedule[1]
  x[steps + 1] = schedule[length(schedule)]
  x
}

# (OA2b) For each value of a new round's schedule (after its start), the
# population of the previous round nearest to it in the previous round's
# barrier: positions from the previous round's schedule and conditional
# ESSs, interpolated at the values (1-based, as the adaptation_map is read).
round_adaptation_map = function(previous_schedule, previous_cess, n, recorded, values)
{
  barrier = c(0, cumsum(sqrt(pmax(log(n) - log(previous_cess), 0))))
  finite = is.finite(previous_schedule)
  position = function(v) stats::approx(previous_schedule[finite], barrier[finite], xout = v, rule = 2, ties = "ordered")$y
  at_recorded = position(recorded)
  vapply(position(values), function(p) which.min(abs(at_recorded - p)), integer(1))
}

# (OA2b) SMC with MCMC moves in rounds (Syed et al., arXiv-2408.12057; the
# design in dev/algorithms/smc.md OA2): see the rounds argument
smc_rounds = function(run)
{
  several = run$several_runs
  rounds = several$rounds
  round_growth = several$round_growth
  number_of_particles = several$number_of_particles
  results_directory = run$results_directory
  if (!is.numeric(rounds) || (length(rounds) != 1) || is.na(rounds) || (rounds < 1) || (rounds != round(rounds)))
    stop("SMC_with_MCMC: rounds must be a positive whole number.", call. = FALSE)
  if (!is.numeric(round_growth) || (length(round_growth) != 1) || is.na(round_growth) || (round_growth < 1))
    stop("SMC_with_MCMC: round_growth must be a number of at least 1.", call. = FALSE)
  if (several$tree)
    stop("SMC_with_MCMC with rounds: not available with tree = ....", call. = FALSE)
  if (several$waste_free_chains > 0)
    stop("SMC_with_MCMC with rounds: not available with waste_free_chains (each round takes its moves' tuning from the previous round's particles).", call. = FALSE)
  sequences = several$sequence$sequences
  if ((length(sequences) != 1) || !(sequences[[1]]$builtin %in% c("annealing", "parameter")) ||
      (length(sequences[[1]]$arguments) < 2) || !is.numeric(sequences[[1]]$arguments[[2]]))
    stop("SMC_with_MCMC with rounds: needs one sequence, annealing(...) or parameter(...), with its values given.", call. = FALSE)
  first_values = sequences[[1]]$arguments[[2]]
  if (any(is.infinite(first_values[-1])) || (is.infinite(first_values[1]) && (sequences[[1]]$builtin != "parameter")))
    stop("SMC_with_MCMC with rounds: only the first value of the sequence may be infinite.", call. = FALSE)

  round_directory = function(k)
  {
    if (results_directory == "" || k == rounds)
      return(results_directory)
    # results_directory is the folder and the prefix of the files (…/res/ilike)
    directory = file.path(dirname(results_directory), paste0("round_", k))
    dir.create(directory, showWarnings = FALSE)
    file.path(directory, basename(results_directory))
  }
  # round k, with what differs from the section as written
  run_round = function(k, entries = list(), changes = list())
    run_prepared(run$run, c(list(recipe = c(list(record_schedule = TRUE, record_adaptation = TRUE), entries), prefix = round_directory(k), add_to_seed = k - 1),
                            changes), k == rounds)

  result = run_round(1)
  table = data.frame(round = 1L, steps = length(attr(result, "cess")), log_evidence = as.numeric(result),
                     barrier = attr(result, "barrier"))
  schedules = list(attr(result, "schedule"))
  log_evidence_adaptive = as.numeric(result)
  steps = length(attr(result, "cess"))
  for (k in seq_len(rounds)[-1])
  {
    previous = result
    # a round of one target never adapts its moves (that is done at every
    # target but the last), so it has no particles for the next round's to
    # be adapted to
    recorded = attr(previous, "adaptation_schedule")
    if (several$adapts && (length(recorded) == 0))
      stop("SMC_with_MCMC with rounds: round ", k - 1, " had only one target, so it has no particles that round ", k,
           "'s moves can be adapted to (smc_adapt adapts at every target but the last). Give the sequence more values, or let it choose them ",
           "with an adaptive target, e.g. target = cess(0.5).", call. = FALSE)
    steps = ceiling(round_growth * steps)
    schedule = optimise_schedule(attr(previous, "schedule"), attr(previous, "cess"), number_of_particles, steps)
    sequencer = several$sequence
    arguments = sequencer$sequences[[1]]$arguments
    sequencer$sequences[[1]]$arguments = stats::setNames(list(arguments[[1]], schedule),
                                                        c(if (is.null(names(arguments))) "" else names(arguments)[1], ""))
    # the adaptors are called once a step, at the target the step reweighted
    # to: the schedule's values after its start
    entries = if (length(recorded) > 0)
      list(adaptation_source = attr(previous, "adaptation_record"),
           adaptation_map = round_adaptation_map(attr(previous, "schedule"), attr(previous, "cess"), number_of_particles, recorded, schedule[-1]))
    result = run_round(k, entries, list(sequence = sequencer, target = list(method = "positive"), smc_termination = list()))
    table = rbind(table, data.frame(round = k, steps = length(attr(result, "cess")), log_evidence = as.numeric(result),
                                    barrier = attr(result, "barrier")))
    schedules[[k]] = attr(result, "schedule")
  }
  attr(result, "adaptation_record") = NULL
  attr(result, "adaptation_schedule") = NULL
  if (!isTRUE(several$record_schedule))
  {
    attr(result, "schedule") = NULL
    attr(result, "cess") = NULL
    attr(result, "barrier") = NULL
  }
  attr(result, "rounds") = table
  attr(result, "schedules") = schedules
  attr(result, "log_evidence_adaptive") = log_evidence_adaptive
  result
}

#' The weighted posterior sample of a nested-sampling run
#'
#' Nested sampling as SMC (sequence = nested_sampling(...); Salomone, South,
#' Drovandi, Kroese and Johansen 2025, Journal of the Royal Statistical Society
#' Series B 87, 1221-1238) keeps every particle that falls below a new level, with
#' the weight P W L (P the prior mass above the previous level, W its
#' normalised weight, L its likelihood), and the final generation with
#' P_T W L. Together they are a weighted sample from the posterior, and the
#' sum of the weights is the estimate of the evidence. With L replaced by
#' L^beta the same points give the tempered posterior p(theta) L^beta / Z_beta
#' and its evidence, for any beta (accurate for beta at most 1; above 1 the
#' weight sits in the few points at the highest levels).
#'
#' @param result The value returned by \code{\link{SMC_with_MCMC}} for a section with sequence = nested_sampling(...).
#' @param beta (optional) The power of the likelihood, or a vector of them. Default 1 (the posterior).
#' @return A data frame with a column for each element of each variable, the log likelihood, the step at which the point was kept, and the normalised weight (a column "weight", or one per beta, "weight_<beta>"), with the attribute "log_evidence" (the estimate of log Z_beta for each beta).
#' @export
nested_sampling_weights = function(result, beta = 1)
{
  sample = attr(result, "nested_sample")
  if (is.null(sample))
    stop("nested_sampling_weights: the result of SMC_with_MCMC for a section with sequence = nested_sampling(...) is needed.", call. = FALSE)
  columns = list()
  for (variable in names(sample$points))
  {
    values = as.matrix(sample$points[[variable]])
    if (ncol(values) == 1)
      columns[[variable]] = values[, 1]
    else
      for (j in seq_len(ncol(values)))
        columns[[paste0(variable, "[", j, "]")]] = values[, j]
  }
  out = as.data.frame(columns, check.names = FALSE)
  out$log_likelihood = sample$log_likelihood
  out$step = sample$step
  log_evidence = numeric(length(beta))
  for (b in seq_along(beta))
  {
    # the weight with L^beta in place of L: log w - (1 - beta) l
    log_w = sample$log_weight - (1 - beta[b])*sample$log_likelihood
    largest = max(log_w)
    log_evidence[b] = largest + log(sum(exp(log_w - largest)))
    out[[if (length(beta) == 1) "weight" else paste0("weight_", beta[b])]] = exp(log_w - log_evidence[b])
  }
  names(log_evidence) = beta
  attr(out, "log_evidence") = log_evidence
  out
}

# (divide-and-conquer SMC) the section's tree = node(…), as the language
# wrote it among the section's methods (NULL without one)
dc_tree_of = function(recipe)
{
  for (method in recipe[["method"]])
    if (is.list(method) && ("dc_tree" %in% names(method)))
      return(method[["dc_tree"]])
  NULL
}

#' The tree of divide-and-conquer SMC
#'
#' The tree that SMC() would use for an algorithm section with tree = … (written in the section, or tree = automatic, built from the model's statements), without running it: one row per node, with its parent, the variables or elements it holds and the number of the model's terms it anneals in. A node's target is the model's terms in its subtree; the root's is the posterior.
#'
#' @param recipe A pre-compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param algorithm (optional) The name of the algorithm section (needed when the recipe has several).
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param seed (optional) The seed of the draws of the prior that give the variables' sizes.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A data frame with columns node, parent (NA for the root), elements and terms.
#' @export
dc_tree = function(recipe,
                   algorithm = NULL,
                   constants = list(),
                   seed = 1,
                   model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  prepared = prepare_recipe(recipe, algorithm, constants)
  warn_flat_evidence(prepared$recipe, "SMC_with_MCMC")
  recipe = prepared$recipe
  recipe$dc_tree = dc_tree_of(recipe)
  note_section_entry_read("dc_tree") # (read here, for check_section_keys)
  if (is.null(recipe$dc_tree))
    stop("dc_tree: the algorithm section has no tree = ....", call. = FALSE)
  table = do_dc_tree(recipe, prepared$constants, seed)
  table$log_evidence = NULL
  table
}

