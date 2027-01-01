#' Find a mode or a maximum likelihood with optimiser moves.
#'
#' Runs an algorithm section whose moves are optimisers (\code{sgd}, \code{adam},
#' \code{newton} or \code{lbfgs}; the ilike book, section "Optimisers") and reports the
#' result: each chain is a restart. The objective is the log of the moves'
#' factors: the posterior's mode by default, the likelihood's maximum when the
#' moves are given \code{factors = [...]} without the prior. The path is
#' written as \code{MCMC} writes a chain (load it with
#' \code{load_mcmc_output}). End the run with \code{termination =
#' converged(gradient = 1e-8)} (stops when the gradient is that small) or
#' \code{termination = iterations(n)}.
#'
#' @param recipe A compiled ilike recipe, or the name of an ilike file.
#' @param initial_values (optional) A list of starting points, one per chain (a named list each).
#' @param results_name (optional) A folder for the path; by default a temporary one, removed afterwards.
#' @param results_path (optional) Where results_name is made (default: the working directory).
#' @param algorithm (optional) The name of the algorithm section (needed when the recipe has several).
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param seed (optional) The seed of the random numbers (default 1).
#' @param refine (optional) For a section annealing beyond power 1 (a global search): the name of a section of
#' local optimisers (e.g. lbfgs), run from the best particle found; give it the same objective (factors).
#' @param ... Other arguments of \code{\link{MCMC}} (e.g. \code{number_of_chains}), or of \code{\link{SMC_with_MCMC}} for an annealing section.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A list: \code{optimum}, each chain's last point (a list of named lists); \code{average}, the mean of
#' the second half of each chain's path (Polyak-Ruppert averaging, for noisy gradients); \code{objective}, the
#' log of the moves' factors at each optimum; \code{hessian}, the Hessian of that objective at the first chain's
#' optimum with respect to the moved variables (on the model's scale; from the model's second derivatives,
#' NULL with a warning where a factor has none), with \code{variables} naming its order;
#' \code{gradient_norm}, each chain's last gradient norm; \code{iterations}, each chain's number of iterations;
#' \code{path}, the loaded path; and \code{factors}, the factors of the objective (numbered from 1; all when NULL).
#' For a section whose sequence is annealing beyond power 1 (\code{sequence = annealing(power, [0, 1, 1000])};
#' the ilike book, section "SMC sequence"), the search is global: SMC_with_MCMC (or, with one particle and a fixed
#' schedule, simulated annealing) follows the annealed targets, and the list has \code{optimum}, the particle of the
#' last generation with the largest objective (the factors annealing raises: the likelihood's, or with
#' \code{objective = posterior} or \code{whole_posterior} all of them), \code{objective}, \code{particles} and
#' \code{particle_objectives} (the last generation), \code{iterations} (the number of targets), \code{hessian},
#' \code{method} ("annealing") and, with \code{refine}, \code{annealed_optimum} and \code{annealed_objective}
#' (before the local optimisers) and \code{refine_iterations}. With an annealing section, \code{best} and \code{best_objective}: the best point seen, of every generation
#' reweighted at powers of 1 or more (each particle's objective read from its incremental weight, with no extra
#' evaluations) and of the last generation; \code{refine} starts from it.
#' For a section with \code{move t = saem(theta, iterations = K, ...)} beside moves on latent variables (the ilike book,
#' section "Latent variables: SAEM"), SAEM: one start in \code{initial_values}; the list has \code{optimum} (theta's last
#' value), \code{average} (the mean of the second half of the steps after the burn-in), \code{path} (theta and the gain at
#' every step), \code{iterations} (the steps taken), \code{variables}, \code{factors}, \code{method} ("saem") and
#' \code{objective} (NA: the marginal likelihood is not computed). After the steps, theta is held at the average for
#' \code{information = L} more generations (default 10): from them, Louis' identity estimates the observed information
#' I, and the list has \code{hessian} (-I, labelled by theta's elements), \code{standard_errors} (the square roots of the
#' diagonal of I's inverse; NA with a warning if I is not positive definite; for a probability vector, the inverse of I
#' restricted to the directions that keep its sum at 1) and \code{information_generations}; with
#' \code{information = 0}, \code{hessian} and \code{standard_errors} are NULL. With \code{information = averaged}
#' no generations are held: Louis' two terms are averaged through the steps (saem with its gains, pgd over the steps of
#' the average), and \code{information_averaged} is TRUE. \code{information_mc_error} and
#' \code{standard_errors_mc_error} are the Monte Carlo standard deviations of I's elements and of the standard errors
#' (from the spread of the generations' or steps' estimates, with batch means for correlated steps). With \code{stop = converged(score = z,
#' window = m)} the steps end once the particles' mean score, averaged over the last m steps, is within z of its
#' standard error of 0 (\code{stopped_by_score} is then TRUE). With \code{objective = likelihood} (in saem or pgd) the
#' prior of theta is left out of the steps, the information and the score: the result is the maximum likelihood
#' estimate, its standard errors and \code{hessian} the likelihood's (the default, \code{objective = posterior}, gives the
#' posterior mode).
#' With \code{move t = pgd(theta, iterations = K, ...)} the same, from gradient steps (\code{method} "pgd"; no burn-in).
#' With \code{pgd(..., weights = ratio)} or \code{saem(..., weights = ratio)} the particles are reweighted when theta changes (each step shortened to keep
#' the conditional effective sample size), and \code{path} also has \code{log_evidence}: the running estimate of
#' log p(y | theta) + log p(theta) at each step's theta (log p(y | theta) with \code{objective = likelihood}; the first
#' particles are drawn with theta at its start), and
#' \code{objective} is its last value. That is at \code{average}, not at \code{optimum}: after the last step theta is held at the
#' average for the standard errors, and the last row of \code{log_evidence} is there too (with \code{information = 0} or
#' \code{averaged} nothing is held, and both are at \code{optimum}). It is reliable with an annealed section: without one, the first step is
#' a single importance step and the estimate can be far too low. With \code{sequence = annealing(power, ...)} in the section, the power at each step is beside it, and a warning
#' is given if the steps ended before the power reached 1 (for saem, also if it reached 1 after the burn-in); the
#' \code{fraction} column is the part of each proposed step taken.
#' @export
maximise = function(recipe,
                    initial_values = list(),
                    results_name = "",
                    results_path = getwd(),
                    algorithm = NULL,
                    constants = list(),
                    seed = 1,
                    refine = NULL,
                    ...,
                    model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  plan = maximise_plan(recipe, initial_values, algorithm, constants, seed, refine, ...)
  plan$run(plan, results_name, results_path)
}

# What maximise() runs, by the kind of section: the call of MCMC() or SMC_with_MCMC() (planned), what
# is needed afterwards, and the function that makes the run and reads the answer from it
maximise_plan = function(recipe, initial_values, algorithm, constants, seed, refine, ...)
{
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  if (!identical(recipe$language, "ilike"))
    stop("maximise: a recipe in the ilike language is needed.", call. = FALSE)
  available = names(recipe$algorithms)
  name = if (is.null(algorithm)) { if (length(available) == 1) available else stop("maximise: choose an algorithm section with algorithm = \"...\".", call. = FALSE) } else algorithm
  section = recipe$algorithms[[name]]
  if (is.null(section))
    stop(paste0("maximise: the recipe has no algorithm called ", name, "."), call. = FALSE)
  # (ML) a section with saem(...) or pgd(...): SAEM or the score step over its
  # variables, from a population of the section's moves on the latent variables
  # (SMC_with_MCMC, not reweighted)
  for (kind in c("saem", "pgd"))
    if (!is.null(section[[kind]]))
    {
      if (!is.null(refine))
        stop("maximise: refine = \"section\" follows a global search by annealing, not ", kind, "(...).", call. = FALSE)
      return(held_update_plan(recipe, name, section, kind, initial_values, constants, seed, ...))
    }
  # (G) a section annealing beyond power 1: a global search by annealed SMC (or
  # simulated annealing, with one particle)
  for (m in section$method)
    if (!is.null(m$smc_sequence) && (m$smc_sequence$type %in% c("annealing", "tempering", "level_set")))
      return(annealing_plan(recipe, name, section, m$smc_sequence, initial_values, constants, seed, refine, ...))
  if (!is.null(refine))
    stop("maximise: refine = \"section\" follows a global search by annealing (an algorithm section with sequence = annealing(...) beyond power 1).", call. = FALSE)
  optimiser_plan(recipe, name, section, c("sgd", "adam", "newton", "lbfgs"), "maximise", initial_values, constants, seed, ...)
}

# The run of a section of optimiser moves (maximise(), kinds the optimisers)
# or of robbins_monro moves (find_root(): no objective or Hessian, h's norm
# instead): planned, and made. Internal.
optimiser_plan = function(recipe, name, section, kinds, who, initial_values, constants, seed, ...)
{
  moves = list()
  for (kind in grep("_proposal$", names(section), value = TRUE))
    for (entry in section[[kind]])
    {
      proposal = entry[[kind]]
      type = if (is.list(proposal) && !is.null(proposal$type)) proposal$type else ""
      if (!(kind == "unadjusted_proposal" && type %in% kinds))
      {
        if (who == "find_root")
          stop(paste0("find_root: the moves of algorithm ", name, " must be robbins_monro(...) moves (for a maximum, use maximise())."), call. = FALSE)
        stop(paste0("maximise: the moves of algorithm ", name, " must be optimisers (move m = sgd(...), adam(...), newton(...) or lbfgs(...)); ",
                    if (type == "robbins_monro") "for a root of h, use find_root()." else "for sampling, use MCMC."), call. = FALSE)
      }
      index = entry[["unadjusted_factor_index"]]
      moves[[length(moves) + 1]] = list(variables = proposal$variables,
                                        factors = if (is.null(index)) NULL else sort(as.integer(do_recipe_factor_index(list(index = index)))))
    }
  if (length(moves) == 0)
    stop(paste0(who, ": algorithm ", name, " has no moves."), call. = FALSE)
  # the objective's factors: the moves' (all, unless every move names the same ones)
  factors = moves[[1]]$factors
  for (m in moves)
    if (!identical(m$factors, factors))
      factors = NULL
  # (C567) a stacked move ([s, mu]) names its variables "s;mu": the Hessian is over each of them
  variables = unique(unlist(strsplit(unlist(lapply(moves, function(m) m$variables)), ";", fixed = TRUE)))

  list(planned = planned_call("MCMC", quote(f(recipe, initial_values = initial_values, constants = constants, seed = seed, algorithm = name, ...)), environment()),
       recipe = recipe, name = name, constants = constants, factors = factors, variables = variables, who = who, run = run_optimiser_section)
}

run_optimiser_section = function(plan, results_name, results_path)
{
  recipe = plan$recipe
  name = plan$name
  constants = plan$constants
  factors = plan$factors
  variables = plan$variables
  who = plan$who

  temporary = (results_name == "")
  if (temporary)
  {
    results_name = basename(tempfile(paste0("ilike_", who, "_")))
    results_path = tempdir()
  }
  directory = file.path(results_path, results_name)
  if (temporary)
    on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  make_planned_call(plan$planned, results_name = results_name, results_path = results_path)
  path = load_mcmc_output(directory)
  diagnostics = tryCatch(load_mcmc_diagnostics(directory), error = function(e) NULL)

  # each chain's last point and the mean of its second half, as named lists
  point = function(rows)
  {
    out = list()
    for (v in unique(rows$ParameterName))
    {
      r = rows[rows$ParameterName == v, ]
      out[[v]] = r$Value[order(r$Dimension)]
    }
    out
  }
  chains = sort(unique(path$Chain))
  optimum = list(); average = list(); iterations = integer(0); gradient_norm = numeric(0)
  for (k in chains)
  {
    rows = path[path$Chain == k, ]
    last = max(rows$Iteration)
    optimum[[length(optimum) + 1]] = point(rows[rows$Iteration == last, ])
    half = rows[rows$Iteration > last/2, ]
    means = aggregate(Value ~ ParameterName + Dimension, data = half, FUN = mean)
    average[[length(average) + 1]] = point(means)
    iterations = c(iterations, last)
    if (!is.null(diagnostics) && ("gradient_norm" %in% names(diagnostics)))
    {
      d = diagnostics[diagnostics$Chain == k, ]
      gradient_norm = c(gradient_norm, d$gradient_norm[which.max(d$Iteration)])
    }
  }
  if (who == "find_root")
    return(list(root = optimum, average = average, h_norm = gradient_norm, iterations = iterations, variables = variables, path = path))
  index = if (is.null(factors)) integer(0) else factors
  objective = sapply(optimum, function(p) evaluate_log(recipe, parameters = p, index = index,
                                                     constants = constants, algorithm = name))
  hessian = tryCatch(evaluate_hessian_log(recipe, parameters = optimum[[1]], variables = variables, index = index,
                                          constants = constants, algorithm = name),
                     error = function(e) { warning(paste("maximise: no Hessian:", conditionMessage(e)), call. = FALSE); NULL })
  list(optimum = optimum, average = average, objective = objective, hessian = hessian, variables = variables,
       gradient_norm = gradient_norm, iterations = iterations, path = path, factors = factors)
}

# (G, dev/algorithms/optimisation.md) maximise() on a section whose sequence is
# annealing beyond power 1: SMC_with_MCMC follows the targets exp(power * l)
# (the factors the objective raises: annealing's objective = likelihood,
# posterior or whole_posterior, or its factors = [...]); the answer is the
# particle of the last generation with the largest objective, optionally
# polished by the local optimisers of the section named by refine. Internal.
annealing_plan = function(recipe, name, section, annealing, initial_values, constants, seed, refine, ...)
{
  if (length(initial_values) > 0)
    stop("maximise: algorithm ", name, " is an annealing search, whose particles start from the prior (or its proposal): initial_values do not apply.", call. = FALSE)
  # (X) a level-set section (the cross-entropy method as SMC): the objective is
  # the likelihood's factors or the posterior's; no schedule beyond 1, and no
  # best point from the weights (they are 0 or 1)
  level_set = identical(annealing$type, "level_set")
  schedule = if (level_set) Inf else unlist(annealing$parameters[[1]])
  if (!level_set && (!is.numeric(schedule) || (max(schedule) <= 1)))
    stop("maximise: algorithm ", name, "'s annealing ends at power ", max(schedule), ": a search for a maximum needs powers above 1 ",
         "(e.g. sequence = annealing(power, [0, 1, 1000], steps = 50) with target = cess(0.9), or particles = 1 and steps for simulated annealing).", call. = FALSE)
  objective_kind = if (level_set) { if (is.null(section$level_set_objective)) "likelihood" else section$level_set_objective }
                   else if (is.null(section$annealing_objective)) "likelihood" else section$annealing_objective
  listed = annealing$parameters$factors
  kind_of_factor = function(f) {
    if (!is.list(f)) return("likelihood")
    if (any(c("prior", "evaluate_log_prior") %in% names(f))) return("prior")
    if ("simulate_prior" %in% names(f)) return("none")
    "likelihood"
  }
  kinds = vapply(recipe$factor, kind_of_factor, "")
  if (!is.null(listed))
    index = sort(as.integer(listed))
  else if (objective_kind == "likelihood")
  {
    if (!level_set && !is.null(section$is_proposal))
      stop("maximise: with a proposal and no factors listed, annealing raises every factor (the prior too) and the proposal to 1 - power; ",
           "give objective = posterior (the posterior's mode) or factors = [...] (the listed factors' maximum).", call. = FALSE)
    index = which(kinds == "likelihood")
  }
  else
    index = integer(0)

  # (only the last generation is needed: written once, at the end, unless asked
  # otherwise; writing at every target is what costs a long schedule its time)
  extra = list(...)
  if (is.null(extra$write_to_file_at_each_iteration))
    extra$write_to_file_at_each_iteration = FALSE
  # (L4) the best particle of all generations at powers >= 1, from the weights
  tracked = recipe
  if (!level_set)
    tracked$algorithms[[name]]$track_best_variable = as.character(annealing$variables)
  call = as.call(c(quote(f), list(quote(tracked), constants = quote(constants), seed = quote(seed), algorithm = quote(name)), extra))
  list(planned = planned_call("SMC_with_MCMC", call, environment()), recipe = recipe, name = name, constants = constants, seed = seed, refine = refine,
       index = index, level_set = level_set, objective_kind = objective_kind, run = maximise_by_annealing)
}

maximise_by_annealing = function(plan, results_name, results_path)
{
  recipe = plan$recipe
  name = plan$name
  constants = plan$constants
  index = plan$index
  temporary = (results_name == "")
  if (temporary)
  {
    results_name = basename(tempfile("ilike_maximise_"))
    results_path = tempdir()
  }
  directory = file.path(results_path, results_name)
  if (temporary)
    on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  run = make_planned_call(plan$planned, results_name = results_name, results_path = results_path)
  best_all = attr(run, "best")
  best_all_objective = attr(run, "best_objective")
  path = load_smc_output(directory)
  final = path[path$Target == max(path$Target), ]
  final = final[final$Iteration == max(final$Iteration), ] # (the generation after the last moves)
  point = function(rows)
  {
    out = list()
    for (v in unique(rows$ParameterName))
    {
      r = rows[rows$ParameterName == v, ]
      out[[v]] = r$Value[order(r$Dimension)]
    }
    out
  }
  particles = lapply(sort(unique(final$Particle)), function(k) point(final[final$Particle == k, ]))
  # (evaluate_log leaves the section's SMC settings, particles and so on, to the SMC, C1661)
  objectives = vapply(particles, function(p) evaluate_log(recipe, parameters = p, index = index, constants = constants,
                                                         algorithm = name), 0.0)
  best = which.max(objectives)
  variables = unique(final$ParameterName)
  # (L4) the best point seen: of every generation reweighted at powers >= 1
  # (tracked in the run) and of the last generation (after the last moves)
  if (!is.null(best_all))
    best_all = lapply(best_all, function(v) as.vector(v))[variables]
  if (is.null(best_all) || !(best_all_objective > objectives[best]))
  {
    best_all = particles[[best]]
    best_all_objective = objectives[best]
  }
  result = list(optimum = list(particles[[best]]), objective = objectives[best], particles = particles, particle_objectives = objectives,
                best = list(best_all), best_objective = best_all_objective,
                variables = variables, iterations = max(path$Target), path = path,
                factors = if (length(index) == 0) NULL else index, method = if (plan$level_set) "level_set" else "annealing",
                annealing_objective = plan$objective_kind)
  if (!is.null(plan$refine))
  {
    start = best_all
    polished = maximise(recipe, initial_values = list(start), algorithm = plan$refine, constants = constants, seed = plan$seed)
    result$annealed_optimum = result$optimum
    result$annealed_objective = result$objective
    result$optimum = polished$optimum
    result$objective = polished$objective
    result$hessian = polished$hessian
    result$refine_iterations = polished$iterations
    return(result)
  }
  result$hessian = tryCatch(evaluate_hessian_log(recipe, parameters = particles[[best]], variables = variables, index = index,
                                                 constants = constants, algorithm = name),
                            error = function(e) { warning(paste("maximise: no Hessian:", conditionMessage(e)), call. = FALSE); NULL })
  result
}

# (ML, dev/algorithms/optimisation.md) maximise() on a section with saem(theta, ...)
# (SAEM: Delyon, Lavielle & Moulines 1999; with MCMC draws, Kuhn & Lavielle 2004)
# or pgd(theta, ...) (the score step: particle gradient descent, Kuntz, Lim &
# Johansen 2023; with noise = true the interacting particle Langevin
# algorithm, Akyildiz et al.), run by SMC_with_MCMC with theta held fixed
# across the particles and updated after each generation's moves. The answer:
# theta's last value, the Polyak average of the second half of the steps after
# the burn-in (SAEM's; none for pgd), and the path. Internal.
held_update_plan = function(recipe, name, section, kind, initial_values, constants, seed, ...)
{
  saem = section[[kind]]
  label = if (kind == "saem") "SAEM" else "pgd(...)"
  variables = as.character(saem$variables)
  if (length(initial_values) != 1)
    stop("maximise: algorithm ", name, " is ", label, ": give its starting values as initial_values = list(list(",
         paste0(variables, " = ...", collapse = ", "), ")) (one start: the particles are one population).", call. = FALSE)
  start = initial_values[[1]]
  missing = setdiff(variables, names(start))
  if (length(missing) > 0)
    stop("maximise: algorithm ", name, " is ", label, ": initial_values has no starting value for ", paste(missing, collapse = ", "), ".", call. = FALSE)
  start = start[variables]
  run_recipe = recipe
  run_recipe$algorithms[[name]][[kind]]$start = lapply(start, function(v) if (is.matrix(v)) v else as.numeric(v))

  extra = list(...)
  if (is.null(extra$write_to_file_at_each_iteration))
    extra$write_to_file_at_each_iteration = FALSE
  call = as.call(c(quote(f), list(quote(run_recipe), constants = quote(constants), seed = quote(seed), algorithm = quote(name)), extra))
  list(planned = planned_call("SMC_with_MCMC", call, environment()), section = section, kind = kind, start = start, variables = variables,
       run = maximise_by_held_update)
}

maximise_by_held_update = function(plan, results_name, results_path)
{
  section = plan$section
  kind = plan$kind
  saem = section[[kind]]
  start = plan$start
  variables = plan$variables
  temporary = (results_name == "")
  if (temporary)
  {
    results_name = basename(tempfile("ilike_maximise_"))
    results_path = tempdir()
  }
  directory = file.path(results_path, results_name)
  if (temporary)
    on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  # (the defaults SMC_with_MCMC announces, one move per step, no adaptive target,
  # are SAEM's own: not announced)
  run = suppressMessages(make_planned_call(plan$planned, results_name = results_name, results_path = results_path))
  info = attr(run, "held_update")
  if (is.null(info))
    stop("maximise: the run returned no path.", call. = FALSE)
  values = as.matrix(info$path)
  labels = as.character(info$labels)
  steps = nrow(values) - 1
  # a row of theta's elements as a named list, in each starting value's shape
  # (the elements are in the order of the variables, each column by column)
  as_point = function(row)
  {
    out = list()
    position = 0
    for (v in variables)
    {
      n = length(start[[v]])
      x = row[position + seq_len(n)]
      if (is.matrix(start[[v]]))
        x = matrix(x, nrow = nrow(start[[v]]))
      out[[v]] = x
      position = position + n
    }
    out
  }
  path = data.frame(step = 0:steps, gain = as.numeric(info$gain))
  path = cbind(path, as.data.frame(values))
  names(path) = c("step", "gain", labels)
  # (ML4) weights = ratio: generation g (1-based) is weighted at the value of
  # row g - 1, so each row has the SMC's running estimate of the log
  # normalising constant at it: at power 1, log p(y | theta) + log p(theta).
  # (C2700) The last row's is at the average when theta is then held there for
  # the standard errors (information = L): the reweighting after the last step
  # goes straight to it.
  # (ML4b) The first particles are drawn at the start theta_0, and the SMC's
  # estimate lacks only log p(theta_0) (the prior cancels with the first
  # proposal), added here; when it is not known (theta's prior reads other
  # parameters, or the first proposal is not the model's prior alone) the
  # column is right up to a constant the same for every row, and objective
  # stays NA. The annealing's power, when the section has one, beside it.
  objective = NA_real_
  ratio = identical(as.character(saem$weights), "ratio")
  if (ratio)
  {
    evidence = as.numeric(info$log_evidence)
    at_rows = rep(NA_real_, steps + 1)
    used = seq_len(min(length(evidence), steps + 1))
    at_rows[used] = evidence[used]
    constant = as.numeric(info$start_log_prior)
    absolute = (length(constant) == 1) && is.finite(constant)
    if (absolute)
      at_rows = at_rows + constant
    path$log_evidence = at_rows
    # (ML4c) the fraction of each proposed step taken (1: not shortened)
    fraction = as.numeric(info$fraction)
    path$fraction = c(NA_real_, fraction[seq_len(steps)])[seq_len(steps + 1)]
    at_one = TRUE
    if (isTRUE(saem$own_sequence))
    {
      power_variable = "power"
      for (m in section$method)
        if (!is.null(m$smc_sequence) && !is.null(m$smc_sequence$variables))
          power_variable = as.character(m$smc_sequence$variables)[1]
      schedule = as.numeric(info$schedule)
      powers = rep(NA_real_, steps + 1)
      powers[used] = schedule[used]
      path[[power_variable]] = powers
      at_one = isTRUE(powers[steps + 1] >= 1 - 1e-12)
      # (ML4c) SAEM's averaged statistics should be at power 1 after the
      # burn-in: those averaged while the power rose stay in the average
      if ((kind == "saem") && at_one)
      {
        reached = which(powers >= 1 - 1e-12)[1] - 1
        if (reached > as.numeric(saem$burnin))
          warning("maximise: the annealing reached ", power_variable, " = 1 at step ", reached, ", after the burn-in (", saem$burnin,
                  " steps), so the averaged statistics include some from the tempered likelihood: a longer burnin is safer.",
                  call. = FALSE)
      }
      if (!at_one)
        warning("maximise: the steps ended before the annealing reached ", power_variable, " = 1 (", signif(powers[steps + 1], 3),
                "), so the estimate is for a tempered likelihood: more iterations are needed.", call. = FALSE)
    }
    if (absolute && at_one)
      objective = at_rows[steps + 1]
  }
  # (ML3) the average is computed in C++ (the mean of the steps after
  # burnin + (steps - burnin)/2), where theta was then held for the Louis
  # estimate of the observed information I: hessian = -I, standard errors
  # sqrt(diag(I^-1))
  hessian = NULL
  standard_errors = NULL
  information_mc_error = NULL
  standard_errors_mc_error = NULL
  if (!is.null(info$information))
  {
    information = as.matrix(info$information)
    dimnames(information) = list(labels, labels)
    hessian = -information
    # (ML2b) a probability vector moves only in the directions summing to 0:
    # the covariance is J (J' I J)^-1 J', J a basis of the directions theta
    # can move in (the identity without such a vector)
    J = if (is.null(info$constraint_basis)) diag(nrow(information)) else as.matrix(info$constraint_basis)
    restricted = t(J) %*% information %*% J
    restricted = (restricted + t(restricted))/2
    inverse = tryCatch(if (all(eigen(restricted, symmetric = TRUE, only.values = TRUE)$values > 0)) J %*% solve(restricted) %*% t(J) else NULL,
                       error = function(e) NULL)
    if (is.null(inverse))
    {
      warning("maximise: the estimate of the observed information at the average is not positive definite, so there are no ",
              "standard errors (more particles, or more generations with information = ..., may help).", call. = FALSE)
      standard_errors = stats::setNames(rep(NA_real_, length(labels)), labels)
    }
    else
      standard_errors = stats::setNames(sqrt(diag(inverse)), labels)
    # (ML3c) the Monte Carlo standard deviations of I's elements and of the
    # standard errors (from the generations' or steps' spread, by batch means)
    if (!is.null(info$information_mc_error))
    {
      information_mc_error = as.matrix(info$information_mc_error)
      dimnames(information_mc_error) = list(labels, labels)
    }
    if (!is.null(info$standard_errors_mc_error) && !is.null(inverse))
      standard_errors_mc_error = stats::setNames(as.numeric(info$standard_errors_mc_error), labels)
  }
  else if (nzchar(as.character(info$information_problem)))
    warning("maximise: no standard errors: ", as.character(info$information_problem), call. = FALSE)
  list(optimum = list(as_point(values[nrow(values), ])), average = list(as_point(as.numeric(info$average))),
       objective = objective, hessian = hessian, standard_errors = standard_errors,
       information_mc_error = information_mc_error, standard_errors_mc_error = standard_errors_mc_error,
       information_generations = as.integer(info$information_generations), information_averaged = isTRUE(info$information_averaged),
       stopped_by_score = isTRUE(info$stopped_by_score),
       variables = variables, iterations = steps, path = path, factors = as.integer(saem$factors), method = kind)
}

#' Find a root of a function by stochastic approximation.
#'
#' Runs an algorithm section whose moves are \code{robbins_monro(x, h = cpp::h, ...)} (the ilike book, section
#' "Optimisers"): each iteration moves x towards a zero of h, a C++ function of the file,
#' \code{Parameters h(RandomNumberGenerator &rng, const Parameters &parameters)}, returning h's value under x's name.
#' h may be noisy (it may draw from rng, e.g. a simulation): the gain a_k = rate/(k + 1 + offset)^decay then averages the
#' noise out (Robbins and Monro 1951), and the Polyak average of the second half of the path estimates the root. With
#' \code{jacobian = spsa(c = ...)} the step is Newton's, x <- x - a_k Jbar^-1 h(x), with Jbar the running mean of
#' Jacobian estimates from h at x +- c Delta (Spall 2000). Each chain is a restart. End the run with
#' \code{termination = converged(gradient = 1e-8)} (stops when |h| is that small: for an exact h) or
#' \code{termination = iterations(n)}.
#'
#' @param recipe A compiled ilike recipe, or the name of an ilike file.
#' @param initial_values (optional) A list of starting points, one per chain (a named list each).
#' @param results_name (optional) A folder for the path; by default a temporary one, removed afterwards.
#' @param results_path (optional) Where results_name is made (default: the working directory).
#' @param algorithm (optional) The name of the algorithm section (needed when the recipe has several).
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param seed (optional) The seed of the random numbers (default 1).
#' @param ... Other arguments of \code{\link{MCMC}} (e.g. \code{number_of_chains}).
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A list: \code{root}, each chain's last point (a list of named lists); \code{average}, the mean of the second
#' half of each chain's path (the estimate for a noisy h); \code{h_norm}, each chain's last |h|; \code{iterations};
#' \code{variables}; and \code{path}, the loaded path.
#' @export
find_root = function(recipe,
                     initial_values = list(),
                     results_name = "",
                     results_path = getwd(),
                     algorithm = NULL,
                     constants = list(),
                     seed = 1,
                     ...,
                     model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  plan = find_root_plan(recipe, initial_values, algorithm, constants, seed, ...)
  plan$run(plan, results_name, results_path)
}

find_root_plan = function(recipe, initial_values, algorithm, constants, seed, ...)
{
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  if (!identical(recipe$language, "ilike"))
    stop("find_root: a recipe in the ilike language is needed.", call. = FALSE)
  available = names(recipe$algorithms)
  name = if (is.null(algorithm)) { if (length(available) == 1) available else stop("find_root: choose an algorithm section with algorithm = \"...\".", call. = FALSE) } else algorithm
  section = recipe$algorithms[[name]]
  if (is.null(section))
    stop(paste0("find_root: the recipe has no algorithm called ", name, "."), call. = FALSE)
  optimiser_plan(recipe, name, section, "robbins_monro", "find_root", initial_values, constants, seed, ...)
}
