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
#' @param model_parameter_list (optional) Values for the constants of the model.
#' @param seed (optional) The seed of the random numbers (default 1).
#' @param refine (optional) For a section annealing beyond power 1 (a global search): the name of a section of
#' local optimisers (e.g. lbfgs), run from the best particle found; give it the same objective (factors).
#' @param ... Other arguments of \code{\link{MCMC}} (e.g. \code{number_of_chains}), or of \code{\link{SMC_with_MCMC}} for an annealing section.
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
#' @export
maximise = function(recipe,
                    initial_values = list(),
                    results_name = "",
                    results_path = getwd(),
                    algorithm = NULL,
                    model_parameter_list = list(),
                    seed = 1,
                    refine = NULL,
                    ...)
{
  if (is.character(recipe))
    recipe = compile(filenames = recipe, model_parameter_list = model_parameter_list)
  if (!identical(recipe$language, "ilike"))
    stop("maximise: a recipe in the ilike language is needed.")
  available = names(recipe$algorithms)
  name = if (is.null(algorithm)) { if (length(available) == 1) available else stop("maximise: choose an algorithm section with algorithm = \"...\".") } else algorithm
  section = recipe$algorithms[[name]]
  if (is.null(section))
    stop(paste0("maximise: the recipe has no algorithm called ", name, "."))
  # (G) a section annealing beyond power 1: a global search by annealed SMC (or
  # simulated annealing, with one particle)
  for (m in section$method)
    if (!is.null(m$smc_sequence) && (m$smc_sequence$type %in% c("annealing", "tempering", "level_set")))
      return(maximise_by_annealing(recipe, name, section, m$smc_sequence, initial_values, results_name, results_path,
                                   model_parameter_list, seed, refine, ...))
  if (!is.null(refine))
    stop("maximise: refine = \"section\" follows a global search by annealing (an algorithm section with sequence = annealing(...) beyond power 1).")
  run_optimiser_section(recipe, name, section, c("sgd", "adam", "newton", "lbfgs"), "maximise", initial_values, results_name,
                        results_path, model_parameter_list, seed, TRUE, ...)
}

# The run of a section of optimiser moves (maximise(), kinds the optimisers)
# or of robbins_monro moves (find_root(), objective = FALSE: no objective or
# Hessian, h's norm instead). Internal.
run_optimiser_section = function(recipe, name, section, kinds, who, initial_values, results_name, results_path,
                                 model_parameter_list, seed, objective, ...)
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
    stop(paste0(who, ": algorithm ", name, " has no moves."))
  # the objective's factors: the moves' (all, unless every move names the same ones)
  factors = moves[[1]]$factors
  for (m in moves)
    if (!identical(m$factors, factors))
      factors = NULL
  # (C567) a stacked move ([s, mu]) names its variables "s;mu": the Hessian is over each of them
  variables = unique(unlist(strsplit(unlist(lapply(moves, function(m) m$variables)), ";", fixed = TRUE)))

  temporary = (results_name == "")
  if (temporary)
  {
    results_name = basename(tempfile(paste0("ilike_", who, "_")))
    results_path = tempdir()
  }
  directory = file.path(results_path, results_name)
  if (temporary)
    on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  MCMC(recipe, results_name = results_name, results_path = results_path, initial_values = initial_values,
       model_parameter_list = model_parameter_list, seed = seed, algorithm = name, ...)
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
  if (!objective)
    return(list(root = optimum, average = average, h_norm = gradient_norm, iterations = iterations, variables = variables, path = path))
  index = if (is.null(factors)) integer(0) else factors
  objective = sapply(optimum, function(p) evaluate_log(recipe, parameters = p, index = index,
                                                     model_parameter_list = model_parameter_list, algorithm = name))
  hessian = tryCatch(evaluate_hessian_log(recipe, parameters = optimum[[1]], variables = variables, index = index,
                                          model_parameter_list = model_parameter_list, algorithm = name),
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
maximise_by_annealing = function(recipe, name, section, annealing, initial_values, results_name, results_path,
                                 model_parameter_list, seed, refine, ...)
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

  temporary = (results_name == "")
  if (temporary)
  {
    results_name = basename(tempfile("ilike_maximise_"))
    results_path = tempdir()
  }
  directory = file.path(results_path, results_name)
  if (temporary)
    on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  # (only the last generation is needed: written once, at the end, unless asked
  # otherwise; writing at every target is what costs a long schedule its time)
  extra = list(...)
  if (is.null(extra$write_to_file_at_each_iteration))
    extra$write_to_file_at_each_iteration = FALSE
  # (L4) the best particle of all generations at powers >= 1, from the weights
  tracked = recipe
  if (!level_set)
    tracked$algorithms[[name]]$track_best_variable = as.character(annealing$variables)
  run = do.call(SMC_with_MCMC, c(list(tracked, results_name = results_name, results_path = results_path, model_parameter_list = model_parameter_list,
                                      seed = seed, algorithm = name), extra))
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
  # (the section's SMC settings, particles and so on, are not evaluate_log's)
  bare = recipe
  bare$algorithms[[name]]$settings = NULL
  objectives = vapply(particles, function(p) evaluate_log(bare, parameters = p, index = index, model_parameter_list = model_parameter_list,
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
                factors = if (length(index) == 0) NULL else index, method = if (level_set) "level_set" else "annealing",
                annealing_objective = objective_kind)
  if (!is.null(refine))
  {
    start = best_all
    polished = maximise(recipe, initial_values = list(start), algorithm = refine, model_parameter_list = model_parameter_list, seed = seed)
    result$annealed_optimum = result$optimum
    result$annealed_objective = result$objective
    result$optimum = polished$optimum
    result$objective = polished$objective
    result$hessian = polished$hessian
    result$refine_iterations = polished$iterations
    return(result)
  }
  result$hessian = tryCatch(evaluate_hessian_log(bare, parameters = particles[[best]], variables = variables, index = index,
                                                 model_parameter_list = model_parameter_list, algorithm = name),
                            error = function(e) { warning(paste("maximise: no Hessian:", conditionMessage(e)), call. = FALSE); NULL })
  result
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
#' @param model_parameter_list (optional) Values for the constants of the model.
#' @param seed (optional) The seed of the random numbers (default 1).
#' @param ... Other arguments of \code{\link{MCMC}} (e.g. \code{number_of_chains}).
#' @return A list: \code{root}, each chain's last point (a list of named lists); \code{average}, the mean of the second
#' half of each chain's path (the estimate for a noisy h); \code{h_norm}, each chain's last |h|; \code{iterations};
#' \code{variables}; and \code{path}, the loaded path.
#' @export
find_root = function(recipe,
                     initial_values = list(),
                     results_name = "",
                     results_path = getwd(),
                     algorithm = NULL,
                     model_parameter_list = list(),
                     seed = 1,
                     ...)
{
  if (is.character(recipe))
    recipe = compile(filenames = recipe, model_parameter_list = model_parameter_list)
  if (!identical(recipe$language, "ilike"))
    stop("find_root: a recipe in the ilike language is needed.")
  available = names(recipe$algorithms)
  name = if (is.null(algorithm)) { if (length(available) == 1) available else stop("find_root: choose an algorithm section with algorithm = \"...\".") } else algorithm
  section = recipe$algorithms[[name]]
  if (is.null(section))
    stop(paste0("find_root: the recipe has no algorithm called ", name, "."))
  run_optimiser_section(recipe, name, section, "robbins_monro", "find_root", initial_values, results_name, results_path,
                        model_parameter_list, seed, FALSE, ...)
}
