#' Evaluate a model specified in a recipe.
#'
#' @param recipe A pre-compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param results_name (optional) The name of the directory to which results will be written (default is to not write output to file).
#' @param results_path (optional) The path in which the results folder will be created (current working directory is the default).
#' @param parameters A list containing the parameters at which to evaluate the model.
#' @param index (optional) The index of the factors to evaluate, where the indexing starts at 1 (default is to evaluate all factors).
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param external_packages (optional) A vector of names of other R packages the functions rely on.
#' @param julia_bin_dir (optional) The directory containing the Julia bin file - only needed if Julia functions are used.
#' @param julia_required_libraries (optional) Vector of strings, each of which is a Julia packge that will be installed and loaded.
#' @param verify_cpp_function_types (optional) If TRUE, check the types of the parameters of user-defined .cpp functions. If FALSE (default), types are not checked.
#' @param keep_temporary_recipe_code (optional) If FALSE (default), the .cpp file generated for compilation is deleted. If TRUE,
#' @param seed (optional) The seed for the random number generator.
#' @param grain_size (optional) Has no effect, and gives a warning if given: the evaluation is of one point, on one thread. (A factor that runs in parallel takes its chunk size from its own arguments.) Kept so that calls written for the algorithm functions still run.
#' @param algorithm (optional) For a recipe in the ilike language: the name of the algorithm section to use (needed when the recipe has several). Of its settings, evaluation takes those it has, such as seed, and ignores those of the algorithm itself, such as particles.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param algorithm_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param fixed_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return The log of the model's target at the point: the sum of the factors' logs. For a model with an estimate that can be negative (\code{debias = roulette(...)}, \code{block_poisson(...)} or \code{taylor(...)}, and \code{multifidelity(...)}) it is the log of the absolute value, with an attribute \code{sign}, 1 or -1: the mean of \code{sign * exp(value)} over seeds is then the unbiased estimate, not that of \code{exp(value)}.
#' @export
evaluate_log = function(recipe,
                         results_name = "",
                         results_path = getwd(),
                    parameters,
                    index = matrix(0,0,0),
                         constants = list(),
                         external_packages = c(),
                         julia_bin_dir="",
                         julia_required_libraries=c(),
                         verify_cpp_function_types=FALSE,
                         keep_temporary_recipe_code=FALSE,
                         seed = NULL,
                         grain_size = 100000,
                         algorithm = NULL,
                         model_parameter_list,
                         algorithm_parameter_list,
                         fixed_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  # a new run: its start-of-run notes are printed once each (dev/plan.md 3.11)
  reset_informs()
  # grain_size was never passed to the engine (one point is evaluated, on one
  # thread): say so when it is given in the call. In an algorithm section it
  # is the algorithm's, and is left to it without a message.
  if (!missing(grain_size))
    warning("evaluate_log: grain_size has no effect (one point is evaluated, on one thread).", call. = FALSE)

  if (is.character(recipe))
    recipe = compile(filenames = recipe,
                     constants = constants,
                     external_packages = external_packages,
                     julia_bin_dir = julia_bin_dir,
                     julia_required_libraries = julia_required_libraries,
                     verify_cpp_function_types = verify_cpp_function_types,
                     keep_temporary_recipe_code = keep_temporary_recipe_code)
  else if (!is.list(recipe))
    stop('"Receipe" argument must be either a compiled ilike recipe, the filename of an ilike file, or a vector of filenames of ilike files.')

  # a recipe in the ilike language: the algorithm to run, and the constants
  # with the file's defaults (dev/ilike-language.md)
  prepared = prepare_recipe(recipe, algorithm, constants)
  recipe = prepared$recipe
  constants = prepared$constants
  # (C1661) the section's settings that evaluation has (seed, grain_size, ...)
  # are taken; the rest (particles, iterations, ...) are its algorithm's, not
  # evaluation's, and are left to it
  apply_algorithm_settings(prepared$settings, names(match.call())[-1], environment(), names(formals(sys.function())),
                           unknown = "ignore")

  if (!results_name == "")
    results_directory = make_results_directory(results_name,results_path)
  else
    results_directory = ""

  if (is.null(seed))
  {
    seed = ilike_rdtsc()
  }

  set.seed(r_seed(seed))

  return(do_evaluate_log(recipe,
                          constants,
                          proposal_constants(recipe, constants),
                          parameters,
                          index,
                          results_directory,
                          seed))
}

# The gradient of the log target with respect to one variable at a point (the
# sum of the factors' gradients; index chooses factors, numbered from 1), for
# checking gradients against finite differences (dev/plan.md I4e), and the
# estimated gradients of unnormalised distributions (seed). Internal.
evaluate_gradient_log = function(recipe, parameters, variable, index = integer(0), constants = list(),
                                 algorithm = NULL, seed = 1)
{
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  prepared = prepare_recipe(recipe, algorithm, constants)
  # (seed: for factors whose gradient is estimated by simulation, C287)
  do_evaluate_gradient_log(prepared$recipe, prepared$constants, parameters, variable, as.integer(index), seed)
}

# The gradient of a log density f(parameters, data) with respect to one
# variable by central differences: each element moved by
# h = eps^(1/3) max(1, |x|), the step that balances the truncation error,
# O(h^2), against the rounding error, O(eps / h): the same rule as the C++
# that gradient = autodiff generates (dev/plan.md 3.10). Used by
# check_gradient. Internal.
finite_difference_gradient = function(f, variable, parameters, data = NULL)
{
  x = parameters[[variable]]
  if (is.null(x))
    stop(paste("finite differences: the variable ", variable, " is not in the parameters.", sep = ""), call. = FALSE)
  gradient = x
  storage.mode(gradient) = "double"
  scale = .Machine$double.eps^(1/3)
  moved = parameters
  for (k in seq_along(x))
  {
    h = scale * max(1, abs(x[k]))
    up = x[k] + h
    down = x[k] - h
    moved[[variable]][k] = up
    f_up = f(moved, data)
    moved[[variable]][k] = down
    f_down = f(moved, data)
    moved[[variable]][k] = x[k]
    gradient[k] = (f_up - f_down) / (up - down)
  }
  gradient
}

#' Check gradients against finite differences.
#'
#' Compares the gradient of the log target (or of some of its factors) that a
#' recipe provides, from functions written by the user, from model statements,
#' or from \code{gradient = autodiff}, with central differences of the log
#' target itself, element by element.
#'
#' @param recipe A compiled ilike recipe, or the name of an ilike file.
#' @param parameters A named list: the point at which to check.
#' @param variables (optional) The variables whose gradients are checked (default: all those in \code{parameters}).
#' @param index (optional) The factors to check, numbered from 1 (default: all factors).
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param algorithm (optional) For a recipe with several algorithm sections: the name of one.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A data frame with one row per element: \code{variable}, \code{element}, \code{gradient} (the recipe's),
#' \code{finite_difference}, and \code{error}, the absolute difference divided by \code{max(1, |finite_difference|)}.
#' Errors around 1e-6 or smaller are what finite differences can resolve.
#' @export
check_gradient = function(recipe, parameters, variables = names(parameters), index = integer(0),
                          constants = list(), algorithm = NULL, model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  evaluation_index = if (length(index) > 0) as.integer(index) else matrix(0, 0, 0)
  log_target = function(p) evaluate_log(recipe, parameters = p, index = evaluation_index, seed = 1,
                                        constants = constants, algorithm = algorithm)
  rows = list()
  for (variable in variables)
  {
    gradient = as.vector(evaluate_gradient_log(recipe, parameters, variable, index, constants, algorithm))
    finite_difference = as.vector(finite_difference_gradient(function(p, data) log_target(p), variable, parameters))
    rows[[length(rows) + 1]] = data.frame(variable = variable, element = seq_along(finite_difference),
                                          gradient = gradient, finite_difference = finite_difference,
                                          error = abs(gradient - finite_difference) / pmax(1, abs(finite_difference)))
  }
  do.call(rbind, rows)
}

# (engine.md 3.10b, C501) The Hessian of the log target with respect to the
# variables stacked (each column-major, in the order given) at a point (the sum
# of the factors' second derivatives; index chooses factors, numbered from 1).
# Internal; used by check_hessian.
evaluate_hessian_log = function(recipe, parameters, variables, index = integer(0), constants = list(),
                                algorithm = NULL, seed = 1)
{
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  prepared = prepare_recipe(recipe, algorithm, constants)
  do_evaluate_hessian_log(prepared$recipe, prepared$constants, parameters, as.character(variables), as.integer(index), seed)
}

#' Check second derivatives against differences of the gradient.
#'
#' Compares the Hessian of the log target (or of some of its factors) that a
#' recipe provides, from \code{second_gradient} functions written by the user
#' or generated, with central differences of the recipe's own gradient (see
#' \code{\link{check_gradient}} to check the gradient first).
#'
#' @param recipe A compiled ilike recipe, or the name of an ilike file.
#' @param parameters A named list: the point at which to check.
#' @param variables (optional) The variables whose second derivatives are checked, stacked in this order (default: all those in \code{parameters}).
#' @param index (optional) The factors to check, numbered from 1 (default: all factors).
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param algorithm (optional) For a recipe with several algorithm sections: the name of one.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A data frame with one row per pair of elements of the stacked variables: \code{row}, \code{column}
#' (positions in the stack), \code{hessian} (the recipe's), \code{finite_difference}, and \code{error}, the absolute
#' difference divided by \code{max(1, |finite_difference|)}.
#' @export
check_hessian = function(recipe, parameters, variables = names(parameters), index = integer(0),
                         constants = list(), algorithm = NULL, model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  hessian = evaluate_hessian_log(recipe, parameters, variables, index, constants, algorithm)
  # the stacked gradient at a point
  gradient = function(p) unlist(lapply(variables, function(v) as.vector(evaluate_gradient_log(recipe, p, v, index, constants, algorithm))))
  difference = matrix(0, nrow(hessian), ncol(hessian))
  column = 0
  for (variable in variables)
  {
    x = parameters[[variable]]
    moved = parameters
    for (k in seq_along(x))
    {
      column = column + 1
      h = .Machine$double.eps^(1/3) * max(1, abs(x[k]))
      moved[[variable]][k] = x[k] + h
      up = gradient(moved)
      moved[[variable]][k] = x[k] - h
      down = gradient(moved)
      moved[[variable]][k] = x[k]
      difference[, column] = (up - down) / (2 * h)
    }
  }
  grid = expand.grid(row = seq_len(nrow(hessian)), column = seq_len(ncol(hessian)))
  data.frame(row = grid$row, column = grid$column, hessian = as.vector(hessian), finite_difference = as.vector(difference),
             error = abs(as.vector(hessian) - as.vector(difference)) / pmax(1, abs(as.vector(difference))))
}

# Draws from the simulator of an unnormalised distribution in a recipe
# (x ~ ising(...), x ~ potts(...); dev/plan.md 3.20, S3): method "exact"
# (coupling from the past: ising, and potts by its random-cluster representation) or "sweeps" (that many heat-bath sweeps,
# from x in parameters if given, otherwise from the base measure). One row
# per draw. Internal: for tests and for the doubly intractable methods to come.
simulate_unnormalised = function(recipe, variable, parameters = list(), draws = 1, method = "exact", sweeps = 100,
                                 seed = 1, constants = list())
{
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  algorithms = names(recipe$algorithms)
  prepared = prepare_recipe(recipe, if (length(algorithms) > 0) algorithms[1] else NULL, constants)
  do_simulate_unnormalised(prepared$recipe, variable, parameters, as.integer(draws), method, as.integer(sweeps), seed)
}

# (M2, dev/algorithms/unnormalised.md) The path estimate of a normaliser =
# sav(…) factor, for the tests: its cache filled with a new draw at each row
# of points (the constant's parameters, in the order of its normaliser), its
# tree to root with the score's matrix V and k neighbours, then reps
# estimates of log Z(root)/Z(theta) at parameters, with fresh draws at the
# points (fresh = TRUE) or the cache's; with the path's score and hops.
# Internal.
path_estimate_check = function(recipe, variable, parameters, points, root, V, neighbours = 10, reps = 1, fresh = TRUE,
                               seed = 1, constants = list())
{
  algorithms = names(recipe$algorithms)
  prepared = prepare_recipe(recipe, if (length(algorithms) > 0) algorithms[1] else NULL, constants)
  do_path_estimate_check(prepared$recipe, variable, parameters, as.matrix(points), as.numeric(root), as.matrix(V),
                         as.integer(neighbours), as.integer(reps), fresh, seed)
}

