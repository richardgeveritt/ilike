#' The Laplace approximation of the posterior.
#'
#' Approximates the posterior by a Gaussian at its mode, N(m, Sigma), with Sigma the inverse of the negative
#' Hessian of the log posterior there, on the scale where each parameter is unconstrained (\code{transform =
#' "auto"}: log of a positive parameter, logit of one in an interval; the mode is then that of the density on
#' that scale, which includes the log-Jacobian), and the log evidence log pi(m) + (d/2) log 2 pi + (1/2) log|Sigma|.
#' The mode is found by Newton's method with the model's second derivatives (or differences of its gradient);
#' if the algorithm section has optimiser moves (\code{sgd}, \code{adam}, \code{newton}, \code{lbfgs}), they are run first
#' (\code{\link{maximise}}) and Newton's method starts from where they end. Draws from the approximation are
#' written as importance sampling writes its points (load them with \code{load_smc_output}): with \code{correct =
#' TRUE} they are weighted by pi/q, so that the output is exact in the limit and the evidence is the importance
#' sampling estimate; the weights' effective sample size shows how good the approximation is. Models with
#' estimated factors (particle filters, ABC, synthetic likelihoods) are refused.
#'
#' @param recipe A compiled ilike recipe, or the name of an ilike file.
#' @param initial_values (optional) A named list: where the search for the mode starts (needed unless the
#' algorithm section has optimiser moves, which then start from their own initial values or the prior).
#' @param results_name (optional) A folder for the draws (none written when "").
#' @param results_path (optional) Where results_name is made (default: the working directory).
#' @param draws (optional) The number of draws from the approximation (default 10000; 0: none).
#' @param correct (optional) TRUE: importance weights pi/q on the draws (default FALSE: equal weights).
#' @param transform (optional) "auto" (default) or "none" (the Gaussian on the model's scale).
#' @param tolerance (optional) Newton's method stops when the gradient's norm is below this (default 1e-8).
#' @param max_iterations (optional) The most iterations of Newton's method (default 1000).
#' @param algorithm (optional) The name of the algorithm section (needed when the recipe has several).
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param seed (optional) The seed of the random numbers (default 1).
#' @param parallel (optional) Draw and weight in parallel (default FALSE).
#' @param grain_size (optional) The chunk size for parallel runs.
#' @param derivatives (optional) "exact" (default: a factor without a gradient or second derivatives is refused) or
#' "differences" (central differences where they are missing, asked for explicitly).
#' @param ... Other arguments of \code{\link{maximise}}, when the section has optimiser moves.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param algorithm_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A list: \code{mode} (on the model's scale, a named list); \code{covariance} (Sigma mapped to the model's
#' scale by the delta method, in the order of \code{variables}); \code{mode_transformed} and
#' \code{covariance_transformed} (the Gaussian itself, on the transformed scale); \code{log_evidence} (the Laplace
#' approximation of the log marginal likelihood); \code{importance_log_evidence} (with \code{correct = TRUE}, the
#' importance sampling estimate); \code{log_target} (at the mode, on the transformed scale); \code{iterations},
#' \code{gradient_norm}, \code{converged}, \code{hessian_by_differences}, \code{search} ("newton", or "lbfgs" when the
#' Hessian is by differences of an exact gradient in more than 10 dimensions: the Hessian is then made once, at the mode),
#' \code{transformed}, \code{variables} and \code{scale} ("auto", "none", or "section": the section's \code{transform}).
#' \code{\link{fit_proposal}} makes an importance proposal of it.
#' @export
Laplace = function(recipe,
                   initial_values = NULL,
                   results_name = "",
                   results_path = getwd(),
                   draws = 10000,
                   correct = FALSE,
                   transform = "auto",
                   tolerance = 1e-8,
                   max_iterations = 1000,
                   algorithm = NULL,
                   constants = list(),
                   seed = 1,
                   parallel = FALSE,
                   grain_size = 1,
                   derivatives = "exact",
                   ...,
                   model_parameter_list,
                   algorithm_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  reset_informs()
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  if (!identical(recipe$language, "ilike"))
    stop("Laplace: a recipe in the ilike language is needed.")
  if (is.null(recipe$laplace) || is.null(recipe$laplace$variables))
    stop("Laplace: the model has no parameters with distributions.")
  refuse_discrete_gaussian(recipe, "Laplace")
  warn_flat_evidence(recipe, "Laplace")
  original = recipe
  has_section = length(recipe$algorithms) > 0
  prepared = if (has_section) prepare_recipe(recipe, algorithm, constants, transform_allowed = TRUE) else
    list(recipe = recipe, constants = constants, settings = list())
  # (called by INLA, the section may hold INLA's settings, which INLA has checked: taken if Laplace has them, else left)
  apply_algorithm_settings(prepared$settings, names(match.call())[-1], environment(), names(formals(sys.function())),
                           unknown = if (isTRUE(.ilike_env$laplace_for_inla)) "ignore" else "refuse")
  .ilike_env$laplace_for_inla = NULL
  transform = as.character(transform)
  if (!(transform %in% c("auto", "none")))
    stop("Laplace: transform is \"auto\" or \"none\".")
  # the scale: the argument if given; else the section's transform = … (auto,
  # none or a list, as for IENKI); else auto
  transform_source = transform
  if (!("transform" %in% names(match.call())))
  {
    if (!is.null(prepared$recipe[["algorithm_transform"]]))
      transform_source = "section"
    else if (isTRUE(prepared$recipe[["algorithm_transform_none"]]))
      transform_source = "none"
  }
  variables = as.character(recipe$laplace$variables)
  if ((transform_source == "none") && !is.null(recipe$laplace$transform))
    warning("Laplace: transform = none puts the Gaussian on the model's scale, where some parameters are bounded: ",
            "draws outside their supports have no density (with correct = TRUE their weights are not finite).", call. = FALSE)

  # optimiser moves in the section: their optimum is the start
  optimisers_only = FALSE
  for_moves = NULL
  name = NULL
  if (has_section)
  {
    name = if (is.null(algorithm)) names(recipe$algorithms)[1] else algorithm
    section = recipe$algorithms[[name]]
    # only when every move is an optimiser (a section written for MCMC is ignored here)
    kinds = grep("_proposal$", names(section), value = TRUE)
    optimisers_only = (length(kinds) > 0) && all(sapply(kinds, function(kind) all(sapply(section[[kind]], function(entry) {
      proposal = entry[[kind]]
      (kind == "unadjusted_proposal") && is.list(proposal) && !is.null(proposal$type) && (proposal$type %in% c("sgd", "adam", "newton", "lbfgs"))
    }))))
    if (optimisers_only)
    {
      # the moves run by MCMC: without Laplace's own settings
      for_moves = original
      for_moves$algorithms[[name]]$settings[c("draws", "correct", "tolerance", "max_iterations")] = NULL
      for_moves$algorithms[[name]]$algorithm_transform = NULL
      for_moves$algorithms[[name]]$algorithm_transform_none = NULL
    }
  }
  # (write_algorithm() stops here, before the optimisers are run)
  prepared_run("Laplace", algorithm = algorithm, settings = prepared$settings, recipe = prepared$recipe, constants = prepared$constants, algorithm_parameters = list(),
               optimisers = optimisers_only, for_moves = for_moves, section = name, initial_values = initial_values, scale = transform_source, tolerance = tolerance,
               max_iterations = max_iterations, draws = draws, correct = isTRUE(correct), derivatives = as.character(derivatives), seed = seed)
  if (optimisers_only)
  {
    m = maximise(for_moves, initial_values = if (is.null(initial_values)) list() else list(initial_values),
                 algorithm = name, constants = constants, seed = seed, ...)
    start = m$optimum[[which.max(m$objective)]]
    initial_values = if (is.null(initial_values)) start else utils::modifyList(initial_values, start)
  }
  if (is.null(initial_values))
    stop("Laplace: give initial_values (where the search for the mode starts), or optimiser moves in the algorithm section.")
  missing = setdiff(variables, names(initial_values))
  if (length(missing) > 0)
    stop(paste0("Laplace: initial_values has no value for ", paste(missing, collapse = ", "), "."))

  results_directory = if (results_name == "") "" else make_results_directory(results_name, results_path)
  set.seed(r_seed(seed))
  out = do_laplace(prepared$recipe, prepared$constants, proposal_constants(prepared$recipe, prepared$constants), initial_values, variables,
                   transform_source, tolerance, as.integer(max_iterations), as.integer(draws), isTRUE(correct),
                   isTRUE(parallel), as.integer(grain_size), results_directory, seed, as.character(derivatives))
  out$variables = variables
  out$scale = transform_source # (for fit_proposal)
  # a column vector for each variable (as the starting values), not a one-column matrix
  out$mode = lapply(out$mode, function(v) if (is.matrix(v) && (ncol(v) == 1)) as.numeric(v) else v)
  if (!isTRUE(out$converged))
    warning(paste0("Laplace: Newton's method stopped with gradient norm ", signif(out$gradient_norm, 3),
                   " (tolerance ", tolerance, "): the Gaussian is at the point reached."), call. = FALSE)
  out
}

# a Gaussian has no meaning for a parameter that takes whole numbers (the
# search moved it between them, or stopped at the point given)
refuse_discrete_gaussian = function(recipe, who)
{
  discrete = recipe$laplace$discrete
  if (length(discrete) == 0)
    return(invisible(NULL))
  name = names(discrete)[1]
  stop(who, ": ", name, " is discrete (", discrete[[1]], "), so the posterior has no Gaussian approximation in it. Sum it out (integrate ", name,
       " with enumeration, for a finite number of values), give it as data, or use MCMC or SMC.", call. = FALSE)
}
