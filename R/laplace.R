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
  recipe = compiled_recipe(recipe, constants)
  # (the same recipe with only the section's moves, for the search that MCMC() runs: without Laplace's own settings)
  moves_only = function(section)
  {
    moves = recipe
    moves$algorithms[[section]]$settings[c("draws", "correct", "tolerance", "max_iterations")] = NULL
    moves$algorithms[[section]]$algorithm_transform = NULL
    moves$algorithms[[section]]$algorithm_transform_none = NULL
    moves
  }
  settings_checked = isTRUE(.ilike_env$laplace_for_inla) # (called by INLA, whose settings the section may hold: INLA has checked them)
  .ilike_env$laplace_for_inla = NULL
  run = prepare_run("Laplace", recipe, algorithm, options_given(match.call(), environment(), but = setdiff(names(match.call()), names(formals()))),
                    values = initial_values, settings_checked = settings_checked,
                    also_described = function(run, d)
                      list(for_moves = if (d$options$optimisers) moves_only(run$front_end_part$section), section = run$front_end_part$section, initial_values = initial_values))
  part = run$front_end_part
  changes = NULL
  if (part$optimisers)
  {
    m = maximise(moves_only(part$section), initial_values = if (is.null(initial_values)) list() else list(initial_values),
                 algorithm = part$section, constants = constants, seed = part$seed, ...)
    start = m$optimum[[which.max(m$objective)]]
    changes = list(initial_values = if (is.null(initial_values)) start else utils::modifyList(initial_values, start))
    set_state_again(run, recipe, part$seed) # (that was a run of its own)
  }
  out = run_prepared(run$run, changes)
  # a column vector for each variable (as the starting values), not a one-column matrix
  out$mode = lapply(out$mode, function(v) if (is.matrix(v) && (ncol(v) == 1)) as.numeric(v) else v)
  if (!isTRUE(out$converged))
    warning(paste0("Laplace: Newton's method stopped with gradient norm ", signif(out$gradient_norm, 3),
                   " (tolerance ", part$tolerance, "): the Gaussian is at the point reached."), call. = FALSE)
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
