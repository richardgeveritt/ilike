#' SMC samplers
#'
#' Runs an SMC sampler along a sequence of targets (an annealing or tempering sequence, …), choosing how a moved particle is weighted by \code{weighting}:
#' \itemize{
#'   \item \code{"invariant"}: SMC with MCMC moves (as \code{\link{SMC_with_MCMC}}): reweight, resample, then move by MCMC moves; each particle is weighted at its point before the move, which assumes the moves leave the current target invariant (exact for Metropolis-Hastings moves, approximate for unadjusted ones).
#'   \item \code{"backward"}: the sampler of Del Moral, Doucet and Jasra: each particle is drawn from a forward kernel K (given in the algorithm section by kernel = …) around a resampled particle, and weighted by the target times a backward kernel over the previous target times K; the backward kernel is K evaluated backwards (weighting = backward(reverse)), so that for a symmetric kernel no kernel density is evaluated. Any kernel with a density can be used, an unadjusted Langevin step (kernel = langevin(…)) among them. If the kernel can step to where the prior or the likelihood is zero, the backward kernel is cut to where they are not, by extra draws of the kernel for each particle (with an evaluation of the prior at each and, where the likelihood has zeros, of the likelihood), so that the evidence stays unbiased; other runs make no such draws.
#'   \item \code{"marginal"}: marginal SMC (as \code{\link{SMC_marginal}}): drawn from K, weighted by the target over the mixture of K around the whole previous generation.
#' }
#' The power of an annealing or tempering sequence is a variable, called power when the section has no sequence (one step from the prior to the posterior) or has sequence = repeat(T). It cannot have the name of a variable of the model: for a model with a variable called power, choose another name, as in sequence = annealing(beta, [0, 1]) or sequence = repeat(T, variable = beta).
#'
#' A section with tree = node(…) (or tree = automatic, built from the model's statements; see \code{\link{dc_tree}}) is run by divide-and-conquer SMC (Lindsten et al., 2017): a tree of nodes, each holding some of the variables, each an SMC with MCMC moves on its part of the model, started from its children's populations; the root's target is the posterior. Its result has an attribute nodes, a data frame with each node's parent, variables and log evidence.
#'
#' Without \code{weighting} (here or in the section), a section with kernel = … is run with "marginal" weighting and one with moves with "invariant" weighting. The other arguments are those of \code{\link{SMC_with_MCMC}} (invariant) or \code{\link{SMC_marginal}} (backward, marginal), given through \code{...}.
#'
#' @param recipe A pre-compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param weighting (optional) "invariant", "backward" or "marginal"; overrides the section's weighting = ….
#' @param algorithm (optional) For a recipe in the ilike language: the name of the algorithm section to run (needed when the recipe has several). The section may also hold lines and run-time settings of other algorithms, which this one passes over; a setting that no algorithm has (a misspelt name) stops with a message.
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param ... The other arguments of \code{\link{SMC_with_MCMC}} or \code{\link{SMC_marginal}} (number_of_particles, results_name, seed, …).
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return Estimate of the log marginal likelihood (the evidence), as the function run returns it.
#' @export
SMC = function(recipe,
               weighting = NULL,
               algorithm = NULL,
               constants = list(),
               ...,
               model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  if (is.character(recipe))
  {
    dots = list(...)
    compile_arguments = dots[intersect(names(dots), c("external_packages", "julia_bin_dir", "julia_required_libraries",
                                                     "verify_cpp_function_types", "keep_temporary_recipe_code"))]
    recipe = do.call(compile, c(list(filenames = recipe, constants = constants), compile_arguments))
  }
  else if (!is.list(recipe))
    stop('"recipe" argument must be either a compiled ilike recipe, the filename of an ilike file, or a vector of filenames of ilike files.')

  if (is.null(weighting))
  {
    prepared = prepare_recipe(recipe, algorithm, constants)
    weighting = prepared$settings$weighting
    if (is.null(weighting))
      weighting = if (!is.null(prepared$recipe$smc_kernel)) "marginal" else "invariant"
  }
  # (divide-and-conquer SMC) a tree's nodes are SMC with MCMC moves
  if (!identical(weighting, "invariant"))
  {
    prepared = prepare_recipe(recipe, algorithm, constants)
    if (!is.null(dc_tree_of(prepared$recipe)))
      stop(paste("SMC: with tree = ..., the weighting is each node's: node(..., weighting = ", weighting,
                 ", kernel = k), k a move of the section of the form metropolis_hastings(...) (the others are SMC with MCMC moves).",
                 sep = ""), call. = FALSE)
  }
  if (identical(weighting, "invariant"))
    return(SMC_with_MCMC(recipe, algorithm = algorithm, constants = constants,
                         weighting = weighting, ...))
  if (identical(weighting, "marginal") || identical(weighting, "backward"))
    return(SMC_marginal(recipe, algorithm = algorithm, constants = constants,
                        weighting = weighting, ...))
  stop("SMC: weighting is \"invariant\", \"backward\" or \"marginal\".", call. = FALSE)
}
