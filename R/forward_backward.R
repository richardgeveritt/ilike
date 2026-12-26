#' Smoothing and the most probable path of a hidden Markov model with a finite state.
#'
#' For a model whose likelihood is \code{forward(inner, …)} or whose latent path
#' is held by \code{ssm(inner, path = x)}, with a state taking the values 1 to
#' K (\code{transition x = categorical(matrix = P)}), runs the forward
#' algorithm and its backward pass at given values of the parameters. It gives,
#' exactly, the filtering distributions p(x_t | y_1..t), the smoothing
#' distributions p(x_t | y_1..T), optionally the pairwise distributions
#' p(x_t = i, x_(t+1) = j | y_1..T), the most probable path (Viterbi) and the
#' log-likelihood.
#'
#' Given an MCMC run instead (\code{results_directory}), it averages the
#' smoothing (and pairwise) distributions over the run's stored points after
#' the burn-in: the posterior probabilities p(x_t = k | y), with the
#' parameters integrated out, estimated by averaging exact conditional
#' probabilities (a Rao-Blackwellised estimate). The run need not have drawn
#' any paths.
#'
#' @param recipe The compiled model (the output of \code{\link{compile}}), or the name of its file.
#' @param parameters (one point) A named list of the parameters' values.
#' @param results_directory (an MCMC run, instead of \code{parameters}) The folder in which its results are stored.
#' @param burn_in (with \code{results_directory}) The number of stored iterations of each chain to leave out (default 0).
#' @param factor (optional) The position of the finite-state factor among the model's factors, counting from 1; needed only when there are several.
#' @param pairwise (optional) TRUE to compute the pairwise distributions too (K x K x (T - 1) numbers; default FALSE).
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param algorithm (optional) For a recipe with several algorithm sections: the name of the one to use.
#' @return At one point, a list: \code{log_likelihood}; \code{filtering} and \code{smoothing}, T x K matrices (row t, column k: the probability that x_t = k); \code{viterbi}, the most probable path (values 1 to K); and with \code{pairwise = TRUE}, \code{pairwise}, a K x K x (T - 1) array whose slice t is the joint distribution of (x_t, x_(t+1)). For an MCMC run, a list with \code{smoothing} (and \code{pairwise}) averaged over its points, and \code{points}, the number of points used.
#' @export
forward_backward = function(recipe, parameters = NULL, results_directory = NULL, burn_in = 0, factor = NULL,
                            pairwise = FALSE, constants = list(), model_parameter_list, algorithm = NULL)
{
  refuse_old_parameter_lists(names(match.call()))
  reset_informs()
  if (is.character(recipe))
    recipe = compile(filenames = recipe, constants = constants)
  else if (!is.list(recipe))
    stop("forward_backward: recipe is a compiled model (the output of compile()) or the name of its file.")
  if (is.null(parameters) == is.null(results_directory))
    stop("forward_backward: give either parameters (one point) or results_directory (an MCMC run).")
  prepared = prepare_recipe(recipe, algorithm, constants)
  factor_number = if (is.null(factor)) 0L else as.integer(factor)
  if (!is.null(parameters))
  {
    if (!is.list(parameters) || is.null(names(parameters)))
      stop("forward_backward: parameters is a named list of the parameters' values.")
    return(do_forward_backward(prepared$recipe, prepared$constants, list(), list(parameters),
                               factor_number, pairwise, 1)[[1]])
  }
  output = load_mcmc_output(results_directory)
  keys = paste(output$Chain, output$Iteration)
  rows = split(seq_len(nrow(output)), factor(keys, levels = unique(keys)))
  first = sapply(rows, function(r) output$Iteration[r[1]])
  rows = rows[first > burn_in]
  if (length(rows) == 0)
    stop("forward_backward: no stored points after the burn-in.")
  points = lapply(rows, function(r) {
    sub = output[r, ]
    point = list()
    for (name in unique(sub$ParameterName))
    {
      values = sub[sub$ParameterName == name, ]
      point[[name]] = values$Value[order(values$Dimension)]
    }
    point
  })
  results = do_forward_backward(prepared$recipe, prepared$constants, list(), unname(points),
                                factor_number, pairwise, 1)
  averaged = list(smoothing = Reduce(`+`, lapply(results, function(r) r$smoothing))/length(results))
  if (pairwise)
    averaged$pairwise = Reduce(`+`, lapply(results, function(r) r$pairwise))/length(results)
  averaged$points = length(results)
  averaged
}
