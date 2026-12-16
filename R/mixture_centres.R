#' The states of MCMC chains, as the centres of a mixture of proposals.
#'
#' Layered adaptive importance sampling: the states of one or more MCMC chains
#' (an upper layer, from \code{\link{MCMC}}) become the centres of the
#' components of an importance proposal (the lower layer), for example
#' \code{proposal = mixture(k in 1:K, mvnorm(theta, centres[k, ], S))} in an
#' algorithm section, with \code{centres} and \code{K} given to
#' \code{\link{compile}} through \code{model_parameter_list}.
#'
#' @param output The output of an MCMC run, as \code{\link{load_mcmc_output}} gives it, or the directory of its results.
#' @param variable The name of the variable whose states are the centres.
#' @param burn_in (optional) The number of iterations of each chain to leave out at its start (default 0).
#' @param thin (optional) Keep every thin-th iteration after the burn-in (default 1).
#' @return A matrix with one row per kept state (chains in turn) and one column per element of the variable.
#' @export
mixture_centres = function(output, variable, burn_in = 0, thin = 1)
{
  if (is.character(output))
    output = load_mcmc_output(output)
  if (!is.data.frame(output) || !all(c("Iteration", "Chain", "ParameterName", "Dimension", "Value") %in% names(output)))
    stop("output is the output of an MCMC run (load_mcmc_output(...)) or the directory of its results.", call. = FALSE)
  if (!is.numeric(burn_in) || burn_in < 0 || !is.numeric(thin) || thin < 1 || thin != round(thin))
    stop("burn_in is at least 0 and thin a whole number of at least 1.", call. = FALSE)
  states = output[output$ParameterName == variable, , drop = FALSE]
  if (nrow(states) == 0)
    stop(paste("The output has no variable called ", variable, ".", sep = ""), call. = FALSE)
  kept = states[states$Iteration > burn_in & ((states$Iteration - burn_in - 1) %% thin == 0), , drop = FALSE]
  if (nrow(kept) == 0)
    stop("No state is left after burn_in and thin.", call. = FALSE)
  kept = kept[order(kept$Chain, kept$Iteration, kept$Dimension), , drop = FALSE]
  d = max(kept$Dimension)
  matrix(kept$Value, ncol = d, byrow = TRUE)
}
