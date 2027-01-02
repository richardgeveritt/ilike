#' Take output from the functions load_mcmc_output, load_smc_output or load_enk_output and convert it to a more standard format (non-tidy format with one column per dimension).
#'
#' @param output Output from the functions load_mcmc_output, load_smc_output or load_enk_output.
#' @param variables (optional) Variables to include in the output (default is all).
#' @export
ilike_pivot_wider <- function(output,
                              variables=NULL)
{
  if (!is.null(variables))
  {
    output = poorman::filter(output,ParameterName %in% variables)
  }

  new_variable_names = mapply(FUN = function(a,b) { paste(a,"_",b,sep="") },output$ParameterName,output$Dimension)
  output = subset(output,select = -c(ParameterName,Dimension))
  output$Parameter = new_variable_names
  output = poorman::distinct(output)
  return(poorman::pivot_wider(output, names_from = "Parameter", values_from = "Value"))
}

#' Change ilike output from the wide format (one row per point, one column per
#' scalar, as given by \code{wide = TRUE} in the load functions or by
#' \code{ilike_pivot_wider}) to the long format (one row per scalar, with
#' columns ParameterName, Dimension and Value), as used by ggsmc.
#'
#' @param output Output in the wide format.
#' @return The output in the long format: the index columns, then ParameterName, Dimension and Value; rows ordered point by point, as in the load functions.
#' @export
ilike_pivot_longer <- function(output)
{
  index_names = c("ExternalIndex", "ExternalTarget", "ExternalTargetParameters", "ExternalIteration", "ExternalParticle", "Target", "Time",
                  "NormalisingConstant", "ISESS", "ParetoK", "TargetParameters", "Iteration", "Particle",
                  "Chain", "AncestorIndex", "LogWeight", "FilteringLogWeight", "Sign")
  output = as.data.frame(output)
  # (the columns of an SMC run with subspaces, SubspaceK_<name> and SubspaceESS_<name>, belong to the step, not to a variable)
  is_index = (names(output) %in% index_names) | grepl("^Subspace(K|ESS)_", names(output))
  value_names = names(output)[!is_index]
  # (a Kalman filter's covariances, Covariance_<variable>_<i>_<variable>_<j>, would pass for variables called Covariance_...)
  if (any(grepl("^Covariance_", value_names)))
    stop("ilike_pivot_longer: the output has the covariance columns of a Kalman filter (", value_names[grepl("^Covariance_", value_names)][1],
         ", ...), which the long format keeps beside each element: load the output in the long format directly (wide = FALSE).")
  if (length(value_names) == 0)
    stop("ilike_pivot_longer: no value columns (named variable_dimension, e.g. theta_1) found.")
  parts = regmatches(value_names, regexec("^(.*)_([0-9]+)$", value_names))
  if (any(lengths(parts) != 3))
    stop("ilike_pivot_longer: columns not named variable_dimension: ",
         paste(value_names[lengths(parts) != 3], collapse = ", "))
  parameter_names = vapply(parts, function(x) x[2], character(1))
  dimensions = as.integer(vapply(parts, function(x) x[3], character(1)))
  n = nrow(output); p = length(value_names)
  long = output[rep(seq_len(n), each = p), is_index, drop = FALSE]
  rownames(long) = NULL
  long$ParameterName = rep(parameter_names, times = n)
  long$Dimension = rep(dimensions, times = n)
  long$Value = as.vector(t(as.matrix(output[, value_names, drop = FALSE])))
  long
}

#' Loading SMC output into R memory.
#'
#' @param results_directory The folder in which the results are stored.
#' @param ggmcmc (optional) Output in tidy format for plotting in ggmcmc package.
#' @param ggsmc (optional) Output in tidy format for plotting in ggsmc package.
#' @param ilike.output (optional) Output can be processed by ilike,output package (default is TRUE). Choosing TRUE for this argument is incompatiable with ggmcmc=TRUE, since the two packages require different formatting of the output.
#' @param as.mcmc (optional) Output treats particles as different MCMC chains.
#' @param as.enk (optional) Output treats particles as an ensemble. Not needed with nesting_level = 1, where the kind of the inner algorithm is found from its output.
#' @param which.targets (optional) The indices of the targets to output (defaults to all).
#' @param directory_prefix (optional; for nested output only) The first part of the name of the directory within results_directory that contains the results. (default is "ilike", giving a directory of results_directory/ilike_smc)
#' @param external_log_weights (optional; for nested output only) The weights of the importance points external to the current folder. (default is 1, to be used at the top level of nested output)
#' @param external_target_parameters (optional; for nested output only) The parameters of the target external to the current folder. (default is "", corresponding to no parameters)
#' @param nesting_level (optional; for nested output only) The level of nesting at which to extract points. (default is 0, representing the top level of nested output)
#' @param factor (optional; for nested output only) The factor from which to extract points. (default is 1)
#' @param wide (optional) If TRUE, return one row per point, with one column per scalar (named variable_dimension, e.g. theta_1) next to the index columns, instead of one row per scalar (default FALSE). Much faster for large outputs; ilike_pivot_longer converts it to the long format (needed by ggsmc).
#' @return A data frame containing the SMC output. For SMC with MCMC moves,
#'   each row is a particle at its target: the final state of the move that
#'   moved it there (with waste-free chains every state of a chain is a
#'   particle), with its LogWeight; the weights of a target's rows are
#'   normalised to sum to 1.
#' With nesting_level = 1 and a Kalman filter as the factor, each point is the mean of the filter's state, and the columns whose names start with Covariance hold its covariance matrix.
#'
#' With nesting_level = 1 and an inner SMC that chooses its own targets (or stops early), the inner runs may have different numbers of targets: Target counts each run's own, TargetParameters gives the value each run had there, and the rows of a target are those of the outer points (ExternalIndex) whose run reached it and stored it. A run's last target is the largest Target of its ExternalIndex.
#' @export
load_smc_output = function(results_directory,
                           ggmcmc = FALSE,
                           ggsmc = TRUE,
                           ilike.output = TRUE,
                           as.mcmc = FALSE,
                           as.enk = FALSE,
                           which.targets = NULL,
                           directory_prefix = "ilike",
                           external_log_weights = c(0),
                           external_target_parameters = "",
                           nesting_level = 0,
                           factor = 1,
                           wide = FALSE)
{
  description = results_directory

  if (nesting_level==0)
  {
    if (grepl("^factor[0-9]+_kf$", directory_prefix)) # (C2290: from nesting_level = 1)
    {
      results_directory = file.path(results_directory, directory_prefix)
    }
    else if (as.enk==TRUE)
    {
      results_directory = paste(results_directory,"/",directory_prefix,"_enk",sep="")
    }
    else
    {
      results_directory = paste(results_directory,"/",directory_prefix,"_smc",sep="")
    }
  }
  else
  {
    results_directory = paste(results_directory,"/",directory_prefix,"_smc",sep="")
  }

  # Throw error if directory does not exist.
  if (!dir.exists(results_directory))
  {
    stop(paste("Results directory ",results_directory," does not exist.",sep=""))
  }

  # the points of a factor's own algorithm, with those of this one that each of its runs belongs to
  if (nesting_level == 1)
    return(read_nested_output_in_core(path.expand(description), directory_prefix, as.integer(factor), as.mcmc, which.targets, wide,
                                      as.character(external_target_parameters)))

  if (nesting_level==2)
  {
    stop("Currently function only written for nesting_level = 0 or 1.")
  }

  if (as.mcmc && as.enk)
  {
    stop("Cannot treat output as both MCMC chains and an ensemble.")
  }

  if ( (ggmcmc==TRUE) && (as.mcmc==FALSE))
  {
    stop('as.mcmc must be set to TRUE if correct input for the ggmcmc package is to be produced.')
  }

  if ( (ggsmc==TRUE) && (as.mcmc==TRUE))
  {
    stop('as.mcmc must be set to FALSE if correct input for the ggsmc package is to be produced.')
  }

  if ( (ilike.output == TRUE) && (ggmcmc == TRUE) )
  {
    stop("ilike.output and ggmcmc cannot both be TRUE, since the output formats are incompatible.")
  }

  if (wide && ggmcmc)
    stop("wide = TRUE and ggmcmc = TRUE are incompatible: ggmcmc needs the long format.")
  # ggsmc = FALSE and ilike.output = FALSE asked for the wide format
  # (previously made by ilike_pivot_wider at the end).
  if ( (ggsmc==FALSE) && (ilike.output==FALSE) && (ggmcmc==FALSE) )
    wide = TRUE

  # (MCMC(), and load_mcmc_output(), mark the entries that a point does not have)
  read = read_points(results_directory, as.mcmc = as.mcmc, as.enk = as.enk, which.targets = which.targets, wide = wide, ggmcmc = ggmcmc,
                     mask = !as.mcmc, external_log_weights = external_log_weights)
  output = read$output
  if (ggmcmc)
    attributes(output)[c("nChains", "nParameters", "nIterations", "nBurnin", "nThin", "description")] =
      list(read$chains, nlevels(output$Parameter), read$longest, 0, 1, description)
  output
}

# The points in a folder's output.h5 (read_output() in src/results_reader.cpp), as read_output_in_core() gives them
read_points <- function(directory, as.mcmc = FALSE, as.enk = FALSE, which.targets = NULL, wide = FALSE, ggmcmc = FALSE, mask = TRUE,
                        external_log_weights = 0)
{
  path = path.expand(file.path(directory, "output.h5"))
  if (!file.exists(path))
    stop(paste("HDF5 output file not found:", path))
  read_output_in_core(path, as.mcmc, as.enk, which.targets, wide, mask, ggmcmc, external_log_weights)
}

#' Loading MCMC output into R memory.
#'
#' @param results_directory The folder in which the results are stored.
#' @param ggmcmc (optional) Output in tidy format for plotting in ggmcmc package (default is FALSE if ilike.output is set to TRUE or not set and TRUE otherwise).
#' @param ilike.output (optional) Output can be processed by ilike,output package (default is TRUE if ggmcmc is set to FALSE or is not set and FALSE otherwise). Choosing TRUE for this argument is incompatible with ggmcmc=TRUE, since the two packages require different formatting of the output.
#' @param wide (optional) If TRUE, return one row per point, with one column per scalar (named variable_dimension, e.g. theta_1), instead of one row per scalar (default FALSE). Much faster for large outputs; ilike_pivot_longer converts it to the long format.
#' @return A list containing the MCMC chains.
#' @export
load_mcmc_output = function(results_directory,
                            ggmcmc = NULL,
                            ilike.output = NULL,
                            wide = FALSE)
{
  # (MH, dev/algorithms/kalman.md) MFDS() on a hierarchical model
  if (is_mfds_groups_folder(results_directory))
  {
    if (isTRUE(ggmcmc) || identical(ilike.output, FALSE))
      stop("load_mcmc_output: ggmcmc output is not available for MFDS on a hierarchical model.", call. = FALSE)
    output = load_mfds_groups(results_directory)
    return(if (wide) ilike_pivot_wider(output) else output)
  }
  if (is.null(ggmcmc) && is.null(ilike.output))
  {
    ggmcmc = FALSE
    ilike.output = TRUE
  }
  else if (!is.null(ggmcmc) && is.null(ilike.output))
  {
    if (ggmcmc == TRUE)
      ilike.output = FALSE
    else
      ilike.output = TRUE
  }
  else if (is.null(ggmcmc) && !is.null(ilike.output))
  {
    if (ilike.output == TRUE)
      ggmcmc = FALSE
    else
      ggmcmc = TRUE
  }
  else
  {
    if ( (ilike.output == TRUE) && (ggmcmc == TRUE) )
    {
      stop("ilike.output and ggmcmc cannot both be TRUE, since the output formats are incompatible.")
    }
  }

  directory = file.path(results_directory, "ilike_smc")
  if (!dir.exists(directory))
    stop(paste("Results directory ", directory, " does not exist.", sep = ""))
  if (wide && ggmcmc)
    stop("wide = TRUE and ggmcmc = TRUE are incompatible: ggmcmc needs the long format.")
  read = read_points(directory, as.mcmc = TRUE, wide = wide || !(ilike.output || ggmcmc), ggmcmc = ggmcmc)
  output = read$output
  if (ggmcmc)
  {
    names(output)[names(output) == "Value"] = "value"
    attributes(output)[c("nChains", "nParameters", "nIterations", "nBurnin", "nThin", "description")] =
      list(read$chains, nlevels(output$Parameter), read$longest, read$burn_in, read$thin, results_directory)
  }
  # (the run's burn-in and thinning, recorded by MCMC; Iteration counts the stored iterations)
  attr(output, "burn_in") = read$burn_in
  attr(output, "thin") = read$thin
  output
}

# What one HDF5 file holds, as it is stored, for methods that need more than the tables: a list of the datasets named in
# ..., with NULL for those that are not there ("@name": an attribute of the file). A dataset with rows and columns is a
# matrix with one column for each of its rows.
stored_values <- function(path, ...)
  read_stored_in_core(path.expand(path), c(...))

# the names in a group of the file
stored_names <- function(path, group = "/")
  stored_names_in_core(path.expand(path), group)

# The output file of a run of MCMC, IS, SMC, a particle filter or Laplace ("": none)
padded_output_file <- function(results_directory)
{
  # (the results folder, or, inside MCMC, the prefix the writer appends "_smc" to)
  for (path in c(file.path(results_directory, "ilike_smc", "output.h5"), file.path(paste0(results_directory, "_smc"), "output.h5"),
                 file.path(results_directory, "output.h5")))
    if (file.exists(path))
      return(path)
  ""
}

#' Loading ensemble Kalman output into R memory.
#'
#' @param results_directory The folder in which the results are stored.
#' @param ggsmc (optional) Output in tidy format for plotting in ggsmc package.
#' @param external_log_weights (optional; for nested output only) The weights of the importance points external to the current folder. (default is 1, to be used at the top level of nested output)
#' @param external_target_parameters (optional; for nested output only) The parameters of the target external to the current folder. (default is "", corresponding to no parameters)
#' @param nesting_level (optional; for nested output only) The level of nesting at which to extract points. (default is 0, representing the top level of nested output)
#' @param factor (optional; for nested output only) The factor from which to extract points. (default is 0)
#' @param wide (optional) If TRUE, return one row per point, with one column per scalar (named variable_dimension, e.g. theta_1), instead of one row per scalar (default FALSE). Much faster for large outputs; ilike_pivot_longer converts it to the long format.
#' @return A list containing the ensemble members (called particles).
#' @export
load_enk_output = function(results_directory,
                           ggsmc = TRUE,
                           external_log_weights = c(0),
                           external_target_parameters = "",
                           nesting_level = 0,
                           factor = 1,
                           wide = FALSE)
{
  return(load_smc_output(results_directory = results_directory,
                         ggsmc = ggsmc,
                         as.enk=TRUE,
                         wide = wide,
                         external_log_weights = external_log_weights,
                         external_target_parameters = external_target_parameters,
                         nesting_level = nesting_level,
                         factor = factor))
}

#' Loading Kalman filter output into R memory.
#'
#' The output of \code{\link{KF}} is not a sample: at each time the filter's
#' distribution of the state is Gaussian, so its means and standard deviations
#' are loaded.
#'
#' @param results_directory The folder in which the results are stored.
#' @return A data frame with one row for each element of the state at each time: Target (the time's number, from 1), TargetParameters (the values of the time variables there), NormalisingConstant (the log marginal likelihood of the data up to this time), ParameterName and Dimension (the element of the state), Mean and SD (of the filtering distribution, given the data up to this time), and PredictedMean and PredictedSD (given the data before it). Its attribute covariances is a list with the filtering covariance matrix of the whole state at each time.
#' @export
load_kf_output = function(results_directory)
  read_table_in_core(path.expand(results_directory), "filter", "load_kf_output")

#' Loading the adaptation of adaptive MCMC moves into R memory.
#'
#' For MCMC moves with an adaptor (an m_adaptor or mh_adaptor block, or an
#' adapt_m_proposal or adapt_mh_proposal function), each chain records the
#' adapted parameters of its proposal: at every stored iteration, the scales
#' and the running estimate of the target's mean (the trace); and at the end
#' of the chain, also the estimated covariance (its upper triangle) and, for
#' principal-components moves, the eigenvalues and directions (the final
#' state). With score_fit they are the coefficients of the mass and, when the step
#' size is adapted, its square (the parameter ending in ".scale"). Parameter names are prefixed with "moveK." when the MCMC consists
#' of several moves. A move has nothing to record until it is first used, so with
#' moves drawn at random (weights) its values are NaN at the iterations stored
#' before that, and for the whole of a chain that never uses it.
#'
#' @param results_directory The folder in which the results are stored.
#' @param target (optional) The stored SMC iteration to read (default: the last one, which for MCMC holds the chains).
#' @return A list with data frames trace (columns Chain, Iteration, Parameter, Value; Iteration counts stored iterations, as in load_mcmc_output) and final (columns Chain, Parameter, Value).
#' @export
load_mcmc_adaptation = function(results_directory,
                                target = NULL)
{
  read = function(table) read_table_in_core(path.expand(results_directory), table, "load_mcmc_adaptation", target)
  list(trace = read("adaptation"), final = read("adaptation_final"))
}


#' Load the tuning values of an SMC run with esjd adaptation.
#'
#' With `smc_adapt = esjd(...)` on a move, each particle of `SMC_with_MCMC` moves
#' with its own tuning values, chosen from how far the particles moved at the
#' previous step. This function reads the summary of those values written at
#' each step: per tuned move and parameter, the mean, standard deviation and
#' 10%, 50% and 90% quantiles over the particles.
#'
#' @param results_directory The results directory of the run (`results_name`).
#' @return A data frame with one row per move step and tuner: columns step (the move step: 1 for the first move),
#'   tuner (its number, when several moves or proposals are tuned), variable, and for each tuned parameter
#'   (scale, or step and steps) its mean, sd, q10, q50 and q90; for pretune also step_max and steps_max (the
#'   ranges of the next trial moves); for choose, kernelK.share (the share of the particles using each proposal).
#' @export
load_smc_tuning = function(results_directory)
  read_table_in_core(path.expand(results_directory), "tuning", "load_smc_tuning")

#' Load the number of particles of SMC^2's filters at each step.
#'
#' In SMC^2 (an outer `SMC_with_MCMC` whose `sequence = data(...)` takes in the
#' observations of a factor `pf(inner, ...)`), the setting
#' `increase = exchange(below = b, multiply = m, max = M)` of `pf` gives the
#' filters more particles when the acceptance rate of the moves falls below
#' `b` (the exchange step of Chopin, Jacob and Papaspiliopoulos, 2013). This
#' function reads the record of each step that moved the particles.
#'
#' @param results_directory The results directory of the run (`results_name`).
#' @return A data frame with one row per step that moved the particles and filter with `exchange`: columns step,
#'   factor (the factor's number in the model), acceptance_rate (the fraction of particles the step's moves
#'   changed), particles_before and particles_after (the filters' number of particles before and after the step's
#'   exchange; equal when there was none).
#' @export
load_smc_inner_particles = function(results_directory)
  read_table_in_core(path.expand(results_directory), "inner_particles", "load_smc_inner_particles")

#' Load the per-iteration diagnostics of an MCMC run with nuts.
#'
#' A `nuts` move records, at every stored iteration of each chain, the depth
#' of the tree it built (the trajectory doubled that many times), the number
#' of leapfrog steps (gradient evaluations), whether the trajectory diverged
#' (the error in the Hamiltonian passed 1000, a sign that the step is too
#' large for the curvature of the target there), and the acceptance statistic
#' (the average acceptance probability over the last doubling, which the
#' adaptors drive towards their target). Many divergences after warm-up mean
#' the chain may miss part of the target; a tree depth often at max_depth
#' means the step is too small or the target poorly scaled.
#'
#' A move with \code{bernoulli_factory} factors, or with
#' \code{accept = portkey(...)}, records \code{factory_loops}: the number of
#' loops of the Bernoulli factory that made each accept decision (each loop
#' flips the factors' coins once). A long tail of loops means the bounds are
#' loose; \code{portkey} with \code{beta} below 1 limits it.
#'
#' A move with \code{screen = [...]} (delayed acceptance) records
#' \code{stages_passed}: the number of stages each proposal passed, from 0
#' (rejected by the first screen) to the number of screens plus one
#' (accepted).
#'
#' @param results_directory The folder in which the results are stored.
#' @param target (optional) The stored SMC iteration to read (default: the last one, which for MCMC holds the chains).
#' @return A data frame with one row per stored iteration: Chain, Iteration (counting stored iterations, as in load_mcmc_output), then the moves' diagnostics (for nuts tree_depth, leapfrog_steps, divergent (logical) and accept_stat; for a Bernoulli factory factory_loops; with screens stages_passed).
#' @export
load_mcmc_diagnostics = function(results_directory,
                                 target = NULL)
  read_table_in_core(path.expand(results_directory), "diagnostics_of_chains", "load_mcmc_diagnostics", target)

#' Load the skeleton of the piecewise-deterministic moves of an MCMC run.
#'
#' A \code{zig_zag} or \code{bps} move given \code{skeleton = true} records the
#' corners of its path: for every stored iteration, the start of its run, each
#' event (with the velocity after it) and the end. Between corners the path is
#' a straight line, so time averages along the path (for example the integral
#' of a function of the parameters divided by the time) can be computed from
#' these rows.
#'
#' @param results_directory The folder in which the results are stored.
#' @param variable (optional) The variable whose skeleton to read (default: the first recorded).
#' @return A data frame with one row per corner: Chain, Iteration (the stored iteration), Time (the process time, counted over the chain's runs of the move), Kind ("start", "event" or "end"), then the position x1, ..., xd and the velocity v1, ..., vd. For a move with a \code{transform} the path is straight on the transformed scale, so x and v are on that scale, and the columns lower1, ..., lowerd and upper1, ..., upperd give the scale of each element: the log of its distance from a finite limit, the logit between two, and the element itself with none (\code{NaN}: a transform of the whole variable).
#' @export
load_mcmc_skeleton = function(results_directory, variable = NULL)
  read_table_in_core(path.expand(results_directory), "skeleton_of_chains", "load_mcmc_skeleton", variable = variable)

#' Load the skeleton of the piecewise-deterministic moves of an SMC run.
#'
#' In SMC with MCMC moves, a \code{zig_zag} or \code{bps} move given
#' \code{skeleton = true} records the corners of each particle's path, as in
#' MCMC (see \code{\link{load_mcmc_skeleton}}), at every SMC iteration that
#' moves the particles. The time is counted over the particle's runs of the
#' move, and continues through resampling (a particle's copies share their
#' past).
#'
#' @param results_directory The folder in which the results are stored.
#' @param variable (optional) The variable whose skeleton to read (default: the first recorded).
#' @param target (optional) The SMC iteration to read, numbered as the Target column of \code{\link{load_smc_output}} (default: every iteration that holds a skeleton).
#' @return A data frame with one row per corner: Target, Particle, Iteration (the move's stored iteration), Time, Kind ("start", "event" or "end"), then the position x1, ..., xd and the velocity v1, ..., vd. For a move with a \code{transform} the path is straight on the transformed scale, so x and v are on that scale, and the columns lower1, ..., lowerd and upper1, ..., upperd give the scale of each element: the log of its distance from a finite limit, the logit between two, and the element itself with none (\code{NaN}: a transform of the whole variable). Where the particles had different weights while they moved (a step that did not resample), LogWeight has them, and \code{\link{skeleton_average}} uses them.
#' @export
load_smc_skeleton = function(results_directory, variable = NULL, target = NULL)
  read_table_in_core(path.expand(results_directory), "skeleton_of_particles", "load_smc_skeleton", target, variable)

#' Time averages along the skeleton of a piecewise-deterministic move.
#'
#' The estimators that PDMP methods are usually given with: the integral of
#' a function of the position along the path, divided by the time the path
#' took. Between the corners that \code{\link{load_mcmc_skeleton}} and
#' \code{\link{load_smc_skeleton}} read, the path is the straight line
#' x + v s, so with no function given the averages of each coordinate and of
#' its square are computed exactly; a function is integrated along each piece
#' by Gauss-Legendre quadrature, which is exact for polynomials of degree up
#' to 2 nodes - 1.
#'
#' A piece is two consecutive corners of one run of the move (the same chain,
#' or target and particle, and iteration). The function sees only the move's
#' variable: within a sequence of moves (the Gibbs zig-zag), the averages are
#' those of the variables the PDMP moves, as in the Gibbs zig-zag's estimators.
#' To leave out a burn-in, subset the skeleton first (for example by
#' Iteration or Time).
#'
#' For a move with a \code{transform} the averages, and the position that the
#' function sees, are on the model's scale; the path is not straight there, so
#' the averages without a function are by quadrature too.
#'
#' @param skeleton The output of \code{\link{load_mcmc_skeleton}} or \code{\link{load_smc_skeleton}}.
#' @param f (optional) A function of the position (a numeric vector of length d), returning a number or a numeric vector.
#' @param by (optional) The columns whose groups are averaged separately (default: Chain for MCMC, Target for SMC; character(0) for one average over everything).
#' @param nodes (optional) The number of Gauss-Legendre nodes per piece, when f is given or the move has a transform (default 5).
#' @return Without f, a data frame with the group's columns, Dimension, Mean, SD and Time (the total time averaged over); with f, a data frame with the group's columns, Value (the element of f's value: 1, 2, ...), Average and Time.
#' @export
skeleton_average = function(skeleton, f = NULL, by = NULL, nodes = 5)
{
  needed <- c("Iteration", "Time", "Kind")
  if (!is.data.frame(skeleton) || !all(needed %in% names(skeleton)))
    stop("skeleton_average: skeleton is the output of load_mcmc_skeleton or load_smc_skeleton.")
  run_columns <- intersect(c("Chain", "Target", "Particle"), names(skeleton))
  if (is.null(by))
    by <- if ("Target" %in% names(skeleton)) "Target" else intersect("Chain", names(skeleton))
  if (!all(by %in% names(skeleton)))
    stop("skeleton_average: by names columns of the skeleton (", paste(names(skeleton), collapse = ", "), ").")
  xs <- grep("^x[0-9]+$", names(skeleton), value = TRUE)
  vs <- grep("^v[0-9]+$", names(skeleton), value = TRUE)
  d <- length(xs)
  # the pieces: a corner and the next one of the same run
  n <- nrow(skeleton)
  same <- rep(TRUE, max(0, n - 1))
  for (column in c(run_columns, "Iteration"))
    same <- same & (skeleton[[column]][-1] == skeleton[[column]][-n])
  same <- same & (skeleton$Kind[-1] != "start")
  starts <- which(same)
  if (length(starts) == 0)
    stop("skeleton_average: the skeleton has no piece of path (two corners of one run).")
  x <- as.matrix(skeleton[starts, xs, drop = FALSE])
  v <- as.matrix(skeleton[starts, vs, drop = FALSE])
  h <- skeleton$Time[starts + 1] - skeleton$Time[starts]
  # (SMC: each particle's path counts with its weight while it moved)
  w <- rep(1, length(starts))
  if ("LogWeight" %in% names(skeleton))
    w <- exp(skeleton$LogWeight[starts] - max(skeleton$LogWeight[starts]))
  group <- if (length(by) == 0) rep(1L, length(starts)) else interaction(skeleton[starts, by, drop = FALSE], drop = TRUE, lex.order = TRUE)
  groups <- split(seq_along(starts), group)
  keys <- if (length(by) == 0) NULL else skeleton[starts[vapply(groups, `[`, integer(1), 1)], by, drop = FALSE]
  # a move with a transform: the path is straight on the move's scale z, and
  # what is averaged is a function of x(z)
  transformed <- length(grep("^lower[0-9]+$", names(skeleton))) > 0
  if (transformed)
  {
    lower <- as.matrix(skeleton[starts, paste0("lower", seq_len(d)), drop = FALSE])
    upper <- as.matrix(skeleton[starts, paste0("upper", seq_len(d)), drop = FALSE])
    if (anyNA(lower) || anyNA(upper))
      stop("skeleton_average: the move's transform is not one of each element alone (such as that of a simplex or a covariance matrix), so ",
           "the path cannot be averaged on the model's scale; use the chain's points, load_mcmc_output() or load_smc_output().")
    to_model <- function(z, i)
    {
      a <- lower[i, ]
      b <- upper[i, ]
      ifelse(is.finite(a) & is.finite(b), a + (b - a)*stats::plogis(z), ifelse(is.finite(a), a + exp(z), ifelse(is.finite(b), b - exp(z), z)))
    }
  }
  else
    to_model <- function(z, i) z
  if (is.null(f) && transformed)
  {
    rule <- gauss_legendre(nodes)
    first <- second <- matrix(0, length(starts), d)
    for (q in seq_along(rule$nodes))
    {
      at <- matrix(to_model(x + v*h*(rule$nodes[q] + 1)/2, seq_along(starts)), ncol = d)
      first <- first + at*h*rule$weights[q]/2
      second <- second + at^2*h*rule$weights[q]/2
    }
  }
  else if (is.null(f))
  {
    # integrals of x_k and x_k^2 along x + v s, s in [0, h]
    first <- x*h + v*h^2/2
    second <- x^2*h + x*v*h^2 + v^2*h^3/3
  }
  if (is.null(f))
  {
    out <- do.call(rbind, lapply(seq_along(groups), function(g) {
      i <- groups[[g]]
      total <- sum(w[i]*h[i])
      mean <- colSums(w[i]*first[i, , drop = FALSE])/total
      sd <- sqrt(pmax(colSums(w[i]*second[i, , drop = FALSE])/total - mean^2, 0))
      frame <- data.frame(Dimension = seq_len(d), Mean = unname(mean), SD = unname(sd), Time = sum(h[i]))
      if (!is.null(keys)) cbind(keys[rep(g, d), , drop = FALSE], frame) else frame
    }))
  }
  else
  {
    if (!is.function(f))
      stop("skeleton_average: f is a function of the position.")
    rule <- gauss_legendre(nodes)
    out <- do.call(rbind, lapply(seq_along(groups), function(g) {
      i <- groups[[g]]
      total <- sum(w[i]*h[i])
      integral <- 0
      for (j in i)
        for (q in seq_along(rule$nodes))
        {
          s <- h[j]*(rule$nodes[q] + 1)/2
          integral <- integral + w[j]*(h[j]/2)*rule$weights[q]*as.numeric(f(to_model(x[j, ] + s*v[j, ], j)))
        }
      frame <- data.frame(Value = seq_along(integral), Average = integral/total, Time = sum(h[i]))
      if (!is.null(keys)) cbind(keys[rep(g, length(integral)), , drop = FALSE], frame) else frame
    }))
  }
  rownames(out) <- NULL
  out
}

# Gauss-Legendre nodes and weights on [-1, 1] (Golub & Welsch 1969: the
# eigenvalues of the Jacobi matrix, and the first components of its eigenvectors)
gauss_legendre = function(n)
{
  if ((length(n) != 1) || (n < 1) || (n != round(n)))
    stop("skeleton_average: nodes is a whole number >= 1.")
  if (n == 1)
    return(list(nodes = 0, weights = 2))
  k <- seq_len(n - 1)
  b <- k/sqrt(4*k^2 - 1)
  J <- matrix(0, n, n)
  J[cbind(k, k + 1)] <- b
  J[cbind(k + 1, k)] <- b
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(nodes = e$values[o], weights = 2*e$vectors[1, o]^2)
}

#' Load the per-iteration diagnostics of the hmc and nuts moves of an SMC run.
#'
#' In SMC with MCMC moves, each move of an \code{hmc} or \code{nuts} kernel
#' records the same diagnostics as in MCMC (see
#' \code{\link{load_mcmc_diagnostics}}), for every particle at every SMC
#' iteration. In ordinary SMC each particle is the final state of its move, so
#' its row is that of the move's last transition (with waste-free chains, every
#' stored state has its row). After the run, \code{SMC_with_MCMC} warns
#' when transitions in the moves of the last generation (the ones that made the
#' final sample) diverged, counting every transition of those moves, not only
#' the last; divergences in
#' earlier generations, while the tempered target and the tuning change, are
#' common and are not reported.
#'
#' @param results_directory The folder in which the results are stored.
#' @param target (optional) The SMC iteration to read, numbered as the Target column of \code{\link{load_smc_output}} (default: every iteration that holds diagnostics).
#' @return A data frame with one row per stored state of each particle's move (in ordinary SMC only the final state, with Iteration 1; with waste-free chains every state): Target, Particle, Iteration, then the diagnostics' columns (for nuts tree_depth, leapfrog_steps, divergent (logical) and accept_stat; for hmc leapfrog_steps, accept_stat, energy_error and divergent).
#' @export
load_smc_diagnostics = function(results_directory,
                                target = NULL)
  read_table_in_core(path.expand(results_directory), "diagnostics_of_particles", "load_smc_diagnostics", target)

#' Posterior expectations from a run with factor estimates that may be negative.
#'
#' A run whose factor estimates may be negative (normaliser = estimate(...,
#' debias = roulette(...), block_poisson(...) or taylor(...))) targets the
#' absolute value of the estimated posterior and records each point's sign.
#' The expectation of a function of the parameters under the posterior is
#' then the mean of the function weighted by the signs (Lyne et al. 2015):
#' sum(s_i f_i)/sum(s_i) for MCMC, and sum(W_i s_i f_i)/sum(W_i s_i) for
#' importance sampling and SMC, with W_i the points' normalised weights.
#'
#' @param output The output of load_mcmc_output, or of load_smc_output, with its Sign column.
#' @param parameter The name of a parameter.
#' @param dimension Its element (default 1).
#' @param f A function of the parameter's values (default: the identity).
#' @param burn_in MCMC: the number of first iterations of each chain to leave out.
#' @param target IS and SMC: the target whose points are used (default: the last).
#' @return A list: the estimate, and the (weighted) mean sign (near 0 makes the estimate unreliable).
#' @export
signed_mean <- function(output, parameter, dimension = 1, f = identity, burn_in = 0, target = NULL)
{
  if (!("Sign" %in% names(output)))
    stop("signed_mean: the output has no Sign column (no factor estimate of the run could be negative).")
  if ("LogWeight" %in% names(output) && "Target" %in% names(output))
  {
    # importance sampling and SMC: the points of one target, weighted
    if (is.null(target))
      target = max(output$Target)
    rows = output[(output$ParameterName == parameter) & (output$Dimension == dimension) & (output$Target == target), , drop = FALSE]
    if (nrow(rows) == 0)
      stop("signed_mean: no values of ", parameter, "[", dimension, "] at target ", target, ".")
    w = exp(rows$LogWeight - max(rows$LogWeight))
    w = w / sum(w)
    s = rows$Sign
    if (sum(w * s) == 0)
      stop("signed_mean: the weighted signs sum to zero, so the estimate is not defined.")
    return(list(estimate = sum(w * s * f(rows$Value)) / sum(w * s), mean_sign = sum(w * s)))
  }
  rows = output[(output$ParameterName == parameter) & (output$Dimension == dimension) & (output$Iteration > burn_in), , drop = FALSE]
  if (nrow(rows) == 0)
    stop("signed_mean: no values of ", parameter, "[", dimension, "] after the burn-in.")
  s = rows$Sign
  if (sum(s) == 0)
    stop("signed_mean: the signs sum to zero, so the estimate is not defined.")
  list(estimate = sum(s * f(rows$Value)) / sum(s), mean_sign = mean(s))
}
