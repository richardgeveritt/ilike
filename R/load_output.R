# a list of names written by h5_set_str_attr (src/ilike_hdf5_utils.h): an attribute of
# the file, or a dataset if it is too long for one
h5_names = function(h5f, name)
{
  if (name %in% hdf5r::h5attr_names(h5f)) h5f$attr_open(name)$read() else h5f[[name]]$read()
}
h5_has_names = function(h5f, name) (name %in% hdf5r::h5attr_names(h5f)) || (name %in% names(h5f))

extract_numbers <- function(inputString)
{
  # Use regular expression to find all numbers in the string
  matches <- gregexpr("\\d+", inputString, perl = TRUE)

  # Extract the matched numbers
  numbers <- regmatches(inputString, matches)[[1]]

  # Convert the character vector to numeric
  numbers <- as.numeric(numbers)

  return(numbers)
}

order_directories <- function(all_dirs)
{
  numbers = matrix(0,length(all_dirs))
  for (k in 1:length(all_dirs))
  {
    split = strsplit(all_dirs[k],"/")[[1]]
    numbers[k] = extract_numbers(split[length(split)])
  }

  return(all_dirs[sort(numbers,index.return=TRUE)$ix])
}

get_directory_numbers <- function(all_dirs)
{
  numbers = matrix(0,length(all_dirs))

  for (k in 1:length(all_dirs))
  {
    split = strsplit(all_dirs[k],"/")[[1]]
    numbers[k] = extract_numbers(split[length(split)])
  }

  return(numbers)
}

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

# whether an output file of an (ensemble) Kalman filter inside another
# algorithm holds the runs of the outer points
holds_nested_runs = function(h5_path)
{
  if (!file.exists(h5_path))
    return(FALSE)
  h5f <- hdf5r::H5File$new(h5_path, mode = "r")
  on.exit(h5f$close_all())
  ("nested_external_points" %in% hdf5r::h5attr_names(h5f)) && ("log_likelihood" %in% names(h5f))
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

  if (nesting_level > 0)
  {
    # The iterationK directories hold the factor outputs; they are absent when
    # the algorithm was run with write_factor_output = FALSE.
    all_dirs = list.dirs(results_directory,recursive = FALSE)
    if (length(all_dirs) == 0)
      stop("No factor outputs in ", results_directory, ": was the algorithm run with write_factor_output = FALSE?")
    all_dirs = order_directories(all_dirs)
  }

  # Factor name.
  factor_name = paste("factor",factor,sep="")

  # If nesting_level == 0, then we are at the top level of the nesting hierarchy.
  # We need to run the main body of the function.
  # If nesting_level != 0, we are not at the top level.
  # We need to run load_smc_output at the top level to get the external points.
  # We need to find a list of subdirectories, and call load_smc_output (using external points input)
  # in each subdirectory, and concatenate the output.
  # For now, throw error if nesting_level>1, since then we need to do something additional to make the correct external_weights
  # to pass into the function.
  if (nesting_level==1)
  {
    # The outer points and their weights: each outer iteration's points, in
    # the order their nested outputs were written (point by point), give the
    # external weights of that iteration's nested output.
    outer = load_smc_output(results_directory = description, as.mcmc = as.mcmc,
                            ggsmc = !as.mcmc, directory_prefix = directory_prefix, wide = TRUE)
    lines_output = NULL
    for (i in 1:length(all_dirs))
    {
      numbers = extract_numbers(all_dirs[i])
      target_id = numbers[length(numbers)]
      # a particle filter or SMC (_smc), an ensemble Kalman filter (_enk) or
      # a Kalman filter (_kf; one point, its mean); none when nothing was stored
      kind = c("_smc", "_enk", "_kf")
      kind = kind[dir.exists(file.path(all_dirs[i], paste(factor_name, kind, sep = "")))]
      if (length(kind) == 0)
        next
      nested_enk = kind[1] != "_smc"
      if (nested_enk && !holds_nested_runs(file.path(all_dirs[i], paste(factor_name, kind[1], sep = ""), "output.h5")))
        next
      # MCMC output: the outer points loaded are those of the final iteration
      if (as.mcmc && (target_id != max(get_directory_numbers(all_dirs))))
        next
      if ("Target" %in% names(outer))
        outer_points = outer[outer$Target == target_id, , drop = FALSE]
      else
        outer_points = outer
      if ("LogWeight" %in% names(outer_points))
        external_log_weights = outer_points$LogWeight
      else
        external_log_weights = rep(0, nrow(outer_points))
      if ("TargetParameters" %in% names(outer_points))
        external_target_parameters = as.character(outer_points$TargetParameters[1])
      sub_output = load_smc_output(results_directory=all_dirs[i],
                                   ggmcmc=FALSE,
                                   ggsmc=ggsmc,
                                   as.mcmc = FALSE,
                                   as.enk = nested_enk,
                                   which.targets = which.targets,
                                   directory_prefix = if (kind[1] == "_kf") paste(factor_name, "_kf", sep = "") else factor_name,
                                   external_log_weights = external_log_weights,#poorman::filter(poorman::filter(theta_output,Target==i),Dimension==1)$LogWeight,
                                   nesting_level = nesting_level-1,
                                   wide = wide)


      sub_output$ExternalTarget = rep(target_id,nrow(sub_output))
      sub_output$ExternalTargetParameters = rep(external_target_parameters,nrow(sub_output))#rep(poorman::filter(theta_output,Target==target_id)$TargetParameters[1],nrow(sub_output))
      # (dev/algorithms/active-subspaces.md AS6) under an outer SMC, which
      # writes one inner run per stored outer state: the iteration and
      # particle of the run's outer state. (dev/algorithms/smc.md WP) The
      # outer SMC writes each particle's final state, whose inner weights are
      # those of the target, and its LogWeight is the external weight
      if (!as.mcmc && all(c("Iteration", "Particle") %in% names(outer_points)) && ("ExternalIndex" %in% names(sub_output)) && (nrow(sub_output) > 0))
      {
        sub_output$ExternalIteration = outer_points$Iteration[sub_output$ExternalIndex]
        sub_output$ExternalParticle = outer_points$Particle[sub_output$ExternalIndex]
      }
      # (AS3) a reparameterised model whose inactive variables are integrated
      # out: theta at each inner point, from its outer point's active variables
      sub_output = add_nested_reparameterised_variable(sub_output, outer_points, description, wide = wide)

      if (is.null(lines_output))
        lines_output = sub_output
      else
        lines_output = rbind(lines_output,sub_output)
    }

    if (is.null(lines_output))
      stop("No nested output for factor ", factor, " in ", results_directory, ".")
    return(lines_output)
  }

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

# (dev/algorithms/active-subspaces.md AS2a) A model with reparameterise
# theta = A %*% a + B %*% i has a and i as its variables and theta as a
# deterministic node. The run records the reparameterisation in the output
# file, and the loaders add theta = A a + B i at every point (iteration or
# particle), so results can be compared in theta.
# the reparameterisation recorded with a run, or NULL
read_reparameterisation <- function(h5f)
{
  if (!("reparameterised_names" %in% hdf5r::h5attr_names(h5f)))
    return(NULL)
  names_r = h5f$attr_open("reparameterised_names")$read()
  dims = h5f$attr_open("reparameterised_dimensions")$read()
  list(theta = names_r[1], a = names_r[2], i = names_r[3], d = dims[1], k = dims[2], m = dims[3],
       A = matrix(h5f[["reparameterised_A"]]$read(), dims[1], dims[2]),
       B = matrix(h5f[["reparameterised_B"]]$read(), dims[1], dims[3]))
}

# (AS3) theta = A a + B i at the inner points of a nested output (i integrated
# out by importance sampling or SMC: AS-MH, AS-PMMH), a from the outer point
# each inner run belongs to (ExternalIndex: the outer points in the order
# their nested outputs were written). With the inner weights, these rows give
# the estimator that uses every weighted inactive point.
add_nested_reparameterised_variable <- function(sub_output, outer_points, results_directory, wide = FALSE)
{
  path = padded_output_file(results_directory)
  if ((path == "") || is.null(sub_output) || (nrow(sub_output) == 0) || !("ExternalIndex" %in% names(sub_output)))
    return(sub_output)
  h5f = hdf5r::H5File$new(path, mode = "r")
  on.exit(try(h5f$close_all(), silent = TRUE), add = TRUE)
  rp = read_reparameterisation(h5f)
  if (is.null(rp))
    return(sub_output)
  d = rp$d; k = rp$k; m = rp$m; A = rp$A; B = rp$B
  theta = rp$theta; a = rp$a; i = rp$i
  columns_a = paste0(a, "_", seq_len(k))
  if (!all(columns_a %in% names(outer_points)))
    return(sub_output)
  outer_a = as.matrix(outer_points[columns_a])
  if (wide)
  {
    columns_i = paste0(i, "_", seq_len(m))
    if (!all(columns_i %in% names(sub_output)))
      return(sub_output)
    values = outer_a[sub_output$ExternalIndex, , drop = FALSE] %*% t(A) + as.matrix(sub_output[columns_i]) %*% t(B)
    for (j in seq_len(d))
      sub_output[[paste0(theta, "_", j)]] = values[, j]
    return(sub_output)
  }
  rows_i = which(sub_output$ParameterName == i)
  if (length(rows_i) == 0)
    return(sub_output)
  keys = setdiff(names(sub_output), c("ParameterName", "Dimension", "Value"))
  key_of = function(rows) do.call(paste, c(lapply(keys, function(x) sub_output[[x]][rows]), sep = "\r"))
  first = rows_i[sub_output$Dimension[rows_i] == 1]
  points = key_of(first)
  values_i = matrix(NA_real_, length(points), m)
  values_i[cbind(match(key_of(rows_i), points), sub_output$Dimension[rows_i])] = sub_output$Value[rows_i]
  values = outer_a[sub_output$ExternalIndex[first], , drop = FALSE] %*% t(A) + values_i %*% t(B)
  added = sub_output[rep(first, each = d), , drop = FALSE]
  added$ParameterName = theta
  added$Dimension = rep(seq_len(d), times = length(first))
  added$Value = as.vector(t(values))
  rbind(sub_output, added)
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
{
  h5_path = file.path(results_directory, "ilike_kf", "output.h5")
  if (!file.exists(h5_path))
    stop("load_kf_output: there is no Kalman filter output in ", results_directory, ".", call. = FALSE)
  h5f = hdf5r::H5File$new(h5_path, mode = "r")
  on.exit(try(h5f$close_all(), silent = TRUE), add = TRUE)
  names_of_state = h5_names(h5f, "variable_names")
  sizes = as.integer(h5_names(h5f, "variable_sizes"))
  log_likelihood = h5f[["log_likelihood"]]$read()
  targets = sort(as.integer(names(h5f[["iteration"]])))
  covariances = vector("list", length(targets))
  rows = vector("list", length(targets))
  for (k in seq_along(targets))
  {
    group = h5f[[paste0("iteration/", targets[k])]]
    covariances[[k]] = as.matrix(group[["posterior_covariances"]]$read())
    rows[[k]] = data.frame(Target = targets[k], TargetParameters = as.character(group[["schedule_parameters"]]$read()),
                           NormalisingConstant = log_likelihood[k], ParameterName = rep(names_of_state, sizes), Dimension = sequence(sizes),
                           Mean = as.vector(group[["posterior_means"]]$read()), SD = sqrt(diag(covariances[[k]])),
                           PredictedMean = as.vector(group[["predicted_means"]]$read()),
                           PredictedSD = sqrt(diag(as.matrix(group[["predicted_covariances"]]$read()))))
  }
  output = do.call(rbind, rows)
  attr(output, "covariances") = stats::setNames(covariances, targets)
  output
}

# #' Change data to be in "wide" format, with one column per variable.
# #'
# #' @param output The output from a "load_output" function.
# #' @return The output in wide format.
# ilike_pivot_wider = function(output)
# {
#   new_variable_names = mapply(FUN = function(a,b) { paste(a,"_",b,sep="") },output$ParameterName,output$Dimension)
#   output = subset(output,select = -c(ParameterName,Dimension))
#   output$Parameter = new_variable_names
#   output = dplyr::distinct(output)
#   return(tidyr::pivot_wider(output,names_from=Parameter,values_from=Value))
# }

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
  h5_path <- file.path(results_directory, "ilike_smc", "output.h5")
  if (!file.exists(h5_path))
    stop(paste("HDF5 output file not found:", h5_path))
  h5f <- hdf5r::H5File$new(h5_path, mode = "r")
  on.exit(try(h5f$close_all(), silent = TRUE), add = TRUE)
  if (!h5_has_names(h5f, "adaptation_trace_names"))
    stop("load_mcmc_adaptation: the output holds no adaptation (no adaptive MCMC move was used).")
  trace_names <- h5_names(h5f, "adaptation_trace_names")
  final_names <- h5_names(h5f, "adaptation_final_names")

  targets <- sort(as.integer(names(h5f[["iteration"]])))
  if (is.null(target))
    target <- max(targets)
  group <- h5f[[paste0("iteration/", target)]]
  if (!("adaptation_trace" %in% names(group)))
    stop("load_mcmc_adaptation: iteration ", target, " holds no adaptation.")

  # stored as [rows x columns]; hdf5r returns the transpose (and drops
  # dimensions of size 1)
  read_rows <- function(dataset, number_of_columns)
  {
    raw <- dataset$read()
    if (is.matrix(raw))
      return(t(raw))
    matrix(raw, ncol = number_of_columns, byrow = TRUE)
  }
  trace <- read_rows(group[["adaptation_trace"]], length(trace_names))
  final <- read_rows(group[["adaptation_final"]], length(final_names))

  # the stored points of chain k are rows sum(lengths[1:(k-1)]) + 1, ...
  ol <- h5f[["output_lengths"]]
  ol_dims <- ol$dims
  ol_mat <- matrix(as.numeric(ol$read()), nrow = ol_dims[2], ncol = ol_dims[1], byrow = TRUE)
  lengths <- ol_mat[which(targets == target), ]
  if (sum(lengths) != nrow(trace))
    stop("load_mcmc_adaptation: the adaptation trace does not match the stored points.")
  chain <- rep(seq_along(lengths), lengths)
  iteration <- sequence(lengths)

  list(trace = data.frame(Chain = rep(chain, times = length(trace_names)),
                          Iteration = rep(iteration, times = length(trace_names)),
                          Parameter = rep(trace_names, each = nrow(trace)),
                          Value = as.vector(trace),
                          stringsAsFactors = FALSE),
       final = data.frame(Chain = rep(seq_len(nrow(final)), times = length(final_names)),
                          Parameter = rep(final_names, each = nrow(final)),
                          Value = as.vector(final),
                          stringsAsFactors = FALSE))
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
{
  h5_path = file.path(results_directory, "ilike_smc", "output.h5")
  h5f = if (file.exists(h5_path)) hdf5r::H5File$new(h5_path, mode = "r") else NULL
  if (is.null(h5f) || !h5f$exists("tuning"))
  {
    if (!is.null(h5f)) h5f$close_all()
    stop("load_smc_tuning: no tuning values in ", results_directory, " (the run used no esjd adaptation).")
  }
  on.exit(h5f$close_all(), add = TRUE)
  # one group per tuner: the variable as an attribute, the step and each
  # statistic as datasets with one value per move step
  tuners = h5f[["tuning"]]$ls()$name
  tuners = tuners[order(as.integer(tuners))]
  parts = lapply(tuners, function(k)
  {
    g = h5f[["tuning"]][[k]]
    statistics = g$attr_open("statistics")$read()
    step = as.numeric(g[["step"]]$read())
    frame = data.frame(step = step, tuner = as.integer(k), variable = g$attr_open("variable")$read(),
                       stringsAsFactors = FALSE)
    for (s in statistics)
      frame[[s]] = as.numeric(g[[s]]$read())
    frame
  })
  # one row per step and tuner, one column per statistic (NA where a tuner has none)
  statistics = unique(unlist(lapply(parts, function(f) setdiff(names(f), c("step", "tuner", "variable")))))
  parts = lapply(parts, function(f) { for (s in setdiff(statistics, names(f))) f[[s]] = NA_real_; f[, c("step", "tuner", "variable", statistics)] })
  output = do.call(rbind, parts)
  output = output[order(output$tuner, output$step), ]
  rownames(output) = NULL
  output
}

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
{
  h5_path = file.path(results_directory, "ilike_smc", "output.h5")
  h5f = if (file.exists(h5_path)) hdf5r::H5File$new(h5_path, mode = "r") else NULL
  if (is.null(h5f) || !h5f$exists("inner_particles"))
  {
    if (!is.null(h5f)) h5f$close_all()
    stop("load_smc_inner_particles: no record in ", results_directory, " (no filter with increase = exchange(...)).")
  }
  on.exit(h5f$close_all(), add = TRUE)
  factors = h5f[["inner_particles"]]$ls()$name
  factors = factors[order(as.integer(factors))]
  output = do.call(rbind, lapply(factors, function(k)
  {
    g = h5f[["inner_particles"]][[k]]
    data.frame(step = as.numeric(g[["step"]]$read()), factor = as.integer(k),
               acceptance_rate = as.numeric(g[["acceptance_rate"]]$read()),
               particles_before = as.numeric(g[["particles_before"]]$read()),
               particles_after = as.numeric(g[["particles_after"]]$read()))
  }))
  output = output[order(output$factor, output$step), ]
  rownames(output) = NULL
  output
}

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
{
  h5f <- open_diagnostics_file(results_directory, "load_mcmc_diagnostics")
  on.exit(try(h5f$close_all(), silent = TRUE), add = TRUE)
  targets <- sort(as.integer(names(h5f[["iteration"]])))
  if (is.null(target))
    target <- max(targets)
  output <- read_diagnostics(h5f, targets, target, "load_mcmc_diagnostics")
  names(output)[1] <- "Chain"
  output
}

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
{
  opened <- open_skeleton_file(results_directory, variable, "load_mcmc_skeleton")
  h5f <- opened$file
  on.exit(try(h5f$close_all(), silent = TRUE), add = TRUE)
  targets <- sort(as.integer(names(h5f[["iteration"]])))
  output <- read_skeleton(h5f, max(targets), opened$variable, "load_mcmc_skeleton")
  if (is.null(output))
    stop("load_mcmc_skeleton: the last iteration holds no skeleton of ", opened$variable, ".")
  names(output)[1] <- "Chain"
  output
}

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
{
  opened <- open_skeleton_file(results_directory, variable, "load_smc_skeleton")
  h5f <- opened$file
  on.exit(try(h5f$close_all(), silent = TRUE), add = TRUE)
  targets <- sort(as.integer(names(h5f[["iteration"]])))
  name <- paste0("skeleton_", opened$variable)
  if (is.null(target))
    target <- targets[vapply(targets, function(t) name %in% names(h5f[[paste0("iteration/", t)]]), logical(1))]
  output <- do.call(rbind, lapply(target, function(t) {
    if (!(t %in% targets))
      stop("load_smc_skeleton: there is no iteration ", t, ".")
    one <- read_skeleton(h5f, t, opened$variable, "load_smc_skeleton")
    if (is.null(one))
      stop("load_smc_skeleton: iteration ", t, " holds no skeleton of ", opened$variable, ".")
    names(one)[1] <- "Particle"
    # the weights the particles had while they moved (all equal after a resampling)
    group <- h5f[[paste0("iteration/", t)]]
    if ("previous_normalised_log_weights" %in% names(group))
    {
      weights <- as.numeric(group[["previous_normalised_log_weights"]]$read())
      if ((length(weights) >= max(one$Particle)) && any(weights != weights[1]))
        one$LogWeight <- weights[one$Particle]
    }
    cbind(data.frame(Target = rep(as.integer(t), nrow(one))), one)
  }))
  rownames(output) <- NULL
  output
}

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

# (C528, C529) The output file of a run, checked to hold a skeleton of the
# variable (the first recorded when NULL).
open_skeleton_file = function(results_directory, variable, caller)
{
  h5_path <- file.path(results_directory, "ilike_smc", "output.h5")
  if (!file.exists(h5_path))
    stop(paste("HDF5 output file not found:", h5_path))
  h5f <- hdf5r::H5File$new(h5_path, mode = "r")
  if (!("skeleton_variables" %in% hdf5r::h5attr_names(h5f)))
  {
    h5f$close_all()
    stop(caller, ": the output holds no skeleton (give a zig_zag or bps move skeleton = true).")
  }
  variables <- h5f$attr_open("skeleton_variables")$read()
  if (is.null(variable))
    variable <- variables[1]
  if (!(variable %in% variables))
  {
    h5f$close_all()
    stop(caller, ": no skeleton of ", variable, " (recorded: ", paste(variables, collapse = ", "), ").")
  }
  list(file = h5f, variable = variable)
}

# One iteration's skeleton rows of a variable as a data frame (Which,
# Iteration, Time, Kind, x1, ..., v1, ...), or NULL if it holds none.
read_skeleton = function(h5f, target, variable, caller)
{
  group <- h5f[[paste0("iteration/", target)]]
  name <- paste0("skeleton_", variable)
  if (!(name %in% names(group)))
    return(NULL)
  raw <- group[[name]]$read()
  values <- if (is.matrix(raw)) t(raw) else matrix(raw, nrow = 1)
  d <- (ncol(values) - 4)/2
  output <- data.frame(Which = as.integer(values[, 1]), Iteration = as.integer(values[, 2]), Time = values[, 3],
                       Kind = c("start", "event", "end", "scale")[values[, 4] + 1])
  for (k in seq_len(d))
    output[[paste0("x", k)]] <- values[, 4 + k]
  for (k in seq_len(d))
    output[[paste0("v", k)]] <- values[, 4 + d + k]
  # (a move with a transform: before each run's start, a row with the limits that
  # give the scale of each element; they become columns of the run's corners)
  scales <- which(output$Kind == "scale")
  if (length(scales) > 0)
  {
    run <- scales[cumsum(output$Kind == "scale")]
    for (k in seq_len(d))
    {
      output[[paste0("lower", k)]] <- values[run, 4 + k]
      output[[paste0("upper", k)]] <- values[run, 4 + d + k]
    }
    output <- output[-scales, , drop = FALSE]
    rownames(output) <- NULL
  }
  output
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
{
  h5f <- open_diagnostics_file(results_directory, "load_smc_diagnostics")
  on.exit(try(h5f$close_all(), silent = TRUE), add = TRUE)
  targets <- sort(as.integer(names(h5f[["iteration"]])))
  if (is.null(target))
    target <- targets[vapply(targets, function(t) "diagnostics" %in% names(h5f[[paste0("iteration/", t)]]), logical(1))]
  output <- do.call(rbind, lapply(target, function(t) {
    one <- read_diagnostics(h5f, targets, t, "load_smc_diagnostics")
    names(one)[1] <- "Particle"
    cbind(data.frame(Target = rep(as.integer(t), nrow(one))), one)
  }))
  rownames(output) <- NULL
  output
}

# The output file of a run, checked to hold diagnostics (C212).
open_diagnostics_file = function(results_directory, caller)
{
  h5_path <- file.path(results_directory, "ilike_smc", "output.h5")
  if (!file.exists(h5_path))
    stop(paste("HDF5 output file not found:", h5_path))
  h5f <- hdf5r::H5File$new(h5_path, mode = "r")
  if (!h5_has_names(h5f, "diagnostics_names"))
  {
    h5f$close_all()
    stop(caller, ": the output holds no diagnostics (no hmc or nuts move was used).")
  }
  h5f
}

# One stored iteration's diagnostics: a data frame with a first column (the
# chain, or the particle) to be named by the caller, Iteration, and the
# diagnostics' columns.
read_diagnostics = function(h5f, targets, target, caller)
{
  names <- h5_names(h5f, "diagnostics_names")
  if (!(as.character(target) %in% names(h5f[["iteration"]])))
    stop(caller, ": there is no iteration ", target, ".")
  group <- h5f[[paste0("iteration/", target)]]
  if (!("diagnostics" %in% names(group)))
    stop(caller, ": iteration ", target, " holds no diagnostics.")
  raw <- group[["diagnostics"]]$read()
  values <- if (is.matrix(raw)) t(raw) else matrix(raw, ncol = length(names), byrow = TRUE)

  ol <- h5f[["output_lengths"]]
  ol_dims <- ol$dims
  ol_mat <- matrix(as.numeric(ol$read()), nrow = ol_dims[2], ncol = ol_dims[1], byrow = TRUE)
  lengths <- ol_mat[which(targets == target), ]
  if (sum(lengths) != nrow(values))
    stop(caller, ": the diagnostics do not match the stored points.")

  output <- data.frame(Which = rep(seq_along(lengths), lengths),
                       Iteration = sequence(lengths))
  for (k in seq_along(names))
    output[[names[k]]] <- values[, k]
  # (in a scan, one set of columns per move: moveK.divergent, …)
  for (name in grep("(^|\\.)divergent$", names(output), value = TRUE))
    output[[name]] <- output[[name]] != 0
  output
}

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
