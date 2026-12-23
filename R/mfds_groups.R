# MFDS for hierarchical models, in two stages (dev/algorithms/kalman.md MH;
# src/mfds_groups.cpp). Stage 1 fits every group of parameters with a wide
# working prior, all the groups in the same evaluations of the model, and keeps
# points for each; stage 2 is MCMC() on the hyperparameters, with the file's
# moves, on a density made from those points.

# whether a recipe is a hierarchical model for MFDS: Gaussian data with known
# noise, and a prior that is not one Gaussian because its arguments read
# parameters
mfds_is_hierarchical = function(recipe)
{
  # ([[ ]]: $mfds would also find mfds_transform)
  !is.null(recipe[["mfds"]]) && !is.null(recipe[["mfds"]]$prior_reason) && grepl("depends on", recipe[["mfds"]]$prior_reason, fixed = TRUE) &&
    is.null(recipe[["mfds"]]$simulate_reason)
}

# the settings of an MFDS section that are not MCMC's
mfds_own_settings = c("ensemble_members", "number_of_ensemble_members", "iterations", "number_of_iterations", "delta_t", "iterations_to_store", "noise",
                      "tolerance", "correct", "draws", "df", "prior_weight", "working_prior", "number_of_chains", "seed", "grain_size", "parallel")

mfds_groups_file = "groups.rds"

# the recipe with only the section that stage 2 runs, without the settings
# that are stage 1's (write_algorithm() reads the MCMC run from it too)
mfds_second_stage = function(original, algorithm)
{
  name = if (is.null(algorithm)) names(original$algorithms)[1] else algorithm
  section = original$algorithms[[name]]
  section$settings[intersect(names(section$settings), mfds_own_settings)] = NULL
  section$method = Filter(function(m) is.null(m$enk_shifter), section$method)
  if (length(section$method) == 0)
    section$method = NULL
  original$algorithms = stats::setNames(list(section), name)
  original
}

mfds_hierarchical = function(original, algorithm, recipe, constants, results_name, results_path, number_of_ensemble_members, number_of_iterations,
                             delta_t, tolerance, tolerance_given, noise, draws, df, prior_weight, working_prior, number_of_chains, initial_values, parallel, seed)
{
  if (identical(noise, "estimated"))
    stop("MFDS: noise = estimated is not available for a hierarchical model, whose groups are fitted with the known noise.", call. = FALSE)
  if (is.null(recipe[["mfds"]]$mean))
    stop("MFDS: a hierarchical model needs Gaussian data with a covariance that depends on no parameter, or on hyperparameters only, but ", recipe[["mfds"]]$noise_reason, ".", call. = FALSE)
  if (any(vapply(recipe$method, function(m) !is.null(m$enk_shifter) && !grepl("adjustment", paste(unlist(m$enk_shifter$type), collapse = "")), TRUE)))
    stop("MFDS: the groups of a hierarchical model are moved by the adjustment update: remove the shifter, or use adjustment().", call. = FALSE)
  if (length(recipe$order_of_mcmc) == 0)
    stop("MFDS: ", sub(" (a prior with parameters in its arguments is not Gaussian)", "", recipe[["mfds"]]$prior_reason, fixed = TRUE), ", so this is a hierarchical model, whose ",
         "hyperparameters are sampled by MCMC after the ensemble: give the algorithm section a move for them, e.g. ",
         "move m = metropolis(mvnorm_rw([mu, tau], [[0.5, 0], [0, 0.5]]), adapt = scaled_am()), and termination = iterations(10000).", call. = FALSE)
  if (!is.list(working_prior) || (length(working_prior) > 0 && is.null(names(working_prior))))
    stop("MFDS: working_prior is a named list, e.g. list(theta = c(0, 5)): each parameter's mean and sd (on the log scale for a positive parameter).", call. = FALSE)
  if (!is.numeric(number_of_chains) || length(number_of_chains) != 1 || number_of_chains < 1 || number_of_chains != round(number_of_chains))
    stop("MFDS: number_of_chains must be a positive whole number.", call. = FALSE)

  make_results_directory(results_name, results_path)
  folder = file.path(results_path, results_name)
  fit = do_mfds_groups(recipe, constants, number_of_ensemble_members, number_of_iterations, delta_t, tolerance, draws, df, prior_weight, working_prior,
                       if (is.null(initial_values)) list() else initial_values[[1]], seed)
  phi = fit$hyperparameters
  sizes = table(fit$group_sizes)
  message("MFDS: a hierarchical model: ", fit$groups, " group", if (fit$groups > 1) "s", " of ", paste(names(sizes), collapse = " or "), " parameter value",
          if (any(fit$group_sizes > 1)) "s", ", hyperparameters ", paste(phi, collapse = ", "), "; ", fit$evaluations, " evaluations of the data's mean.")
  if (tolerance > 0 && !fit$settled)
    warning("MFDS: the ensemble had not settled after ", fit$iterations, " iterations (about ", signif(fit$distance, 2), " standard deviations left). The points ",
            "are still valid, but may be badly placed: see the groups' effective sample sizes.", call. = FALSE)

  # stage 2: the section's moves on the hyperparameters' density
  second = mfds_second_stage(original, algorithm)
  name = names(second$algorithms)
  target = list(evaluate_log_likelihood = do_mfds_groups_target())
  gradient = do_mfds_groups_target_gradient()
  if (!is.null(gradient))
    target$evaluate_gradient_log_likelihood = gradient
  second$factor = list(target)
  second$factor_names = "points"
  second[["mfds"]] = NULL
  second$laplace = NULL
  if (is.null(initial_values))
  {
    if (length(fit$improper) > 0)
      stop("MFDS: the prior of ", fit$improper[1], " cannot be simulated (it is improper), so the chains need starting values: ",
           "initial_values = list(list(", paste(phi, "= ...", collapse = ", "), ")).", call. = FALSE)
    initial_values = do_mfds_groups_start(recipe, constants, number_of_chains, seed + 1)
  }
  initial_values = lapply(initial_values, function(v) v[phi])
  MCMC(second, algorithm = name, results_name = "hyperparameters", results_path = folder, initial_values = initial_values, constants = constants,
       parallel = parallel, seed = seed + 2, progress = FALSE)
  chain = load_mcmc_output(file.path(folder, "hyperparameters"))
  chain = chain[as.character(chain$ParameterName) %in% phi, , drop = FALSE]
  key = paste(chain$Chain, chain$Iteration)
  points = unique(key)
  first = match(points, key)
  matrix_of = lapply(phi, function(p) {
    rows = as.character(chain$ParameterName) == p
    m = matrix(NA_real_, length(points), max(chain$Dimension[rows]))
    m[cbind(match(key[rows], points), chain$Dimension[rows])] = chain$Value[rows]
    m
  })
  values = do.call(cbind, matrix_of)
  colnames(values) = unlist(lapply(seq_along(phi), function(i) if (ncol(matrix_of[[i]]) == 1) phi[i] else paste0(phi[i], "[", seq_len(ncol(matrix_of[[i]])), "]")))
  theta = do_mfds_groups_theta(phi, values, seed + 3)
  rhat = apply(values, 2, split_rhat, chain = chain$Chain[first])
  labels = do.call(rbind, lapply(names(fit$points), function(p) data.frame(ParameterName = p, Dimension = seq_len(ncol(fit$points[[p]])))))
  effective = theta$ess
  saveRDS(list(chain = chain$Chain[first], iteration = chain$Iteration[first], theta = theta$theta, labels = labels, element_group = fit$element_group,
               effective_points = effective, points = fit$points, evaluations = fit$evaluations, iterations = fit$iterations, quadratic = fit$quadratic, rhat = rhat), file.path(folder, mfds_groups_file))
  if (any(effective < 0.02*draws | effective < 20))
    warning("MFDS: some groups' parameters are represented by few of their ", draws, " points (the least effective number is ", signif(min(effective), 2),
            ", in group ", which.min(effective), "): use more (draws), or a wider working prior.", call. = FALSE)
  if (any(rhat > 1.05, na.rm = TRUE))
    warning("MFDS: the hyperparameters' chains disagree (R-hat is ", signif(max(rhat, na.rm = TRUE), 3), " for ", names(rhat)[which.max(rhat)],
            "; it should be below 1.05), so the results may be wrong. Run them for longer (termination)", if (!is.null(gradient)) ", or use nuts for them",
            ": this needs no more evaluations of the data's mean.", call. = FALSE)
  invisible(structure(folder, effective_points = effective, evaluations = fit$evaluations, rhat = rhat))
}

# the chains of a hierarchical MFDS run, with the groups' parameters drawn
# given the hyperparameters: what load_mcmc_output gives for its folder
load_mfds_groups = function(folder, ...)
{
  stored = readRDS(file.path(folder, mfds_groups_file))
  chain = load_mcmc_output(file.path(folder, "hyperparameters"))
  rows = nrow(stored$theta)
  key = paste(chain$Chain, chain$Iteration)
  template = chain[match(paste(stored$chain, stored$iteration), key), , drop = FALSE]
  added = do.call(rbind, lapply(seq_len(nrow(stored$labels)), function(k) {
    block = template
    block$ParameterName = stored$labels$ParameterName[k]
    block$Dimension = stored$labels$Dimension[k]
    block$Value = stored$theta[, k]
    block
  }))
  chain$ParameterName = as.character(chain$ParameterName)
  out = rbind(chain, added)
  out = out[order(out$Chain, out$Iteration), , drop = FALSE]
  rownames(out) = NULL
  attr(out, "burn_in") = attr(chain, "burn_in")
  attr(out, "thin") = attr(chain, "thin")
  out
}
