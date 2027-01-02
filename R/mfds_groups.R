# MFDS for hierarchical models, in two stages (dev/algorithms/kalman.md MH;
# src/mfds_groups.cpp). Stage 1 fits every group of parameters with a wide
# working prior, all the groups in the same evaluations of the model, and keeps
# points for each; stage 2 is MCMC() on the hyperparameters, with the file's
# moves, on a density made from those points.

# the settings of an MFDS section that are not MCMC's
mfds_own_settings = c("ensemble_members", "number_of_ensemble_members", "iterations", "number_of_iterations", "delta_t", "iterations_to_store", "noise",
                      "tolerance", "correct", "draws", "df", "prior_weight", "working_prior", "number_of_chains", "seed", "grain_size", "parallel")

# what stage 2 adds to the folder (earlier versions: groups.rds)
mfds_groups_file = "groups.h5"

is_mfds_groups_folder = function(folder) any(file.exists(file.path(folder, c(mfds_groups_file, "groups.rds"))))

read_mfds_groups = function(folder)
{
  stored = read_values_in_core(path.expand(file.path(folder, mfds_groups_file)), "groups")
  if (is.null(stored))
    return(readRDS(file.path(folder, "groups.rds")))
  stored$labels = as.data.frame(stored$labels)
  stored$rhat = stats::setNames(stored$rhat, stored$rhat_names)
  stored$rhat_names = NULL
  stored
}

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

# run: what prepare_run() gave, whose run is stage 1; original: the recipe as compiled
mfds_hierarchical = function(run, original, algorithm, folder, initial_values)
{
  draws = run$front_end_part$draws
  seed = run$front_end_part$seed
  tolerance = run$front_end_part$tolerance
  constants = run$constants
  # (the folder is kept while the run is held: nothing is in it yet)
  fit = run_prepared(run$run, last = FALSE)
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
    initial_values = fit$starts
  }
  initial_values = lapply(initial_values, function(v) v[phi])
  MCMC(second, algorithm = name, results_name = "hyperparameters", results_path = folder, initial_values = initial_values, constants = constants,
       parallel = run$front_end_part$parallel, seed = seed + 2, progress = FALSE)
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
  write_values_in_core(path.expand(file.path(folder, mfds_groups_file)), "groups",
          list(chain = chain$Chain[first], iteration = chain$Iteration[first], theta = theta$theta, labels = labels, element_group = fit$element_group,
               effective_points = effective, points = fit$points, evaluations = fit$evaluations, iterations = fit$iterations, quadratic = fit$quadratic, rhat = unname(rhat),
               rhat_names = names(rhat)))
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
  stored = read_mfds_groups(folder)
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
