# The algorithms ilike_app() runs and what its Results tab shows for each
# (dev/interface.md, "A Shiny app, run locally"). The functions for MCMC and for
# the weighted particles of SMC are in R/app.R; here are the list of algorithms,
# the choice of one from a file's text, and the results of the others: filters,
# importance sampling, IENKI, Laplace, INLA and maximise.

# What the Run tab shows, for each entry function: the arguments with an input
# of their own. A test checks that each is an argument of its function.
app_shown_arguments = list(
  MCMC = c("algorithm", "number_of_chains", "burn_in", "thin", "store", "seed", "parallel", "results_name", "results_path", "progress"),
  SMC = c("algorithm", "number_of_particles", "store", "seed", "parallel", "results_name", "results_path", "progress"),
  IS = c("algorithm", "number_of_importance_points", "store", "seed", "parallel", "results_name", "results_path", "progress"),
  PF = c("algorithm", "number_of_particles", "seed", "parallel", "results_name", "results_path", "progress"),
  KF = c("algorithm", "results_name", "results_path"),
  EnKF = c("algorithm", "number_of_ensemble_members", "seed", "parallel", "results_name", "results_path"),
  IENKI = c("algorithm", "number_of_ensemble_members", "seed", "parallel", "results_name", "results_path"),
  Laplace = c("algorithm", "initial_values", "draws", "correct", "seed", "parallel", "results_name", "results_path"),
  INLA = c("algorithm", "initial_values", "seed"),
  maximise = c("algorithm", "initial_values", "number_of_chains", "seed", "results_name", "results_path", "progress"))

app_entry_labels = c("MCMC" = "MCMC", "SMC sampler" = "SMC", "Importance sampling" = "IS", "Particle filter" = "PF", "Kalman filter" = "KF",
                     "Ensemble Kalman filter" = "EnKF", "Ensemble Kalman inversion" = "IENKI", "Laplace approximation" = "Laplace", "INLA" = "INLA",
                     "Mode or maximum likelihood" = "maximise")

# The kind of output each gives: chains (load_mcmc_output), weighted particles
# (load_smc_output), equally weighted ones (load_enk_output), the Kalman
# filter's Gaussians (load_kf_output), or a list
app_output_kinds = c(MCMC = "chains", SMC = "particles", IS = "particles", PF = "particles", KF = "gaussians", EnKF = "ensemble",
                     IENKI = "ensemble", Laplace = "laplace", INLA = "inla", maximise = "optimum")

app_loaders = c(chains = "load_mcmc_output", particles = "load_smc_output", gaussians = "load_kf_output", ensemble = "load_enk_output",
                laplace = "load_smc_output")

# Does a run leave a folder worth keeping? INLA() writes none, and that of
# maximise() does not have all of its result (for saem and pgd, not the path):
# these are taken away as an .rds file.
app_keeps_folder = function(entry) !(entry %in% c("INLA", "maximise"))

app_shows = function(entry, argument) argument %in% app_shown_arguments[[entry]]

# The argument for the number of particles, points or members, or NULL
app_count_argument = function(entry)
{
  found = intersect(app_shown_arguments[[entry]], c("number_of_particles", "number_of_importance_points", "number_of_ensemble_members"))
  if (length(found) == 0) NULL else found
}

# For conditionalPanel(): is the chosen function one that has this argument?
app_condition = function(...)
{
  has = names(app_shown_arguments)[vapply(app_shown_arguments, function(shown) any(c(...) %in% shown), logical(1))]
  paste0("[", paste0("'", has, "'", collapse = ", "), "].indexOf(input.entry) >= 0")
}

# The function that most likely runs a section, from the section's text (body)
# and the file's, both without comments: a first choice for the Run tab, which
# the user can change. Several functions can run some sections (a linear
# Gaussian state-space model can be given to all three filters).
app_guess_entry = function(body, text)
{
  has = function(pattern, where = body) grepl(pattern, where, perl = TRUE)
  setting = function(...) has(paste0("(^|[\\n;{])\\s*(", paste(c(...), collapse = "|"), ")\\s*="))
  members = setting(setting_aliases("number_of_ensemble_members"), "shifter")
  # climbing: optimiser moves, a level set, or powers that go beyond 1
  if (has("\\bmove\\b[^=\\n]*=\\s*(sgd|adam|newton|lbfgs|saem|pgd)\\s*\\(") || has("\\bsequence\\s*=\\s*level_set\\s*\\("))
    return("maximise")
  powers = regmatches(body, regexec("\\bannealing\\s*\\(\\s*\\w+\\s*,\\s*\\[([^\\]]*)\\]", body, perl = TRUE))[[1]]
  if (length(powers) == 2 && any(suppressWarnings(as.numeric(strsplit(powers[2], ",")[[1]])) > 1, na.rm = TRUE))
    return("maximise")
  if (setting("sequence"))
    return(if (members) "IENKI" else "SMC")
  if (has("(^|[\\n;{])\\s*move\\b"))
    return("MCMC")
  if (has("\\btime\\s*=\\s*ssm\\s*\\(", text))
  {
    if (members)
      return("EnKF")
    assigned = regmatches(text, gregexpr("\\b(transition|factor)\\s+\\w+\\s*\\+?=\\s*\\w+", text, perl = TRUE))[[1]]
    linear = length(assigned) > 0 && all(grepl("=\\s*linear_gaussian$", assigned))
    return(if (linear && !setting(setting_aliases("number_of_particles"), "lookahead", "twisting", "transition_proposal")) "KF" else "PF")
  }
  if (members)
    return("IENKI")
  if (setting("design", "theta_derivatives", "check_joint"))
    return("INLA")
  if (setting("draws", "correct"))
    return("Laplace")
  "IS"
}

# The number of particles, points or members that a section sets, or NA
app_section_count = function(body, entry)
{
  argument = app_count_argument(entry)
  if (is.null(argument))
    return(NA_real_)
  pattern = paste0("(?:^|[\\n;{])\\s*(?:", paste(setting_aliases(argument), collapse = "|"), ")\\s*=\\s*([0-9]+)\\s*(?=$|[\\n;}])")
  found = regmatches(body, regexec(pattern, body, perl = TRUE))[[1]]
  if (length(found) < 2) NA_real_ else as.numeric(found[2])
}

# In the worker: the results of a run, from the folder it wrote (NULL: none) or
# the value it returned
app_load_results = function(entry, folder, value)
{
  kind = app_output_kinds[[entry]]
  if (kind == "optimum")
    return(value$path)
  if (kind == "inla" || (kind == "laplace" && !dir.exists(file.path(folder, "ilike_smc"))))
    return(NULL)
  if (kind == "chains")
    return(load_mcmc_output(folder, ggmcmc = TRUE))
  utils::getFromNamespace(app_loaders[[kind]], "ilike")(folder)
}

# ---- Plots ----

# Has the output targets (steps of a sampler, times of a filter) to choose from?
app_has_targets = function(run) !is.null(run$output) && run$entry != "MCMC" && "Target" %in% names(run$output)

app_filter_plot_name = c("Means and intervals" = "filter")

# The plots offered for a run, by name
app_plots = function(run)
{
  densities = app_smc_plots[app_smc_plots != "ess"]
  switch(run$entry,
         MCMC = app_mcmc_plots,
         SMC = app_smc_plots,
         IS = densities,
         PF = c(app_filter_plot_name, app_smc_plots),
         KF = app_filter_plot_name,
         EnKF = c(app_filter_plot_name, densities),
         IENKI = c(app_filter_plot_name, densities),
         Laplace = if (is.null(run$output)) character(0) else densities,
         INLA = c("Latent variables" = "latent"),
         maximise = if (!app_has_targets(run)) c("Path" = "path") else if (is.null(app_missing_for_results("SMC"))) densities else character(0))
}

app_plot_parameters = function(run)
{
  if (run$entry == "INLA") unique(run$value$latent$variable)
  else if (is.null(run$output)) character(0)
  else if (run$entry == "maximise" && !app_has_targets(run)) unique(app_optimiser_path(run$output)$Label)
  else app_smc_parameters(run$output)$Label
}

# A mean and a band against At, for results that are not samples (the filters
# with particles use ggsmc's plot_filter(), which this looks like)
app_band_plot = function(table, across, title)
{
  .data = ggplot2::.data
  ggplot2::ggplot(table, ggplot2::aes(x = .data$At)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$Lower, ymax = .data$Upper), alpha = 0.3, fill = "steelblue") +
    ggplot2::geom_line(ggplot2::aes(y = .data$Mean), colour = "steelblue4") +
    ggplot2::labs(x = across, y = "Value", title = title)
}

# The path of an optimiser (load_mcmc_output's format) or of saem and pgd (a
# column for each element), as one row for each step, start and element
app_optimiser_path = function(path)
{
  if ("ParameterName" %in% names(path))
  {
    pairs = app_smc_parameters(path)
    return(data.frame(Step = path$Iteration, Start = path$Chain, Value = path$Value,
                      Label = pairs$Label[match(paste(path$ParameterName, path$Dimension), paste(pairs$ParameterName, pairs$Dimension))]))
  }
  elements = setdiff(names(path), c("step", "gain", "fraction", "power"))
  data.frame(Step = rep(path$step, length(elements)), Start = 1, Value = unlist(path[elements], use.names = FALSE),
             Label = rep(elements, each = nrow(path)))
}

app_path_plot = function(path, label, most_points = 2000)
{
  .data = ggplot2::.data
  rows = app_optimiser_path(path)
  rows = rows[rows$Label == label, ]
  # (as for the traces of chains, only the drawing leaves steps out)
  every = ceiling(max(rows$Step)/most_points)
  rows = rows[rows$Step %% every == 0 | rows$Step == stats::ave(rows$Step, rows$Start, FUN = max), ]
  rows$Start = factor(rows$Start)
  plot = if (nlevels(rows$Start) > 1) ggplot2::ggplot(rows, ggplot2::aes(x = .data$Step, y = .data$Value, colour = .data$Start)) + ggplot2::geom_line()
         else ggplot2::ggplot(rows, ggplot2::aes(x = .data$Step, y = .data$Value)) + ggplot2::geom_line(colour = "steelblue4")
  plot + ggplot2::labs(x = "Step", y = label, title = paste0(label, ": the path of the search"),
                       caption = if (every > 1) paste("One step in", every, "is drawn."))
}

app_run_plot = function(run, kind, label, target)
{
  if (kind == "path")
    return(app_path_plot(run$output, label))
  if (kind == "latent")
  {
    rows = run$value$latent[run$value$latent$variable == label, ]
    return(app_band_plot(data.frame(At = rows$element, Mean = rows$mean, Lower = rows$q025, Upper = rows$q975), "Element",
                         paste0(label, ": posterior mean and 95% interval of each element")))
  }
  if (kind != "filter")
    return(app_smc_plot(run$output, kind, label, target))
  pairs = app_smc_parameters(run$output)
  chosen = pairs[match(label, pairs$Label), ]
  if (run$entry == "KF")
  {
    rows = run$output[run$output$ParameterName == chosen$ParameterName & run$output$Dimension == chosen$Dimension, ]
    half = stats::qnorm(0.95)*rows$SD
    return(app_band_plot(data.frame(At = rows$Target, Mean = rows$Mean, Lower = rows$Mean - half, Upper = rows$Mean + half), "Target",
                         paste0(label, ": filtering mean and 90% interval")))
  }
  ggsmc::plot_filter(run$output, parameters = chosen$ParameterName, dimensions = chosen$Dimension, intervals = c(0.05, 0.95)) +
    ggplot2::labs(title = paste0(label, ": mean and 90% interval at each target"))
}

# ---- Tables ----

app_kf_table = function(output, target)
{
  rows = output[output$Target == target, ]
  pairs = app_smc_parameters(output)
  label = pairs$Label[match(paste(rows$ParameterName, rows$Dimension), paste(pairs$ParameterName, pairs$Dimension))]
  data.frame(Parameter = label, rows[, c("Mean", "SD", "PredictedMean", "PredictedSD")], row.names = NULL)
}

# The names of the elements of a point, a named list
app_element_labels = function(point)
{
  unlist(lapply(names(point), function(name)
  {
    size = length(point[[name]])
    if (size == 1) name else paste0(name, "[", seq_len(size), "]")
  }))
}

# The start with the largest objective: the first of those that agree
app_best_start = function(value)
{
  objective = value$objective
  if (all(is.na(objective))) 1L else which(objective >= max(objective, na.rm = TRUE) - 1e-6)[1]
}

# The standard errors of maximise(), in the order of the point's elements: from
# saem and pgd as they are, or from the Hessian of the objective, which is at
# the first start's optimum. NULL: there are none.
app_optimum_errors = function(value, point, best)
{
  labels = app_element_labels(point)
  if (!is.null(value$standard_errors))
  {
    errors = value$standard_errors[match(labels, names(value$standard_errors))]
    return(if (all(is.na(errors))) NULL else unname(errors))
  }
  # (the Hessian's order is that of variables)
  order = app_element_labels(point[intersect(value$variables, names(point))])
  if (is.null(value$hessian) || best != 1 || nrow(value$hessian) != length(order))
    return(NULL)
  variance = tryCatch(diag(solve(-value$hessian)), error = function(e) NULL)
  if (is.null(variance) || anyNA(variance) || any(variance <= 0)) NULL else sqrt(variance)[match(labels, order)]
}

app_optimum_tables = function(value)
{
  best = app_best_start(value)
  # (only what was moved: a variable with no move stays where it started)
  moved = function(point) if (is.null(value$variables)) point else point[names(point) %in% value$variables]
  numbers = function(point) unlist(moved(point), use.names = FALSE)
  point = moved(value$optimum[[best]])
  table = data.frame(Parameter = app_element_labels(point), Optimum = numbers(point))
  if (!is.null(value$average)) table$Average = numbers(value$average[[best]][names(point)])
  if (!is.null(value$best)) table$BestSeen = numbers(value$best[[1]][names(point)])
  table$SE = app_optimum_errors(value, point, best)
  if (length(value$optimum) == 1)
    return(list("The optimum" = table))
  starts = do.call(rbind, lapply(value$optimum, numbers))
  colnames(starts) = table$Parameter
  list("The best optimum" = table,
       "Each start" = data.frame(Start = seq_along(value$optimum), Objective = value$objective, Iterations = value$iterations, starts, check.names = FALSE))
}

# The mode, and the standard deviations of the Gaussian on the model's scale
app_laplace_table = function(value)
{
  labels = app_element_labels(value$mode)
  mode = unlist(value$mode, use.names = FALSE)
  variance = diag(as.matrix(value$covariance))
  data.frame(Parameter = labels, Mode = mode, SD = if (length(variance) == length(mode)) sqrt(variance) else NA_real_)
}

app_inla_latent_table = function(value)
{
  latent = value$latent
  data.frame(Parameter = paste0(latent$variable, "[", latent$element, "]"), Mean = latent$mean, SD = latent$sd,
             "Q2.5" = latent$q025, Q50 = latent$q50, "Q97.5" = latent$q975, check.names = FALSE)
}

# The tables of a run, by title. target: the target chosen, for the kinds of
# output that have targets.
app_run_tables = function(run, target)
{
  switch(app_output_kinds[[run$entry]],
         chains = list("Summary" = app_mcmc_table(run$output, run$chains)),
         particles = , ensemble = stats::setNames(list(app_smc_table(run$output, target)), if (run$entry == "IS") "Summary" else "Summary at the target"),
         gaussians = list("Summary at the target" = app_kf_table(run$output, target)),
         laplace = c(list("The approximation" = app_laplace_table(run$value)),
                     if (!is.null(run$output) && is.null(app_missing_for_results("Laplace")))
                       stats::setNames(list(app_smc_table(run$output, target)), if (is.null(run$value$importance_log_evidence)) "Its draws" else "Its draws, weighted")),
         optimum = app_optimum_tables(run$value),
         inla = list("Hyperparameters" = stats::setNames(run$value$theta_summary, c("Parameter", "Mean", "SD")),
                     "Latent variables" = app_inla_latent_table(run$value)))
}

app_table_ui = function(table)
{
  row = function(cells, tag) shiny::tags$tr(lapply(cells, tag))
  shiny::tags$table(class = "table shiny-table",
                    shiny::tags$thead(row(names(table), shiny::tags$th)),
                    shiny::tags$tbody(lapply(seq_len(nrow(table)), function(i) row(vapply(table, function(column) as.character(column[i]), character(1)), shiny::tags$td))))
}

# What to know about a run besides its plots and tables: a character vector
# for the page and for the assistant
app_run_notes = function(run)
{
  number = function(x, digits = 6) formatC(as.numeric(x)[1], digits = digits, format = "g")
  value = run$value
  if (run$entry == "MCMC")
    return(character(0))
  if (run$entry == "Laplace")
    return(c(paste("Laplace approximation of the log marginal likelihood:", number(value$log_evidence)),
             if (!is.null(value$importance_log_evidence))
               paste0("Importance sampling estimate of the log marginal likelihood: ", number(value$importance_log_evidence),
                      if (!is.null(run$output)) paste0(" (effective sample size ", round(run$output$ISESS[1]), " of ", max(run$output$Particle), " draws)")),
             if (!isTRUE(value$converged)) "The search for the mode did not converge, so the approximation cannot be relied on."))
  if (run$entry == "INLA")
    return(c(paste("Approximation of the log marginal likelihood:", number(value$log_evidence)), value$latent_note))
  if (run$entry == "maximise")
  {
    best = app_best_start(value)
    held = isTRUE(value$method %in% c("saem", "pgd"))
    starts = length(value$optimum)
    return(c(
      if (is.na(value$objective[best])) "The objective (the marginal likelihood) is not computed by this method."
      else paste0(if (held) "Estimate of the objective, at the average: " else "Objective at the optimum (the log of the factors the moves use): ", number(value$objective[best])),
      if (starts > 1) paste(sum(value$objective >= value$objective[best] - 1e-3, na.rm = TRUE), "of", starts, "starts reached it, to within 0.001 of the objective."),
      if (length(value$gradient_norm) == starts) paste0("Size of the gradient there: ", number(value$gradient_norm[best], 2), "."),
      if (best != 1 && is.null(value$standard_errors)) "No standard errors are given: the Hessian is at the first start's optimum, which is not the best one."))
  }
  if (run$entry == "KF")
    return(paste("Log marginal likelihood:", number(value)))
  variance = attr(value, "relative_variance")
  c(paste0("Estimate of the log marginal likelihood: ", number(value),
           # (the variance of log Z is near that of Z over Z squared)
           if (run$entry %in% c("IS", "PF") && length(variance) == 1 && is.finite(variance) && variance >= 0)
             paste0(" (standard error about ", number(sqrt(variance), 2), ")")),
    if (run$entry == "IS")
      paste0("Effective sample size: ", round(run$output$ISESS[1]), " of ", max(run$output$Particle), " points",
             if (is.finite(run$output$ParetoK[1])) paste0("; Pareto k of the weights: ", number(run$output$ParetoK[1], 2), " (above 0.7 the estimates cannot be relied on)"), "."),
    if (!is.null(attr(value, "smoothed"))) "The plots and the table are of the filter: the smoothed members are not shown here.")
}

# What the assistant is told of a run other than MCMC
app_describe_results = function(run)
{
  notes = app_run_notes(run)
  kind = app_output_kinds[[run$entry]]
  if (kind %in% c("laplace", "inla", "optimum"))
  {
    tables = app_run_tables(run, 1)
    return(c(notes, unlist(Map(function(title, table) c(paste0(title, ":"), app_describe_table(table)), names(tables), tables), use.names = FALSE)))
  }
  output = run$output
  targets = app_smc_targets(output)
  shorten = function(lines) if (length(lines) > 60) c(utils::head(lines, 30), "...", utils::tail(lines, 30)) else lines
  c(notes,
    if (run$entry %in% c("SMC", "PF"))
      c(paste0("Effective sample size of the weights at each target, of ", max(output$Particle), " particles:"),
        shorten(paste0(names(targets), ": ", round(output$ISESS[!duplicated(output$Target)])))),
    if (is.null(app_missing_for_results(run$entry)) || kind == "gaussians")
      c(if (length(targets) > 1) "Summary at the last target:" else "Summary:", app_describe_table(app_run_tables(run, max(output$Target))[[1]])))
}

# ---- Taking the results away ----

# The R code that loads the results kept in a folder
app_load_code = function(entry, folder)
{
  paste0(if (entry == "Laplace") "draws" else "output", " = ilike::", app_loaders[[app_output_kinds[[entry]]]], "(", deparse(folder), ")")
}

# A folder name that is free: results, results_2, ...
app_free_name = function(place)
{
  names = c("results", paste0("results_", 2:1000))
  names[!file.exists(file.path(place, names))][1]
}

# Copies a run's folder to one called name beside the model, and gives its path.
# Nothing that exists is replaced, and a copy that fails is taken away.
app_keep_results = function(folder, place, name)
{
  name = trimws(if (is.null(name)) "" else name)
  if (!nzchar(name))
    stop("Give a name for the folder of the results.", call. = FALSE)
  if (basename(name) != name || name %in% c(".", ".."))
    stop("Give a folder name only: the results are put beside the model.", call. = FALSE)
  kept = file.path(place, name)
  if (file.exists(kept))
    stop("There is already something called ", name, " in the model's folder: give another name for the results.", call. = FALSE)
  if (!suppressWarnings(dir.create(kept)))
    stop("The folder ", kept, " could not be made.", call. = FALSE)
  copied = file.copy(list.files(folder, all.files = TRUE, no.. = TRUE, full.names = TRUE), kept, recursive = TRUE, copy.date = TRUE)
  size = function(path) sum(file.size(list.files(path, all.files = TRUE, recursive = TRUE, full.names = TRUE)))
  if (!all(copied) || !identical(size(folder), size(kept)))
  {
    unlink(kept, recursive = TRUE)
    stop("The results could not be copied to ", kept, " (is the disk full?). They are still here until the next run.", call. = FALSE)
  }
  kept
}

# What the .rds file holds
app_whole_result = function(run) list(algorithm = run$entry, code = run$code, value = run$value, output = run$output)
