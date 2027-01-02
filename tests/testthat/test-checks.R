# The checks stored as data: each folder of checks/ holds a model file with its
# algorithm sections and check.json, which names the runs (function, algorithm
# section, seed) and the values expected of them, with an absolute tolerance
# and where each value comes from. This is R's runner of them; the form is
# described in checks/README.md, for the runners of other languages.

checks_format = 1 # (the newest form this runner reads)

# Numbers as check.json writes them: a list of numbers is a vector, an object
# with rows, columns and by_columns is a matrix, and any other object a named
# list (constants of an imported file are one inside another).
check_input = function(x)
{
  if (!is.list(x))
    return(if (is.numeric(x)) as.numeric(x) else x)
  if (!is.null(x$by_columns))
  {
    numbers = as.numeric(unlist(x$by_columns))
    stopifnot(length(numbers) == x$rows*x$columns)
    return(matrix(numbers, x$rows, x$columns))
  }
  if (!is.null(names(x)))
    return(lapply(x, check_input))
  x = unlist(x)
  if (is.numeric(x)) as.numeric(x) else x
}

# The evaluations (evaluate_...) and the helpers with no model (helper_...).
check_evaluation = function(recipe, run)
{
  constants = if (is.null(run$constants)) list() else check_input(run$constants)
  parameters = check_input(run$parameters)
  factors = as.integer(unlist(run$factors)) # (none: all of them)
  prepared = function() ilike:::prepare_recipe(recipe, run$algorithm, constants)
  switch(run[["function"]],
    evaluate_log = ilike::evaluate_log(recipe, parameters = parameters, constants = constants, algorithm = run$algorithm, seed = run$seed,
                                       index = if (length(factors) > 0) factors else matrix(0, 0, 0)),
    evaluate_gradient = ilike:::evaluate_gradient_log(recipe, parameters, run$variable, factors, constants, run$algorithm, run$seed),
    evaluate_hessian = ilike:::evaluate_hessian_log(recipe, parameters, unlist(run$variables), factors, constants, run$algorithm, run$seed),
    evaluate_gradients_at_points = {
      p = prepared()
      ilike:::do_evaluate_gradients_at_points(p$recipe, p$constants, parameters, check_input(run$points), run$variable, factors, 0, run$seed)
    },
    evaluate_data = ilike:::do_get_data(prepared()$recipe),
    evaluate_terms = {
      p = prepared()
      ilike:::do_evaluate_terms(p$recipe, p$constants, parameters, factors, run$seed)
    },
    evaluate_predictive_score = {
      p = prepared()
      ilike:::do_predictive_score(p$recipe, p$constants, lapply(run$parameters_list, check_input), as.numeric(unlist(run$log_weights)),
                                  factors, run$draws, check_input(run$data), run$seed)
    },
    evaluate_forward_backward = ilike::forward_backward(recipe, parameters, constants = constants, algorithm = run$algorithm),
    evaluate_simulate_forecast = ilike::simulate_forecast(recipe, parameters, run$time, n = run$draws, seed = run$seed),
    evaluate_simulate_unnormalised = ilike:::simulate_unnormalised(recipe, run$variable, parameters, run$draws, seed = run$seed, constants = constants),
    helper_pareto_k_hat = ilike:::do_pareto_k_hat(as.numeric(unlist(run$arguments$log_weights))),
    helper_pareto_smooth_log_weights = ilike:::do_pareto_smooth_log_weights(as.numeric(unlist(run$arguments$log_weights))),
    stop("check.json: unknown function ", run[["function"]]))
}

# The table of an entry that holds its points (or, for the Kalman filter, its means).
main_table = c(MCMC = "output", IS = "output", SMC = "output", SMC_with_MCMC = "output", SMC_marginal = "output", PF = "output", EnKF = "output",
               IENKI = "output", MFDS = "output", Laplace = "output", KF = "filter", unbiased_MCMC = "pairs")

# One table of a results folder. nesting_level and factor pick the points of an algorithm inside the one that ran.
check_table = function(folder, entry, table, nesting_level = 0, factor = 1)
{
  # (MFDS on a hierarchical model writes chains, not an ensemble)
  chains = (entry == "MCMC") || ilike:::is_mfds_groups_folder(folder)
  switch(table,
    output = if (nesting_level > 0) ilike::load_smc_output(folder, nesting_level = nesting_level, factor = factor)
             else if (chains) ilike::load_mcmc_output(folder)
             else if (entry %in% c("EnKF", "IENKI", "MFDS")) ilike::load_enk_output(folder)
             else ilike::load_smc_output(folder),
    filter = ilike::load_kf_output(folder),
    pairs = ilike::load_unbiased_mcmc_output(folder),
    adaptation = ilike::load_mcmc_adaptation(folder)$trace,
    adaptation_final = ilike::load_mcmc_adaptation(folder)$final,
    skeleton = ilike::load_mcmc_skeleton(folder),
    diagnostics = if (chains) ilike::load_mcmc_diagnostics(folder) else ilike::load_smc_diagnostics(folder),
    tuning = ilike::load_smc_tuning(folder),
    inner_particles = ilike::load_smc_inner_particles(folder),
    stop("check.json: unknown table ", table))
}

# One run: its value, a function that reads its tables, and the messages and warnings on the way (a warning the check
# does not name is left to testthat, which reports it).
check_run = function(file, recipe, run, folder)
{
  messages = character(0)
  warnings = character(0)
  entry = run[["function"]]
  value = withCallingHandlers({
    if (is.null(recipe) && !is.null(file)) # (a file that must not compile)
      recipe = ilike::compile(file)
    if (grepl("^(evaluate|helper)_", entry))
      check_evaluation(recipe, run)
    else
    {
      arguments = list(recipe, algorithm = run$algorithm)
      arguments$seed = run$seed # (KF() has none)
      if (!is.null(run$constants))
        arguments$constants = check_input(run$constants)
      if (!is.null(run$initial_values)) # (one start, or a list with one for each chain)
      {
        one = !is.null(names(run$initial_values))
        starts = if (one) check_input(run$initial_values) else lapply(run$initial_values, check_input)
        arguments$initial_values = if (one && !(entry %in% c("Laplace", "INLA"))) list(starts) else starts
      }
      if (entry != "INLA") # (it writes no folder)
        arguments = c(arguments, results_name = basename(folder), results_path = dirname(folder))
      do.call(getExportedValue("ilike", entry), arguments)
    }
  }, message = function(m) {
    messages <<- c(messages, conditionMessage(m))
    invokeRestart("muffleMessage")
  }, warning = function(w) {
    if (!is.null(run$warning) && grepl(run$warning, conditionMessage(w), fixed = TRUE))
    {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  })
  list(value = value, entry = entry, folder = folder, table = function(...) check_table(folder, entry, ...), messages = messages, warnings = warnings)
}

# What a run stored, to compare two runs: the value and the main table, without the column of elapsed seconds.
check_stored = function(result)
{
  if (!(result$entry %in% names(main_table)))
    return(list(value = result$value))
  output = result$table(main_table[[result$entry]])
  if (result$entry != "unbiased_MCMC") # (there, Time counts steps)
    output$Time = NULL
  list(value = result$value, output = output)
}

# The part of a returned list that name picks (a path, when it has several entries); in R a part may be an attribute.
check_part = function(value, name)
{
  for (key in unlist(name))
    value = if (is.list(value) && !is.null(value[[key]])) value[[key]] else attr(value, key)
  if (is.null(value))
    stop("check.json: the value has no part ", paste(unlist(name), collapse = ", "))
  value
}

# The table an expectation names (none: the run's main one), as R's loaders give it.
expected_table = function(result, expected)
{
  table = if (is.null(expected$table)) main_table[[result$entry]] else expected$table
  if (is.null(expected$nesting_level))
    return(result$table(table))
  result$table(table, expected$nesting_level, expected$factor)
}

# The quantities of stored results are the core's (src/results_quantities.h), the same for every language.
check_quantity = function(result, expected)
{
  if (expected$quantity == "log_evidence")
    return(as.numeric(result$value))
  if (expected$quantity == "value")
    return(check_part(result$value, expected$name))
  table = if (is.null(expected$table)) "" else expected$table
  level = if (is.null(expected$nesting_level)) 0 else expected$nesting_level
  factor = if (is.null(expected$factor)) 1 else expected$factor
  if (expected$quantity == "entry")
    return(ilike:::entry_of_table_in_core(result$folder, table, expected$column, expected$where, level, factor))
  if (!(expected$quantity %in% c("mean", "variance")))
    stop("check.json: unknown quantity ", expected$quantity)
  if (is.null(expected$variable)) # (of a returned array, over its first index; element counts the others by columns)
  {
    x = check_part(result$value, expected$name)
    return(ilike:::moments_in_core(matrix(x, dim(x)[1])[, expected$element])[[expected$quantity]])
  }
  ilike:::moments_in_table_in_core(result$folder, table, expected$variable, expected$element, level, factor)[[expected$quantity]]
}

expect_quantity = function(result, expected, label)
{
  label = paste(c(label, expected$quantity, unlist(expected$name), expected$table, expected$column, expected$variable, expected$element), collapse = " ")
  if (expected$quantity == "table")
  {
    x = expected_table(result, expected)
    expect_identical(names(x), unlist(expected$columns), label = paste(label, "columns"))
    # (the core's own table, which other languages are given, has the same shape)
    shape = ilike:::shape_of_table_in_core(result$folder, if (is.null(expected$table)) "" else expected$table,
                                           if (is.null(expected$nesting_level)) 0 else expected$nesting_level, if (is.null(expected$factor)) 1 else expected$factor)
    expect_identical(shape, list(columns = names(x), rows = as.numeric(nrow(x))), label = paste(label, "the core's table"))
    if (!is.null(expected$rows))
      expect_equal(nrow(x), expected$rows, tolerance = 0, label = paste(label, "rows"))
    else
      expect_gt(nrow(x), 0, label = paste(label, "rows"))
    for (name in names(expected$attributes))
      expect_equal(as.numeric(attr(x, name)), as.numeric(unlist(expected$attributes[[name]])), tolerance = 0, label = paste(label, "attribute", name))
    return(invisible())
  }
  found = check_quantity(result, expected)
  value = check_input(expected$value)
  if (is.character(value))
    return(expect_identical(found, value, label = label))
  if (is.matrix(value))
    expect_identical(dim(found), dim(value), label = paste(label, "dimensions"))
  else
    expect_identical(length(found), length(value), label = paste(label, "length"))
  expect_lte(max(abs(as.numeric(found) - as.numeric(value))), expected$tolerance, label = paste("the error of", label))
}

# What a model needs of the language that runs it.
skip_without = function(needs)
{
  for (need in needs)
    switch(need,
      r = NULL,
      python = {
        skip_if_not_installed("reticulate")
        skip_if_not(reticulate::py_available(initialize = TRUE) && reticulate::py_module_available("numpy"), "no Python with numpy")
      },
      julia = {
        skip_if_not_installed("JuliaCall")
        skip_if(Sys.which("julia") == "", "Julia is not on the PATH")
      },
      skip(paste("this runner cannot give", need)))
}

for (folder in list.dirs(test_path("checks"), recursive = FALSE)) local({
  check = jsonlite::fromJSON(file.path(folder, "check.json"), simplifyVector = FALSE)
  test_that(paste0(basename(folder), ": ", check$description), {
    if (isTRUE(check$slow))
      skip_on_cran()
    if (!is.null(check$format) && (check$format > checks_format))
      stop("check.json: format ", check$format, " is newer than this runner (", checks_format, ")")
    skip_without(unlist(check$needs))
    file = if (is.null(check$file)) NULL else file.path(folder, check$file)
    compiled = function() suppressMessages(if ("julia" %in% unlist(check$needs)) ilike::compile(file, julia_bin_dir = dirname(Sys.which("julia")))
                                           else ilike::compile(file))
    refused = any(vapply(check$runs, function(run) !is.null(run$error), TRUE))
    recipe = if (is.null(file)) NULL else if (refused) tryCatch(compiled(), error = function(e) NULL) else compiled()
    stored = list() # (the runs with a name, for identical_to and differs_from)
    results = tempfile("check_")
    dir.create(results)
    on.exit(unlink(results, recursive = TRUE))
    for (k in seq_along(check$runs))
    {
      run = check$runs[[k]]
      output = file.path(results, paste0("run", k))
      if (!is.null(run$error))
      {
        expect_error(check_run(file, recipe, run, output), run$error, fixed = TRUE)
        next
      }
      result = check_run(file, recipe, run, output)
      label = paste0(run[["function"]], "(", run$algorithm, "), run ", k, ":")
      expectations = c(check$expect, run$expect)
      compared = c(run$identical_to, run$differs_from)
      # (a run that expects nothing must be one that others are compared with)
      expect_gt(length(expectations) + length(compared) + length(run$name), 0)
      for (expected in expectations)
        expect_quantity(result, expected, label)
      if (!is.null(run$message))
        expect_true(any(grepl(run$message, result$messages, fixed = TRUE)), label = paste(label, "the message", run$message))
      if (!is.null(run$warning))
        expect_gt(length(result$warnings), 0, label = paste(label, "warnings that say", run$warning))
      if (!is.null(run$name))
        stored[[run$name]] = check_stored(result)
      if (!all(compared %in% names(stored)))
        stop("check.json: no earlier run is called ", paste(setdiff(compared, names(stored)), collapse = ", "))
      if (!is.null(run$identical_to))
        expect_identical(check_stored(result), stored[[run$identical_to]], label = label)
      if (!is.null(run$differs_from))
        expect_false(identical(check_stored(result), stored[[run$differs_from]]), label = paste(label, "the same as", run$differs_from))
    }
  })
})
