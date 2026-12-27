# The checks stored as data: each folder of checks/ holds a model file with its
# algorithm sections and check.json, which names the runs (function, algorithm
# section, seed) and the values expected of them, with an absolute tolerance
# and where each value comes from. This is R's runner of them.
# A run has expect, or error: part of the message of a call that must be
# refused (when compiling or running). An expect at the top is added to every
# run's own. The function evaluate_log takes the run's parameters, and its
# quantity is value.

check_run = function(file, recipe, run)
{
  if (is.null(recipe)) # (a file that must not compile)
    recipe = suppressMessages(ilike::compile(file))
  if (run[["function"]] == "evaluate_log")
    return(list(value = suppressMessages(ilike::evaluate_log(recipe, parameters = lapply(run$parameters, unlist), algorithm = run$algorithm, seed = run$seed))))
  name = tempfile("check_")
  dir.create(name)
  on.exit(unlink(name, recursive = TRUE))
  arguments = list(recipe, results_name = "run", results_path = name, algorithm = run$algorithm, seed = run$seed)
  if (!is.null(run$initial_values))
    arguments$initial_values = list(lapply(run$initial_values, unlist))
  value = suppressMessages(do.call(getExportedValue("ilike", run[["function"]]), arguments))
  chain = run[["function"]] == "MCMC"
  output = if (chain) ilike::load_mcmc_output(file.path(name, "run")) else ilike::load_smc_output(file.path(name, "run"))
  if (!chain)
    output = output[output$Target == max(output$Target), ]
  list(value = value, output = output)
}

check_quantity = function(result, expected)
{
  if (expected$quantity %in% c("log_evidence", "value"))
    return(as.numeric(result$value))
  x = result$output
  x = x[(x$ParameterName == expected$variable) & (x$Dimension == expected$element), ]
  w = if (is.null(x$LogWeight)) rep(1, nrow(x)) else exp(x$LogWeight - max(x$LogWeight))
  mean = sum(w*x$Value)/sum(w)
  switch(expected$quantity,
         mean = mean,
         variance = sum(w*(x$Value - mean)^2)/sum(w),
         stop("check.json: unknown quantity ", expected$quantity))
}

for (folder in list.dirs(test_path("checks"), recursive = FALSE)) local({
  check = jsonlite::fromJSON(file.path(folder, "check.json"), simplifyVector = FALSE)
  test_that(paste0(basename(folder), ": ", check$description), {
    if (isTRUE(check$slow))
      skip_on_cran()
    file = file.path(folder, check$file)
    refused = any(vapply(check$runs, function(run) !is.null(run$error), TRUE))
    recipe = if (refused) tryCatch(suppressMessages(ilike::compile(file)), error = function(e) NULL) else suppressMessages(ilike::compile(file))
    for (run in check$runs)
    {
      if (!is.null(run$error))
      {
        expect_error(check_run(file, recipe, run), run$error, fixed = TRUE)
        next
      }
      result = check_run(file, recipe, run)
      expectations = c(check$expect, run$expect)
      expect_gt(length(expectations), 0)
      for (expected in expectations)
        expect_lte(abs(check_quantity(result, expected) - expected$value), expected$tolerance,
                   label = paste0(run[["function"]], "(", run$algorithm, "): the error of ", expected$quantity, " ", expected$variable))
    }
  })
})
