# ilike_app() (R/app.R). The server is run by shiny::testServer(), without a
# browser; the checks and runs are real, in the app's worker processes.

skip_without_app = function(...)
{
  for (package in c("shiny", "bslib", "callr", ...))
    skip_if_not_installed(package)
}

# A folder with a copy of an example, deleted when the test ends
app_folder = function(example = "lang_gaussian_posterior.ilike", envir = parent.frame())
{
  folder = tempfile("app_test")
  dir.create(folder)
  withr::defer(unlink(folder, recursive = TRUE), envir = envir)
  file.copy(system.file("extdata", example, package = "ilike"), file.path(folder, "model.ilike"))
  normalizePath(folder, "/")
}

app_inputs = list(entry = "MCMC", algorithm = "mcmc", chains = 2, burn_in = 0, thin = 1, particles = 500, seed = 1, parallel = FALSE,
                  threads = 2, store = "", results_name = "", other = "")

# (testServer() needs the test code given to it directly, so no helper wraps it;
# it sees the server's variables first, folder among them)

wait_for_worker = function(session, state, seconds = 180)
{
  end = Sys.time() + seconds
  while (!is.null(shiny::isolate(state$job)) && Sys.time() < end)
  {
    Sys.sleep(0.1)
    session$elapse(300)
  }
  expect_null(shiny::isolate(state$job))
}

test_that("the inputs that the app shows for each function, from the core's description of it", {
  results = c("results_name", "results_path")
  shown = list(MCMC = c("algorithm", "number_of_chains", "burn_in", "thin", "store", "seed", "parallel", results, "progress"),
               SMC = c("algorithm", "number_of_particles", "store", "seed", "parallel", results, "progress"),
               IS = c("algorithm", "number_of_importance_points", "store", "seed", "parallel", results, "progress"),
               PF = c("algorithm", "number_of_particles", "seed", "parallel", results, "progress"), KF = c("algorithm", results),
               EnKF = c("algorithm", "number_of_ensemble_members", "seed", "parallel", results), IENKI = c("algorithm", "number_of_ensemble_members", "seed", "parallel", results),
               Laplace = c("algorithm", "initial_values", "draws", "correct", "seed", "parallel", results), INLA = c("algorithm", "initial_values", "seed"),
               maximise = c("algorithm", "initial_values", "number_of_chains", "seed", results, "progress"))
  expect_identical(ilike:::app_entries, names(shown))
  for (entry in names(shown))
    expect_setequal(ilike:::app_shown(entry), shown[[entry]])
  # (maximise passes two on to MCMC; SMC all but the first few to one of its samplers)
  expect_true(all(ilike:::app_inputs_passed_on$maximise %in% names(formals(ilike::MCMC))))
  expect_true(all(shown$SMC %in% names(formals(ilike::SMC_marginal))))
  expect_identical(vapply(names(shown), ilike:::app_output_kind, ""), c(MCMC = "chains", SMC = "particles", IS = "particles", PF = "particles", KF = "gaussians", EnKF = "ensemble",
                                                                       IENKI = "ensemble", Laplace = "laplace", INLA = "inla", maximise = "optimum"))
  expect_identical(names(ilike:::app_entry_labels())[1:3], c("MCMC", "SMC sampler", "Importance sampling"))
})

test_that("the algorithm sections and what runs them are read from the text", {
  text = c("// algorithm hidden { }", "/* algorithm hidden_too {", "} */", "model { x ~ norm(0, 1) }",
           "algorithm one {", "  move m = metropolis(norm_rw(x, 1))", "  termination = iterations(10) // sequence = none here", "}",
           "algorithm two { sequence = annealing(power, [0, 1]) }", "cpp { double sequence = 1.0; }")
  expect_equal(ilike:::app_algorithm_sections(text), data.frame(name = c("one", "two"), entry = c("MCMC", "SMC"), count = NA_real_))
  expect_equal(nrow(ilike:::app_algorithm_sections("model { x ~ norm(0, 1) }")), 0)
  # a section with no name, and the number of particles it sets
  expect_equal(ilike:::app_algorithm_sections("algorithm {\n  importance_points = 50\n}"), data.frame(name = "main", entry = "IS", count = 50))
})

test_that("a run's arguments and code follow the inputs", {
  arguments = ilike:::app_run_arguments(app_inputs)
  expect_identical(arguments, list(algorithm = "mcmc", number_of_chains = 2, seed = 1))
  changed = utils::modifyList(app_inputs, list(burn_in = 10, thin = 2, store = " mu, tau ", parallel = TRUE, seed = NA, other = "constants = list(n = 5), grain_size = 2"))
  arguments = ilike:::app_run_arguments(changed)
  expect_identical(arguments[c("burn_in", "thin", "store", "parallel")], list(burn_in = 10, thin = 2, store = c("mu", "tau"), parallel = TRUE))
  expect_null(arguments$seed)
  expect_equal(arguments$constants, quote(list(n = 5)))
  code = ilike:::app_run_code("MCMC", "model.ilike", arguments, threads = 3)
  expect_no_error(parse(text = code))
  expect_match(code[1], "numThreads = 3", fixed = TRUE)
  expect_match(paste(code, collapse = " "), "grain_size = 2", fixed = TRUE)
  smc = ilike:::app_run_arguments(utils::modifyList(app_inputs, list(entry = "SMC", algorithm = "smc")))
  expect_identical(smc, list(algorithm = "smc", number_of_particles = 500, seed = 1))

  wrong = function(...) ilike:::app_run_arguments(utils::modifyList(app_inputs, list(...)))
  expect_error(wrong(chains = 0), "number of chains must be a whole number")
  expect_error(wrong(chains = 1.5), "number of chains must be a whole number")
  expect_error(wrong(other = "seed = 2"), "Set seed with the inputs above")
  expect_error(wrong(other = "3"), "each needs a name")
  expect_error(wrong(other = "a = "), "has no value")
  expect_error(wrong(other = "a = = 1"), "not R code")
  expect_error(wrong(other = "a = 1, a = 2"), "twice")
  expect_error(wrong(other = "a = 1); (b = 2"), "form name = value")
})

test_that("the function a section is for is guessed from the file", {
  entries = function(example)
  {
    text = readLines(system.file("extdata", paste0(example, ".ilike"), package = "ilike"))
    found = ilike:::app_algorithm_sections(text)
    if (nrow(found) == 0) attr(found, "alone") else stats::setNames(found$entry, found$name)
  }
  expect_equal(entries("lang_ssm_apf")[c("kalman", "bootstrap", "controlled")], c(kalman = "KF", bootstrap = "PF", controlled = "PF"))
  expect_equal(entries("lang_ssm_one_line"), "KF")
  expect_equal(entries("lang_ssm_nonlinear"), "PF")
  expect_equal(entries("lang_algorithmic_enkf")[["mcmc"]], "MCMC") # (the filter is inside the model)
  expect_equal(entries("lang_mis")[c("single", "annealed")], c(single = "IS", annealed = "SMC"))
  expect_equal(entries("lang_optimisation")[c("mode", "anneal", "ce", "lap")], c(mode = "maximise", anneal = "maximise", ce = "maximise", lap = "Laplace"))
  expect_equal(unname(entries("lang_pgd_ratio")), rep("maximise", 4))
  expect_equal(entries("lang_inla")[["mcmc"]], "MCMC")
  expect_equal(ilike:::likely_entry_point("ensemble_members = 10", "time = ssm(i, 0, 4, t, 0, dt, 1, 1)"), "EnKF")
  expect_equal(ilike:::likely_entry_point("ensemble_members = 10\n sequence = annealing(power, [0, 1])", ""), "IENKI")
  expect_equal(ilike:::likely_entry_point("design = grid", ""), "INLA")
  text = readLines(system.file("extdata", "lang_ssm_apf.ilike", package = "ilike"))
  expect_equal(ilike:::app_algorithm_sections(text)$count[1:2], c(NA, 100))
})

test_that("each function is given only its own arguments", {
  arguments = function(...) ilike:::app_run_arguments(utils::modifyList(app_inputs, list(burn_in = 5, store = "x", parallel = TRUE, initial = "mu = 0, s = 1", draws = 50, correct = TRUE, ...)))
  expect_identical(arguments(entry = "KF", algorithm = ""), list())
  expect_identical(arguments(entry = "PF", algorithm = "a"), list(algorithm = "a", number_of_particles = 500, seed = 1, parallel = TRUE))
  expect_identical(arguments(entry = "IS", algorithm = "", particles = NA), list(store = "x", seed = 1, parallel = TRUE))
  expect_identical(arguments(entry = "EnKF", algorithm = "")$number_of_ensemble_members, 500)
  laplace = arguments(entry = "Laplace", algorithm = "")
  expect_equal(laplace, list(initial_values = quote(list(mu = 0, s = 1)), draws = 50, correct = TRUE, seed = 1, parallel = TRUE))
  expect_error(ilike:::app_run_arguments(utils::modifyList(app_inputs, list(entry = "INLA", initial = "3"))), "The starting values: each needs a name", fixed = TRUE)
  # maximise has a line for each start, or a number of them
  starts = function(...) ilike:::app_run_arguments(utils::modifyList(app_inputs, list(entry = "maximise", algorithm = "", ...)))
  expect_equal(starts(initial = "mu = 0, s = 1\n\nmu = 2, s = 3")$initial_values, quote(list(list(mu = 0, s = 1), list(mu = 2, s = 3))))
  expect_identical(starts(starts = 3), list(number_of_chains = 3, seed = 1))
  expect_error(starts(starts = 3, initial = "mu = 0"), "Give either", fixed = TRUE)
  for (entry in ilike:::app_entries)
    expect_no_error(parse(text = ilike:::app_run_code(entry, "model.ilike", arguments(entry = entry), threads = 2)))
  expect_length(ilike:::app_run_code("INLA", "model.ilike", list()), 1)
  expect_no_match(ilike:::app_run_code("Laplace", "model.ilike", list(draws = 0)), "load_", fixed = TRUE)
})

test_that("progress and messages are told apart in a run's log", {
  log = tempfile()
  on.exit(unlink(log))
  bar = strrep("\u25A0", 6)
  connection = file(log, "wb")
  writeLines(enc2utf8(c("No proposal: 50% default", paste("MCMC", bar, "             16% |  ETA: 16s"), "",
                        paste("SMC", bar, "         33% | target 3, power = 0.5, ESS 900 ETA: 12s"), "a message")), connection, useBytes = TRUE)
  close(connection)
  expect_equal(ilike:::app_progress(log), list(percent = 33, text = "target 3, power = 0.5, ESS 900 ETA: 12s"))
  expect_equal(ilike:::app_log_messages(log), c("No proposal: 50% default", "a message"))
  expect_null(ilike:::app_progress(tempfile()))
})

test_that("the effective sample size of an autoregression is near its known value, for one chain and for several", {
  skip_if_not_installed("ggmcmc")
  # x[t] = 0.8 x[t - 1] + e: draws/ESS = (1 + 0.8)/(1 - 0.8) = 9
  set.seed(1)
  n = 20000
  chain = function() as.numeric(stats::arima.sim(list(ar = 0.8), n))
  output_of = function(chains)
  {
    output = data.frame(ExternalIndex = 1, Time = 0, Iteration = rep(seq_len(n), chains), Chain = rep(seq_len(chains), each = n),
                        value = unlist(lapply(seq_len(chains), function(i) chain())), Parameter = factor("x_1"))
    structure(output, nChains = chains, nParameters = 1, nIterations = n, nBurnin = 0, nThin = 1, description = "x")
  }
  expect_equal(ilike:::app_effective_size(output_of(1)), n/9, tolerance = 0.2)
  expect_equal(ilike:::app_effective_size(output_of(3)), 3*n/9, tolerance = 0.2)
})

test_that("ilike_app() refuses what it cannot open, and is reached from this machine only", {
  skip_without_app()
  expect_error(ilike::ilike_app("no_such_file.ilike"), "existing .ilike file", fixed = TRUE)
  expect_error(ilike::ilike_app(directory = "no_such_folder"), "there is no folder", fixed = TRUE)
  app = ilike::ilike_app(file.path(app_folder(), "model.ilike"))
  expect_s3_class(app, "shiny.appobj")
  expect_identical(app$options$host, "127.0.0.1")
  # with a plain text box when shinyAce is not installed
  expect_match(as.character(ilike:::app_ui("a model", tempdir(), FALSE)), "<textarea id=\"editor\"", fixed = TRUE)
})

test_that("files are opened, changed and saved, and nothing is replaced without asking", {
  skip_without_app()
  work = app_folder()
  file = file.path(work, "model.ilike")
  before = readLines(file)
  writeLines("other", file.path(work, "other.ilike"))
  shiny::testServer(ilike:::app_server(file, work, FALSE),
  {
    expect_false(changed())
    session$setInputs(editor = "new text", save_name = "other.ilike")
    expect_true(changed())
    # another file: asked first
    session$setInputs(save = 1)
    expect_identical(readLines(file.path(work, "other.ilike")), "other")
    # a name that leaves the folder is refused
    session$setInputs(save_name = "../model.ilike", save = 2)
    expect_identical(readLines(file), before)
    # the open file is written back
    session$setInputs(save_name = "model", save = 3)
    expect_identical(readLines(file), "new text")
    expect_false(changed())
    # changed by another program: asked first
    writeLines("from elsewhere", file)
    Sys.setFileTime(file, Sys.time() + 10)
    session$setInputs(editor = "newer text", save = 4)
    expect_identical(readLines(file), "from elsewhere")
    session$setInputs(save_anyway = 1)
    expect_identical(readLines(file), "newer text")
    # opening over unsaved text: asked first
    session$setInputs(editor = "unsaved", open_file = "", open_example = "lang_model_schools.ilike", open = 1)
    expect_identical(state$file, file)
    session$setInputs(open_anyway = 1)
    expect_null(state$file)
    expect_match(state$saved, "eight schools", fixed = TRUE)
  })
})

test_that("a check reports an error by the file's name, and leaves no file behind", {
  skip_without_app_workers()
  skip_without_app()
  work = app_folder()
  before = list.files(work, all.files = TRUE)
  # (the folder as the check starts: on a slow machine it can have ended, and its
  # copy of the model be deleted, before setInputs() returns)
  start = ilike:::app_start_worker
  during = NULL
  testthat::local_mocked_bindings(app_start_worker = function(...) { during <<- list.files(work, all.files = TRUE); start(...) },
                                  .package = "ilike")
  shiny::testServer(ilike:::app_server(file.path(work, "model.ilike"), work, FALSE),
  {
    session$setInputs(editor = "model { x ~ nosuchdistribution(0, 1) }", check = 1)
    expect_equal(length(during), length(before) + 1)
    wait_for_worker(session, state)
    expect_false(state$check$ok)
    expect_match(state$check$message, "nosuchdistribution", fixed = TRUE)
    expect_no_match(state$check$message, "ilike_app_", fixed = TRUE)
    # an error in the C++: the compiler's own message is shown
    session$setInputs(editor = sub("return dnorm(params", "return nosuchfunction(params", state$saved, fixed = TRUE), check = 2)
    wait_for_worker(session, state)
    expect_false(state$check$ok)
    expect_match(state$check$message, "nosuchfunction", fixed = TRUE)
  })
  expect_identical(list.files(work, all.files = TRUE), before)
})

test_that("MCMC and SMC run in the worker with the results of the same calls here", {
  skip_without_app_workers()
  skip_without_app("ggmcmc", "ggsmc")
  skip_if(utils::packageVersion("ggsmc") < "0.3.0")
  work = app_folder()
  file = file.path(work, "model.ilike")
  shiny::testServer(ilike:::app_server(file, work, FALSE),
  {
    do.call(session$setInputs, c(app_inputs, list(editor = state$saved)))
    session$setInputs(results_name = "kept", run = 1)
    wait_for_worker(session, state)
    expect_true(state$run$ok)
    ilike::MCMC(file, algorithm = "mcmc", number_of_chains = 2, seed = 1, results_name = "here", results_path = work)
    here = ilike::load_mcmc_output(file.path(work, "here"), ggmcmc = TRUE)
    expect_identical(state$run$output$value, here$value)
    expect_true(dir.exists(file.path(work, "kept")))
    table = ilike:::app_mcmc_table(state$run$output, state$run$chains)
    expect_equal(table$Mean, mean(here$value))
    expect_equal(table[["Q97.5"]], unname(stats::quantile(here$value, 0.975, type = 1)))
    expect_lt(table$Rhat, 1.05)
    expect_true(table$ESS > 500 && table$ESS < 20000)
    for (kind in ilike:::app_mcmc_plots)
    {
      session$setInputs(plot_kind = kind, plot_parameters = "theta_1")
      expect_no_error(suppressWarnings(ggplot2::ggplot_build(current_plot())))
    }
    # kept, with the code that loads it
    expect_equal(state$kept_folder, file.path(work, "kept"))
    expect_match(output$keeping$html, "load_mcmc_output", fixed = TRUE)
    # the downloads hold the results in full
    sample = utils::read.csv(output$save_sample)
    expect_equal(sample$value, here$value)
    expect_equal(utils::read.csv(output$save_table_1, check.names = FALSE)$Mean, mean(here$value))
    expect_equal(readRDS(output$save_rds)$output, state$run$output)
    # the same name again is refused before anything runs
    session$setInputs(run = 2)
    expect_null(state$job)

    session$setInputs(entry = "SMC", algorithm = "smc", results_name = "", run = 3)
    wait_for_worker(session, state)
    expect_true(state$run$ok)
    z = suppressMessages(ilike::SMC(file, algorithm = "smc", number_of_particles = 500, seed = 1))
    expect_equal(as.numeric(state$run$value), as.numeric(z))
    for (kind in ilike:::app_smc_plots)
    {
      session$setInputs(plot_kind = kind, plot_parameter = "theta", target = "4")
      expect_no_error(suppressWarnings(ggplot2::ggplot_build(current_plot())))
    }
    table = ilike:::app_smc_table(state$run$output, 4)
    last = state$run$output[state$run$output$Target == 4, ]
    expect_equal(table$Mean, sum(exp(last$LogWeight)*last$Value)/sum(exp(last$LogWeight)))
    temporary = state$run$folder
  })
  expect_false(any(startsWith(list.files(work, all.files = TRUE), ".ilike_app_")))
})

test_that("a run can be stopped, a failed run says why, and a crash leaves the app running", {
  skip_without_app_workers()
  skip_without_app()
  work = app_folder()
  long = sub("iterations(10000)", "iterations(2000000000)", readLines(file.path(work, "model.ilike")), fixed = TRUE)
  shiny::testServer(ilike:::app_server(file.path(work, "model.ilike"), work, FALSE),
  {
    do.call(session$setInputs, c(app_inputs, list(editor = paste(long, collapse = "\n"))))
    session$setInputs(run = 1)
    process = state$job$process
    expect_true(process$is_alive())
    session$setInputs(stop = 1)
    process$wait(5000)
    expect_false(process$is_alive())
    expect_null(state$job)
    expect_true(state$stopped)

    session$setInputs(editor = state$saved, algorithm = "nosuchalgorithm", run = 2)
    wait_for_worker(session, state)
    expect_false(state$run$ok)
    expect_match(state$run$message, "nosuchalgorithm", fixed = TRUE)
  })
  expect_identical(setdiff(list.files(work, all.files = TRUE), c(".", "..")), "model.ilike")

  # a worker that dies without an answer
  log = tempfile()
  process = callr::r_bg(function() tools::pskill(Sys.getpid(), 9), stdout = log, stderr = "2>&1")
  process$wait(20000)
  result = ilike:::app_worker_result(process, log)
  expect_false(result$ok)
  expect_match(result$message, "ended unexpectedly", fixed = TRUE)
})

test_that("load_kf_output gives the means and standard deviations of the Kalman recursions", {
  results = withr::local_tempdir()
  z = ilike::KF(system.file("extdata", "lang_ssm_one_line.ilike", package = "ilike"), results_name = "kf", results_path = results)
  output = ilike::load_kf_output(file.path(results, "kf"))
  # x[t] = 0.9 x[t - 1] + N(0, 0.5), y[t] = x[t] + N(0, 1), x[0] ~ N(0, 1)
  y = c(0.5, 1.0, 0.2, -0.3, 0.8)
  expected = matrix(0, 5, 5)
  m = 0; v = 1; log_z = 0
  for (t in 1:5)
  {
    if (t > 1) { m = 0.9*m; v = 0.81*v + 0.5 }
    predicted = c(m, sqrt(v))
    log_z = log_z + stats::dnorm(y[t], m, sqrt(v + 1), log = TRUE)
    gain = v/(v + 1)
    m = m + gain*(y[t] - m); v = (1 - gain)*v
    expected[t, ] = c(log_z, m, sqrt(v), predicted)
  }
  expect_equal(unname(as.matrix(output[, c("NormalisingConstant", "Mean", "SD", "PredictedMean", "PredictedSD")])), expected, tolerance = 1e-8)
  expect_equal(as.numeric(z), log_z, tolerance = 1e-8)
  expect_equal(output$Target, 1:5)
  expect_equal(as.numeric(attr(output, "covariances")[["5"]]), v, tolerance = 1e-8)
  expect_error(ilike::load_kf_output(results), "no Kalman filter output", fixed = TRUE)

  # a state of two elements
  constants = list(p1 = c(0, 0), p2 = diag(2))
  ilike::KF(system.file("extdata", "test_enkf_bivariate.ilike", package = "ilike"), constants = constants, results_name = "two", results_path = results)
  two = ilike::load_kf_output(file.path(results, "two"))
  expect_equal(two$Dimension, rep(1:2, 10))
  expect_equal(two$SD[3:4]^2, unname(diag(attr(two, "covariances")[["2"]])))
})

# Runs an example by the app's server, and gives what the Results tab shows
app_results_of = function(example, inputs, constants = NULL)
{
  work = app_folder(example, envir = parent.frame())
  shown = NULL
  shiny::testServer(ilike:::app_server(file.path(work, "model.ilike"), work, FALSE),
  {
    do.call(session$setInputs, c(utils::modifyList(app_inputs, inputs), list(editor = state$saved)))
    session$setInputs(run = 1)
    wait_for_worker(session, state)
    run = state$run
    expect_true(run$ok, label = run$message)
    if (isTRUE(run$ok))
    {
      target = if (!ilike:::app_has_targets(run)) NULL else as.character(max(run$output$Target))
      session$setInputs(target = target)
      kinds = ilike:::app_plots(run)
      for (kind in kinds)
      {
        session$setInputs(plot_kind = kind, plot_parameter = ilike:::app_plot_parameters(run)[1])
        expect_no_error(suppressWarnings(ggplot2::ggplot_build(current_plot())))
      }
      shown <<- list(run = run, kinds = unname(kinds), page = as.character(output$results$html), keeping = as.character(output$keeping$html),
                     whole = readRDS(output$save_rds), second = if (run$entry == "INLA") utils::read.csv(output$save_table_2), tables = as.character(output$tables$html),
                     described = ilike:::app_describe_run(run))
    }
  })
  shown
}

test_that("the filters run in the app and show the filtering distributions", {
  skip_without_app_workers()
  skip_without_app("ggsmc")
  skip_if(utils::packageVersion("ggsmc") < "0.3.0")
  example = "lang_ssm_apf.ilike"
  kf = app_results_of(example, list(entry = "KF", algorithm = "kalman"))
  pf = app_results_of(example, list(entry = "PF", algorithm = "bootstrap", particles = 5000))
  enkf = app_results_of(example, list(entry = "EnKF", algorithm = "kalman", particles = 5000))
  exact = kf$run$output
  expect_match(kf$page, "Log marginal likelihood:", fixed = TRUE)
  expect_match(kf$tables, "PredictedMean", fixed = TRUE)
  expect_equal(kf$kinds, "filter")
  expect_true("ess" %in% pf$kinds)
  expect_false("ess" %in% enkf$kinds)
  # the plots of the three show the same thing, up to Monte Carlo error
  band = function(shown, columns)
  {
    data = suppressWarnings(ggplot2::ggplot_build(ilike:::app_run_plot(shown$run, "filter", "x", 5)))$data
    c(data[[1]]$ymin, data[[1]]$ymax, data[[2]]$y)
  }
  truth = band(kf)
  expect_equal(truth, c(exact$Mean - 1.6448536*exact$SD, exact$Mean + 1.6448536*exact$SD, exact$Mean), tolerance = 1e-6)
  expect_lt(max(abs(band(pf) - truth)), 0.1)
  expect_lt(max(abs(band(enkf) - truth)), 0.1)
  expect_equal(as.numeric(pf$run$value), as.numeric(kf$run$value), tolerance = 0.02)
  expect_match(pf$described, "Effective sample size of the weights at each target, of 5000 particles", fixed = TRUE)
  expect_match(kf$described, "Summary at the last target", fixed = TRUE)
})

test_that("importance sampling, Laplace and INLA run in the app", {
  skip_without_app_workers()
  skip_without_app("ggsmc")
  skip_if(utils::packageVersion("ggsmc") < "0.3.0")
  is = app_results_of("lang_mis.ilike", list(entry = "IS", algorithm = "balance", particles = 2000))
  expect_equal(is$kinds, c("density", "histogram"))
  expect_match(is$page, "Effective sample size: ", fixed = TRUE)
  expect_match(is$page, "standard error about", fixed = TRUE)
  expect_match(is$tables, "theta", fixed = TRUE)

  laplace = app_results_of("lang_optimisation.ilike", list(entry = "Laplace", algorithm = "lap", initial = "theta = 0, s = 1", correct = TRUE))
  expect_match(laplace$tables, "Its draws, weighted", fixed = TRUE)
  table = ilike:::app_laplace_table(laplace$run$value)
  expect_equal(table$Parameter, c("theta", "s"))
  expect_equal(table$SD, sqrt(diag(laplace$run$value$covariance)))
  expect_match(laplace$described, "Laplace approximation of the log marginal likelihood", fixed = TRUE)
  # no draws: the approximation alone
  none = app_results_of("lang_optimisation.ilike", list(entry = "Laplace", algorithm = "lap", initial = "theta = 0, s = 1", draws = 0))
  expect_null(none$run$output)
  expect_match(none$tables, "The approximation", fixed = TRUE)

  inla = app_results_of("lang_inla.ilike", list(entry = "INLA", algorithm = "mcmc", initial = "s = 0.2, mu = 0", other = 'theta_derivatives = "differences"'))
  expect_equal(inla$kinds, "latent")
  expect_match(inla$tables, "Hyperparameters", fixed = TRUE)
  expect_match(inla$tables, "x[30]", fixed = TRUE)
  expect_match(inla$keeping, "no results folder to keep", fixed = TRUE)
  expect_no_match(inla$keeping, "save_sample", fixed = TRUE)
  expect_equal(inla$whole$value$log_evidence, inla$run$value$log_evidence)
  expect_equal(nrow(inla$second), 30)
})

test_that("ensemble Kalman inversion runs in the app", {
  skip_without_app_workers()
  skip_without_app("ggsmc")
  skip_if(utils::packageVersion("ggsmc") < "0.3.0")
  work = withr::local_tempdir()
  writeLines(c("data { y = [1.2] }", "model {", "  theta ~ norm(0, 1)", "  factor f = linear_gaussian(y, theta, 1, 1)", "}",
               "algorithm eki {", "  ensemble_members = 4000", "}"), file.path(work, "model.ilike"))
  shiny::testServer(ilike:::app_server(file.path(work, "model.ilike"), work, FALSE),
  {
    expect_equal(sections()$entry, "IENKI")
    do.call(session$setInputs, c(utils::modifyList(app_inputs, list(entry = "IENKI", algorithm = "eki", particles = NA)), list(editor = state$saved)))
    session$setInputs(run = 1)
    wait_for_worker(session, state)
    expect_true(state$run$ok, label = state$run$message)
    # the posterior is N(0.6, 0.5)
    table = ilike:::app_run_tables(state$run, max(state$run$output$Target))[[1]]
    expect_equal(table$Mean, 0.6, tolerance = 0.1)
    expect_equal(table$SD, sqrt(0.5), tolerance = 0.1)
    expect_equal(max(state$run$output$Particle), 4000)
  })
})

test_that("results are kept after a run, and not deleted without asking", {
  skip_without_app_workers()
  skip_without_app("ggmcmc", "ggsmc")
  skip_if(utils::packageVersion("ggsmc") < "0.3.0")
  work = app_folder()
  file = file.path(work, "model.ilike")
  shiny::testServer(ilike:::app_server(file, work, FALSE),
  {
    do.call(session$setInputs, c(utils::modifyList(app_inputs, list(entry = "SMC", algorithm = "smc")), list(editor = state$saved)))
    session$setInputs(run = 1)
    wait_for_worker(session, state)
    session$setInputs(target = "4")
    first = state$run
    expect_null(state$kept_folder)
    expect_match(output$keeping$html, "Not kept", fixed = TRUE)
    expect_match(output$kept_line$html, "href=\"#keep_results\"", fixed = TRUE)
    expect_match(output$results$html, "id=\"keep_results\"", fixed = TRUE)

    # a new run asks first
    session$setInputs(run = 2)
    expect_null(state$job)
    expect_true(dir.exists(first$folder))

    # names that are taken, or lead elsewhere, are refused
    for (name in c("model.ilike", "../elsewhere", "", ".."))
      session$setInputs(keep_name = name, keep = stats::runif(1))
    expect_null(state$kept_folder)
    session$setInputs(keep_name = "after", keep = 2)
    expect_equal(state$kept_folder, file.path(work, "after"))
    expect_identical(ilike::load_smc_output(file.path(work, "after"))$Value, first$output$Value)
    expect_match(output$keeping$html, "load_smc_output", fixed = TRUE)
    # what was plotted is still there
    expect_identical(state$run, first)
    expect_equal(utils::read.csv(output$save_table_1)$Mean, ilike:::app_smc_table(first$output, 4)$Mean)

    # kept, so a new run does not ask; the kept folder stays
    session$setInputs(run = 3)
    expect_equal(state$job$kind, "run")
    wait_for_worker(session, state)
    expect_true(dir.exists(file.path(work, "after")))

    # the whole result downloaded: no asking either
    session$setInputs(run = 4)
    expect_null(state$job)
    whole = readRDS(output$save_rds)
    expect_equal(as.numeric(whole$value), as.numeric(state$run$value))
    expect_equal(whole$output, state$run$output)
    session$setInputs(run = 5)
    expect_equal(state$job$kind, "run")
    wait_for_worker(session, state)

    # the user can say not to ask, and can delete them
    session$setInputs(run_anyway = 1)
    expect_equal(state$job$kind, "run")
    wait_for_worker(session, state)
    session$setInputs(no_asking = TRUE, run = 6)
    expect_equal(state$job$kind, "run")
    session$setInputs(stop = 1)
  })
  expect_setequal(list.files(work), c("after", "model.ilike"))
})

test_that("a free name is offered for the results, and a folder is copied whole", {
  place = withr::local_tempdir()
  expect_equal(ilike:::app_free_name(place), "results")
  dir.create(file.path(place, "results"))
  expect_equal(ilike:::app_free_name(place), "results_2")
  from = file.path(withr::local_tempdir(), "run1")
  dir.create(file.path(from, "ilike_smc", "iteration1"), recursive = TRUE)
  writeLines("a", file.path(from, "ilike_smc", "output.h5"))
  writeLines("b", file.path(from, "ilike_smc", "iteration1", "factor1_exact.h5"))
  kept = ilike:::app_keep_results(from, place, "copy")
  expect_setequal(list.files(kept, recursive = TRUE), list.files(from, recursive = TRUE))
  expect_error(ilike:::app_keep_results(from, place, "copy"), "already something called copy", fixed = TRUE)
})

test_that("maximise runs in the app: optimisers, a global search and pgd", {
  skip_without_app_workers()
  skip_without_app("ggsmc")
  skip_if(utils::packageVersion("ggsmc") < "0.3.0")
  example = "lang_optimisation.ilike"
  climb = app_results_of(example, list(entry = "maximise", algorithm = "exact", initial = "theta = 0, s = 1\ntheta = 3, s = 2"))
  here = ilike::maximise(system.file("extdata", example, package = "ilike"), algorithm = "exact", initial_values = list(list(theta = 0, s = 1), list(theta = 3, s = 2)), seed = 1)
  expect_equal(climb$run$value$optimum, here$optimum)
  expect_equal(climb$kinds, "path")
  tables = ilike:::app_run_tables(climb$run, NA)
  best = tables[["The best optimum"]]
  expect_equal(best$Optimum, unname(unlist(here$optimum[[1]])), tolerance = 1e-6)
  # the standard errors, against the Hessian by differences of the log posterior written here
  y = c(1.2, 0.4, 2.1, 1.7, 0.9, 1.4, 0.2, 1.1)
  target = function(x) stats::dnorm(x[1], 0, 10, log = TRUE) + stats::dgamma(x[2], 2, 1, log = TRUE) + sum(stats::dnorm(y, x[1], x[2], log = TRUE))
  expect_equal(best$SE, sqrt(diag(solve(-stats::optimHess(best$Optimum, target)))), tolerance = 1e-3)
  expect_equal(nrow(tables[["Each start"]]), 2)
  expect_match(climb$page, "2 of 2 starts reached it", fixed = TRUE)
  expect_match(climb$keeping, "Path (CSV)", fixed = TRUE)
  expect_match(climb$described, "The best optimum:", fixed = TRUE)
  path = ilike:::app_optimiser_path(climb$run$output)
  expect_equal(path$Value[path$Label == "s" & path$Start == 2], climb$run$output$Value[climb$run$output$ParameterName == "s" & climb$run$output$Chain == 2])

  search = app_results_of(example, list(entry = "maximise", algorithm = "anneal"))
  expect_equal(search$kinds, c("density", "histogram"))
  expect_equal(ilike:::app_run_tables(search$run, NA)[[1]]$Optimum, best$Optimum, tolerance = 0.05)
  expect_match(search$tables, "BestSeen", fixed = TRUE)

  em = app_results_of("lang_pgd_ratio.ilike", list(entry = "maximise", algorithm = "continuation", initial = "theta = 1"))
  expect_equal(em$kinds, "path")
  table = ilike:::app_run_tables(em$run, NA)[["The optimum"]]
  expect_equal(table$SE, unname(em$run$value$standard_errors))
  expect_equal(table$Average, em$run$value$average[[1]]$theta)
  expect_true("log_evidence" %in% ilike:::app_plot_parameters(em$run))
})

test_that("the standard errors follow the elements they belong to", {
  # the Hessian is in the order of variables, not of the point; the second start is the best
  value = list(optimum = list(list(a = c(1, 2), b = 3), list(a = c(4, 5), b = 6)), objective = c(0, 0), iterations = c(3, 4),
               variables = c("b", "a"), hessian = -diag(c(1, 1/4, 1/9)))
  expect_equal(ilike:::app_optimum_tables(value)[[1]]$Parameter, c("a[1]", "a[2]", "b"))
  expect_equal(ilike:::app_optimum_tables(value)[[1]]$SE, c(2, 3, 1))
  shown = ilike:::app_format_table(ilike:::app_optimum_tables(value)[["Each start"]])
  expect_equal(trimws(shown$Start), c("1", "2"))
  expect_equal(trimws(shown$Iterations), c("3", "4"))
  value$objective = c(0, 1)
  table = ilike:::app_optimum_tables(value)[[1]]
  expect_equal(table$Optimum, c(4, 5, 6))
  expect_null(table$SE)
  expect_match(ilike:::app_run_notes(list(entry = "maximise", value = value)), "not the best one", fixed = TRUE, all = FALSE)
})

test_that("the summary of MCMC is the same with ggilike and without it", {
  set.seed(1)
  output = data.frame(Chain = rep(1:2, each = 50), Iteration = rep(1:50, 2), Parameter = factor(rep(c("b_1", "a_2"), each = 100), levels = c("b_1", "a_2")),
                      value = stats::rnorm(200))
  own = ilike:::app_mcmc_summary(output, use_ggilike = FALSE)
  expect_equal(own$Parameter, c("b_1", "a_2"))
  expect_equal(own$Mean[2], mean(output$value[101:200]))
  # missing values are left out
  gaps = output
  gaps$value[1:3] = NA
  expect_equal(ilike:::app_mcmc_summary(gaps)$Mean[1], mean(output$value[4:100]))
  skip_if_not_installed("ggilike")
  expect_equal(ilike:::app_mcmc_summary(output, use_ggilike = TRUE), own)
})
