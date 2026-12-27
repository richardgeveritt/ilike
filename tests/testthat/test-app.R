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

test_that("every argument the app shows is an argument of its function", {
  shown = ilike:::app_shown_arguments
  expect_true(all(shown$MCMC %in% names(formals(ilike::MCMC))))
  # (SMC passes these on through ...; parallel is the invariant sampler's)
  expect_true(all(shown$SMC %in% names(formals(ilike::SMC_with_MCMC))))
  expect_true(all(setdiff(shown$SMC, "parallel") %in% names(formals(ilike::SMC_marginal))))
})

test_that("the algorithm sections and what runs them are read from the text", {
  text = c("// algorithm hidden { }", "/* algorithm hidden_too {", "} */", "model { x ~ norm(0, 1) }",
           "algorithm one {", "  move m = metropolis(norm_rw(x, 1))", "  termination = iterations(10) // sequence = none here", "}",
           "algorithm two { sequence = annealing(power, [0, 1]) }", "cpp { double sequence = 1.0; }")
  expect_equal(ilike:::app_algorithm_sections(text), data.frame(name = c("one", "two"), entry = c("MCMC", "SMC")))
  expect_equal(nrow(ilike:::app_algorithm_sections("model { x ~ norm(0, 1) }")), 0)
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
  expect_error(wrong(other = "3"), "needs a name")
  expect_error(wrong(other = "a = "), "has no value")
  expect_error(wrong(other = "a = = 1"), "not R code")
  expect_error(wrong(other = "a = 1, a = 2"), "twice")
  expect_error(wrong(other = "a = 1); (b = 2"), "form name = value")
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
  shiny::testServer(ilike:::app_server(file.path(work, "model.ilike"), work, FALSE),
  {
    session$setInputs(editor = "model { x ~ nosuchdistribution(0, 1) }", check = 1)
    expect_equal(length(list.files(work, all.files = TRUE)), length(before) + 1)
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
    expect_equal(table[["Q97.5"]], unname(stats::quantile(here$value, 0.975)))
    expect_lt(table$Rhat, 1.05)
    expect_true(table$ESS > 500 && table$ESS < 20000)
    for (kind in ilike:::app_mcmc_plots)
    {
      session$setInputs(plot_kind = kind, plot_parameters = "theta_1")
      expect_no_error(suppressWarnings(ggplot2::ggplot_build(current_plot())))
    }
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
