# The example files that the book's chapter "Choosing an algorithm", the skill and ilike_assistant() send users to
# for NUTS, ABC-SMC and minibatch SGLD (C576): each compiles and each of its sections starts and runs briefly. Their
# statistical behaviour is checked by the tests of the methods (test-nuts.R, test-abc-smc.R, test-thermostat.R).

test_that("lang_nuts.ilike, lang_abc_smc.ilike and lang_sgld.ilike compile and their sections run", {
  skip_on_cran()
  d = tempfile("recommended_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  example = function(f) ilike::compile(system.file("extdata", f, package = "ilike"))
  quiet = function(e) suppressMessages(suppressWarnings(e))

  r = example("lang_nuts.ilike")
  start = list(list(mu = 0, tau = 1, eta = rep(0, 8)))
  for (a in c("nuts", "mala"))
  {
    quiet(ilike::MCMC(r, algorithm = a, results_path = d, results_name = a, seed = 1, initial_values = start,
                      model_parameter_list = list(n_iter = 200, n_warmup = 100)))
    expect_equal(max(ilike::load_mcmc_output(file.path(d, a))$Iteration), 200)
  }

  r = example("lang_abc_smc.ilike")
  expect_true(is.finite(quiet(ilike::SMC_with_MCMC(r, algorithm = "abc_smc", results_path = d, results_name = "abc_smc",
                                                   seed = 1, number_of_particles = 100))))
  quiet(ilike::MCMC(r, algorithm = "mcmc", results_path = d, results_name = "abc_mcmc", seed = 1,
                    initial_values = list(list(theta = 1)), model_parameter_list = list())) # 10,000 cheap iterations

  r = example("lang_sgld.ilike")
  m = quiet(ilike::maximise(r, algorithm = "find", initial_values = list(list(theta = 5))))
  expect_lt(abs(m$average[[1]]$theta - 0.3), 0.2)
  for (a in c("sgld", "mala"))
  {
    quiet(ilike::MCMC(r, algorithm = a, results_path = d, results_name = paste0("sgld_file_", a), seed = 1, initial_values = m$average,
                      model_parameter_list = list(n_iter = 1500)))
    expect_equal(max(ilike::load_mcmc_output(file.path(d, paste0("sgld_file_", a)))$Iteration), 1500)
  }
})
