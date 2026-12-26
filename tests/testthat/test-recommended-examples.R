# The example files that the book's chapter "Choosing an algorithm", the skill and ilike_assistant() send users to
# for NUTS, ABC-SMC and minibatch SGLD (C576): each compiles and each of its sections starts and runs briefly. Their
# statistical behaviour is checked by the tests of the methods (test-nuts.R, test-abc-smc.R, test-thermostat.R).

test_that("lang_nuts.ilike, lang_abc_smc.ilike, lang_sgld.ilike, lang_pdmp_subsample.ilike and lang_moving_limits.ilike compile and their sections run", {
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
                      constants = list(n_iter = 200, n_warmup = 100)))
    expect_equal(max(ilike::load_mcmc_output(file.path(d, a))$Iteration), 200)
  }

  r = example("lang_abc_smc.ilike")
  expect_true(is.finite(quiet(ilike::SMC_with_MCMC(r, algorithm = "abc_smc", results_path = d, results_name = "abc_smc",
                                                   seed = 1, number_of_particles = 100))))
  quiet(ilike::MCMC(r, algorithm = "mcmc", results_path = d, results_name = "abc_mcmc", seed = 1,
                    initial_values = list(list(theta = 1)), constants = list())) # 10,000 cheap iterations

  r = example("lang_sgld.ilike")
  m = quiet(ilike::maximise(r, algorithm = "find", initial_values = list(list(theta = 5))))
  expect_lt(abs(m$average[[1]]$theta - 0.3), 0.2)
  for (a in c("sgld", "mala"))
  {
    quiet(ilike::MCMC(r, algorithm = a, results_path = d, results_name = paste0("sgld_file_", a), seed = 1, initial_values = m$average,
                      constants = list(n_iter = 1500)))
    expect_equal(max(ilike::load_mcmc_output(file.path(d, paste0("sgld_file_", a)))$Iteration), 1500)
  }

  # (exact subsampling: its bound is never passed, and it agrees with nuts on fewer observations)
  r = example("lang_pdmp_subsample.ilike")
  m = quiet(ilike::maximise(r, algorithm = "find", initial_values = list(list(b = c(0, 0, 0))), constants = list(n = 5000)))
  means = sapply(c("subsample", "full"), function(a) {
    quiet(ilike::MCMC(r, algorithm = a, results_path = d, results_name = paste0("pdmp_", a), seed = 1, initial_values = m$average, constants = list(n = 5000)))
    o = ilike::load_mcmc_output(file.path(d, paste0("pdmp_", a)))
    o = o[o$Iteration > 500, ]
    c(tapply(o$Value, o$Dimension, mean), sd = min(tapply(o$Value, o$Dimension, sd))) })
  expect_equal(sum(ilike::load_mcmc_diagnostics(file.path(d, "pdmp_subsample"))$bound_violations), 0)
  expect_lt(max(abs(means[1:3, 1] - means[1:3, 2])), 0.3*means["sd", 2])

  # (a limit that reads another parameter: always inside it, and no divergent transitions after the warm-up)
  r = example("lang_moving_limits.ilike")
  quiet(ilike::MCMC(r, algorithm = "mcmc", results_path = d, results_name = "limits", seed = 1, initial_values = list(list(s = 0, w = 0.5, a = 0.2, b = 0.3))))
  o = ilike::load_mcmc_output(file.path(d, "limits"))
  expect_lt(max(o$Value[o$ParameterName == "a"] + o$Value[o$ParameterName == "b"]), 1)
  g = ilike::load_mcmc_diagnostics(file.path(d, "limits"))
  expect_lt(mean(g$divergent[g$Iteration > 500]), 0.01)
})
