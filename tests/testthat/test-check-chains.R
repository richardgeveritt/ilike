# MCMC(check_chains = TRUE): a warning when the chains disagree

test_that("MCMC compares its chains when asked", {
  f = tempfile(fileext = ".ilike")
  name = basename(tempfile("check_chains_"))
  on.exit(unlink(c(f, name), recursive = TRUE))
  writeLines(c("model {", "  mu ~ norm(0, 1)", "  for (j in 1:2) beta[j] ~ norm(mu, 1)", "}",
               "algorithm good {", "  move a = metropolis(norm_rw(mu, 2))", "  move b = metropolis(mvnorm_rw(beta, [[2, 0], [0, 2]]))", "  termination = iterations(4000)", "}",
               "algorithm stuck {", "  move a = metropolis(norm_rw(mu, 2))", "  move b = metropolis(mvnorm_rw(beta, [[0.000001, 0], [0, 0.000001]]))", "  termination = iterations(400)", "  check_chains = true", "}"), f)
  recipe = ilike::compile(f)
  run = function(algorithm, ..., results_name = name) suppressMessages(ilike::MCMC(recipe, algorithm = algorithm, results_name = results_name, seed = 1, progress = FALSE, ...))
  expect_no_warning(rhat <- run("good", number_of_chains = 3, check_chains = TRUE, burn_in = 10))
  expect_named(rhat, c("mu", "beta[1]", "beta[2]"), ignore.order = TRUE)
  expect_lt(max(rhat), 1.05)
  load = function() { o = ilike::load_mcmc_output(name); o[names(o) != "Time"] } # (the clock's)
  checked = load()
  # the chains are the same without the check, which is off by default
  unlink(name, recursive = TRUE)
  expect_null(run("good", number_of_chains = 3, burn_in = 10))
  expect_identical(load(), checked)
  unlink(name, recursive = TRUE)
  # (set in the file; the argument overrides it)
  expect_warning(run("stuck", number_of_chains = 3), "the chains disagree .R-hat is .* for beta.*of 3 values")
  unlink(name, recursive = TRUE)
  expect_no_warning(run("stuck", number_of_chains = 3, check_chains = FALSE))
  unlink(name, recursive = TRUE)
  expect_warning(run("stuck", number_of_chains = 1), "the chain is still drifting")
  unlink(name, recursive = TRUE)
  expect_warning(run("good", number_of_chains = 2, check_chains = TRUE, burn_in = 3980), "could not compare")
  expect_error(run("good", check_chains = TRUE, results_name = ""), "needs a results_name")
  expect_error(run("good", check_chains = NA), "must be TRUE or FALSE")
})
