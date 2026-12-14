# Controlled SMC inside PMMH, and its warm starts across the chain's runs
# (warm_start = "none" | "fixed" | "previous").

warm_files <- function(dir, twisting)
{
  writeLines(c("model {", "  x ~ norm(0, 1)",
               "  transition x = linear_gaussian(matrix = cpp::transition_matrix, covariance = 0.5)",
               "  factor obs = linear_gaussian(y, x, 1, 1)",
               "  time = ssm(index = i, first_index = 0, last_index = 4, time = t, initial_time = 0,",
               "             time_difference = dt, time_step = 1, predictions_per_update = 1)", "}",
               "algorithm filter {", "  particles = 10", paste("  twisting =", twisting), "}",
               "cpp {", "arma::mat transition_matrix(const Parameters &parameters) { arma::mat A(1, 1); A(0, 0) = parameters[\"a\"][0]; return A; }", "}"),
             file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ unif(0, 1)",
               "  factor filt = pf(inner)", "}", "algorithm mcmc {", "  move m = metropolis(norm_rw(a, 0.2))", "  termination = iterations(150)", "}"), f)
  f
}

warm_chain <- function(twisting)
{
  dir = tempfile("warm")
  dir.create(dir)
  out = "warm_start_output" # (a results name: a folder in the working directory)
  on.exit(unlink(c(dir, out), recursive = TRUE), add = TRUE)
  recipe = suppressMessages(ilike::compile(warm_files(dir, twisting)))
  unlink(out, recursive = TRUE)
  suppressMessages(ilike::MCMC(recipe, results_name = out, seed = 1, initial_values = list(list(a = 0.5))))
  o = ilike::load_mcmc_output(out)
  o$Value[o$ParameterName == "a"]
}

test_that("a twisted filter runs inside PMMH; on a linear-Gaussian model every warm start gives the exact chain", {

  # one fit gives the exact likelihood whatever the starting policy, so the
  # chains from none and previous are the same (both are the exact MH chain);
  # fixed keeps the policy fitted at a = 0.5, so its estimates elsewhere vary
  none = warm_chain("controlled(iterations = 1)")
  expect_true(all(is.finite(none)) && (length(unique(none)) > 10))
  expect_identical(warm_chain("controlled(iterations = 1, warm_start = \"previous\")"), none)
  fixed = warm_chain("controlled(iterations = 1, warm_start = \"fixed\")")
  expect_true(all(is.finite(fixed)))
  expect_false(identical(fixed, none))
  expect_error(warm_chain("controlled(warm_start = \"sometimes\")"), "warm_start")
})
