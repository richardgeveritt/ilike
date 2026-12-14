# (TW-S4, dev/algorithms/smc.md) the weighting and twisting settings in an
# SMC run inside another algorithm: integrate u with smc(…, weighting =
# backward | marginal, kernel = …, twisting = …). Model: w ~ N(0, 1),
# u ~ N(w, 1), y = 1.5 ~ N(u, 1), so w | y ~ N(0.5, 2/3); u integrated out by
# the inner SMC, w moved by MCMC (pseudo-marginal).

inner_smc_file = function(smc, iterations)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 1.5 }", "model {", "  w ~ norm(0, 1)",
               paste0("  integrate u with smc(particles = 20, ", smc, ", sequence = annealing(power, [0, 0.25, 0.5, 0.75, 1]))"),
               "  u ~ norm(w, 1)", "  y ~ norm(u, 1)", "}",
               "algorithm mcmc {", "  move m = metropolis(norm_rw(w, 1))", paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}

inner_smc_moments = function(f, results)
{
  on.exit(unlink(results, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), initial_values = list(list(w = 0.5)), results_name = results, seed = 1))
  o = ilike::load_mcmc_output(results)
  v = o$Value[o$ParameterName == "w"]
  v = v[-(1:1000)]
  c(mean(v), var(v))
}

inner_settings = c(backward = "weighting = backward, kernel = langevin(u, 1, 0.5)",
                   marginal = "weighting = marginal, kernel = norm_rw(u, 1)",
                   twisted = "weighting = backward, kernel = langevin(u, 1, 0.5), twisting = controlled(iterations = 1)")

test_that("an inner SMC takes weighting and twisting, and the refusals", {

  on.exit(unlink("inner_smc_short", recursive = TRUE), add = TRUE)
  for (s in inner_settings) {
    f = inner_smc_file(s, 50)
    unlink("inner_smc_short", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), initial_values = list(list(w = 0.5)),
                                 results_name = "inner_smc_short", seed = 1))
    o = ilike::load_mcmc_output("inner_smc_short")
    expect_true(all(is.finite(o$Value[o$ParameterName == "w"])))
  }
  # keep = true (sample_path, conditional_smc) is for SMC with MCMC moves
  f = inner_smc_file("weighting = backward, kernel = langevin(u, 1, 0.5), keep = true", 50)
  expect_error(suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), initial_values = list(list(w = 0.5)), seed = 1)),
               "keep = true")
  # twisting is not for MCMC moves
  f = inner_smc_file("move = metropolis(norm_rw(u, 1)), termination = iterations(1), twisting = controlled(iterations = 1)", 50)
  expect_error(suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), initial_values = list(list(w = 0.5)), seed = 1)),
               "MCMC kernel cannot be twisted")
})

test_that("an inner SMC with the backward kernel, the mixture or twisting: the outer posterior is exact", {

  skip_on_cran() # three chains of 20,000 iterations
  # (measured: means 0.490, 0.490, 0.481, variances 0.664, 0.683, 0.663)
  for (name in names(inner_settings)) {
    m = inner_smc_moments(inner_smc_file(inner_settings[[name]], 20000), paste0("inner_smc_", name))
    expect_equal(m, c(0.5, 2/3), tolerance = 0.06, label = name)
  }
})
