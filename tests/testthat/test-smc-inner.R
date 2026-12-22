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

# An outer algorithm with parallel = TRUE gives each group of its chunks a
# copy of the inner SMC, whose random numbers come from the outer point's
# chunk: the results are the sequential run's. This needs every inner run to
# start afresh: a covariance tuned from few particles (left as it was when it
# cannot be estimated) and the number of iterations of adaptive_iterations
# must not pass from one run, or one copy, to another. ABC kernels with
# decreasing tolerances add early stopping in an outer Metropolis step.
test_that("an inner SMC in parallel outer runs gives exactly the sequential results", {

  on.exit(unlink("inner_smc_parallel", recursive = TRUE), add = TRUE)
  sequence = ", sequence = annealing(power, [0, 0.25, 1])"
  inner = c(tuned = paste0("particles = 3, move = metropolis(norm_rw(u, 0.5), smc_adapt = gaussian(2.38)), termination = iterations(2)", sequence),
            iterations = paste0("particles = 10, move = metropolis(norm_rw(u, 0.5)), termination = adaptive_iterations(0.1, 5)", sequence),
            backward = paste0("particles = 10, weighting = backward, kernel = langevin(u, 1, 0.5)", sequence),
            marginal = paste0("particles = 3, weighting = marginal, kernel = norm_rw(u, 1, smc_adapt = gaussian())", sequence),
            abc = "particles = 10, move = metropolis(norm_rw(u, 0.5)), termination = iterations(2), sequence = parameter(epsilon, [Inf, 2, 1])",
            esjd = paste0("particles = 10, move = metropolis(norm_rw(u, 0.5), smc_adapt = esjd(scale = [0.1, 3])), termination = iterations(1)", sequence))
  for (name in names(inner)) {
    f = tempfile(fileext = ".ilike")
    writeLines(c("data { y = 1.5 }", "model {", "  w ~ norm(0, 1)", paste0("  integrate u with smc(", inner[[name]], ")"),
                 "  u ~ norm(w, 1)", if (name == "abc") "  y ~ abc_uniform(u, epsilon)" else "  y ~ norm(u, 1)", "}",
                 "algorithm mcmc {", "  move m = metropolis(norm_rw(w, 1))", "  termination = iterations(30)", "}",
                 "algorithm is { importance_points = 40 }",
                 "algorithm smc {", "  move m = metropolis(norm_rw(w, 1))", "  termination = iterations(1)",
                 "  sequence = annealing(outer, [0, 0.3, 1])", "}"), f)
    recipe = suppressMessages(ilike::compile(f))
    run = function(algorithm, parallel) {
      unlink("inner_smc_parallel", recursive = TRUE)
      z = suppressMessages(switch(algorithm,
        mcmc = ilike::MCMC(recipe, algorithm = "mcmc", initial_values = rep(list(list(w = 0.5)), 4), number_of_chains = 4, seed = 1,
                           parallel = parallel, results_name = "inner_smc_parallel"),
        is = ilike::IS(recipe, algorithm = "is", seed = 1, parallel = parallel, grain_size = 8, results_name = "inner_smc_parallel"),
        smc = ilike::SMC(recipe, algorithm = "smc", number_of_particles = 24, seed = 1, parallel = parallel, grain_size = 8,
                         results_name = "inner_smc_parallel")))
      o = if (algorithm == "mcmc") ilike::load_mcmc_output("inner_smc_parallel") else ilike::load_smc_output("inner_smc_parallel")
      o$Time = NULL
      list(as.numeric(z), o)
    }
    for (algorithm in c("mcmc", "is", "smc")) {
      sequential = run(algorithm, FALSE)
      # (esjd's values are kept from run to run: sequential, with the warning)
      if (name == "esjd")
        expect_warning(parallel <- run(algorithm, TRUE), "done sequentially", label = paste(name, algorithm))
      else
        expect_no_warning(parallel <- run(algorithm, TRUE))
      expect_identical(parallel, sequential, label = paste(name, algorithm))
    }
  }
})

test_that("parallel = TRUE of an inner SMC says that it does nothing there", {

  f = inner_smc_file("move = metropolis(norm_rw(u, 1)), termination = iterations(1), parallel = TRUE", 5)
  recipe = suppressMessages(ilike::compile(f))
  expect_message(ilike::MCMC(recipe, initial_values = list(list(w = 0.5)), seed = 1), "the inner particles are moved in turn")
})
