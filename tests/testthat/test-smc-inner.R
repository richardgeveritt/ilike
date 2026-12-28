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

# A chunk of outer points draws every point's first inner generation before it
# evaluates any, so what one inner run needs must be kept with that run, not
# only in the sampler: with twisting, the policy its pilot runs fitted (this
# used to stop with "more moves than the policy has steps"), and with a
# bounded prior, which particles are outside it.
test_that("inner SMC runs of several outer points do not use each other's state", {

  on.exit(unlink("inner_smc_twisted", recursive = TRUE), add = TRUE)
  file = function(prior, smc) {
    f = tempfile(fileext = ".ilike")
    writeLines(c("data { y = 1.5 }", "model {", "  w ~ norm(0, 1)",
                 paste0("  integrate u with smc(", smc, ", sequence = annealing(power, [0, 0.25, 0.5, 1]))"),
                 paste0("  u ~ ", prior), "  y ~ norm(u, 1)", "}",
                 "algorithm mcmc {", "  move m = metropolis(norm_rw(w, 1))", "  termination = iterations(20)", "}",
                 "algorithm is { importance_points = 2000 }",
                 "algorithm smc {", "  move m = metropolis(norm_rw(w, 1))", "  termination = iterations(1)",
                 "  sequence = annealing(outer, [0, 0.3, 1])", "}"), f)
    suppressMessages(ilike::compile(f))
  }
  evidence = function(recipe, ...) as.numeric(suppressMessages(ilike::IS(recipe, algorithm = "is", seed = 1, ...)))
  twisted = file("norm(w, 1)", "particles = 20, weighting = backward, kernel = langevin(u, 1, 0.5), twisting = controlled(iterations = 1)")
  exact = dnorm(1.5, 0, sqrt(3), log = TRUE)
  expect_lt(abs(evidence(twisted) - exact), 0.06) # (sd 0.012)
  expect_lt(abs(as.numeric(suppressMessages(ilike::SMC(twisted, algorithm = "smc", number_of_particles = 500, seed = 1))) - exact), 0.12) # (sd 0.024)
  # two chains, with output; run sequentially with parallel = TRUE too
  chains = function(parallel) {
    unlink("inner_smc_twisted", recursive = TRUE)
    suppressMessages(ilike::MCMC(twisted, algorithm = "mcmc", initial_values = rep(list(list(w = 0.5)), 2), number_of_chains = 2, seed = 1,
                                 parallel = parallel, results_name = "inner_smc_twisted"))
    o = ilike::load_mcmc_output("inner_smc_twisted")
    o$Time = NULL
    o
  }
  sequential = chains(FALSE)
  expect_warning(parallel <- chains(TRUE), "done sequentially")
  expect_identical(parallel, sequential)
  # the same estimate whether points share a chunk or not (0.5 apart before)
  bounded = file("unif(w - 2, w + 2)", "particles = 50, weighting = backward, kernel = norm_rw(u, 2)")
  expect_lt(abs(evidence(bounded, grain_size = 1) - evidence(bounded, grain_size = 256)), 0.1)
})

# (C2280) an inner SMC with a kernel whose particles can all end with weight
# zero: with 3 particles this happens to many of the points. weighting =
# backward multiplies ratios, so the estimate is then 0; weighting = marginal
# estimates the constant afresh from the last generation, so a run whose
# population dies on the way goes on (ending it with 0 gave 0.36 of the
# evidence). Both used to stop the outer run
test_that("integrate with smc(kernel = ...) whose particles all get weight zero: the outer run goes on and the evidence is right", {
  dying = function(weighting, prior, likelihood, y, scale, sequence = "annealing(power, [0, 0.5, 1])") {
    f = tempfile(fileext = ".ilike")
    writeLines(c(paste0("data { y = ", y, " }"), "model {", "  w ~ unif(0, 1)",
                 paste0("  integrate u with smc(particles = 3, kernel = norm_rw(u, ", scale, "), weighting = ", weighting, ", sequence = ", sequence, ")"),
                 prior, likelihood, "}", "algorithm is { importance_points = 20000 }",
                 "algorithm mcmc { move m = metropolis(norm_rw(w, 1)); termination = iterations(100) }"), f)
    f
  }
  evidence = function(r, ...) as.numeric(suppressMessages(ilike::IS(r, algorithm = "is", seed = 1, ...)))
  # dead in the reweighting: y within 0.2 of u, u ~ norm(w, 1)
  exact = log(integrate(Vectorize(function(w) (pnorm(1.2 - w) - pnorm(0.8 - w))/0.4), 0, 1)$value)
  # dead in the move: u in an interval of width 0.01, moved by steps of 0.05
  exact_move = log(integrate(function(w) dnorm(0.5, w + 0.005), 0, 1)$value)
  for (weighting in c("backward", "marginal")) {
    r = suppressMessages(ilike::compile(dying(weighting, "  u ~ norm(w, 1)", "  y ~ unif(u - 0.2, u + 0.2)", 1, 1)))
    z = evidence(r)
    expect_lt(abs(z - exact), if (weighting == "backward") 0.15 else 0.07)
    expect_identical(suppressWarnings(evidence(r, parallel = TRUE)), z)
    r = suppressMessages(ilike::compile(dying(weighting, "  u ~ unif(w, w + 0.01)", "  y ~ norm(u, 1)", 0.5, 0.05)))
    expect_lt(abs(evidence(r) - exact_move), 0.15)
    suppressMessages(ilike::MCMC(r, algorithm = "mcmc", results_name = "smc_inner_dying", seed = 1, initial_values = list(list(w = 0.5))))
    w = ilike::load_mcmc_output("smc_inner_dying")
    expect_true(all((w$Value > 0) & (w$Value < 1)))
    unlink("smc_inner_dying", recursive = TRUE)
  }
})

test_that("SMC with a kernel, every weight zero in a reweighting: an evidence of 0, as SMC with MCMC moves gives", {
  for (sampler in c("kernel = norm_rw(u, 0.5); weighting = backward", "kernel = norm_rw(u, 0.5); weighting = marginal",
                    "move m = metropolis(norm_rw(u, 0.5)); termination = iterations(1)")) {
    f = tempfile(fileext = ".ilike")
    writeLines(c("data { y = 50 }", "model {", "  u ~ norm(0, 1)", "  y ~ unif(u - 0.2, u + 0.2)", "}",
                 "algorithm smc {", paste0("  ", sampler), "  sequence = annealing(power, [0, 0.5, 1])", "}"), f)
    expect_identical(as.numeric(suppressMessages(ilike::SMC(suppressMessages(ilike::compile(f)), algorithm = "smc", number_of_particles = 20, seed = 1))), -Inf)
  }
})

# (C2680) An inner run's tuning reads the resampled generation, as a run of its
# own does. Before, it read the new one, still empty: pretune's trial moves
# crashed R, and esjd had no variances, whatever its metric.
test_that("moves of an inner SMC are tuned from its particles (esjd, pretune)", {
  inner = function(move)
  {
    f = tempfile(fileext = ".ilike")
    on.exit(unlink(f), add = TRUE)
    # log p(y | w) = log N(y; 1.2 w, 1 + 4 + 0.04)
    writeLines(c("data { y = 1.5 }", "model {", "  w ~ norm(0, 1)",
                 paste0("  integrate u with smc(particles = 30, move = ", move, ", termination = iterations(1), sequence = annealing(power, [0, 0.25, 0.5, 1]))"),
                 "  u[1] ~ norm(w, 2)", "  u[2] ~ norm(w, 1)", "  y ~ norm(u[1] + 0.2 * u[2], 1)", "}", "algorithm is { seed = 1 }"), f)
    suppressMessages(ilike::compile(f))
  }
  log_z = function(r, seeds) sapply(seeds, function(s) ilike::evaluate_log(r, algorithm = "is", parameters = list(w = 0.5), seed = s)) - dnorm(0.5, log = TRUE)
  exact = dnorm(1.5, 1.2 * 0.5, sqrt(1 + 4 + 0.04), log = TRUE)
  estimate = function(z) log(mean(exp(z)))
  tuned = log_z(inner("metropolis_hastings(hmc(u, step = 0.3, steps = 3), smc_adapt = pretune(max_steps = 5))"), 1:100)
  expect_true(all(is.finite(tuned)))
  expect_equal(estimate(tuned), exact, tolerance = 0.05)
  walk = function(metric) paste0("metropolis(mvnorm_rw(u, [[1, 0], [0, 1]]), smc_adapt = esjd(scale = [0.1, 3], metric = \"", metric, "\"))")
  diagonal = log_z(inner(walk("diagonal")), 1:100)
  full = log_z(inner(walk("full")), 1:100)
  expect_equal(estimate(diagonal), exact, tolerance = 0.05)
  expect_equal(estimate(full), exact, tolerance = 0.05)
  expect_false(identical(diagonal, full))
})

# (C5220) an unadjusted move's state is evaluated when it is stored and again
# when the chain ends. A finished inner run with weighting = backward or
# marginal was not marked as finished, and the second evaluation crashed R
test_that("an unadjusted move beside an inner SMC of each weighting, in MCMC and in SMC", {
  on.exit(unlink("inner_smc_twice", recursive = TRUE), add = TRUE)
  settings = c(inner_settings, invariant = "move = metropolis(norm_rw(u, 1)), termination = iterations(1)")
  file = function(s, move, outer = NULL) {
    f = inner_smc_file(s, 5)
    lines = readLines(f)
    at = grep("move m = ", lines)
    lines[at] = paste0("  move m = ", move)
    writeLines(append(lines, outer, at), f)
    f
  }
  for (s in settings)
    for (move in c("unadjusted(norm_rw(w, 0.1))", "sgd(w, 0.01, gradient = spsa(c = 0.05, factors = all))"))
    {
      unlink("inner_smc_twice", recursive = TRUE)
      suppressMessages(ilike::MCMC(ilike::compile(file(s, move)), initial_values = list(list(w = 0.5)), results_name = "inner_smc_twice", seed = 1))
      o = ilike::load_mcmc_output("inner_smc_twice")
      expect_length(o$Value[o$ParameterName == "w"], 5)
      expect_true(all(is.finite(o$Value)))
    }
  # w ~ N(0, 1), y = 1.5 ~ N(w, 2): log evidence -1.843; with steps this small the unadjusted moves change little
  for (s in settings)
  {
    e = suppressMessages(as.numeric(ilike::SMC(ilike::compile(file(s, "unadjusted(norm_rw(w, 0.01))", "  sequence = annealing(beta, [0, 0.5, 1])")),
                                               number_of_particles = 300, seed = 1)))
    expect_equal(e, dnorm(1.5, 0, sqrt(3), log = TRUE), tolerance = 0.1)
  }
})
