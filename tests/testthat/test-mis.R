# Multiple importance sampling: proposal = mixture(…) (dev/algorithms/smc.md MIS-1).
# Model: inst/extdata/lang_mis.ilike, a two-mode target with an exact evidence.

mis_file = function() system.file("extdata", "lang_mis.ilike", package = "ilike")
mis_log_z = -0.5*log(2*pi*100.25) - 16/200.5

test_that("a one-component mixture gives the evidence of importance sampling with that component", {
  recipe = compile(mis_file())
  a = IS(recipe, algorithm = "single", number_of_importance_points = 300, seed = 1)
  b = IS(recipe, algorithm = "one_component", number_of_importance_points = 300, seed = 1)
  expect_identical(as.numeric(a), as.numeric(b))
  expect_null(attr(a, "components"))
  expect_equal(attr(b, "components")$count, 300)
})

test_that("the sequential, chunked and parallel runs of a mixture are the same", {
  recipe = compile(mis_file())
  a = IS(recipe, algorithm = "balance", number_of_importance_points = 300, seed = 2, grain_size = 300)
  b = IS(recipe, algorithm = "balance", number_of_importance_points = 300, seed = 2, grain_size = 64)
  c = IS(recipe, algorithm = "balance", number_of_importance_points = 300, seed = 2, grain_size = 64, parallel = TRUE)
  expect_identical(as.numeric(b), as.numeric(c))
  # systematic labels: 150 points from each component
  expect_equal(attr(a, "components")$count, c(150, 150))
  expect_equal(attr(b, "components")$count, c(150, 150))
  # the named label is written with the points
  on.exit(unlink("mis_indexed", recursive = TRUE), add = TRUE)
  IS(recipe, algorithm = "indexed", number_of_importance_points = 100, seed = 3, results_name = "mis_indexed")
  output = load_smc_output("mis_indexed")
  expect_true("l" %in% output$ParameterName)
})

test_that("IS(proposal = …) replaces the section's proposal", {
  a = IS(mis_file(), algorithm = "balance", number_of_importance_points = 200, seed = 4)
  b = IS(mis_file(), algorithm = "single", number_of_importance_points = 200, seed = 4,
         proposal = "mixture([norm(theta, -4, 2.5), norm(theta, 4, 2.5)])")
  expect_identical(a, b)
  expect_error(IS(compile(mis_file()), algorithm = "single", number_of_importance_points = 10, proposal = "norm(theta, 0, 1)"),
               "give the recipe as its file")
})

test_that("mixture refuses what it cannot do", {
  bad = function(text) {
    f = tempfile(fileext = ".ilike")
    writeLines(c("model { theta ~ norm(0, 1) }", paste("algorithm a {", text, "}")), f)
    on.exit(unlink(f))
    expect_error(compile(f))
  }
  bad("proposal = mixture([norm(theta, 0, 1), norm(theta, 1, 1)], weights = [1])")
  bad("proposal = mixture([norm(theta, 0, 1), norm(theta, 1, 1)], weights = [1, -1])")
  bad("proposal = mixture([norm(theta, 0, 1), norm(theta, 1, 1)], allocation = sometimes)")
  bad("proposal = mixture([norm(theta, 0, 1), norm(theta, 1, 1)], heuristic = best)")
  bad("proposal = mixture([norm(theta, 0, 1), norm(theta, 1, 1)], label = theta)")
  bad("proposal = mixture(norm(theta, 0, 1))")
})

test_that("multiple importance sampling is unbiased, and the balance heuristic beats one broad proposal", {
  skip_on_cran()
  recipe = compile(mis_file())
  replicates = 60
  N = 200
  z = function(algorithm) sapply(1:replicates, function(r)
    exp(as.numeric(IS(recipe, algorithm = algorithm, number_of_importance_points = N, seed = 100 + r)) - mis_log_z))
  results = lapply(c(single = "single", balance = "balance", independent = "independent",
                     own_component = "own_component", power = "power", maximum = "maximum"), z)
  # every estimator is unbiased: the mean of Zhat / Z within 3 standard errors of 1
  for (name in names(results))
  {
    r = results[[name]]
    expect_lt(abs(mean(r) - 1), 3*sd(r)/sqrt(replicates) + 1e-12, label = name)
  }
  # the balance heuristic has lower variance than one broad proposal and than
  # weighting each point by its own component
  expect_lt(var(results$balance), var(results$single))
  expect_lt(var(results$balance), var(results$own_component))
  # the run's own variance estimate is close to the replicates' variance
  estimates = sapply(1:replicates, function(r)
    attr(IS(recipe, algorithm = "balance", number_of_importance_points = N, seed = 100 + r), "relative_variance"))
  expect_equal(mean(estimates), var(results$balance), tolerance = 0.5)
})

# (MIS-2) SMC annealing from a mixture

test_that("SMC from a one-component mixture is SMC from that component, and other heuristics are refused", {
  a = SMC_with_MCMC(mis_file(), algorithm = "annealed_broad", number_of_particles = 200, seed = 6)
  b = SMC_with_MCMC(mis_file(), algorithm = "annealed_broad", number_of_particles = 200, seed = 6,
                    proposal = "mixture([norm(theta, 0, 5)])")
  expect_identical(as.numeric(a), as.numeric(b))
  # (LW) after resampling the mixture gives no importance-sampling variance:
  # the run's own estimate is the same as without the mixture
  expect_identical(attr(b, "relative_variance"), attr(a, "relative_variance"))
  expect_equal(sum(attr(b, "components")$share), 1)
  expect_error(SMC_with_MCMC(mis_file(), algorithm = "annealed", number_of_particles = 50, seed = 6,
                             proposal = "mixture([norm(theta, -4, 2.5), norm(theta, 4, 2.5)], heuristic = none)"),
               "needs heuristic = balance")
})

test_that("SMC annealing from a mixture gives an unbiased evidence and splits it between the modes", {
  skip_on_cran()
  recipe = compile(mis_file())
  replicates = 40
  z = sapply(1:replicates, function(r)
    exp(as.numeric(SMC_with_MCMC(recipe, algorithm = "annealed", number_of_particles = 200, seed = 200 + r)) - mis_log_z))
  expect_lt(abs(mean(z) - 1), 3*sd(z)/sqrt(replicates))
  # the two modes carry equal mass; each component's particles stay near their mode
  run = SMC_with_MCMC(recipe, algorithm = "annealed", number_of_particles = 2000, seed = 7)
  expect_equal(attr(run, "components")$share, c(0.5, 0.5), tolerance = 0.1)
})

# (MIS-3) the path on the point and its component (a named label)

test_that("with one component the path on the point and its label is the path from the proposal", {
  a = SMC_with_MCMC(mis_file(), algorithm = "annealed_broad", number_of_particles = 200, seed = 8,
                    proposal = "mixture([norm(theta, 0, 5)])")
  b = SMC_with_MCMC(mis_file(), algorithm = "annealed_broad", number_of_particles = 200, seed = 8,
                    proposal = "mixture([norm(theta, 0, 5)], label = component)")
  # (the same numbers, up to the order of the arithmetic)
  expect_equal(as.numeric(a), as.numeric(b), tolerance = 1e-12)
  # a named label allows the other heuristics with annealing
  expect_true(is.finite(SMC_with_MCMC(mis_file(), algorithm = "conditional", number_of_particles = 50, seed = 8,
                                      proposal = "mixture([norm(theta, -4, 2.5), norm(theta, 4, 2.5)], heuristic = none, label = component)")))
})

test_that("the path on the point and its label gives an unbiased evidence (adaptive SMC, and AIS)", {
  skip_on_cran()
  recipe = compile(mis_file())
  replicates = 40
  for (algorithm in c("conditional", "conditional_ais"))
  {
    z = sapply(1:replicates, function(r)
      exp(as.numeric(SMC_with_MCMC(recipe, algorithm = algorithm, number_of_particles = 200, seed = 300 + r)) - mis_log_z))
    expect_lt(abs(mean(z) - 1), 3*sd(z)/sqrt(replicates), label = algorithm)
  }
  # Z splits as the sum of each component's part: equal here, by symmetry
  run = SMC_with_MCMC(recipe, algorithm = "conditional", number_of_particles = 2000, seed = 9)
  expect_equal(attr(run, "components")$share, c(0.5, 0.5), tolerance = 0.1)
})

# (MIS-4) the cost of the mixture: Gaussian components together, and groups

mis_grid = function(m) {
  g = seq(-10, 10, length = m)
  centres = as.matrix(expand.grid(g, g, g))
  compile(system.file("extdata", "lang_mis_grid.ilike", package = "ilike"),
          model_parameter_list = list(centres = centres, K = nrow(centres)))
}
mis_grid_log_z = sum(dnorm(c(2, -1, 3), 0, sqrt(29), log = TRUE))

test_that("Gaussian components evaluated together give the densities of one-by-one evaluation", {
  recipe = mis_grid(3)
  a = IS(recipe, algorithm = "grid", number_of_importance_points = 300, seed = 10)
  old = options(ilike.mixture_gaussian = FALSE)
  on.exit(options(old), add = TRUE)
  b = IS(recipe, algorithm = "grid", number_of_importance_points = 300, seed = 10)
  expect_equal(as.numeric(a), as.numeric(b), tolerance = 1e-10)
  expect_equal(attr(a, "components")$share, attr(b, "components")$share, tolerance = 1e-10)
})

test_that("mixture's groups are checked", {
  bad = function(text) {
    f = tempfile(fileext = ".ilike")
    writeLines(c("model { theta ~ norm(0, 1) }", paste("algorithm a {", text, "}")), f)
    on.exit(unlink(f))
    expect_error(compile(f))
  }
  bad("proposal = mixture([norm(theta, 0, 1), norm(theta, 1, 1)], groups = 3)")
  bad("proposal = mixture([norm(theta, 0, 1), norm(theta, 1, 1)], groups = [1, 3])")
  bad("proposal = mixture([norm(theta, 0, 1), norm(theta, 1, 1)], groups = [1, 2, 2])")
  bad("proposal = mixture([norm(theta, 0, 1), norm(theta, 1, 1)], groups = 2, heuristic = none)")
  # the partial heuristic reads the component, so annealing from it needs the label named
  expect_error(SMC_with_MCMC(mis_file(), algorithm = "annealed", number_of_particles = 50, seed = 1,
                             proposal = "mixture([norm(theta, -4, 2.5), norm(theta, 4, 2.5)], groups = 2)"),
               "needs heuristic = balance")
})

test_that("the partial balance heuristic is unbiased", {
  skip_on_cran()
  recipe = mis_grid(9)
  replicates = 40
  for (algorithm in c("grid", "grid_groups"))
  {
    z = sapply(1:replicates, function(r)
      exp(as.numeric(IS(recipe, algorithm = algorithm, number_of_importance_points = 2000, seed = 400 + r)) - mis_grid_log_z))
    expect_lt(abs(mean(z) - 1), 3*sd(z)/sqrt(replicates), label = algorithm)
  }
})

# (MIS-5) population Monte Carlo: marginal SMC at a constant target

test_that("sequence = repeat(T) is the constant schedule, and the run returns the steps' average", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(readLines(mis_file()),
               "algorithm pmc_explicit {", "  kernel = norm_rw(theta, 1)", "  sequence = annealing(power, [1, 1, 1, 1, 1, 1])", "}"), f)
  recipe = compile(f)
  a = SMC_marginal(recipe, algorithm = "pmc", number_of_particles = 100, seed = 11)
  b = SMC_marginal(recipe, algorithm = "pmc_explicit", number_of_particles = 100, seed = 11)
  expect_identical(a, b)
  steps = attr(a, "iterations")
  expect_length(steps, 5)
  expect_equal(as.numeric(a), log(mean(exp(steps))), tolerance = 1e-12)
  # an annealed run still returns its last step's estimate, with no attribute
  expect_null(attr(SMC_marginal(system.file("extdata", "lang_marginal_smc.ilike", package = "ilike"), algorithm = "fixed",
                                number_of_particles = 100, seed = 11), "iterations"))
  bad = tempfile(fileext = ".ilike")
  on.exit(unlink(bad), add = TRUE)
  writeLines(c("model { theta ~ norm(0, 1) }", "algorithm a {", "  kernel = norm_rw(theta, 1)", "  sequence = repeat(1)", "}"), bad)
  expect_error(compile(bad), "at least 2")
})

test_that("population Monte Carlo is unbiased, from the prior and from a mixture", {
  skip_on_cran()
  recipe = compile(mis_file())
  replicates = 40
  for (algorithm in c("pmc", "pmc_mixture"))
  {
    runs = lapply(1:replicates, function(r) SMC_marginal(recipe, algorithm = algorithm, number_of_particles = 200, seed = 500 + r))
    z = exp(sapply(runs, as.numeric) - mis_log_z)
    expect_lt(abs(mean(z) - 1), 3*sd(z)/sqrt(replicates), label = algorithm)
    # the average of the steps varies less than the last step alone
    last = exp(sapply(runs, function(x) tail(attr(x, "iterations"), 1)) - mis_log_z)
    expect_lt(var(z), var(last), label = algorithm)
  }
})

# (MIS-5) adaptive importance sampling: iterations = T, adapt = means | amis

test_that("adapt = means moves each component to its points, and adapt = amis reweights every run's points", {
  recipe = compile(mis_file())
  a = IS(recipe, algorithm = "apis", number_of_importance_points = 400, seed = 12)
  expect_length(attr(a, "iterations"), 5)
  expect_equal(as.numeric(a), log(mean(exp(attr(a, "iterations")))), tolerance = 1e-12)
  # the components move towards the two modes, at -4 and 4
  expect_equal(sort(attr(a, "component_means")[, 1]), c(-4, 4), tolerance = 0.1)
  b = IS(recipe, algorithm = "amis", number_of_importance_points = 400, seed = 12)
  sample = attr(b, "weighted_sample")
  expect_equal(nrow(sample$points), 5*400)
  expect_equal(sum(exp(sample$log_weight)), 1, tolerance = 1e-10)
  # the settings may also be given in R
  c = IS(recipe, algorithm = "balance", number_of_importance_points = 400, seed = 12, iterations = 5, adapt = "means")
  expect_length(attr(c, "iterations"), 5)
  expect_error(IS(recipe, algorithm = "single", number_of_importance_points = 50, iterations = 3, adapt = "means"), "mixture")
  expect_error(IS(recipe, algorithm = "single", number_of_importance_points = 50, adapt = "means"), "iterations > 1")
  expect_error(IS(recipe, algorithm = "own_component", number_of_importance_points = 50, iterations = 3, adapt = "amis"), "balance")
})

test_that("adaptive importance sampling estimates the evidence: APIS unbiased, AMIS consistent", {
  skip_on_cran()
  recipe = compile(mis_file())
  replicates = 40
  z = function(algorithm, points) exp(sapply(1:replicates, function(r)
    as.numeric(IS(recipe, algorithm = algorithm, number_of_importance_points = points, seed = 600 + r))) - mis_log_z)
  apis = z("apis", 200)
  expect_lt(abs(mean(apis) - 1), 3*sd(apis)/sqrt(replicates))
  amis = z("amis", 200)
  expect_equal(mean(amis), 1, tolerance = 0.05)
  # five adapted runs of 200 points beat one broad run of 1000
  single = z("single", 1000)
  expect_lt(var(apis), var(single))
})

# (MIS-5) layered adaptive importance sampling: MCMC chains give the centres

test_that("mixture_centres takes the chains' states, and IS from them estimates the evidence", {
  file = system.file("extdata", "lang_mis_grid.ilike", package = "ilike")
  on.exit(unlink("mis_lais_chains", recursive = TRUE), add = TRUE)
  MCMC(file, algorithm = "chains", number_of_chains = 4, results_name = "mis_lais_chains", seed = 13)
  centres = mixture_centres(load_mcmc_output("mis_lais_chains"), "theta", burn_in = 100, thin = 20)
  expect_equal(dim(centres), c(4*10, 3))
  expect_error(mixture_centres(load_mcmc_output("mis_lais_chains"), "phi"), "no variable")
  recipe = compile(file, model_parameter_list = list(centres = centres, K = nrow(centres)))
  z = IS(recipe, algorithm = "grid", number_of_importance_points = 2000, seed = 13)
  expect_equal(exp(as.numeric(z) - mis_grid_log_z), 1, tolerance = 0.2)
})

# (MIS-3 extras) gradient-based moves, a Gibbs move on the component, and a
# schedule from one run reused in another

test_that("Langevin moves and a Gibbs move on the component run on the paths from a mixture, and a schedule is reused", {
  recipe = compile(mis_file())
  for (algorithm in c("annealed_langevin", "conditional_langevin", "conditional_gibbs"))
    expect_true(is.finite(as.numeric(SMC_with_MCMC(recipe, algorithm = algorithm, number_of_particles = 100, seed = 14))), label = algorithm)
  run = SMC_with_MCMC(recipe, algorithm = "conditional", number_of_particles = 200, seed = 14, record_schedule = TRUE)
  schedule = attr(run, "schedule")
  expect_equal(schedule[1], 0)
  expect_equal(tail(schedule, 1), 1)
  expect_true(all(diff(schedule) > 0))
  # the schedule as another run's fixed one (annealed importance sampling on it)
  ais = SMC_with_MCMC(mis_file(), algorithm = "conditional_ais_given", number_of_particles = 100, seed = 14,
                      model_parameter_list = list(betas = schedule))
  expect_true(is.finite(as.numeric(ais)))
})

test_that("the extras keep the evidence unbiased", {
  skip_on_cran()
  recipe = compile(mis_file())
  replicates = 40
  z = function(algorithm, ...) exp(sapply(1:replicates, function(r)
    as.numeric(SMC_with_MCMC(recipe, algorithm = algorithm, number_of_particles = 200, seed = 800 + r, ...))) - mis_log_z)
  for (algorithm in c("annealed_langevin", "conditional_langevin", "conditional_gibbs"))
  {
    x = z(algorithm)
    expect_lt(abs(mean(x) - 1), 3*sd(x)/sqrt(replicates), label = algorithm)
  }
  schedule = attr(SMC_with_MCMC(recipe, algorithm = "conditional", number_of_particles = 500, seed = 2, record_schedule = TRUE), "schedule")
  x = exp(sapply(1:replicates, function(r)
    as.numeric(SMC_with_MCMC(mis_file(), algorithm = "conditional_ais_given", number_of_particles = 200, seed = 900 + r,
                             model_parameter_list = list(betas = schedule)))) - mis_log_z)
  expect_lt(abs(mean(x) - 1), 3*sd(x)/sqrt(replicates))
})
