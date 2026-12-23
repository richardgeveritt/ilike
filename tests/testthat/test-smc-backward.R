# SMC() and weighting = backward (TW-S1, dev/interface.md "One SMC
# function"; SMCGeneric since TW-S0). Model: lang_smc_backward.ilike, the
# conjugate model of lang_marginal_smc.ilike.

backward_file = function() system.file("extdata", "lang_smc_backward.ilike", package = "ilike")

backward_exact = function() {
  y = c(1.2, 0.4, 2.1, 1.5, 0.9); n = length(y)
  S = diag(n) + 2
  list(log_evidence = -0.5*n*log(2*pi) - 0.5*as.numeric(determinant(S)$modulus) - 0.5*as.numeric(t(y) %*% solve(S) %*% y),
       mean = sum(y)/(0.5 + n), sd = sqrt(1/(0.5 + n)))
}

test_that("SMC() runs each weighting as the function it stands for, and the refusals", {

  recipe = suppressMessages(ilike::compile(backward_file()))
  # the same run as the existing functions (same seed)
  expect_identical(as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "marginal", number_of_particles = 50, seed = 1))),
                   as.numeric(suppressMessages(ilike::SMC_marginal(recipe, algorithm = "marginal", number_of_particles = 50, seed = 1))))
  expect_identical(as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "invariant", number_of_particles = 50, seed = 1))),
                   as.numeric(suppressMessages(ilike::SMC_with_MCMC(recipe, algorithm = "invariant", number_of_particles = 50, seed = 1))))
  # without a weighting: a kernel is marginal SMC (lang_marginal_smc.ilike's sections have none)
  marginal = suppressMessages(ilike::compile(system.file("extdata", "lang_marginal_smc.ilike", package = "ilike")))
  expect_identical(as.numeric(suppressMessages(ilike::SMC(marginal, algorithm = "fixed", number_of_particles = 50, seed = 1))),
                   as.numeric(suppressMessages(ilike::SMC_marginal(marginal, algorithm = "fixed", number_of_particles = 50, seed = 1))))
  # weighting = backward runs (a short run)
  expect_true(is.finite(as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "langevin", number_of_particles = 50, seed = 1)))))
  # (TW-S2) rejuvenation moves beside the kernel run; not with marginal weighting
  expect_true(is.finite(as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "rejuvenated", number_of_particles = 50, seed = 1)))))
  expect_error(suppressMessages(ilike::SMC(recipe, algorithm = "rejuvenated", weighting = "marginal", number_of_particles = 50, seed = 1)),
               "rejuvenat")
  # the other functions refuse the weightings they do not run
  expect_error(suppressMessages(ilike::SMC_with_MCMC(recipe, algorithm = "random_walk", number_of_particles = 50, seed = 1)),
               "run it with SMC\\(\\)")
  expect_error(suppressMessages(ilike::SMC_marginal(recipe, algorithm = "random_walk", number_of_particles = 50, seed = 1,
                                                    weighting = "invariant")), "run it with SMC\\(\\)")
  # the language
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  lines = readLines(backward_file())
  writeLines(sub("weighting = backward$", "weighting = sideways", lines), f)
  expect_error(ilike::compile(f), "weighting is invariant, marginal or backward")
  writeLines(sub("weighting = backward(reverse)", "weighting = backward(other)", lines, fixed = TRUE), f)
  expect_error(ilike::compile(f), "the backward kernel is reverse")
})

test_that("weighting = backward: parallel = TRUE gives exactly the sequential run", {
  # the draws keep one stream; the work at each particle (the target, the
  # kernel's gradients and densities) is shared between threads. A symmetric
  # kernel, a gradient-based one, one whose covariance depends on the point,
  # and a twisted one with its pilot runs
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "smc_backward_par"), recursive = TRUE), add = TRUE)
  writeLines(c("model { sigma ~ gamma(2, 1)", "  for (i in 1:3) y[i] ~ norm(0, sigma) }", "data { y = [0.5, -1.2, 0.8] }",
               "algorithm metric {", "  weighting = backward", "  kernel = langevin(sigma, 1, 0.3, expanded_mean = TRUE)",
               "  sequence = annealing(power, [0, 0.1, 0.5, 1])", "}"), f)
  recipe = suppressMessages(ilike::compile(backward_file()))
  metric = suppressMessages(ilike::compile(f))
  controlled = suppressMessages(ilike::compile(system.file("extdata", "lang_smc_controlled.ilike", package = "ilike")))
  run = function(recipe, algorithm, parallel) {
    unlink("smc_backward_par", recursive = TRUE)
    z = suppressMessages(ilike::SMC(recipe, algorithm = algorithm, number_of_particles = 200, seed = 2, parallel = parallel,
                                    results_name = "smc_backward_par"))
    output = ilike::load_smc_output("smc_backward_par")
    output$Time = NULL
    list(as.numeric(z), output)
  }
  for (case in list(list(recipe, "random_walk"), list(recipe, "langevin"), list(metric, "metric"),
                    list(controlled, "controlled")))
    expect_identical(run(case[[1]], case[[2]], TRUE), run(case[[1]], case[[2]], FALSE))
  # rejuvenation moves draw as they evaluate: in chunks of grain_size
  # particles, each with its own stream (200 particles, chunks of 64)
  expect_no_warning(parallel <- run(recipe, "rejuvenated", TRUE))
  expect_identical(parallel, run(recipe, "rejuvenated", FALSE))
  expect_error(ilike::SMC(recipe, algorithm = "rejuvenated", number_of_particles = 20, grain_size = 0), "grain_size")
})

test_that("weighting = backward: the evidence is unbiased with a random walk and with an unadjusted Langevin kernel (and marginal SMC with it)", {

  skip_on_cran() # 60 short runs and one long one
  recipe = suppressMessages(ilike::compile(backward_file()))
  exact = backward_exact()
  # on the scale of Z: E[Z-hat] = Z, for any forward kernel with a density
  # (and marginal SMC with the Langevin kernel, allowed with TW-S1)
  # (TW-S2: and with rejuvenation moves)
  for (algorithm in c("random_walk", "langevin", "marginal", "rejuvenated")) {
    z = sapply(1:30, function(s) exp(as.numeric(suppressMessages(
      ilike::SMC(recipe, number_of_particles = 200, algorithm = algorithm, seed = s))) - exact$log_evidence))
    expect_lt(abs(mean(z) - 1), 3*sd(z)/sqrt(length(z)))
  }
  # the posterior of theta[1] + theta[2]
  on.exit(unlink("smc_backward", recursive = TRUE), add = TRUE)
  suppressMessages(ilike::SMC(recipe, number_of_particles = 2000, algorithm = "random_walk", seed = 1, results_name = "smc_backward"))
  output = ilike::load_smc_output("smc_backward")
  last = output[output$Target == max(output$Target), ]
  first = last[last$Dimension == 1, ]
  second = last[last$Dimension == 2, ]
  w = exp(first$LogWeight - max(first$LogWeight)); w = w/sum(w)
  s = first$Value + second$Value
  m = sum(w*s)
  expect_equal(m, exact$mean, tolerance = 0.05)
  expect_equal(sqrt(sum(w*(s - m)^2)), exact$sd, tolerance = 0.1)
})

# (C2240) A kernel on the model's scale can step outside the prior's support
# (a uniform or gamma prior). The backward kernel is then cut to the support:
# without that the evidence was too small (here 0.6 to 0.8 of its value).
test_that("weighting = backward: the evidence is unbiased when the kernel can leave the prior's support", {

  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  section = function(name, ...) c(paste("algorithm", name, "{"), "  weighting = backward", paste0("  ", c(...)),
                                  "  sequence = annealing(power, [0, 0.25, 0.5, 1])", "}")
  model = function(prior) {
    writeLines(c("data { y = 1.5 }", "model {", paste("  u ~", prior), "  y ~ norm(u, 1)", "}",
                 section("walk", "kernel = norm_rw(u, 1)"), section("langevin", "kernel = langevin(u, 1, 0.5)"),
                 section("twisted", "kernel = norm_rw(u, 0.5)", "twisting = controlled(iterations = 1)")), f)
    suppressMessages(ilike::compile(f))
  }
  evidence = function(recipe, algorithm, seed, ...)
    as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = algorithm, number_of_particles = 200, seed = seed, ...)))
  uniform = model("unif(0, 3)")
  # only these priors are marked: a normal prior's runs are as before
  expect_true("prior_supports" %in% names(uniform$algorithms$walk))
  expect_false("prior_supports" %in% names(model("norm(0, 1)")$algorithms$walk))
  # the extra draws come in chunks with their own streams
  for (algorithm in c("walk", "langevin"))
    expect_identical(evidence(uniform, algorithm, 1, parallel = TRUE), evidence(uniform, algorithm, 1))

  skip_on_cran() # 250 short runs
  exact = log(integrate(function(u) dnorm(1.5, u)/3, 0, 3)$value)
  for (algorithm in c("walk", "langevin", "twisted")) {
    z = exp(sapply(1:50, function(s) evidence(uniform, algorithm, s)) - exact)
    expect_lt(abs(mean(z) - 1), 3*sd(z)/sqrt(length(z)), label = algorithm)
  }
  positive = model("gamma(2, 1)")
  exact = log(integrate(function(u) dgamma(u, 2, 1)*dnorm(1.5, u), 0, Inf)$value)
  for (algorithm in c("walk", "langevin")) {
    z = exp(sapply(1:50, function(s) evidence(positive, algorithm, s)) - exact)
    expect_lt(abs(mean(z) - 1), 3*sd(z)/sqrt(length(z)), label = paste("gamma,", algorithm))
  }
})

# (C2260) The same where the likelihood is zero in places. A statement such as
# y ~ unif(u - 1, u + 1) is known to have zeros; any other likelihood is
# corrected from the first zero a run meets, and costs nothing until then.
test_that("weighting = backward: the evidence is unbiased where the likelihood is zero in places, at no cost elsewhere", {

  f = tempfile(fileext = ".ilike")
  on.exit({ unlink(f); Sys.unsetenv("ILIKE_TEST_LOUD") }, add = TRUE)
  section = c("algorithm walk {", "  weighting = backward", "  kernel = norm_rw(u, 1)", "  sequence = annealing(power, [0, 0.25, 0.5, 1])", "}")
  model = function(likelihood, extra = NULL) {
    writeLines(c("data { y = 1.5 }", "model {", "  u ~ norm(0, 1)", likelihood, "}", extra, section), f)
    suppressMessages(ilike::compile(f))
  }
  # a likelihood written by the user, which prints a line at each evaluation
  written = function(value) model("  factor lik = cpp::ll", c("cpp {",
    "double ll(const Parameters &parameters, const Data &data) {", "  if (std::getenv(\"ILIKE_TEST_LOUD\")) Rprintf(\"L\\n\");",
    "  double u = parameters[\"u\"](0), y = data[\"y\"](0);", paste0("  return ", value, ";"), "}", "}"))
  evidence = function(recipe, seed, ...) as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "walk", number_of_particles = 200, seed = seed, ...)))
  evaluations = function(recipe) {
    Sys.setenv(ILIKE_TEST_LOUD = "1")
    lines = utils::capture.output(evidence(recipe, 1))
    Sys.unsetenv("ILIKE_TEST_LOUD")
    sum(lines == "L")
  }
  known = model("  y ~ unif(u - 1, u + 1)")
  expect_identical(known$algorithms$walk$likelihood_supports, "u")
  expect_null(model("  y ~ norm(u, 1)")$algorithms$walk$likelihood_supports)
  expect_identical(evidence(known, 1, parallel = TRUE), evidence(known, 1))
  # never zero: one evaluation at each particle of the three generations
  expect_equal(evaluations(written("dnorm(y, u, 1.0)")), 600)
  zeros = written("(std::fabs(y - u) < 1.0) ? -std::log(2.0) : -std::numeric_limits<double>::infinity()")
  expect_gt(evaluations(zeros), 600)

  skip_on_cran() # 100 short runs
  exact = log(0.5*(pnorm(2.5) - pnorm(0.5)))
  for (recipe in list(known, zeros)) {
    z = exp(sapply(1:50, function(s) evidence(recipe, s)) - exact)
    expect_lt(abs(mean(z) - 1), 3*sd(z)/sqrt(length(z)))
  }
})

# (C2870) with moves beside the kernel, each step's moved copies were kept among the stored generations: more
# than two stopped the run, and the ancestors written were 1, 2, 3, ...
test_that("a backward sampler with moves: any number of stored generations, and the particles' ancestors", {
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 1.3 }", "model {", "  a ~ norm(0, 2)", "  b ~ norm(0, 1)", "  c ~ norm(0, 1)", "  y ~ norm(a + b + c, 0.6)", "}", "algorithm s {", "  weighting = backward",
               "  kernel = norm_rw(a, 0.5)", "  move m = metropolis(norm_rw(b, 0.5))", "  sequence = annealing(power, [0, 0.1, 0.2, 0.4, 0.7, 1])", "}"), f)
  folder = tempfile()
  dir.create(folder)
  on.exit(unlink(c(f, folder), recursive = TRUE))
  recipe = ilike::compile(f)
  runs = lapply(c(2, 3, 4, 50), function(store)
  {
    name = paste0("s", store)
    value = ilike::SMC(recipe, number_of_particles = 40, seed = 2, results_name = name, results_path = folder, smc_iterations_to_store = store)
    o = ilike::load_smc_output(file.path(folder, name))
    list(value = as.numeric(value), o = o[, setdiff(names(o), "Time")])
  })
  for (run in runs[-1])
    expect_identical(run, runs[[1]])
  o = runs[[1]]$o
  expect_equal(max(o$Target), 5)
  # c is never changed, so it shows whose copy each particle is
  c_at = function(t) { g = o[(o$Target == t) & (o$ParameterName == "c"), ]; g[order(g$Particle), ] }
  for (t in 2:5)
    expect_equal(c_at(t)$Value, c_at(t - 1)$Value[c_at(t)$AncestorIndex])
})
