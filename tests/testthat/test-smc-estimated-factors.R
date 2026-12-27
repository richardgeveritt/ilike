# Marginal SMC and SMC with weighting = backward beside an estimated factor
# (owner, 2026-12-27: in 0.1). Both target p(theta) psi(u) Lhat(theta, u)^t, u
# the estimate's own random numbers. Marginal: a new particle draws u afresh, so
# psi(u) cancels. Backward: with L(theta' | theta) psi(u') as the backward
# kernel all of psi cancels, provided that the ancestor's estimate is the one its
# own weight used: drawn again, one step would put E[Lhat^t] E[Lhat^-t] into the
# evidence, a factor of about exp(0.8) at the 5 points used here.

# theta ~ N(0, 1) and y = 1.5 ~ N(theta/2, 1.25) once u (or the simulation's noise) is integrated out
estimated_nested = function(line) c("data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)", line, "  u ~ norm(0.5*theta, 1)", "  y ~ norm(u, 0.5)", "}")
estimated_simulated = function(kind, sd) c("data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)", paste0("  factor f = sbi(", kind, ", simulate = cpp::sim, data = y)"), "}", "cpp {",
  "Data sim(RandomNumberGenerator &rng, const Parameters &p) {",
  paste0("  return Data(\"y\", arma::mat(1, 1, arma::fill::value(rnorm(rng, 0.5*p[\"theta\"][0], ", sd, ")))); }"), "}")
estimated_models = list(
  is = estimated_nested("  integrate u with is(points = 5)"),
  smc = estimated_nested("  integrate u with smc(particles = 10, move = metropolis(norm_rw(u, 1)), termination = iterations(2), sequence = annealing(power, [0, 0.5, 1]))"),
  laplace = estimated_nested("  integrate u with laplace()"),
  # (a Gaussian kernel of sd 0.5 on a simulation of sd 1)
  abc = estimated_simulated("gaussian_abc(number_of_points = 5, tolerance_variable = epsilon, tolerance = 0.5)", "1.0"),
  # (the unbiased estimate of a normal density, so its mean is the simulator's own)
  sl = estimated_simulated("sl(10, unbiased = true)", "std::sqrt(1.25)"))

estimated_runs = function(file, weighting, variable, seeds)
{
  recipe = suppressMessages(ilike::compile(file))
  sampler = if (weighting == "marginal") ilike::SMC_marginal else ilike::SMC
  rowMeans(sapply(seeds, function(seed) {
    directory = tempfile("estimated")
    on.exit(unlink(directory, recursive = TRUE))
    z = as.numeric(suppressMessages(sampler(recipe, number_of_particles = 2000, results_name = basename(directory), results_path = dirname(directory), seed = seed)))
    o = as.data.frame(ilike::load_smc_output(directory))
    o = o[(o$ParameterName == variable) & (o$Target == max(o$Target)), ]
    w = exp(o$LogWeight - max(o$LogWeight)); w = w/sum(w)
    m = sum(w*o$Value)
    c(z, m, sqrt(sum(w*o$Value^2) - m^2))
  }))
}

estimated_compare = function(lines, variable, exact, scale, directory = tempdir(), label)
  for (weighting in c("marginal", "backward"))
  {
    file = tempfile("estimated", directory, ".ilike")
    writeLines(c(lines, "algorithm a {", paste0("  weighting = ", weighting), paste0("  kernel = norm_rw(", variable, ", ", scale, ")"),
                 "  sequence = annealing(power, [0, 0.3, 0.6, 1])", "}"), file)
    found = estimated_runs(file, weighting, variable, 1:4)
    unlink(file)
    # (backward weighting is the noisier: its weights hold the kernel's reverse, not the mixture)
    bound = if (weighting == "marginal") c(0.04, 0.06, 0.06) else c(0.15, 0.15, 0.15)
    expect_lt(abs(found[1] - exact[1]), bound[1], label = paste(label, weighting, "log evidence error"))
    expect_lt(abs(found[2] - exact[2])/exact[3], bound[2], label = paste(label, weighting, "mean error"))
    expect_lt(abs(found[3]/exact[3] - 1), bound[3], label = paste(label, weighting, "sd error"))
  }

test_that("marginal and backward SMC with a variable integrated out, ABC and a synthetic likelihood: the exact evidence and posterior", {
  skip_on_cran()
  precision = 1 + 0.25/1.25
  exact = c(dnorm(1.5, 0, sqrt(1.25 + 0.25), log = TRUE), (0.5*1.5/1.25)/precision, sqrt(1/precision))
  for (kind in names(estimated_models))
    estimated_compare(estimated_models[[kind]], "theta", exact, 0.8, label = kind)
})

test_that("marginal and backward SMC with a filter: the evidence and posterior from the exact likelihood", {
  skip_on_cran()
  directory = tempfile("estimated_filters")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  file.copy(system.file("extdata", "test_algorithmic_inner_ssm.ilike", package = "ilike"), file.path(directory, "inner.ilike"))
  outer = function(factor) c('import "inner.ilike" as inner', "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ unif(0, 1)", paste0("  factor f = ", factor), "}")
  # the likelihood in R: x[1] ~ N(0, 1), x[t] ~ N(a x[t - 1], 0.5), y[t] ~ N(x[t], 1) (variances)
  log_likelihood = function(a) {
    m = 0; P = 1; total = 0
    for (y in c(0.5, 1, 0.2, -0.3, 0.8))
    {
      total = total + dnorm(y, m, sqrt(P + 1), log = TRUE)
      K = P/(P + 1)
      m = a*(m + K*(y - m)); P = a^2*(1 - K)*P + 0.5
    }
    total
  }
  a = seq(0.0005, 0.9995, by = 0.001)
  l = sapply(a, log_likelihood)
  w = exp(l - max(l))
  mean_a = sum(w*a)/sum(w)
  exact = c(log(mean(w)) + max(l), mean_a, sqrt(sum(w*a^2)/sum(w) - mean_a^2))
  for (factor in c("pf(inner, particles = 10)", "kf(inner)"))
    estimated_compare(outer(factor), "a", exact, 0.2, directory, factor)
})

test_that("marginal and backward SMC refuse a sequence that changes the estimate itself", {
  for (weighting in c("marginal", "backward"))
  {
    f = tempfile(fileext = ".ilike")
    writeLines(c(sub("0.5)$", "s)", estimated_models$is), "algorithm a {", paste0("  weighting = ", weighting), "  kernel = norm_rw(theta, 0.8)", "  sequence = parameter(s, [3, 1, 0.5])", "}"), f)
    sampler = if (weighting == "marginal") ilike::SMC_marginal else ilike::SMC
    expect_error(suppressMessages(sampler(ilike::compile(f), number_of_particles = 10, seed = 1)), "sequence = annealing", fixed = TRUE)
    unlink(f)
  }
})
