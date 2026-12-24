# (NS, dev/algorithms/smc.md V4) nested sampling as SMC (Salomone, South, Drovandi, Kroese & Johansen,
# arXiv-1805.03924): sequence = nested_sampling(l) with target = cess(alpha) and termination = remaining(eps);
# the evidence and the weighted posterior sample, every power of the likelihood after the run, the unbiased
# double run; and (NS-E) the estimator names shared by SMC_with_MCMC and IENKI, with path sampling for SMC.

ns_y = c(0.8, 1.6, 0.3, 1.1, 2.0)
# theta ~ N(0, 1), y_i ~ N(theta, 1): log Z_beta for the likelihood to the power beta
ns_log_z = function(beta) {
  n = length(ns_y); a = 1 + beta*n; b = beta*sum(ns_y)
  -0.5*beta*n*log(2*pi) - 0.5*beta*sum(ns_y^2) + 0.5*b^2/a - 0.5*log(a)
}
ns_recipe = function(extra = character(0), sequence = "nested_sampling(l)", target = "cess(0.37)", termination = "remaining(1e-4)",
                     particles = 1000) {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(paste0("data { y = [", paste(ns_y, collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 1)",
               "  for (i in 1:5) y[i] ~ norm(theta, 1)", "}", "algorithm ns {",
               "  move = metropolis(norm_rw(theta, 0.5), smc_adapt = gaussian(2.38))", "  termination = iterations(10)",
               paste0("  sequence = ", sequence), if (!is.null(target)) paste0("  target = ", target),
               if (!is.null(termination)) paste0("  termination = ", termination), paste0("  particles = ", particles), extra, "}"), f)
  ilike::compile(f)
}

test_that("nested_sampling: the evidence, the posterior and every power of the likelihood; refusals", {
  r = ns_recipe()
  # (measured: log Z -6.917 against -6.937, 11 steps, 0.09 s; 10 seeds: mean -6.934, sd 0.029)
  z = suppressMessages(ilike::SMC_with_MCMC(r, algorithm = "ns", seed = 1))
  expect_equal(as.numeric(z), ns_log_z(1), tolerance = 0.02)
  expect_true(all(diff(attr(z, "levels")) > 0))
  expect_lt(attr(z, "log_prior_mass"), -5)
  w = ilike::nested_sampling_weights(z, beta = c(1, 0.5))
  expect_equal(sum(w$weight_1), 1)
  expect_equal(unname(attr(w, "log_evidence")[1]), as.numeric(z))
  # (measured: posterior mean 0.971 against 0.967; at beta = 0.5, log Z -3.845 against -3.847 and mean 0.835
  # against 0.829)
  expect_equal(sum(w$theta*w$weight_1), sum(ns_y)/(1 + length(ns_y)), tolerance = 0.03)
  expect_equal(unname(attr(w, "log_evidence")[2]), ns_log_z(0.5), tolerance = 0.02)
  expect_equal(sum(w$theta*w$weight_0.5), 0.5*sum(ns_y)/(1 + 0.5*length(ns_y)), tolerance = 0.03)
  # the unbiased double run: NS-SMC on the adaptive run's levels
  u = suppressMessages(ilike::SMC_with_MCMC(r, algorithm = "ns", seed = 1, unbiased = TRUE))
  expect_equal(attr(u, "log_evidence_adaptive"), as.numeric(z))
  expect_equal(as.numeric(u), ns_log_z(1), tolerance = 0.03)
  # refusals: no termination; remaining() without nested sampling; objective = posterior; another estimator
  expect_error(suppressMessages(ilike::SMC_with_MCMC(ns_recipe(termination = NULL), algorithm = "ns", seed = 1)),
               "needs a termination")
  expect_error(suppressMessages(ilike::SMC_with_MCMC(ns_recipe(sequence = "annealing(power, [0, 1])"), algorithm = "ns", seed = 1)),
               "remaining\\(…\\) is the stopping rule")
  expect_error(ns_recipe(sequence = "nested_sampling(l, objective = posterior)"), "objective = … is an option")
  expect_error(suppressMessages(ilike::SMC_with_MCMC(r, algorithm = "ns", seed = 1, estimator = "path")), "nested sampling's")
  expect_error(ilike::nested_sampling_weights(-1), "nested_sampling")
})

test_that("estimator = path and corrected_path in SMC_with_MCMC; the names shared with IENKI", {
  r = ns_recipe(sequence = "annealing(power, [0, 1])", target = "cess(0.9)", termination = NULL)
  product = suppressMessages(ilike::SMC_with_MCMC(r, algorithm = "ns", seed = 1, number_of_particles = 300))
  path = suppressMessages(ilike::SMC_with_MCMC(r, algorithm = "ns", seed = 1, number_of_particles = 300, estimator = "path"))
  # the product estimate is the attribute (not the same run as without a record: a record keeps the generations
  # rich, which draw their random numbers in another order than flat ones)
  expect_equal(attr(path, "log_evidence_product"), ns_log_z(1), tolerance = 0.03)
  expect_equal(as.numeric(product), ns_log_z(1), tolerance = 0.03)
  expect_equal(attr(path, "estimator"), "path")
  expect_null(attr(product, "estimator"))
  expect_error(suppressMessages(ilike::SMC_with_MCMC(r, algorithm = "ns", seed = 1, estimator = "gaussian")), "estimator of IENKI")
  expect_error(suppressMessages(ilike::SMC_with_MCMC(r, algorithm = "ns", seed = 1, estimator = "trapezoid")), "not known")
  # ienki_abc: estimator = name gives the integer estimator_type's run
  g = tempfile(fileext = ".ilike")
  on.exit(unlink(g), add = TRUE)
  writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  factor obs = linear_gaussian(y, theta, 1, 1)", "}",
               "algorithm e {", "  sequence = annealing(power, [0, 0.25, 0.5, 0.75, 1])", "  estimator = path", "}"), g)
  re = ilike::compile(g)
  # the section's estimator = path is IENKI(estimator = "path")
  expect_identical(suppressMessages(ilike::IENKI(re, number_of_ensemble_members = 200, seed = 1)),
                   suppressMessages(ilike::IENKI(re, number_of_ensemble_members = 200, seed = 1, estimator = "path")))
  expect_error(suppressMessages(ilike::IENKI(re, number_of_ensemble_members = 200, seed = 1, estimator = "trapezoid")), "not known")
  skip_on_cran()
  # (measured, 5 seeds of 1000 particles: product -6.935 (sd 0.024), path -6.973 (0.030), corrected_path -6.918
  # (0.028), against -6.937; IENKI with 2000 members: product -1.525, gaussian -1.526, unbiased_gaussian -1.525,
  # path -1.485, corrected_path -1.481, against -1.516)
  for (e in c("path", "corrected_path"))
    expect_equal(as.numeric(suppressMessages(ilike::SMC_with_MCMC(r, algorithm = "ns", seed = 1, estimator = e))), ns_log_z(1), tolerance = 0.02)
  exact = -0.5*log(2*pi) - 0.5*log(2) - 0.25
  for (e in c("product", "gaussian", "unbiased_gaussian", "path", "corrected_path"))
    expect_equal(as.numeric(suppressMessages(ilike::IENKI(re, number_of_ensemble_members = 2000, seed = 1, estimator = e))), exact, tolerance = 0.05)
})

test_that("nested_sampling: the paper's spike and slab, where annealing fails", {
  skip_on_cran()
  # L = 0.1 phi_0.1 + 0.9 phi_0.01 in ten dimensions, on the uniform prior on [-1, 1]^10 (Z = 2^-10 to 1e-9)
  # (measured, 1000 particles, 50 moves a step: 0.78e-3, 1.17e-3, 0.77e-3 with three seeds, 56 steps, 2.3 s;
  # annealing with ess(0.999): 1.1e-4 and 1.0e-4, an order too small, as in the paper)
  d = 10
  ss = paste0("(", paste0("x[", 1:d, "]^2", collapse = " + "), ")")
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("model {", paste0("  for (j in 1:", d, ") x[j] ~ unif(-1, 1)"),
               paste0("  factor spike += log(0.1*exp(-0.5*", ss, "/0.01 - ", d, "*log(0.1*2.506628275)) + 0.9*exp(-0.5*", ss,
                      "/0.0001 - ", d, "*log(0.01*2.506628275)))"), "}",
               "algorithm ns {", paste0("  move = metropolis(mvnorm_rw(x, 0.01*diag(", d, ")), smc_adapt = gaussian(2.38))"),
               "  termination = iterations(50)", "  sequence = nested_sampling(l)", "  target = cess(0.37)", "  termination = remaining(1e-5)",
               "  particles = 1000", "}"), f)
  z = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f), algorithm = "ns", seed = 1))
  expect_equal(exp(as.numeric(z)), 2^-10, tolerance = 0.35)
})

# (C581) a level that leaves no particle (tied particles, which no level splits) is not taken: the bisection goes back
# to its last level with a non-negative score, and when that is the current one the run stops there
test_that("level sets with tied particles: no collapse, the run stops", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  section = function(name, sequence, termination) c(paste0("algorithm ", name, " {"), "  move = metropolis(norm_rw(theta, 1))",
    "  termination = iterations(2)", paste0("  sequence = ", sequence), "  target = cess(0.4)", paste0("  termination = ", termination),
    "  particles = 5", "}")
  writeLines(c("model {", "  theta ~ norm(0, 10)", "  factor bumps += -0.5*theta^2", "}",
               section("ce", "level_set(gamma)", "stable(1e-3, 2)"), section("ns", "nested_sampling(gamma)", "remaining(1e-12)")), f)
  r = ilike::compile(f)
  d = tempfile()
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  # (before C581, with these five particles every weight of the eighth target was +Inf)
  suppressMessages(ilike::SMC_with_MCMC(r, algorithm = "ce", results_name = "x", results_path = d, seed = 1))
  o = ilike::load_smc_output(file.path(d, "x"))
  expect_false(any(is.nan(o$LogWeight) | (o$LogWeight == Inf)))
  expect_message(z <- ilike::SMC_with_MCMC(r, algorithm = "ns", seed = 1), "could not be placed")
  expect_true(is.finite(as.numeric(z)))
})
