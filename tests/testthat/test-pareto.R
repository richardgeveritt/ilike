# (dev/algorithms/smc.md P7) the Pareto k-hat diagnostic of importance
# weights (Vehtari et al., "Pareto smoothed importance sampling", JMLR 2024):
# the C++ fit against an R transcription of the paper's reference code,
# against weights with a known tail, and as load_smc_output's ParetoK column.

# The paper's reference code (Zhang & Stephens' estimator with the weakly
# informative prior), written out in R as a check on the C++.
pareto_k_reference = function(log_weights)
{
  lw = log_weights[is.finite(log_weights)]
  S = length(lw)
  M = ceiling(min(0.2*S, 3*sqrt(S)))
  lw = sort(lw, decreasing = TRUE)
  x = sort(exp(lw[1:M] - lw[1]) - exp(lw[M + 1] - lw[1]))
  n = length(x)
  m = 30 + floor(sqrt(n))
  x_star = x[floor(n/4 + 0.5)]
  theta = 1/x[n] + (1 - sqrt(m/(seq_len(m) - 0.5)))/3/x_star
  l_theta = n*vapply(theta, function(t) { k = mean(log1p(-t*x)); log(-t/k) - k - 1 }, numeric(1))
  w = exp(l_theta - max(l_theta))
  theta_hat = sum(theta*w)/sum(w)
  k = mean(log1p(-theta_hat*x))
  (n*k + 0.5*10)/(n + 10)
}

# (P7 stage 3) The reference code's smoothing (psis_smooth_tail and its
# caller): the M largest log weights replaced by the fitted generalised
# Pareto distribution's quantiles at (z - 1/2)/M above the cut-off, the
# scale from the fit before the prior's shrinkage, truncated at the largest.
pareto_smooth_reference = function(log_weights)
{
  S = length(log_weights)
  M = ceiling(min(0.2*S, 3*sqrt(S)))
  largest = max(log_weights)
  l = log_weights - largest
  ord = order(l, decreasing = TRUE)
  cutoff = max(l[ord[M + 1]], log(.Machine$double.xmin))
  x = sort(exp(l[ord[1:M]]) - exp(cutoff))
  n = M
  m = 30 + floor(sqrt(n))
  x_star = x[floor(n/4 + 0.5)]
  theta = 1/x[n] + (1 - sqrt(m/(seq_len(m) - 0.5)))/3/x_star
  l_theta = n*vapply(theta, function(t) { k = mean(log1p(-t*x)); log(-t/k) - k - 1 }, numeric(1))
  w = exp(l_theta - max(l_theta))
  theta_hat = sum(theta*w)/sum(w)
  k = mean(log1p(-theta_hat*x))
  sigma = -k/theta_hat
  k = (n*k + 0.5*10)/(n + 10)
  p = (seq_len(M) - 0.5)/M
  l[rev(ord[1:M])] = pmin(log(sigma*expm1(-k*log1p(-p))/k + exp(cutoff)), 0)
  l + largest
}

test_that("Pareto k-hat: the C++ fit agrees with the reference code", {
  set.seed(1)
  cases = list(rnorm(37), rnorm(100, sd = 2), -log(runif(1000))*0.6, rlnorm(500), rt(4000, 3))
  for (lw in cases)
    expect_equal(ilike:::do_pareto_k_hat(lw), pareto_k_reference(lw), tolerance = 1e-10)
  # weights of zero (log -inf) are left out
  lw = c(cases[[2]], rep(-Inf, 20))
  expect_equal(ilike:::do_pareto_k_hat(lw), pareto_k_reference(cases[[2]]), tolerance = 1e-10)
  # the scale of the weights does not matter
  expect_equal(ilike:::do_pareto_k_hat(cases[[3]] + 50), ilike:::do_pareto_k_hat(cases[[3]]), tolerance = 1e-10)
})

test_that("Pareto k-hat: the tail index of exact Pareto weights, and the edge cases", {
  set.seed(2)
  # w = U^(-k) has a Pareto tail with shape k. One fit's standard error is
  # about (1 + k)/sqrt(M), M = 425 tail weights of 20,000 (0.08 at k = 0.7):
  # the mean of 20 fits is within 4 standard errors of k
  for (k in c(0.3, 0.7, 1.2))
  {
    fits = replicate(20, ilike:::do_pareto_k_hat(-k*log(runif(20000))))
    expect_lt(abs(mean(fits) - k), 4*(1 + k)/sqrt(425*20))
  }
  # bounded weights: a negative shape
  expect_lt(ilike:::do_pareto_k_hat(log(runif(20000))), 0)
  # equal weights have no tail; too few weights, NaN or +inf give NaN
  expect_equal(ilike:::do_pareto_k_hat(rep(-3, 100)), -Inf)
  expect_true(is.nan(ilike:::do_pareto_k_hat(rnorm(10))))
  expect_true(is.nan(ilike:::do_pareto_k_hat(c(rnorm(100), NaN))))
  expect_true(is.nan(ilike:::do_pareto_k_hat(c(rnorm(100), Inf))))
})

test_that("weighted Pareto k-hat (khat's target role): equal weights give the plain fit, and weights shift the tail", {
  # (P7 stage 2) the fit the target role of khat(c) uses, the CESS's weighting
  set.seed(4)
  for (lw in list(rnorm(37), rnorm(100, sd = 2), -log(runif(1000))*0.6, log(rlnorm(500)), log(abs(rt(4000, 3)))))
  {
    expect_equal(ilike:::do_weighted_pareto_k_hat(lw, rep(0, length(lw))), ilike:::do_pareto_k_hat(lw), tolerance = 1e-10)
    # the particle weights' scale does not matter
    expect_equal(ilike:::do_weighted_pareto_k_hat(lw, rep(-3.7, length(lw))), ilike:::do_pareto_k_hat(lw), tolerance = 1e-10)
  }
  # a particle of weight zero is left out
  lw = rnorm(200)
  expect_equal(ilike:::do_weighted_pareto_k_hat(c(lw, 50), c(rep(0, 200), -Inf)), ilike:::do_pareto_k_hat(lw), tolerance = 1e-10)
  # x Pareto with shape 1, particle weights proportional to 1/x: the weighted
  # distribution of x is Pareto with shape 1/(1 + 1) = 0.5
  fits = replicate(20, { x = runif(20000)^(-1); ilike:::do_weighted_pareto_k_hat(log(x), -log(x)) })
  expect_lt(abs(mean(fits) - 0.5), 0.1)
  expect_gt(mean(replicate(20, ilike:::do_pareto_k_hat(-log(runif(20000))))), 0.8)
  # too few effective particles: NaN
  expect_true(is.nan(ilike:::do_weighted_pareto_k_hat(rnorm(100), c(0, rep(-20, 99)))))
})

test_that("Pareto k-hat: load_smc_output's ParetoK column flags a proposal with too light a tail", {
  # prior N(0, 1) as the proposal; the tilt makes the target N(0, 5), so the
  # weights exp(0.4 x^2) have a Pareto tail with shape 0.8
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "pareto_heavy", "pareto_light"), recursive = TRUE), add = TRUE)
  writeLines(c("model {", "  x ~ norm(0, 1)", "  factor tilt += 0.4 * x^2", "}"), f)
  unlink("pareto_heavy", recursive = TRUE)
  ilike::IS(ilike::compile(f), results_name = "pareto_heavy", number_of_importance_points = 4000, seed = 1)
  o = ilike::load_smc_output("pareto_heavy", wide = TRUE)
  expect_true("ParetoK" %in% names(o))
  expect_equal(length(unique(o$ParetoK)), 1)
  expect_gt(o$ParetoK[1], 0.7)
  # a bounded likelihood: a light tail
  unlink("pareto_light", recursive = TRUE)
  g = tempfile(fileext = ".ilike")
  on.exit(unlink(g), add = TRUE)
  writeLines(c("data {", "  y = 1", "}", "model {", "  x ~ norm(0, 1)", "  y ~ norm(x, 1)", "}"), g)
  ilike::IS(ilike::compile(g), results_name = "pareto_light", number_of_importance_points = 4000, seed = 1)
  o = ilike::load_smc_output("pareto_light", wide = TRUE)
  expect_lt(o$ParetoK[1], 0.5)
  # the long format keeps it as an index column
  expect_true("ParetoK" %in% names(ilike::ilike_pivot_longer(o)))
})

# (dev/algorithms/smc.md P7, stage 2) khat(c) as the SMC's criteria
pareto_smc_model = function(target, resampling, particles)
{
  set.seed(3)
  y = round(rnorm(20, 1.5, 1), 3)
  c("data {", paste0("  y = [", paste(y, collapse = ", "), "]"), "}",
    "model {", "  theta ~ norm(0, 10)", "  for (i in 1:20) y[i] ~ norm(theta, 1)", "}",
    "algorithm smc {", "  move m = metropolis(norm_rw(theta, 0.3), smc_adapt = gaussian(2.38))",
    "  termination = iterations(5)", "  sequence = annealing(power, [0, 1])",
    paste0("  target = ", target), paste0("  resampling = ", resampling), paste0("  particles = ", particles), "}")
}

test_that("khat(c): the next target is where the weights' k-hat is c, and the evidence is right", {
  # resampling at every step: the accumulated weights are the step's own, so
  # each target's ParetoK (from the stored weights) is the criterion's 0.5
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "pareto_smc"), recursive = TRUE), add = TRUE)
  lines = pareto_smc_model("khat(0.5)", "ess(1)", 500)
  writeLines(lines, f)
  unlink("pareto_smc", recursive = TRUE)
  log_z = ilike::SMC_with_MCMC(ilike::compile(f), results_name = "pareto_smc", seed = 1)
  o = ilike::load_smc_output("pareto_smc", wide = TRUE)
  k = tapply(o$ParetoK, o$Target, function(x) x[1])
  n = length(k)
  # (the prior generation is not stored) every target before the last
  # (power 1) has k-hat 0.5, up to the bisection
  expect_gt(n, 1)
  expect_lt(max(abs(k[1:(n - 1)] - 0.5)), 0.01)
  expect_lte(k[n], 0.5 + 0.01)
  # the exact log evidence: y ~ N(0, I + 100 J); over seeds 1-5 the error
  # had sd 0.12, so 0.5 is about 4 sd
  y = as.numeric(strsplit(sub(".*\\[(.*)\\].*", "\\1", lines[2]), ", ")[[1]])
  S = diag(20) + 100
  exact = -0.5*(20*log(2*pi) + as.numeric(determinant(S)$modulus) + sum(y*solve(S, y)))
  expect_lt(abs(as.numeric(log_z) - exact), 0.5)
  # adaptive resampling: on the accumulated weights the schedule stalled
  # (a power repeated six times, never resampled); on the step's weights,
  # as the CESS, every target is a new power
  writeLines(pareto_smc_model("khat(0.5)", "khat(0.7)", 500), f)
  unlink("pareto_smc", recursive = TRUE)
  log_z = ilike::SMC_with_MCMC(ilike::compile(f), results_name = "pareto_smc", seed = 1)
  o = ilike::load_smc_output("pareto_smc", wide = TRUE)
  powers = as.numeric(sub("power=([^;]*);", "\\1", tapply(o$TargetParameters, o$Target, function(x) x[1])))
  expect_true(all(diff(powers) > 0))
  expect_equal(powers[length(powers)], 1)
  expect_lt(abs(as.numeric(log_z) - exact), 0.5)
})

test_that("Pareto smoothing: the C++ agrees with the reference code, and keeps the order and the largest weight", {
  set.seed(5)
  for (lw in list(rnorm(37), rnorm(100, sd = 2), -log(runif(1000))*0.6, log(rlnorm(500)), log(abs(rt(4000, 3)))))
  {
    smoothed = as.numeric(ilike:::do_pareto_smooth_log_weights(lw))
    expect_equal(smoothed, pareto_smooth_reference(lw), tolerance = 1e-10)
    # only the tail changes, it keeps the raw weights' order (the truncated
    # ones tie at the largest), and nothing exceeds the largest raw weight
    M = ceiling(min(0.2*length(lw), 3*sqrt(length(lw))))
    tail = order(lw, decreasing = TRUE)[1:M]
    expect_identical(smoothed[-tail], lw[-tail])
    expect_true(all(diff(smoothed[tail][order(lw[tail])]) >= 0))
    expect_lte(max(smoothed), max(lw))
  }
  # no tail, or too few weights: unchanged
  expect_identical(as.numeric(ilike:::do_pareto_smooth_log_weights(rep(-2, 100))), rep(-2, 100))
  lw = rnorm(20)
  expect_identical(as.numeric(ilike:::do_pareto_smooth_log_weights(lw)), lw)
})

test_that("smoothing = pareto: importance sampling and SMC smooth the weights, which the evidence then uses", {
  # a bounded weight (light tail): the evidence hardly changes
  g = tempfile(fileext = ".ilike")
  on.exit(unlink(c(g, "pareto_raw", "pareto_smoothed"), recursive = TRUE), add = TRUE)
  light = c("data {", "  y = 1", "}", "model {", "  x ~ norm(0, 1)", "  y ~ norm(x, 1)", "}")
  writeLines(light, g)
  unlink(c("pareto_raw", "pareto_smoothed"), recursive = TRUE)
  raw = ilike::IS(ilike::compile(g), results_name = "pareto_raw", number_of_importance_points = 1000, seed = 1)
  writeLines(c(light, "algorithm is {", "  smoothing = pareto", "}"), g)
  smoothed = ilike::IS(ilike::compile(g), results_name = "pareto_smoothed", number_of_importance_points = 1000, seed = 1)
  expect_false(identical(as.numeric(raw), as.numeric(smoothed)))
  expect_lt(abs(as.numeric(raw) - as.numeric(smoothed)), 0.01)
  # the stored weights are the smoothed ones: apart from the shift of
  # normalising, only the largest M = 95 differ
  w_raw = ilike::load_smc_output("pareto_raw", wide = TRUE)$LogWeight
  w_smoothed = ilike::load_smc_output("pareto_smoothed", wide = TRUE)$LogWeight
  d = w_smoothed - w_raw
  changed = sum(abs(d - median(d)) > 1e-10)
  expect_gt(changed, 0)
  expect_lte(changed, ceiling(min(0.2*1000, 3*sqrt(1000))))
  # SMC with MCMC moves: the evidence of the smoothed run is still close
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "pareto_smc"), recursive = TRUE), add = TRUE)
  lines = pareto_smc_model("cess(0.9)", "ess(0.5)", 500)
  writeLines(c(head(lines, -1), "  smoothing = pareto", "}"), f)
  unlink("pareto_smc", recursive = TRUE)
  log_z = ilike::SMC_with_MCMC(ilike::compile(f), results_name = "pareto_smc", seed = 1)
  y = as.numeric(strsplit(sub(".*\\[(.*)\\].*", "\\1", lines[2]), ", ")[[1]])
  S = diag(20) + 100
  exact = -0.5*(20*log(2*pi) + as.numeric(determinant(S)$modulus) + sum(y*solve(S, y)))
  expect_lt(abs(as.numeric(log_z) - exact), 0.5)
  # a misspelt option is refused
  writeLines(c(light, "algorithm is {", "  smoothing = pearson", "}"), g)
  expect_error(ilike::compile(g), "smoothing = pareto")
})

test_that("smoothing = pareto in the particle filter, marginal SMC and a nested importance sampler", {
  dir = tempfile(); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  # the particle filter (the linear-Gaussian model of helper-ssm.R): the
  # smoothed estimate differs from the raw one, and is close to the Kalman
  # filter's exact likelihood
  f = file.path(dir, "apf.ilike")
  writeLines(c(readLines(system.file("extdata", "lang_ssm_apf.ilike", package = "ilike")),
               "algorithm smoothed {", "  particles = 100", "  smoothing = pareto", "}"), f)
  recipe = ilike::compile(f)
  truth = kf_log_likelihood(c(0.5, 1.0, 0.2, -0.3, 0.8))
  raw = as.numeric(suppressMessages(ilike::PF(recipe, algorithm = "bootstrap", seed = 1)))
  smoothed = as.numeric(suppressMessages(ilike::PF(recipe, algorithm = "smoothed", seed = 1)))
  expect_false(identical(raw, smoothed))
  expect_lt(abs(smoothed - truth), 0.5)
  # marginal SMC (the conjugate normal model of test-smc-marginal.R)
  g = file.path(dir, "marginal.ilike")
  lines = readLines(system.file("extdata", "lang_marginal_smc.ilike", package = "ilike"))
  at = which(lines == "algorithm fixed {")
  writeLines(c(lines[1:at], "  smoothing = pareto", lines[(at + 1):length(lines)]), g)
  y = c(1.2, 0.4, 2.1, 1.5, 0.9)
  S = diag(5) + 2
  exact = -2.5*log(2*pi) - 0.5*as.numeric(determinant(S)$modulus) - 0.5*sum(y*solve(S, y))
  raw = as.numeric(suppressMessages(ilike::SMC_marginal(ilike::compile(system.file("extdata", "lang_marginal_smc.ilike", package = "ilike")),
                                                        number_of_particles = 200, algorithm = "fixed", seed = 1)))
  smoothed = as.numeric(suppressMessages(ilike::SMC_marginal(ilike::compile(g), number_of_particles = 200, algorithm = "fixed", seed = 1)))
  expect_false(identical(raw, smoothed))
  expect_lt(abs(smoothed - exact), 0.5)
  # a nested importance sampler: integrate u with is(…, smoothing = pareto);
  # y | theta ~ N(theta, 2), so y ~ N(0, 3)
  nested = function(extra) c("data {", "  y = 1.2", "}", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)",
                             "  y ~ norm(u, 1)", paste0("  integrate u with is(points = 100", extra, ")"), "}")
  h = file.path(dir, "nested.ilike")
  writeLines(nested(""), h)
  raw = as.numeric(suppressMessages(ilike::IS(ilike::compile(h), results_name = "nested_raw", results_path = dir,
                                              number_of_importance_points = 500, seed = 1)))
  writeLines(nested(", smoothing = pareto"), h)
  smoothed = as.numeric(suppressMessages(ilike::IS(ilike::compile(h), results_name = "nested_smoothed", results_path = dir,
                                                   number_of_importance_points = 500, seed = 1)))
  expect_false(identical(raw, smoothed))
  expect_lt(abs(smoothed - (-0.5*log(2*pi*3) - 1.2^2/6)), 0.2)
  writeLines(nested(", smoothing = pearson"), h)
  expect_error(suppressMessages(ilike::IS(ilike::compile(h), results_name = "nested_bad", results_path = dir,
                                          number_of_importance_points = 50, seed = 1)), "smoothing is pareto or none")
})

test_that("smoothing = pareto keeps the raw weights' k-hat as ParetoK", {
  # the same seed draws the same points, so the smoothed run's ParetoK is the
  # raw run's (fitted to the raw weights), not that of the smoothed weights
  dir = tempfile(); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  g = file.path(dir, "heavy.ilike")
  heavy = c("model {", "  x ~ norm(0, 1)", "  factor tilt += 0.4 * x^2", "}")
  writeLines(heavy, g)
  ilike::IS(ilike::compile(g), results_name = "raw", results_path = dir, number_of_importance_points = 2000, seed = 1)
  writeLines(c(heavy, "algorithm is {", "  smoothing = pareto", "}"), g)
  ilike::IS(ilike::compile(g), results_name = "smoothed", results_path = dir, number_of_importance_points = 2000, seed = 1)
  raw = ilike::load_smc_output(file.path(dir, "raw"), wide = TRUE)
  smoothed = ilike::load_smc_output(file.path(dir, "smoothed"), wide = TRUE)
  expect_gt(raw$ParetoK[1], 0.7)
  expect_equal(unique(smoothed$ParetoK), unique(raw$ParetoK), tolerance = 1e-10)
  # (the smoothed weights themselves give another value)
  expect_false(isTRUE(all.equal(ilike:::do_pareto_k_hat(smoothed$LogWeight), raw$ParetoK[1])))
})

test_that("smoothing = pareto(above = a): smooths only a generation whose raw k-hat is at least a", {
  # heavy-tailed weights (k-hat about 0.8): above = 0.5 smooths, as smoothing = pareto does; above = 1.5 does not,
  # as the raw weights; the particle filter with light-tailed (bootstrap) weights is never smoothed at above = 0.5
  dir = tempfile(); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  heavy = c("model {", "  x ~ norm(0, 1)", "  factor tilt += 0.4 * x^2", "}")
  g = file.path(dir, "heavy.ilike")
  evidence = function(section) {
    writeLines(c(heavy, section), g)
    as.numeric(suppressMessages(ilike::IS(ilike::compile(g), number_of_importance_points = 500, seed = 1)))
  }
  raw = evidence(character(0))
  always = evidence(c("algorithm is {", "  smoothing = pareto", "}"))
  expect_false(identical(raw, always))
  expect_identical(evidence(c("algorithm is {", "  smoothing = pareto(above = 0.5)", "}")), always)
  expect_identical(evidence(c("algorithm is {", "  smoothing = pareto(above = 1.5)", "}")), raw)
  f = file.path(dir, "apf.ilike")
  writeLines(c(readLines(system.file("extdata", "lang_ssm_apf.ilike", package = "ilike")),
               "algorithm above {", "  particles = 100", "  smoothing = pareto(above = 0.5)", "}"), f)
  recipe = ilike::compile(f)
  expect_identical(as.numeric(suppressMessages(ilike::PF(recipe, algorithm = "above", seed = 1))),
                   as.numeric(suppressMessages(ilike::PF(recipe, algorithm = "bootstrap", seed = 1))))
  writeLines(c(heavy, "algorithm is {", "  smoothing = pareto(above = high)", "}"), g)
  expect_error(ilike::compile(g), "a is a number")
})

test_that("all_of(c1, c2): the smallest score; the same as one criterion when both are the same", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "pareto_all"), recursive = TRUE), add = TRUE)
  run = function(target, resampling) {
    writeLines(pareto_smc_model(target, resampling, 500), f)
    unlink("pareto_all", recursive = TRUE)
    log_z = as.numeric(suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f), results_name = "pareto_all", seed = 1)))
    o = ilike::load_smc_output("pareto_all", wide = TRUE)
    list(log_z = log_z, targets = length(unique(o$Target)))
  }
  # a criterion combined with itself is that criterion, in either role
  expect_identical(run("all_of(cess(0.9), cess(0.9))", "ess(0.5)"), run("cess(0.9)", "ess(0.5)"))
  expect_identical(run("cess(0.9)", "all_of(ess(0.5), ess(0.5))"), run("cess(0.9)", "ess(0.5)"))
  # every step accepted by both: at least as many targets as either alone
  # (k-hat alone takes two steps here: the increments are bounded)
  both = run("all_of(khat(0.5), cess(0.9))", "all_of(ess(0.5), khat(0.7))")
  expect_gte(both$targets, run("khat(0.5)", "ess(0.5)")$targets)
  expect_gte(both$targets, run("cess(0.9)", "ess(0.5)")$targets)
  lines = pareto_smc_model("cess(0.9)", "ess(0.5)", 500)
  y = as.numeric(strsplit(sub(".*\\[(.*)\\].*", "\\1", lines[2]), ", ")[[1]])
  S = diag(20) + 100
  exact = -0.5*(20*log(2*pi) + as.numeric(determinant(S)$modulus) + sum(y*solve(S, y)))
  expect_lt(abs(both$log_z - exact), 0.5)
  # refusals: one criterion, a named argument
  writeLines(pareto_smc_model("all_of(cess(0.9))", "ess(0.5)", 500), f)
  expect_error(ilike::compile(f), "at least two criteria")
  writeLines(pareto_smc_model("all_of(a = cess(0.9), khat(0.5))", "ess(0.5)", 500), f)
  expect_error(ilike::compile(f), "unnamed")
})

test_that("smoothing = pareto in SMC^2's filters keeps the raw k-hat in their compact records", {
  # the inner filter of SMC^2 (the model of test-smc2.R) smoothed: its files'
  # ParetoK is the raw weights' k-hat, kept in each stored state's record, not
  # the k-hat of the smoothed weights written
  set.seed(4); n = 5; x = numeric(n); x[1] = rnorm(1)
  for (t in 2:n) x[t] = 0.7*x[t-1] + rnorm(1, 0, sqrt(0.5))
  y = round(x + rnorm(n), 3)
  d = tempfile(); dir.create(d)
  on.exit(unlink(c(d, "pareto_smc2"), recursive = TRUE), add = TRUE)
  writeLines(c("model {", "  x ~ norm(0, 1)", "  transition x = linear_gaussian(matrix = cpp::transition_matrix, covariance = 0.5)",
               "  factor obs = density(log = cpp::meas)",
               paste0("  time = ssm(index = i, first_index = 0, last_index = ", n - 1, ", time = t, initial_time = 0,"),
               "             time_difference = dt, time_step = 1, predictions_per_update = 1)", "}", "cpp {",
               "arma::mat transition_matrix(const Parameters &parameters) { arma::mat A(1, 1); A(0, 0) = parameters[\"a\"][0]; return A; }",
               "double meas(const Parameters &parameters, const Data &data) { return dnorm(data[\"y\"][0], parameters[\"x\"][0], 1.0); }",
               "}", "algorithm filter {", "  particles = 30", "  smoothing = pareto", "}"), file.path(d, "inner.ilike"))
  writeLines(c("import \"inner.ilike\" as inner", paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {",
               "  a ~ unif(-1, 1)", "  factor filter = pf(inner)", "}", "algorithm smc {", "  move m = metropolis(norm_rw(a, 0.3))",
               "  termination = iterations(2)",
               paste0("  sequence = data(fraction, [", paste(format((0:n)/n, digits = 15), collapse = ", "), "], factors = [filter], anneal = false)"),
               "  particles = 30", "}"), file.path(d, "smc2.ilike"))
  suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d, "smc2.ilike")), results_name = "pareto_smc2", seed = 1))
  inner = ilike::load_smc_output("pareto_smc2", nesting_level = 1, factor = 2, wide = TRUE)
  key = interaction(inner$ExternalTarget, inner$ExternalIndex, drop = TRUE)
  kept = tapply(inner$ParetoK, key, function(v) v[1])
  refitted = tapply(inner$LogWeight, key, function(v) ilike:::do_pareto_k_hat(v))
  expect_true(all(is.finite(kept)))
  expect_gt(mean(abs(kept - refitted)), 1e-6)
})

test_that("smoothing = pareto(when = resampling | not_resampling): the adaptive variants of Tan, Walker & Everitt", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "pareto_when"), recursive = TRUE), add = TRUE)
  # a fixed schedule of ten powers, moves only after resampling (a-SMC with
  # resampling = khat(0.7))
  base = pareto_smc_model("positive()", "ess(0.5)", 500)
  base = sub("annealing(power, [0, 1])", "annealing(power, [0, 0.001, 0.003, 0.01, 0.03, 0.06, 0.1, 0.2, 0.4, 0.7, 1])", base, fixed = TRUE)
  run = function(resampling, smoothing = NULL) {
    lines = sub("  resampling = ess(0.5)", paste0("  resampling = ", resampling), base, fixed = TRUE)
    lines = c(head(lines, -1), "  move_only_after_resampling = true", if (!is.null(smoothing)) paste0("  smoothing = ", smoothing), "}")
    writeLines(lines, f)
    unlink("pareto_when", recursive = TRUE)
    as.numeric(suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f), results_name = "pareto_when", seed = 1)))
  }
  # smoothing only where the rule resamples, under a rule that never does,
  # and only where it does not, under one that always does: no smoothing
  expect_identical(run("ess(0)", "pareto(when = resampling)"), run("ess(0)"))
  expect_identical(run("ess(1)", "pareto(when = not_resampling)"), run("ess(1)"))
  # aPS-SMC and aPS-SIS/SMC: different from a-SMC, and close to the evidence
  y = as.numeric(strsplit(sub(".*\\[(.*)\\].*", "\\1", base[2]), ", ")[[1]])
  S = diag(20) + 100
  exact = -0.5*(20*log(2*pi) + as.numeric(determinant(S)$modulus) + sum(y*solve(S, y)))
  a_smc = run("khat(0.7)")
  for (when in c("resampling", "not_resampling"))
  {
    z = run("khat(0.7)", paste0("pareto(when = ", when, ")"))
    expect_false(identical(z, a_smc))
    expect_lt(abs(z - exact), 0.5)
  }
  # refused: importance sampling never resamples; an unknown when
  g = tempfile(fileext = ".ilike")
  on.exit(unlink(c(g, "pareto_is_when"), recursive = TRUE), add = TRUE)
  writeLines(c("model {", "  x ~ norm(0, 1)", "}", "algorithm is {", "  smoothing = pareto(when = resampling)", "}"), g)
  expect_error(suppressMessages(ilike::IS(ilike::compile(g), results_name = "pareto_is_when", number_of_importance_points = 50, seed = 1)),
               "never resamples")
  writeLines(c("model {", "  x ~ norm(0, 1)", "}", "algorithm is {", "  smoothing = pareto(when = sometimes)", "}"), g)
  expect_error(ilike::compile(g), "when = resampling")
})

test_that("smoothing = pareto(use = adaptation): only the adaptation sees the smoothed weights", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "pareto_adapt"), recursive = TRUE), add = TRUE)
  run = function(lines, smoothing = NULL) {
    writeLines(c(head(lines, -1), if (!is.null(smoothing)) paste0("  smoothing = ", smoothing), "}"), f)
    unlink("pareto_adapt", recursive = TRUE)
    z = as.numeric(suppressMessages(ilike::SMC_with_MCMC(ilike::compile(f), results_name = "pareto_adapt", seed = 1)))
    list(log_z = z, weights = ilike::load_smc_output("pareto_adapt", wide = TRUE)$LogWeight)
  }
  adaptive = pareto_smc_model("cess(0.9)", "ess(0.5)", 500)
  # without an adaptor nothing reads the copy: exactly the unsmoothed run
  fixed = sub(", smc_adapt = gaussian(2.38))", ")", adaptive, fixed = TRUE)
  expect_identical(run(fixed, "pareto(use = adaptation)"), run(fixed))
  # with one, the proposals differ, and the evidence, from raw weights, is still right
  smoothed = run(adaptive, "pareto(use = adaptation)")
  expect_false(identical(smoothed$log_z, run(adaptive)$log_z))
  y = as.numeric(strsplit(sub(".*\\[(.*)\\].*", "\\1", adaptive[2]), ", ")[[1]])
  S = diag(20) + 100
  exact = -0.5*(20*log(2*pi) + as.numeric(determinant(S)$modulus) + sum(y*solve(S, y)))
  expect_lt(abs(smoothed$log_z - exact), 0.5)
  writeLines(c(head(adaptive, -1), "  smoothing = pareto(use = adaptation, when = resampling)", "}"), f)
  expect_error(ilike::compile(f), "takes no when")
})

test_that("smoothing = pareto(use = adaptation) in adaptive importance sampling: only the fits see the smoothed weights", {
  # lang_mis.ilike's amis and apis sections (target with modes at -4 and 4)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  lines = readLines(system.file("extdata", "lang_mis.ilike", package = "ilike"))
  add_smoothing = function(section) {
    at = which(lines == paste0("algorithm ", section, " {"))
    c(lines[1:at], "  smoothing = pareto(use = adaptation)", lines[(at + 1):length(lines)])
  }
  log_z = -0.5*log(2*pi*100.25) - 16/200.5
  raw = ilike::IS(ilike::compile(system.file("extdata", "lang_mis.ilike", package = "ilike")), algorithm = "amis",
                  number_of_importance_points = 400, seed = 12)
  writeLines(add_smoothing("amis"), f)
  smoothed = ilike::IS(ilike::compile(f), algorithm = "amis", number_of_importance_points = 400, seed = 12)
  # the first run is the same (same proposal and points); the fits, and so the later runs, differ
  expect_identical(attr(smoothed, "iterations")[1], attr(raw, "iterations")[1])
  expect_false(identical(as.numeric(smoothed), as.numeric(raw)))
  expect_lt(abs(as.numeric(smoothed) - log_z), 0.2)
  writeLines(add_smoothing("apis"), f)
  apis = ilike::IS(ilike::compile(f), algorithm = "apis", number_of_importance_points = 400, seed = 12)
  expect_equal(sort(attr(apis, "component_means")[, 1]), c(-4, 4), tolerance = 0.1)
  # by = element has no smoothing: refused, not ignored
  writeLines(c("data { y = [[1.0, 1.5], [0.2, -0.4]] }", "model {", "  mu ~ norm(0, 10)", "  for (i in 1:2) u[i] ~ norm(mu, 1)",
               "  for (i in 1:2) for (j in 1:2) y[i, j] ~ norm(u[i], 1)",
               "  integrate u with is(points = 16, by = element, smoothing = pareto)", "}",
               "algorithm mcmc {", "  move m = metropolis(norm_rw(mu, 0.3))", "  termination = iterations(10)", "}"), f)
  expect_error(suppressMessages(ilike::MCMC(ilike::compile(f), results_name = "pareto_element", results_path = tempdir(), seed = 1)),
               "by = element")
})

test_that("smoothing = pareto: lower spread of the evidence when the weights' variance is infinite", {
  skip_on_cran()
  # x ~ N(0, 1) with the factor exp(0.4 x^2): Z = 1/sqrt(1 - 0.8), and the
  # prior as the proposal gives weights with tail index k = 0.8 > 0.5, so of
  # infinite variance
  g = tempfile(fileext = ".ilike")
  on.exit(unlink(c(g, "pareto_is"), recursive = TRUE), add = TRUE)
  heavy = c("model {", "  x ~ norm(0, 1)", "  factor tilt += 0.4 * x^2", "}")
  runs = function(lines) {
    writeLines(lines, g)
    r = ilike::compile(g)
    vapply(1:20, function(s) { unlink("pareto_is", recursive = TRUE)
      as.numeric(ilike::IS(r, results_name = "pareto_is", number_of_importance_points = 2000, seed = s)) }, numeric(1))
  }
  raw = runs(heavy)
  smoothed = runs(c(heavy, "algorithm is {", "  smoothing = pareto", "}"))
  exact = -0.5*log(1 - 0.8)
  expect_lt(sd(smoothed), sd(raw))
  expect_lt(abs(mean(smoothed) - exact), 0.2)
})

test_that("khat(c) needs at least 25 particles", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(pareto_smc_model("cess(0.5)", "khat(0.7)", 20), f)
  expect_error(ilike::SMC_with_MCMC(ilike::compile(f), seed = 1), "khat\\(...\\) needs at least 25 particles")
})
