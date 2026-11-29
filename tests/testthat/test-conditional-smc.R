# (dev/algorithms/conditional-smc.md CS2, C325) conditional SMC on the latent
# path of a state-space model: factor latent = ssm(inner, path = x), the
# complete-data density, and move m = conditional_smc(x, particles = N,
# path = ancestral | backward), the x-step of particle Gibbs

csmc_y = c(0.5, 1.0, 0.2, -0.3, 0.8)

# the outer model (a ~ U(0, 1) and the path x of the inner linear-Gaussian
# model: x_0 ~ N(0, 1), x_t = a x_{t-1} + N(0, 0.5), y_t ~ N(x_t, 1)) in a
# temporary directory beside a copy of the inner file
csmc_model = function(move, iterations = 10000, factor = "  factor latent = ssm(inner, path = x)",
                      inner = "lang_algorithmic_inner.ilike")
{
  dir = tempfile("csmc")
  dir.create(dir)
  file.copy(system.file("extdata", inner, package = "ilike"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c("ilike 1.0", 'import "inner.ilike" as inner', paste0("data { y = [", paste(csmc_y, collapse = ", "), "] }"),
               "model {", "  a ~ unif(0, 1)", factor, "}", "algorithm mcmc {", paste0("  move m", seq_along(move), " = ", move),
               paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}

# the Kalman (Rauch-Tung-Striebel) smoother of the same model at a (s: the
# sign of the transition at each time, for lang_algorithmic_inner_time.ilike)
csmc_smoother = function(a, y = csmc_y, Q = 0.5, R = 1, s = rep(1, length(y)))
{
  T = length(y); m = P = mp = Pp = numeric(T); A = s*a
  for (t in 1:T) {
    if (t == 1) { mp[t] = 0; Pp[t] = 1 } else { mp[t] = A[t]*m[t - 1]; Pp[t] = A[t]^2*P[t - 1] + Q }
    K = Pp[t]/(Pp[t] + R); m[t] = mp[t] + K*(y[t] - mp[t]); P[t] = (1 - K)*Pp[t]
  }
  ms = m; Ps = P
  for (t in (T - 1):1) { J = P[t]*A[t + 1]/Pp[t + 1]; ms[t] = m[t] + J*(ms[t + 1] - mp[t + 1]); Ps[t] = P[t] + J^2*(Ps[t + 1] - Pp[t + 1]) }
  list(mean = ms, var = Ps)
}

test_that("ssm(inner, path = x) is the complete-data density; conditional_smc refusals", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  a = 0.7; x = c(0.3, 0.6, -0.1, 0.2, 0.9)
  f = csmc_model("conditional_smc(x, particles = 10)")
  exact = dunif(a, 0, 1, log = TRUE) + dnorm(x[1], 0, 1, log = TRUE) + sum(dnorm(x[-1], a*x[-5], sqrt(0.5), log = TRUE)) +
    sum(dnorm(csmc_y, x, 1, log = TRUE))
  expect_equal(suppressMessages(ilike::evaluate_log(suppressMessages(ilike::compile(f)), parameters = list(a = a, x = matrix(x, 5, 1)))),
               exact, tolerance = 1e-10)
  refused = function(f, message) expect_error(suppressMessages(ilike::compile(f)), message, fixed = TRUE)
  refused(csmc_model("conditional_smc(x)"), "particles = N, the number of particles of the conditional filter, is needed")
  refused(csmc_model("conditional_smc(x, particles = 1)"), "is a whole number of at least 2")
  refused(csmc_model("conditional_smc(x, particles = 5, path = forward)"), "path = ancestral (the chosen particle's ancestors), path = backward (backward sampling) or path = ancestor_sampling")
  refused(csmc_model("conditional_smc(z, particles = 5)"), "no factor ssm(inner, path = z) or pf(inner, …, path = z) holds the latent path z")
  # the path takes the inner state's name
  f = csmc_model("conditional_smc(z, particles = 5)", iterations = 5, factor = "  factor latent = ssm(inner, path = z)")
  expect_error(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                           initial_values = list(list(a = a, z = matrix(0, 5, 1)))),
               "the path takes the name of the inner file's state, which is x", fixed = TRUE)
})

test_that("conditional_smc changes only the path", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  for (path in c("ancestral", "backward")) {
    f = csmc_model(paste0("conditional_smc(x, particles = 5, path = ", path, ")"), iterations = 200)
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                                 initial_values = list(list(a = 0.7, x = matrix(0, 5, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    expect_true(all(o$Value[o$ParameterName == "a"] == 0.7))
    expect_gt(length(unique(o$Value[(o$ParameterName == "x") & (o$Dimension == 1)])), 20)
  }
})

test_that("conditional SMC draws from the smoothing distribution; backward sampling mixes better", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  exact = csmc_smoother(0.7)
  run = function(move) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model(move))), results_name = "csmc_output", seed = 1,
                                 initial_values = list(list(a = 0.7, x = matrix(0, 5, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    o[(o$ParameterName == "x") & (o$Iteration > 500), ]
  }
  xx = run("conditional_smc(x, particles = 10, path = backward)")
  expect_lt(max(abs(tapply(xx$Value, xx$Dimension, mean) - exact$mean)), 0.03)
  expect_lt(max(abs(tapply(xx$Value, xx$Dimension, var)/exact$var - 1)), 0.05)
  # three particles: ancestral lines collapse onto the reference path, so x_0
  # rarely changes; backward sampling chooses each time afresh
  lag1 = function(xx) { v = xx$Value[xx$Dimension == 1]; cor(v[-1], v[-length(v)]) }
  ancestral = run("conditional_smc(x, particles = 3, path = ancestral)")
  backward = run("conditional_smc(x, particles = 3, path = backward)")
  expect_lt(lag1(backward), 0.5)
  expect_gt(lag1(ancestral), 0.8)
  expect_lt(max(abs(tapply(backward$Value, backward$Dimension, mean) - exact$mean)), 0.05)
  expect_lt(max(abs(tapply(ancestral$Value, ancestral$Dimension, mean) - exact$mean)), 0.1)
})

# (CS3, C326) particle Gibbs: conditional_smc on the path with a random walk
# on a (which evaluates the complete-data density: the lecture's collapsed
# step); the posterior of a against the Kalman filter's exact one
test_that("particle Gibbs gives the posterior of the transition coefficient", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  set.seed(3); T = 50; x = numeric(T); x[1] = rnorm(1)
  for (t in 2:T) x[t] = 0.7*x[t - 1] + rnorm(1, 0, sqrt(0.5))
  y = round(x + rnorm(T), 3)
  kf_loglik = function(a) {
    m = 0; P = 1; ll = 0
    for (t in 1:T) {
      if (t > 1) { m = a*m; P = a^2*P + 0.5 }
      S = P + 1; ll = ll + dnorm(y[t], m, sqrt(S), log = TRUE); K = P/S; m = m + K*(y[t] - m); P = (1 - K)*P
    }
    ll
  }
  grid = seq(0.0005, 0.9995, by = 0.001); lp = sapply(grid, kf_loglik); p = exp(lp - max(lp)); p = p/sum(p)
  m = sum(p*grid); s = sqrt(sum(p*grid^2) - m^2)
  dir = tempfile("pg"); dir.create(dir)
  inner = readLines(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"))
  writeLines(sub("ssm(i, 0, 4,", paste0("ssm(i, 0, ", T - 1, ","), inner, fixed = TRUE), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c("ilike 1.0", 'import "inner.ilike" as inner', paste0("data { y = [", paste(y, collapse = ", "), "] }"),
               "model {", "  a ~ unif(0, 1)", "  factor latent = ssm(inner, path = x)", "}", "algorithm mcmc {",
               "  move b = conditional_smc(x, particles = 5, path = backward)", "  move c = metropolis(norm_rw(a, 0.15))",
               "  termination = iterations(10000)", "}"), f)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                               initial_values = list(list(a = 0.5, x = matrix(0, T, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  a = o$Value[(o$ParameterName == "a") & (o$Iteration > 1000)]
  expect_equal(mean(a), m, tolerance = 0.05)
  expect_equal(sd(a), s, tolerance = 0.1)
})

# (CS5, C328) ancestor sampling (PGAS) on the ssm path, and conditional moves
# mixed with PMMH moves on a pf(…, path = x) factor (the move replaces the
# factor's run, so later PMMH moves compare against its estimate)
test_that("conditional_smc: PGAS and the mixture with PMMH, refusals", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  pf_factor = "  factor latent = pf(inner, particles = 10, path = x)"
  expect_error(suppressMessages(ilike::compile(csmc_model("conditional_smc(x, path = ancestor_sampling)", factor = pf_factor))),
               "path = ancestor_sampling is not available on pf(…, path = x)", fixed = TRUE)
  f = csmc_model("conditional_smc(x, particles = 5)", iterations = 5, factor = pf_factor)
  expect_error(suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                                            initial_values = list(list(a = 0.7, x = matrix(0, 5, 1))))),
               "on pf(…, path = x) the conditional run is the factor's, with 10 particles", fixed = TRUE)
})

test_that("PGAS draws from the smoothing distribution; PMMH mixed with conditional moves gives the joint posterior", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  exact = csmc_smoother(0.7)
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model("conditional_smc(x, particles = 3, path = ancestor_sampling)"))),
                               results_name = "csmc_output", seed = 1, initial_values = list(list(a = 0.7, x = matrix(0, 5, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  xx = o[(o$ParameterName == "x") & (o$Iteration > 500), ]
  expect_lt(max(abs(tapply(xx$Value, xx$Dimension, mean) - exact$mean)), 0.05)
  v = xx$Value[xx$Dimension == 1]
  expect_lt(cor(v[-1], v[-length(v)]), 0.5)
  # PMMH on a with conditional moves on x: a's posterior from the Kalman filter
  kf_loglik = function(a) {
    m = 0; P = 1; ll = 0
    for (t in 1:5) {
      if (t > 1) { m = a*m; P = a^2*P + 0.5 }
      S = P + 1; ll = ll + dnorm(csmc_y[t], m, sqrt(S), log = TRUE); K = P/S; m = m + K*(csmc_y[t] - m); P = (1 - K)*P
    }
    ll
  }
  grid = seq(0.0005, 0.9995, by = 0.001); lp = sapply(grid, kf_loglik); p = exp(lp - max(lp)); p = p/sum(p)
  m = sum(p*grid); s = sqrt(sum(p*grid^2) - m^2)
  f = csmc_model(c("metropolis(unif_rw(a, 0.3))", "conditional_smc(x, path = backward)"), iterations = 4000,
                 factor = "  factor latent = pf(inner, particles = 10, path = x)")
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                               initial_values = list(list(a = 0.5, x = matrix(0, 5, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  a = o$Value[(o$ParameterName == "a") & (o$Iteration > 400)]
  expect_equal(mean(a), m, tolerance = 0.08)
  expect_equal(sd(a), s, tolerance = 0.12)
})

# (U8, C330) AIS-cSMC (Yildirim, Andrieu & Doucet, arXiv 1809.02527): the
# annealed move on the parameter path with conditional_smc as the latent
# kernel at each bridge; the kernel must be reversible
test_that("AIS-cSMC: annealed with a conditional SMC kernel; non-reversible kernels refused", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  f = csmc_model(c("conditional_smc(x, particles = 5, path = ancestor_sampling)", "annealed(norm_rw(a, 0.3), bridges = 2, kernel = m1)"),
                 iterations = 5)
  expect_error(suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                                            initial_values = list(list(a = 0.5, x = matrix(0, 5, 1))))),
               "conditional_smc with path = ancestor_sampling is not known to be reversible", fixed = TRUE)
  skip_on_cran()
  kf_loglik = function(a) {
    m = 0; P = 1; ll = 0
    for (t in 1:5) {
      if (t > 1) { m = a*m; P = a^2*P + 0.5 }
      S = P + 1; ll = ll + dnorm(csmc_y[t], m, sqrt(S), log = TRUE); K = P/S; m = m + K*(csmc_y[t] - m); P = (1 - K)*P
    }
    ll
  }
  grid = seq(0.0005, 0.9995, by = 0.001); lp = sapply(grid, kf_loglik); p = exp(lp - max(lp)); p = p/sum(p)
  m = sum(p*grid); s = sqrt(sum(p*grid^2) - m^2)
  f = csmc_model(c("conditional_smc(x, particles = 5, path = backward)", "annealed(unif_rw(a, 0.3), bridges = 3, kernel = m1)"),
                 iterations = 4000)
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                               initial_values = list(list(a = 0.5, x = matrix(0, 5, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  a = o$Value[(o$ParameterName == "a") & (o$Iteration > 400)]
  expect_equal(mean(a), m, tolerance = 0.06)
  expect_equal(sd(a), s, tolerance = 0.1)
})

# (U8, C331) MHAAR-RB and MHAAR-S for state-space models (2101.01253 §4,
# Algorithms 7 and 8): averaged(proposal, latent = x, points = M[, paths = N])
# on the path of ssm(inner, path = x), the acceptance ratio averaged over the
# paths of a conditional SMC (all M^T, or N drawn by backward sampling)
test_that("MHAAR-RB and MHAAR-S for state-space models", {
  expect_error(suppressMessages(ilike::compile(csmc_model("averaged(unif_rw(a, 0.3), latent = x, points = 1)"))),
               "is a whole number of at least 2", fixed = TRUE)
  f = tempfile(fileext = ".ilike")
  writeLines(c("ilike 1.0", "data { y = [1, 2] }", "model {", "  theta ~ norm(0, 3)", "  for (t in 1:2) z[t] ~ norm(theta, 1)",
               "  for (t in 1:2) y[t] ~ norm(z[t], 1)", "}", "algorithm mcmc {",
               "  move m = averaged(norm_rw(theta, 0.3), latent = z, points = 3, paths = 2)", "}"), f)
  expect_error(ilike::compile(f), "averaged(…, paths = N) is for a latent path held by ssm(inner, path = z)", fixed = TRUE)
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  kf_loglik = function(a) {
    m = 0; P = 1; ll = 0
    for (t in 1:5) {
      if (t > 1) { m = a*m; P = a^2*P + 0.5 }
      S = P + 1; ll = ll + dnorm(csmc_y[t], m, sqrt(S), log = TRUE); K = P/S; m = m + K*(csmc_y[t] - m); P = (1 - K)*P
    }
    ll
  }
  grid = seq(0.0005, 0.9995, by = 0.001); lp = sapply(grid, kf_loglik); p = exp(lp - max(lp)); p = p/sum(p)
  m = sum(p*grid); s = sqrt(sum(p*grid^2) - m^2)
  for (move in c("averaged(unif_rw(a, 0.3), latent = x, points = 5)", "averaged(unif_rw(a, 0.3), latent = x, points = 5, paths = 3)")) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_model(move, iterations = 6000))), results_name = "csmc_output", seed = 1,
                                 initial_values = list(list(a = 0.5, x = matrix(0, 5, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    a = o$Value[(o$ParameterName == "a") & (o$Iteration > 500)]
    expect_equal(mean(a), m, tolerance = 0.06)
    expect_equal(sd(a), s, tolerance = 0.1)
  }
})

# (dev/algorithms/conditional-smc.md, the time-dependent transitions check)
# after a run the stored particles all see the filter's last time, so backward
# and ancestor sampling evaluated a transition that reads the time at the
# wrong time, and backward sampling on a kept (compacted) run did not find
# the time at all; SMC::set_generation_context sets each generation's
csmc_time_sign = ifelse((0:4) %% 2 == 0, 1, -1)

test_that("backward sampling on a kept run finds the time of a time-dependent transition", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  f = csmc_model(c("metropolis(unif_rw(a, 0.3))", "sample_path(x, path = backward)"), iterations = 50,
                 factor = "  factor latent = pf(inner, particles = 10, path = x)", inner = "lang_algorithmic_inner_time.ilike")
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                               initial_values = list(list(a = 0.9, x = matrix(0, 5, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_gt(length(unique(o$Value[(o$ParameterName == "x") & (o$Dimension == 1)])), 5)
})

test_that("backward and ancestor sampling with a time-dependent transition draw from the smoothing distribution", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  exact = csmc_smoother(0.9, s = csmc_time_sign)
  for (path in c("backward", "ancestor_sampling")) {
    unlink("csmc_output", recursive = TRUE)
    f = csmc_model(paste0("conditional_smc(x, particles = 10, path = ", path, ")"), inner = "lang_algorithmic_inner_time.ilike")
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "csmc_output", seed = 1,
                                 initial_values = list(list(a = 0.9, x = matrix(0, 5, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    o = o[(o$ParameterName == "x") & (o$Iteration > 500), ]
    # (evaluated at the last time, as before the fix, x_0's mean was 0.27 against 0.00)
    expect_lt(max(abs(tapply(o$Value, o$Dimension, mean) - exact$mean)), 0.05)
  }
})

# (dev/algorithms/conditional-smc.md CS2b-2) conditional_smc(u) on integrate u
# with smc(…, keep = true): the factor's SMC sampler run conditionally on the
# lineage of a final point of its current run, which becomes the factor's run
# (theta ~ N(0, 1), u ~ N(theta, 1), y = 1.5 ~ N(u, 1): theta | y ~ N(0.5, 2/3),
# u | y ~ N(1, 2/3), u | theta = 0.5, y ~ N(1, 1/2))
csmc_sampler_model = function(moves, iterations = 200, settings = ", keep = true", particles = 5)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("ilike 1.0", "data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)",
               paste0("  integrate u with smc(particles = ", particles, ", move = metropolis(norm_rw(u, 1)), ",
                      "sequence = annealing(power, [0, 0.25, 0.5, 1]), termination = iterations(1)", settings, ")"),
               "  u ~ norm(theta, 1)", "  y ~ norm(u, 1)", "}", "algorithm mcmc {", paste0("  move m", seq_along(moves), " = ", moves),
               paste0("  termination = iterations(", iterations, ")"), "}"), f)
  f
}

test_that("conditional_smc on an SMC sampler: refusals, and the move changes only u", {
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  refused = function(f, message) expect_error(suppressMessages(ilike::compile(f)), message, fixed = TRUE)
  refused(csmc_sampler_model("conditional_smc(u)", settings = ""), "the sampler's runs must be kept")
  refused(csmc_sampler_model("conditional_smc(u)", settings = ", target = cess(0.9), keep = true"), "an adaptive sequence (target = …)")
  f = csmc_sampler_model("conditional_smc(u)")
  writeLines(sub("metropolis(norm_rw(u, 1))", "metropolis(norm_rw(u, 1), smc_adapt = gaussian(2.38))", readLines(f), fixed = TRUE), f)
  refused(f, "moves tuned from the population (smc_adapt)")
  expect_error(ilike::MCMC(suppressMessages(ilike::compile(csmc_sampler_model("conditional_smc(u, path = backward)", iterations = 5))),
                           results_name = "csmc_output", seed = 1, initial_values = list(list(theta = 0.5, u = matrix(0, 1, 1)))),
               "path = backward is for a particle filter", fixed = TRUE)
  unlink("csmc_output", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_sampler_model("conditional_smc(u)"))), results_name = "csmc_output",
                               seed = 1, initial_values = list(list(theta = 0.5, u = matrix(0, 1, 1)))))
  o = ilike::load_mcmc_output("csmc_output")
  expect_true(all(o$Value[o$ParameterName == "theta"] == 0.5))
  expect_gt(length(unique(o$Value[o$ParameterName == "u"])), 50)
})

test_that("conditional_smc on an SMC sampler, alone and with PMMH, has the exact posterior", {
  skip_on_cran()
  on.exit(unlink("csmc_output", recursive = TRUE), add = TRUE)
  run = function(moves) {
    unlink("csmc_output", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(csmc_sampler_model(moves, iterations = 20000, particles = 2))),
                                 results_name = "csmc_output", seed = 1, initial_values = list(list(theta = 0.5, u = matrix(0, 1, 1)))))
    o = ilike::load_mcmc_output("csmc_output")
    o[o$Iteration > 1000, ]
  }
  # (before C334 the stored run kept slot 0's moved point, not the reference: u's mean 0.94 and variance 0.55 here)
  o = run("conditional_smc(u)")
  u = o$Value[o$ParameterName == "u"]
  expect_equal(c(mean(u), var(u)), c(1, 0.5), tolerance = 0.05)
  o = run(c("metropolis(norm_rw(theta, 1))", "conditional_smc(u)"))
  u = o$Value[o$ParameterName == "u"]; theta = o$Value[o$ParameterName == "theta"]
  expect_equal(c(mean(theta), var(theta), mean(u), var(u)), c(0.5, 2/3, 1, 2/3), tolerance = 0.06)
})
