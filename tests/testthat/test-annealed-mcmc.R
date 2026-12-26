# (C310, dev/plan.md 3.22 U5a) AIS MCMC: move m = annealed(proposal, bridges = K,
# kernel = g), a joint move on the parameters and the latent variables, the
# latter taken along by the moves g at K values between the current and
# proposed parameters (Karagiannis & Andrieu 2013; arXiv 1809.02527)

annealed_model = function(move, others = character(0), T = 50, iterations = 5000)
{
  set.seed(1); z = rnorm(T, 1.5, 1); y = round(rnorm(T, z, 1), 3)
  prec = 1/100 + T/2
  list(lines = c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 10)",
                 paste0("  for (t in 1:", T, ") z[t] ~ norm(theta, 1)"), paste0("  for (t in 1:", T, ") y[t] ~ norm(z[t], 1)"), "}",
                 "algorithm mcmc {", paste0("  for (t in 1:", T, ") move g = gibbs(z[t])"), others, paste0("  move m = ", move),
                 paste0("  termination = iterations(", iterations, ")"), "}"),
       mean = (sum(y)/2)/prec, sd = sqrt(1/prec), T = T)
}

test_that("annealed moves: the refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "annealed_output"), recursive = TRUE), add = TRUE)
  run = function(model) {
    writeLines(model$lines, f)
    unlink("annealed_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_output", seed = 1,
                initial_values = list(list(theta = 0, z = rep(0, model$T))))
  }
  writeLines(annealed_model("annealed(norm_rw(theta, 0.3), bridges = 2, kernel = h)")$lines, f)
  expect_error(ilike::compile(f), "there is no move called h", fixed = TRUE)
  writeLines(annealed_model("annealed(norm_rw(theta, 0.3), bridges = 2)")$lines, f)
  expect_error(ilike::compile(f), "the moves on the latent variables, by name", fixed = TRUE)
  # an annealed move inside another's kernel, and a kernel move that changes theta
  writeLines(annealed_model("annealed(norm_rw(theta, 0.3), bridges = 2, kernel = a)",
                            "  move a = annealed(norm_rw(theta, 0.1), bridges = 1, kernel = g)")$lines, f)
  expect_error(ilike::compile(f), "cannot be part of another's kernel", fixed = TRUE)
  # (stage A: refused when compiling, from the variables each move changes)
  writeLines(annealed_model("annealed(norm_rw(theta, 0.3), bridges = 2, kernel = w)", "  move w = metropolis(norm_rw(theta, 0.1))")$lines, f)
  expect_error(ilike::compile(f), "move w changes theta, which the annealed move's proposal changes", fixed = TRUE)
})

# (C311) with no bridges an annealed move is the plain move on theta: the same chain
test_that("annealed moves with no bridges give the plain move's chain, for symmetric and Langevin proposals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "annealed_output"), recursive = TRUE), add = TRUE)
  chain = function(move) {
    model = annealed_model(move, iterations = 200)
    writeLines(model$lines, f)
    unlink("annealed_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_output", seed = 1,
                initial_values = list(list(theta = 1.5, z = rep(1.5, model$T))))
    ilike::load_mcmc_output("annealed_output")$Value
  }
  expect_identical(chain("annealed(norm_rw(theta, 0.3), bridges = 0, kernel = g)"), chain("metropolis(norm_rw(theta, 0.3))"))
  expect_identical(chain("annealed(langevin(theta, [[1]], 0.15), bridges = 0, kernel = g)"),
                   chain("metropolis_hastings(langevin(theta, [[1]], 0.15))"))
})

# (stage A) the path is a run of the package's SMC, whose moves are made from
# the kernel's statements: a kernel of random-walk moves (proposal kernels:
# the SMC's copies once pointed at the original's) and the cached factors of
# the new state (the path changes the latent variables, read by factors that
# do not read theta)
test_that("annealed moves: a random-walk kernel, and the new state's factors", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "annealed_output"), recursive = TRUE), add = TRUE)
  model = annealed_model("annealed(norm_rw(theta, 1), bridges = 2, kernel = g)", T = 5, iterations = 100)
  model$lines = sub("gibbs(z[t])", "metropolis(norm_rw(z[t], 0.5))", model$lines, fixed = TRUE)
  writeLines(model$lines, f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_output", seed = 1,
              initial_values = list(list(theta = 1.5, z = rep(1.5, model$T))))
  theta = ilike::load_mcmc_output("annealed_output")
  theta = theta$Value[theta$ParameterName == "theta"]
  expect_true(all(is.finite(theta)) && (length(unique(theta)) > 10))
  # gibbs moves on z after an annealed move read the factors of y at the new z
  model = annealed_model("annealed(norm_rw(theta, 1), bridges = 2, kernel = g)", T = 5, iterations = 100)
  writeLines(model$lines, f)
  unlink("annealed_output", recursive = TRUE)
  expect_no_error(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_output", seed = 1,
                              initial_values = list(list(theta = 1.5, z = rep(1.5, model$T)))))
})

# (A2) the path runs the chain's own kernel moves: those a chain adapts, with
# the values reached so far (fixed during each path). A random-walk kernel
# started at a poor scale and adapted gives the annealed move the acceptance
# rate of a good fixed scale (with copies of the moves at their starting
# scale, as before A2, it stayed near the poor one's: 0.29 against 0.27)
test_that("annealed moves: the kernel's moves are the chain's, with their adapted scales", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "annealed_output"), recursive = TRUE), add = TRUE)
  acceptance = function(kernel_move) {
    model = annealed_model("annealed(norm_rw(theta, 1), bridges = 5, kernel = g)", T = 20, iterations = 3000)
    model$lines = sub("gibbs(z[t])", kernel_move, model$lines, fixed = TRUE)
    writeLines(model$lines, f)
    unlink("annealed_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_output", seed = 1,
                initial_values = list(list(theta = 1.5, z = rep(1.5, model$T))))
    theta = ilike::load_mcmc_output("annealed_output")
    theta = theta$Value[theta$ParameterName == "theta"][-(1:1000)]
    mean(diff(theta) != 0)
  }
  poor = acceptance("metropolis(norm_rw(z[t], 20))")
  adapted = acceptance("metropolis(norm_rw(z[t], 20), adapt = scale())")
  good = acceptance("metropolis(norm_rw(z[t], 1.5))")
  expect_gt(adapted, poor + 0.03)
  expect_lt(abs(adapted - good), 0.02)
})

# (A2) in SMC_with_MCMC, a kernel tuned by esjd: the path's particle carries
# the outer particle's tuning (each move in the path reads that particle's
# own scale), and the path's SMC tunes nothing itself
test_that("annealed moves in SMC with a kernel tuned by esjd", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "annealed_output"), recursive = TRUE), add = TRUE)
  set.seed(1); T = 10; z = rnorm(T, 1.5, 1); y = round(rnorm(T, z, 1), 3)
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 10)",
               paste0("  for (t in 1:", T, ") z[t] ~ norm(theta, 1)"), paste0("  for (t in 1:", T, ") y[t] ~ norm(z[t], 1)"), "}",
               "algorithm smc {", paste0("  for (t in 1:", T, ") move g = metropolis(norm_rw(z[t], 1), smc_adapt = esjd(scale = [0.1, 5]))"),
               "  move m = annealed(norm_rw(theta, 1), bridges = 3, kernel = g)", "  sequence = annealing(power, [0, 0.25, 0.5, 0.75, 1])",
               "  particles = 200", "  termination = iterations(2)", "}"), f)
  ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_output", seed = 1)
  o = ilike::load_smc_output("annealed_output")
  final = o[(o$Target == max(o$Target)) & (o$ParameterName == "theta"), ]
  w = exp(final$LogWeight - max(final$LogWeight))
  prec = 1/100 + T/2
  expect_equal(sum(w*final$Value)/sum(w), (sum(y)/2)/prec, tolerance = 0.05)
})

# (C368, dev/algorithms/conditional-smc.md C4 case B) an estimated factor
# among those that read theta: at each bridge its estimate is drawn again from
# its own seed at the new value (common random numbers), so each ratio is
# Zhat(theta_{k+1}, u, s)/Zhat(theta_k, u, s) with the same s. Here an ABC
# factor whose simulations read theta, through a transformed custom proposal
# (whose parameters a copy now repoints): a short run
test_that("annealed moves with an estimated factor reading theta run", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "annealed_output"), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = [1.3, 0.2, 0.9, 1.7, 0.4] }", "model {", "  theta ~ norm(0, 3)", "  z ~ norm(0, 1)",
               "  factor sim = sbi(euclidean_uniform_abc(number_of_points = 20, tolerance_variable = epsilon, tolerance = 0.5),",
               "                   simulate = cpp::simulate_y, data = y, summaries = cpp::summaries)", "}", "cpp {",
               "Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)",
               "{ arma::colvec y(5); for (arma::uword i = 0; i < 5; ++i) y[i] = rnorm(rng, parameters[\"theta\"][0], 1.0); return Data(\"y\", y); }",
               "Data summaries(const Data &data) { arma::colvec s(1); s[0] = arma::mean(arma::vectorise(data[\"y\"])); return Data(\"y\", s); }",
               "}", "algorithm mcmc {", "  move g = metropolis(norm_rw(z, 1))",
               "  move m = annealed(norm_rw(theta, 1), bridges = 2, kernel = g)", "  termination = iterations(300)", "}"), f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_output", seed = 1,
              initial_values = list(list(theta = 0.9, z = 0)))
  o = ilike::load_mcmc_output("annealed_output")
  theta = o$Value[o$ParameterName == "theta"]
  expect_gt(mean(diff(theta) != 0), 0.2)
  expect_true(all(is.finite(theta)))
})

# (C371) a gibbs kernel at a bridge whose theta is outside its prior's support:
# the prior statements are one factor, so the conditional of z[t] (normal) or
# s (gamma) reads the zero prior; the element is left as it is (the path's
# weight is zero there) instead of stopping the run. (The posteriors were
# checked against the exact values in long runs.)
test_that("annealed moves: gibbs kernels at bridges of zero target", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "annealed_output"), recursive = TRUE), add = TRUE)
  run = function(lines, initial) {
    writeLines(lines, f)
    unlink("annealed_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_output", seed = 1, initial_values = list(initial))
    o = ilike::load_mcmc_output("annealed_output")
    o$Value[o$ParameterName == "theta"]
  }
  model = annealed_model("annealed(norm_rw(theta, 0.3), bridges = 3, kernel = g)", T = 3, iterations = 300)
  theta = run(sub("theta ~ norm(0, 10)", "theta ~ unif(0, 4)", model$lines, fixed = TRUE), list(theta = 1.5, z = rep(1.5, 3)))
  expect_true(all(theta > 0 & theta < 4))
  expect_gt(mean(diff(theta) != 0), 0.2)
  theta = run(c("data { y = [0.103, 1.185, 2.588, -0.13, 0.92] }", "model {", "  theta ~ unif(0, 4)", "  s ~ gamma(2, 1)",
                "  for (t in 1:5) y[t] ~ norm(theta, 1/sqrt(s))", "}", "algorithm mcmc {", "  move g = gibbs(s)",
                "  move m = annealed(norm_rw(theta, 0.5), bridges = 3, kernel = g)", "  termination = iterations(300)", "}"),
              list(theta = 1, s = 1))
  expect_true(all(theta > 0 & theta < 4))
  expect_gt(mean(diff(theta) != 0), 0.2)
})

# (C368, case B) exactness: u ~ N(theta, 1), integrate z with is(points = 3),
# z ~ N(u + theta, 1) (the estimate and its points read theta), y = 0.9 ~
# abc_uniform(z, 0.5), against a grid. Keeping the estimate's stored value
# along the path (the behaviour this replaces) gave theta's mean 0.274 and
# variance 0.390 (exact 0.296, 0.343: z = -4.1 and -4.9 at 100,000 iterations).
test_that("annealed moves with an estimate reading theta have the exact posterior", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "annealed_output"), recursive = TRUE), add = TRUE)
  y = 0.9; eps = 0.5
  g = seq(-6, 6, length.out = 601)
  pj = outer(g, g, function(t, u) dnorm(t)*dnorm(u, t, 1)*(pnorm(y + eps - u - t) - pnorm(y - eps - u - t))); pj = pj/sum(pj)
  pt = rowSums(pj); pu = colSums(pj)
  writeLines(c("data { y = 0.9 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)",
               "  integrate z with is(points = 3)", "  z ~ norm(u + theta, 1)", "  y ~ abc_uniform(z, 0.5)", "}",
               "algorithm mcmc {", "  move g = metropolis(norm_rw(u, 1))", "  move a = annealed(norm_rw(theta, 1), bridges = 2, kernel = g)",
               "  termination = iterations(60000)", "}"), f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_output", seed = 1,
              initial_values = list(list(theta = 0.2, u = matrix(0.5, 1, 1))))
  o = ilike::load_mcmc_output("annealed_output")
  o = o[o$Iteration > 1000, ]
  theta = o$Value[o$ParameterName == "theta"]; u = o$Value[o$ParameterName == "u"]
  # (the means' standard errors are about 0.01 here; the control's error is in
  # the variance, 14%)
  expect_lt(abs(mean(theta) - sum(pt*g)), 0.03)
  expect_lt(abs(var(theta)/(sum(pt*g^2) - sum(pt*g)^2) - 1), 0.07)
  expect_lt(abs(mean(u) - sum(pu*g)), 0.03)
  expect_lt(abs(var(u)/(sum(pu*g^2) - sum(pu*g)^2) - 1), 0.07)
})

# (C372, dev/algorithms/conditional-smc.md C4) the same argument for a
# particle filter whose transition reads the moved parameter: a ~ U(0, 1),
# u ~ N(a, 1), pf(inner, particles = 5) with x_t = a x_{t-1} + N(0, 0.5),
# y_t ~ N(x_t, 1); p(a | y) from the Kalman filter on a grid, u | a ~ N(a, 1).
# Keeping the filter's stored value along the path (with the end check off)
# gave a's mean 0.4965 against 0.4676 (z = 11.5 at 100,000 iterations).
test_that("annealed moves with a particle filter whose transition reads theta have the exact posterior", {
  skip_on_cran()
  dir = tempfile("annealed_pf")
  dir.create(dir)
  on.exit(unlink(c(dir, "annealed_output"), recursive = TRUE), add = TRUE)
  file.copy(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"), file.path(dir, "inner.ilike"))
  y = c(0.5, 1.0, 0.2, -0.3, 0.8)
  kf = function(a) { m = 0; P = 1; ll = 0
    for (t in seq_along(y)) { if (t > 1) { m = a*m; P = a^2*P + 0.5 }; S = P + 1; ll = ll + dnorm(y[t], m, sqrt(S), log = TRUE)
      K = P/S; m = m + K*(y[t] - m); P = (1 - K)*P }
    ll }
  g = seq(0.0005, 0.9995, length.out = 1000); p = exp(sapply(g, kf)); p = p/sum(p)
  mean_a = sum(p*g); var_a = sum(p*g^2) - mean_a^2
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(y, collapse = ", "), "] }"),
               "model {", "  a ~ unif(0, 1)", "  u ~ norm(a, 1)", "  factor latent = pf(inner, particles = 5)", "}",
               "algorithm mcmc {", "  move g = metropolis(norm_rw(u, 1))", "  move m = annealed(norm_rw(a, 0.3), bridges = 2, kernel = g)",
               "  termination = iterations(60000)", "}"), f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_output", seed = 1,
              initial_values = list(list(a = 0.5, u = 0.4)))
  o = ilike::load_mcmc_output("annealed_output")
  o = o[o$Iteration > 1000, ]
  a = o$Value[o$ParameterName == "a"]; u = o$Value[o$ParameterName == "u"]
  # (standard errors of the means about 0.003 for a and 0.009 for u)
  expect_lt(abs(mean(a) - mean_a), 0.012)
  expect_lt(abs(var(a)/var_a - 1), 0.04)
  expect_lt(abs(mean(u) - mean_a), 0.03)
  expect_lt(abs(var(u)/(var_a + 1) - 1), 0.04)
})

test_that("annealed moves: the posterior of the Gaussian latent model, and acceptance rising with the bridges", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "annealed_output"), recursive = TRUE), add = TRUE)
  accept = numeric(0)
  for (K in c(0, 5)) {
    model = annealed_model(paste0("annealed(norm_rw(theta, 1), bridges = ", K, ", kernel = g)"))
    writeLines(model$lines, f)
    unlink("annealed_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_output", seed = 1,
                initial_values = list(list(theta = 0, z = rep(0, model$T))))
    o = ilike::load_mcmc_output("annealed_output")
    a = o$Value[o$ParameterName == "theta"][-(1:500)]
    expect_equal(mean(a), model$mean, tolerance = 0.03)
    expect_equal(sd(a), model$sd, tolerance = 0.1)
    accept = c(accept, mean(diff(a) != 0))
  }
  # (about 0.18 with z fixed, 0.23 with five bridges)
  expect_gt(accept[2], accept[1] + 0.03)
})

test_that("annealed moves with a Langevin proposal (the Metropolis-Hastings form): the posterior", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "annealed_output"), recursive = TRUE), add = TRUE)
  model = annealed_model("annealed(langevin(theta, [[1]], 0.15), bridges = 5, kernel = g)")
  writeLines(model$lines, f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_output", seed = 1,
              initial_values = list(list(theta = 0, z = rep(0, model$T))))
  o = ilike::load_mcmc_output("annealed_output")
  a = o$Value[o$ParameterName == "theta"][-(1:500)]
  expect_equal(mean(a), model$mean, tolerance = 0.03)
  expect_equal(sd(a), model$sd, tolerance = 0.1)
})

# (dev/algorithms/conditional-smc.md C4, case A) a factor that is an estimate
# and does not read theta (an importance sampler over z, z ~ N(u, 1), y = 0.9
# ~ abc_uniform(z, 0.5)): along the path it is a fixed factor of (u, v), the
# path's first point takes the chain's estimate and the new state the last
# point's (drawn again from their seeds), and the kernel's moves are
# pseudo-marginal. The path's factors draw from a generator and seed counter
# of their own: sharing the run's made the moves' draws depend on the
# estimates (u's variance 0.42 against 0.52 with theta held still).
test_that("annealed moves with an estimate not reading theta have the exact posterior", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "annealed_output"), recursive = TRUE), add = TRUE)
  y = 0.9; eps = 0.5
  g = seq(-6, 8, length.out = 701)
  pj = outer(g, g, function(t, u) dnorm(t)*dnorm(u, t, 1)*(pnorm(y + eps - u) - pnorm(y - eps - u))); pj = pj/sum(pj)
  pt = rowSums(pj); pu = colSums(pj)
  writeLines(c("data { y = 0.9 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)",
               "  integrate z with is(points = 3)", "  z ~ norm(u, 1)", "  y ~ abc_uniform(z, 0.5)", "}",
               "algorithm mcmc {", "  move g = metropolis(norm_rw(u, 1))", "  move a = annealed(norm_rw(theta, 1), bridges = 2, kernel = g)",
               "  termination = iterations(30000)", "}"), f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_output", seed = 3,
              initial_values = list(list(theta = 0.5, u = matrix(0.9, 1, 1))))
  o = ilike::load_mcmc_output("annealed_output")
  o = o[o$Iteration > 1000, ]
  theta = o$Value[o$ParameterName == "theta"]; u = o$Value[o$ParameterName == "u"]
  expect_equal(c(mean(theta), var(theta), mean(u), var(u)),
               c(sum(pt*g), sum(pt*g^2) - sum(pt*g)^2, sum(pu*g), sum(pu*g^2) - sum(pu*g)^2), tolerance = 0.06)
})

# (C310's later item, closed 2026-12-10 by C425's kernel-only moves) the
# kernel may run only inside the annealed move: left out of
# sweep = deterministic(…), the gibbs moves on z move z only along the bridges
test_that("an annealed move's kernel may run only as its kernel (sweep = deterministic)", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "annealed_kernel_only"), recursive = TRUE), add = TRUE)
  model = annealed_model("annealed(norm_rw(theta, 0.3), bridges = 2, kernel = g)", T = 5, iterations = 200)
  lines = model$lines
  writeLines(append(lines, "  sweep = deterministic(m)", after = length(lines) - 2), f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_kernel_only", seed = 1,
              initial_values = list(list(theta = 0, z = rep(0, model$T))))
  o = ilike::load_mcmc_output("annealed_kernel_only")
  z1 = o$Value[o$ParameterName == "z" & o$Dimension == 1]
  expect_gt(length(unique(z1)), 10) # z moved (by the kernel, inside the annealed move)
})

# (L11, dev/algorithms/unnormalised.md) annealed(…, bridge = geometric): the
# intermediate targets pi(theta, x)^(1 - s) pi(theta', x)^s, the factors
# reading the moved parameters evaluated at both ends. A model whose log
# density is not affine in theta (z_t ~ N(0, exp(theta)), y_t ~ N(z_t, 1)),
# so that the two bridges differ; y_t ~ N(0, 1 + exp(theta)) exactly
test_that("annealed moves with the geometric bridge", {
  T = 50; set.seed(1); z = rnorm(T, 0, exp(0.4)); y = round(rnorm(T, z, 1), 3)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "annealed_output"), recursive = TRUE), add = TRUE)
  lines = function(bridge, iterations) c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 1)",
    paste0("  for (t in 1:", T, ") z[t] ~ norm(0, exp(theta / 2))"), paste0("  for (t in 1:", T, ") y[t] ~ norm(z[t], 1)"), "}",
    "algorithm mcmc {", paste0("  for (t in 1:", T, ") move g = gibbs(z[t])"),
    paste0("  move m = annealed(norm_rw(theta, 0.8), bridges = 5, kernel = g, bridge = ", bridge, ")"),
    paste0("  termination = iterations(", iterations, ")"), "}")
  writeLines(lines("straight", 10), f)
  expect_error(ilike::compile(f), "bridge = parameter | geometric", fixed = TRUE)
  skip_on_cran() # 5,000 iterations
  lp = function(th) dnorm(th, 0, 1, log = TRUE) + sum(dnorm(y, 0, sqrt(1 + exp(th)), log = TRUE))
  grid = seq(-3, 3, length = 3001); l = sapply(grid, lp); w = exp(l - max(l)); w = w / sum(w)
  m = sum(grid * w); s = sqrt(sum(grid^2 * w) - m^2)
  writeLines(lines("geometric", 5000), f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "annealed_output", seed = 1,
              initial_values = list(list(theta = 0.5, z = rep(0, T))))
  o = ilike::load_mcmc_output("annealed_output")
  a = o$Value[(o$ParameterName == "theta") & (o$Iteration > 500)]
  expect_equal(mean(a), m, tolerance = 0.1)
  expect_equal(sd(a), s, tolerance = 0.1)
})

test_that("MCMC() warns when an annealed move keeps the random numbers of an estimate for ever", {
  f = tempfile(fileext = ".ilike"); run = 0
  on.exit(unlink(c(f, paste0("annealed_kept", 1:5)), recursive = TRUE), add = TRUE)
  warned = function(reads, more = NULL)
  {
    writeLines(c("data { y = 0.9 }", "model {", "  s ~ norm(0, 1)", "  z ~ norm(s, 1)", "  u ~ norm(0, 1)", "  y ~ norm(z, 1)", paste0("  factor h += -3 * (u - ", reads, ")^2"), "  integrate u with is(points = 2)", "}",
                 "algorithm mcmc {", "  move m = annealed(norm_rw(s, 1), bridges = 2, kernel = g)", "  move g = metropolis(norm_rw(z, 1))", more, "  termination = iterations(3)", "}"), f)
    run <<- run + 1; found = character(0)
    withCallingHandlers(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = paste0("annealed_kept", run), initial_values = list(list(s = 0, z = 0)), seed = 1),
                        warning = function(w) { found <<- c(found, conditionMessage(w)); invokeRestart("muffleWarning") })
    found
  }
  expect_match(warned("s"), "the estimate of factor u is made again from the same random numbers", fixed = TRUE)
  # (a move of its own on s, or a kernel that changes what the factor reads, makes new ones)
  expect_length(warned("s", "  move r = metropolis(norm_rw(s, 0.5))"), 0)
  expect_length(warned("s - z"), 0)
})
