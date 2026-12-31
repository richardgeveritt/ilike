# Stochastic optimisers as moves (dev/algorithms/optimisation.md): move m = sgd(x, …), adam(x, …) and
# newton(x, …) (O1, O3), lowered into unadjusted moves (gradient ascent is unadjusted Langevin without
# its noise), with gradient = spsa(…) (O2, Spall's simultaneous perturbation) and blocking. The objective
# is the log of the move's factors.

# y[j] ~ N(theta, 1), theta ~ N(0, 10): the posterior mode is sum(y)/(n + 1/100), the likelihood's maximum mean(y)
op_y = local({ set.seed(3); round(rnorm(10, 1.5, 1), 4) })
op_mode = sum(op_y)/(length(op_y) + 1/100)
op_lines = c(paste0("data { y = [", paste(op_y, collapse = ", "), "] }"),
             "model {", "  theta ~ norm(0, 10)", "  for (j in 1:10) y[j] ~ norm(theta, 1)", "}")
op_run = function(lines, move, name, iterations, initial, diagnostics = FALSE, chains = 1)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(lines, "algorithm opt {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = rep(list(initial), chains)[seq_len(chains)])
  o = ilike::load_mcmc_output(name)
  if (diagnostics)
    return(list(o = o, d = ilike::load_mcmc_diagnostics(name)))
  o
}
op_last = function(o, variable = NULL)
{
  if (!is.null(variable))
    o = o[o$ParameterName == variable, ]
  last = o[o$Iteration == max(o$Iteration), ]
  last$Value[order(last$Chain, last$Dimension)]
}

test_that("sgd and adam reach the posterior mode; diagnostics; refusals", {
  r = op_run(op_lines, "sgd(theta, rate = 0.05)", "op_sgd", 300, list(theta = -3), diagnostics = TRUE)
  expect_lt(abs(op_last(r$o) - op_mode), 1e-6)
  expect_equal(names(r$d), c("Chain", "Iteration", "gradient_norm", "rate"))
  expect_true(all(r$d$rate == 0.05))
  expect_lt(tail(r$d$gradient_norm, 1), 1e-4)
  a = op_run(op_lines, "adam(theta, rate = 0.1)", "op_adam", 2000, list(theta = -3))
  expect_lt(abs(op_last(a) - op_mode), 1e-3)
  # several chains are several restarts, each reaching the same point
  three = op_run(op_lines, "sgd(theta, rate = 0.05)", "op_restarts", 300, list(theta = -3), chains = 3)
  expect_lt(max(abs(op_last(three) - op_mode)), 1e-6)
  # the gain a/(k + 1 + A)^kappa
  d = op_run(op_lines, "sgd(theta, rate = 0.05, decay = 0.6, offset = 2)", "op_gain", 5, list(theta = -3), diagnostics = TRUE)$d
  expect_equal(d$rate, 0.05/((0:4) + 3)^0.6)
  expect_error(op_run(op_lines, "unadjusted(adam(theta))", "op_refused", 5, list(theta = 0)), "move of its own")
  expect_error(op_run(op_lines, "metropolis_hastings(sgd(theta))", "op_refused", 5, list(theta = 0)), "move of its own")
  expect_error(op_run(op_lines, "adam(theta, adapt = scale())", "op_refused", 5, list(theta = 0)), "not available")
})

test_that("factors = [...]: the likelihood's maximum; a transform keeps the optimum of x, not of log x", {
  r = op_run(op_lines, "sgd(theta, rate = 0.05, factors = [y])", "op_mle", 300, list(theta = -3))
  expect_lt(abs(op_last(r) - mean(op_y)), 1e-6)
  # y[j] ~ N(0, s): the likelihood's maximum is s^2 = mean(y^2); on log s, with the log-Jacobian a sampler
  # would add, it would be sum(y^2)/(n - 1) instead
  s_lines = c(paste0("data { y = [", paste(op_y, collapse = ", "), "] }"),
              "model {", "  s ~ gamma(2, 1)", "  for (j in 1:10) y[j] ~ norm(0, s)", "}")
  s = op_run(s_lines, "adam(s, rate = 0.05, factors = [y], transform = [log(s)])", "op_log", 3000, list(s = 0.5))
  expect_lt(abs(op_last(s)^2 - mean(op_y^2)), 1e-3)
  expect_gt(abs(op_last(s)^2 - sum(op_y^2)/9), 0.1)
})

test_that("minibatches: adam with a decaying rate ends near the mode", {
  skip_on_cran()
  big_y = local({ set.seed(7); rnorm(1000, 0.3, 1) })
  big_mode = sum(big_y)/(1000 + 1/100)
  big = c(paste0("data { y = [", paste(format(big_y, digits = 15), collapse = ", "), "] }"),
          "model {", "  theta ~ norm(0, 10)", "  for (j in 1:1000) y[j] ~ norm(theta, 1)", "}")
  o = op_run(big, "adam(theta, rate = 0.05, decay = 0.5, subsample = 20)", "op_minibatch", 5000, list(theta = -2))
  theta = o$Value
  # the average of the last half of the iterates (Polyak-Ruppert) is within 0.01 of the mode (posterior sd 0.032)
  expect_lt(abs(mean(theta[2501:5000]) - big_mode), 0.01)
})

# (O2) gradient = spsa(…): Spall's simultaneous-perturbation estimate from evaluations of the objective.
# On a one-dimensional quadratic the two-measurement estimate is exact, so sgd follows the same path.
test_that("sgd with spsa on a quadratic reaches the mode; refusals", {
  r = op_run(op_lines, "sgd(theta, rate = 0.05, gradient = spsa(c = 0.1, factors = all))", "op_spsa", 300, list(theta = -3))
  expect_lt(abs(op_last(r) - op_mode), 1e-6)
  # (Z3: allowed under an accept step for langevin, barker and hmc since 0.0.39.0; not for nuts)
  expect_error(op_run(op_lines, "nuts(theta, step = 0.1, gradient = spsa(c = 0.1, factors = all))", "op_refused", 5,
                      list(theta = 0)), "metropolis_hastings")
  expect_error(op_run(op_lines, "unadjusted(langevin(theta, cov = 1, scale = 0.1, gradient = spsa(c = 0.1, decay = 0.1, factors = all)))", "op_refused", 5,
                      list(theta = 0)), "fixed")
  expect_error(op_run(op_lines, "sgd(theta, gradient = spsa(decay = 0.1, factors = all))", "op_refused", 5, list(theta = 0)), "c, the size")
  expect_error(op_run(op_lines, "sgd(theta, gradient = spsa(c = 0.1, factors = all), subsample = 2)", "op_refused", 5, list(theta = 0)), "give one")
})

# the gradient estimate itself, read from sgd's steps with a tiny rate (z moves by rate * g each iteration)
op_estimates = function(lines, move, name, iterations, initial, rate)
{
  o = op_run(lines, move, name, iterations, initial)
  x = sapply(sort(unique(o$Dimension)), function(k) o$Value[o$Dimension == k])
  x = rbind(unlist(initial), as.matrix(x))
  diff(x)/rate
}

test_that("the spsa estimates are unbiased: two measurements in two dimensions, one measurement", {
  # x[1] ~ N(1, 1), x[2] ~ N(-1, 0.5): at (0, 0) the gradient is (1, -4); the two-measurement estimate
  # g_i + sum_{j != i} g_j Delta_j Delta_i has spread 4 and 1 per draw
  q_lines = c("model {", "  x[1] ~ norm(1, 1)", "  x[2] ~ norm(-1, 0.5)", "}")
  g = op_estimates(q_lines, "sgd(x, rate = 1e-7, gradient = spsa(c = 0.1, factors = all))", "op_unbiased", 4000, list(x = c(0, 0)), 1e-7)
  expect_lt(max(abs(colMeans(g) - c(1, -4))), 0.25)
  # one measurement: f(z + c Delta) Delta / c; in one dimension its mean is [f(z + c) - f(z - c)]/(2c), exact for a
  # quadratic, and its spread |f|/c (c = 1)
  g1 = op_estimates(op_lines, "sgd(theta, rate = 1e-7, gradient = spsa(c = 1, measurements = 1, factors = all))", "op_one", 4000, list(theta = 0), 1e-7)
  exact = sum(op_y) - 0/100
  expect_lt(abs(mean(g1) - exact), 4*sd(g1)/sqrt(length(g1)))
  expect_error(op_run(op_lines, "sgd(theta, gradient = spsa(c = 1, measurements = 3, factors = all))", "op_refused", 5, list(theta = 0)), "1 or 2")
})

# (O3) newton: Spall's adaptive simultaneous-perturbation recursions, and the exact Hessian.
# x[1] ~ N(1, 1), x[2] ~ N(-1, 0.1): curvatures 1 and 100.
nt_lines = c("model {", "  x[1] ~ norm(1, 1)", "  x[2] ~ norm(-1, 0.1)", "}")

test_that("newton with the exact Hessian is Newton's method, also under a transform", {
  # (regularise = 0: the default delta = 1e-4 added to the curvatures would shorten the step by 1e-4 of itself)
  r = op_run(nt_lines, "newton(x, hessian = model, regularise = 0)", "nt_exact", 1, list(x = c(4, 3)), diagnostics = TRUE)
  expect_lt(max(abs(op_last(r$o) - c(1, -1))), 1e-10)
  expect_equal(names(r$d), c("Chain", "Iteration", "gradient_norm", "rate", "curvature_min", "curvature_max"))
  expect_equal(c(r$d$curvature_min, r$d$curvature_max), c(1, 100), tolerance = 1e-10)
  # the variance's maximum likelihood on log s: s^2 = mean(y^2)
  s_lines = c(paste0("data { y = [", paste(op_y, collapse = ", "), "] }"),
              "model {", "  s ~ gamma(2, 1)", "  for (j in 1:10) y[j] ~ norm(0, s)", "}")
  s = op_run(s_lines, "newton(s, hessian = model, factors = [y], transform = [log(s)])", "nt_log", 30, list(s = 0.5))
  expect_lt(abs(op_last(s)^2 - mean(op_y^2)), 1e-8)
})

test_that("2SG: the Hessian from gradients at perturbed points converges, and so does x", {
  # a decaying gain (Spall's practical 0.602): with rate 1 and no decay the first steps, made with the mean of
  # a few estimates whose off-diagonal noise is (1 + 100)/2, can throw the path out
  r = op_run(nt_lines, "newton(x, hessian = spsa(c = 0.1), decay = 0.602)", "nt_2sg", 2000, list(x = c(4, 3)), diagnostics = TRUE)
  expect_lt(max(abs(op_last(r$o) - c(1, -1))), 1e-6)
  expect_equal(tail(r$d$curvature_max, 1), 100, tolerance = 0.05)
  expect_equal(tail(r$d$curvature_min, 1), 1, tolerance = 0.05)
  # warmup: gradient steps with their own gain (stable below 2/100) while the mean accumulates, then Newton steps
  # (after 100 estimates the off-diagonal's noise, 50.5/sqrt(100), can still make the mean nearly singular)
  w = op_run(nt_lines, "newton(x, hessian = spsa(c = 0.1), warmup = 300, warmup_rate = 0.01)", "nt_warmup", 600, list(x = c(4, 3)))
  expect_lt(max(abs(op_last(w) - c(1, -1))), 1e-6)
  # the diagonal map ignores the noisy off-diagonal: here (a diagonal Hessian) each step is exact Newton
  g = op_run(nt_lines, "newton(x, hessian = spsa(c = 0.1), hessian_map = diagonal)", "nt_diagonal", 3, list(x = c(4, 3)))
  expect_lt(max(abs(op_last(g) - c(1, -1))), 1e-3)
})

test_that("2SPSA reaches the maximum of a badly scaled objective where sgd with spsa crawls", {
  # the spsa gradient's noise in the flat direction is the steep one's gradient (Delta_1 Delta_2 g_2), so the
  # gain must decay (Spall's 0.602)
  r = op_run(nt_lines, "newton(x, gradient = spsa(c = 0.01, factors = all), hessian = spsa(c = 0.02), decay = 0.602)", "nt_2spsa", 2000,
             list(x = c(4, 3)), diagnostics = TRUE)
  expect_lt(max(abs(op_last(r$o) - c(1, -1))), 1e-3)
  expect_equal(tail(r$d$curvature_max, 1), 100, tolerance = 0.1)
  # stable for curvature 100 needs rate < 0.02: the flat direction then contracts slowly (and four evaluations a
  # step for newton against two: sgd here has had twice the evaluations)
  s = op_run(nt_lines, "sgd(x, rate = 0.0005, gradient = spsa(c = 0.01, factors = all))", "nt_sgd", 4000, list(x = c(4, 3)))
  expect_gt(abs(op_last(s)[1] - 1), 0.1)
})

test_that("blocking: steps too long, or that lower the objective, are not taken", {
  r = op_run(op_lines, "sgd(theta, rate = 0.05, block_step = 1e-9)", "nt_block_step", 5, list(theta = -3), diagnostics = TRUE)
  expect_true(all(r$o$Value == -3))
  expect_true(all(r$d$blocked == 1))
  # rate 0.25 on curvature 10.01 overshoots (z - mode multiplied by -1.5 each step): the objective falls
  r = op_run(op_lines, "sgd(theta, rate = 0.25, block_objective = 0)", "nt_block_objective", 5, list(theta = -3), diagnostics = TRUE)
  expect_true(all(r$o$Value == -3))
  expect_true(all(r$d$blocked == 1))
  # a step that raises it is taken
  r = op_run(op_lines, "sgd(theta, rate = 0.05, block_objective = 0)", "nt_block_taken", 5, list(theta = -3), diagnostics = TRUE)
  expect_true(all(r$d$blocked == 0))
})

test_that("newton's refusals", {
  expect_error(op_run(nt_lines, "newton(x)", "nt_refused", 5, list(x = c(0, 0))), "hessian = spsa")
  expect_error(op_run(op_lines, "sgd(theta, hessian = model)", "nt_refused", 5, list(theta = 0)), "argument of newton")
  expect_error(op_run(nt_lines, "newton(x, gradient = spsa(c = 0.1, measurements = 1, factors = all), hessian = spsa(c = 0.1))", "nt_refused", 5,
                      list(x = c(0, 0))), "measurements = 1")
  expect_error(op_run(nt_lines, "newton(x, hessian = model, hessian_memory = 10)", "nt_refused", 5, list(x = c(0, 0))), "not averaged")
  expect_error(op_run(nt_lines, "newton(x, hessian = spsa(c = 0.1), hessian_map = cholesky)", "nt_refused", 5, list(x = c(0, 0))),
               "sqrt, shift or diagonal")
  expect_error(op_run(nt_lines, "newton(x, hessian = spsa(c = 0.1), warmup = 10)", "nt_refused", 5, list(x = c(0, 0))), "warmup_rate")
  expect_error(op_run(nt_lines, "unadjusted(newton(x, hessian = model))", "nt_refused", 5, list(x = c(0, 0))), "move of its own")
})

# (O2, O3) a likelihood estimated by a particle filter, of a model with no gradient (a C++ prior): a ~ U(0, 1)
# and a linear-Gaussian state-space model (lang_algorithmic_pf.ilike). The same model with the Kalman filter's
# exact likelihood (kf(inner)) gives the maximum, a = 0.1746 (a very flat likelihood: -6.3918 there, -6.3928
# at 0.22).
pf_files = function()
{
  dir = tempfile()
  dir.create(dir)
  ext = system.file("extdata", package = "ilike")
  file.copy(file.path(ext, "lang_algorithmic_inner.ilike"), dir)
  list(dir = dir, pf = readLines(file.path(ext, "lang_algorithmic_pf.ilike")))
}
pf_run = function(files, move, name, iterations)
{
  f = file.path(files$dir, paste0(name, ".ilike"))
  writeLines(c(files$pf, "algorithm opt {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(a = 0.5)))
  ilike::load_mcmc_output(name)$Value
}

test_that("spsa on a particle filter's likelihood: common random numbers cut the estimate's spread", {
  files = pf_files()
  on.exit(unlink(files$dir, recursive = TRUE), add = TRUE)
  # the estimates at a = 0.5, from sgd's steps with a tiny rate (measured: sd 0.14 with, 0.49 without)
  spread = function(common)
    sd(diff(c(0.5, pf_run(files, paste0("sgd(a, rate = 1e-9, gradient = spsa(c = 0.1, common = ", common, "))"), "pf_spread", 300)))/1e-9)
  expect_lt(spread("true"), 0.5*spread("false"))
})

test_that("adam and 2SPSA with spsa reach the Kalman filter's maximum from the particle filter's estimates", {
  skip_on_cran()
  files = pf_files()
  on.exit(unlink(files$dir, recursive = TRUE), add = TRUE)
  kf = file.path(files$dir, "pf_kf.ilike")
  writeLines(sub("pf\\(inner\\)", "kf(inner)", files$pf), kf)
  recipe = ilike::compile(kf)
  best = optimize(function(a) ilike::evaluate_log(recipe, parameters = list(a = a)), c(0.01, 0.99), maximum = TRUE, tol = 1e-8)$maximum
  # (measured: the average of the last half 0.1745, and 0.1753 for 2SPSA; adam without common random numbers
  # is still at 0.34 after the same number of iterations)
  a = pf_run(files, "adam(a, rate = 0.1, decay = 0.5, gradient = spsa(c = 0.1), transform = [logit(a)])", "pf_adam", 2000)
  expect_lt(abs(mean(a[1001:2000]) - best), 0.005)
  n = pf_run(files, "newton(a, gradient = spsa(c = 0.1), hessian = spsa(c = 0.2), decay = 0.602, transform = [logit(a)])", "pf_2spsa", 2000)
  expect_lt(abs(mean(n[1001:2000]) - best), 0.02)
})

# (SA (b)) adapt = adam(cpp::h, …): a user's adaptation function H through Adam's direction. With a constant
# H = (0.001, 1) the plain recursion moves sd's elements by gain * H, a thousandfold apart; Adam's direction is
# H/(|H| + epsilon), so both move by the sum of the gains rate (n + 1)^-decay.
test_that("adapt = adam(cpp::h): Adam's direction for a user's adaptation function; refusals", {
  lines = c("model {", "  for (j in 1:2) theta[j] ~ norm(0, 1)", "}",
            "algorithm a {", "  move m = metropolis(cpp::step, adapt = ADAPTOR)", "  termination = iterations(200)", "}",
            "cpp {",
            "Parameters step(RandomNumberGenerator &rng, const Parameters &parameters, const Parameters &proposal_parameters) {",
            "  arma::colvec theta = parameters[\"theta\"], sd = proposal_parameters[\"sd\"];",
            "  for (int j = 0; j < 2; ++j) theta[j] = rnorm(rng, theta[j], sd[j]);",
            "  return Parameters(\"theta\", theta);",
            "}",
            "Parameters h(const Parameters &proposal_parameters, const Parameters &parameters, const Parameters &proposed,",
            "             const Parameters &new_parameters, double acceptance_probability) {",
            "  arma::colvec H(2); H[0] = 0.001; H[1] = 1.0;",
            "  return Parameters(\"sd\", H);",
            "}",
            "}")
  run = function(adaptor, name)
  {
    f = tempfile(fileext = ".ilike")
    on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
    writeLines(sub("ADAPTOR", adaptor, lines, fixed = TRUE), f)
    unlink(name, recursive = TRUE)
    ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = c(0, 0))),
                constants = list(sd = c(1, 1)))
    a = ilike::load_mcmc_adaptation(name)$final
    c(a$Value[grepl("sd\\[1\\]", a$Parameter)], a$Value[grepl("sd\\[2\\]", a$Parameter)])
  }
  gains = sum(0.05*((1:200) + 1)^-0.7)
  sd = run("adam(cpp::h, rate = 0.05, decay = 0.7)", "op_adapt_adam")
  expect_equal(sd - 1, rep(gains, 2), tolerance = 1e-5)
  plain = run("cpp::h", "op_adapt_plain")
  expect_equal(plain - 1, sum(((1:200) + 1)^-0.6)*c(0.001, 1), tolerance = 1e-10)
  expect_error(run("adam(cpp::h, decay = 0.4)", "op_adapt_refused"), "diminishes")
  expect_error(run("adam(theta)", "op_adapt_refused"), "user's adaptation function")
})

# (SA (c)) adapt = spsa(…): a proposal's settings tuned for the expected squared jump per unit of cost, by
# simultaneous perturbation with the chain's own iterations as measurements. theta ~ N(0, I_10) with a random
# walk: the jump alpha |y - x|^2 is largest at sd 0.75 (by simulation: 1.228; 1.194 at 0.65, 1.151 at 0.6).
sp_lines = c("model {", "  for (j in 1:10) theta[j] ~ norm(0, 1)", "}")
sp_run = function(move, name, iterations)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(sp_lines, "algorithm a {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = rep(0, 10))))
  ilike::load_mcmc_adaptation(name)
}

test_that("adapt = spsa(): hmc's step and steps are tuned and written; refusals", {
  a = sp_run("metropolis_hastings(hmc(theta, step = 0.05, steps = 5), adapt = spsa(settings = [step, steps]))", "sp_hmc", 500)
  expect_setequal(a$final$Parameter, c("theta.step", "theta.steps"))
  steps = a$final$Value[a$final$Parameter == "theta.steps"]
  expect_true(steps >= 1 && steps == round(steps))
  # the step has grown from a value far too small
  expect_gt(a$final$Value[a$final$Parameter == "theta.step"], 0.05)
  expect_error(sp_run("metropolis(norm_rw(theta, 1), adapt = spsa(settings = steps))", "sp_refused", 5), "tuned by scale")
  expect_error(sp_run("metropolis(norm_rw(theta, 1), adapt = spsa(decay = 0.4))", "sp_refused", 5), "diminishes")
  expect_error(sp_run("metropolis_hastings(barker(theta, 1, 0.1), adapt = spsa())", "sp_refused", 5), "available for")
})

test_that("adapt = spsa() finds the random walk's best step from far below and far above", {
  skip_on_cran()
  # (measured: 0.646 from 0.1 and 0.660 from 5, within 3% of the largest jump; the shortfall is Jensen's
  # inequality, the log of noisy block means)
  for (start in c(0.1, 5))
  {
    a = sp_run(paste0("metropolis(norm_rw(theta, ", start, "), adapt = spsa())"), "sp_rw", 20000)
    sd = start*a$final$Value[a$final$Parameter == "theta.scale"]
    expect_gt(sd, 0.55)
    expect_lt(sd, 0.95)
  }
})

# (SA (d)) gain = venter(…): Venter's adaptive gain for the scale recursion. theta ~ N(0, 1) with norm_rw aiming at
# acceptance 0.44: the root is log scale = log((2/tan(0.22 pi))^2) = 1.7655 (E alpha = (2/pi) atan(2/s)), where the
# slope of the acceptance rate in log scale is only 0.156. With the gain 1/k a slope below 1/2 converges slowly;
# Venter's divides by the estimated slope. (Measured over 5 seeds, the mean squared error of log scale about the root
# over the last half of 20000 iterations: 0.18 with kappa = 1 and C = 1; 0.0008 with venter (kappa 1 by default);
# 0.0020 with the default fixed gain, kappa 0.6.)
vt_run = function(adapt, name, iterations, seed = 1)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c("model {", "  theta ~ norm(0, 1)", "}", "algorithm a {",
               paste0("  move m = metropolis(norm_rw(theta, 1), adapt = ", adapt, ")"),
               paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = seed, initial_values = list(list(theta = 0)))
  a = ilike::load_mcmc_adaptation(name)$trace
  log(a$Value[a$Parameter == "theta.scale"])
}
vt_root = log((2/tan(0.22*pi))^2)

test_that("gain = venter(): stops unperturbed with until; refusals", {
  v = vt_run("scale(target = 0.44, gain = venter(), until = iterations(400))", "vt_until", 600)
  # after adaptation stops the scale is fixed (and written without the perturbation)
  expect_equal(length(unique(v[450:600])), 1)
  expect_error(vt_run("am(gain = venter())", "vt_refused", 5), "acceptance-rate adaptors")
  expect_error(vt_run("scale(gain = kesten())", "vt_refused", 5), "venter")
})

test_that("gain = venter() converges where the gain 1/k is too small for the slope", {
  skip_on_cran()
  mse = function(adapt) mean(sapply(1:3, function(s) mean((vt_run(adapt, "vt_mse", 20000, s)[10001:20000] - vt_root)^2)))
  fixed = mse("scale(target = 0.44, kappa = 1, C = 1)")
  venter = mse("scale(target = 0.44, C = 1, gain = venter())")
  expect_lt(venter, fixed/20)
  expect_lt(venter, 0.003)
})

test_that("gain = venter() on element moves and on acceptance_rate runs and adapts", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "vt_elements", "vt_rate"), recursive = TRUE), add = TRUE)
  writeLines(c("model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)", "}", "algorithm a {",
               "  for (j in 1:3) move m = metropolis(norm_rw(theta[j], 0.1), adapt = scale(gain = venter()))",
               "  termination = iterations(2000)", "}"), f)
  ilike::MCMC(ilike::compile(f), results_name = "vt_elements", seed = 1, initial_values = list(list(theta = c(0, 0, 0))))
  o = ilike::load_mcmc_output("vt_elements")
  # the steps grow from 0.1 towards the target's (acceptance 0.44): the chain explores N(0, 1)
  expect_gt(sd(o$Value[o$Dimension == 1 & o$Iteration > 1000]), 0.6)
  writeLines(c("model {", "  theta ~ norm(0, 1)", "}", "algorithm a {",
               "  move m = metropolis(cpp::step, adapt = acceptance_rate(sd, 0.44, gain = venter()))",
               "  termination = iterations(2000)", "}", "cpp {",
               "Parameters step(RandomNumberGenerator &rng, const Parameters &parameters, const Parameters &proposal_parameters) {",
               "  return Parameters(\"theta\", rnorm(rng, parameters[\"theta\"][0], proposal_parameters[\"sd\"][0]));",
               "}", "}"), f)
  ilike::MCMC(ilike::compile(f), results_name = "vt_rate", seed = 1, initial_values = list(list(theta = 0)),
              constants = list(sd = 0.1))
  a = ilike::load_mcmc_adaptation("vt_rate")$final
  # the sd moves from 0.1 towards the root 2.42 (log scale 1.7655 = 2 log 2.42)
  expect_gt(a$Value[grepl("sd", a$Parameter)], 1)
})

# (O4) maximise(): runs optimiser moves and reports the optimum, its objective and Hessian; termination =
# converged(gradient = …) stops each chain when its optimisers' gradient is that small (chains then differ in length).
test_that("maximise(): the posterior mode and the likelihood's maximum, with their Hessians; converged; refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(op_lines,
               "algorithm post {", "  move m = newton(theta, hessian = model)", "  termination = converged(gradient = 1e-10)", "}",
               "algorithm mle {", "  move m = adam(theta, rate = 0.1, factors = [y])",
               "  termination = converged(gradient = 1e-8, max_iterations = 5000)", "}",
               "algorithm slow {", "  move m = sgd(theta, rate = 1e-6)", "  termination = converged(gradient = 1e-8, max_iterations = 50)", "}",
               "algorithm sample {", "  move m = metropolis(norm_rw(theta, 1))", "  termination = iterations(10)", "}"), f)
  r = ilike::compile(f)
  m = ilike::maximise(r, algorithm = "post", initial_values = list(list(theta = -3)))
  expect_lt(abs(m$optimum[[1]]$theta - op_mode), 1e-10)
  expect_equal(as.numeric(m$hessian), -(10 + 1/100), tolerance = 1e-10)
  expect_lt(m$iterations, 10)
  expect_null(m$factors)
  # the likelihood's maximum (factors = [y]): two restarts, of different lengths
  l = ilike::maximise(r, algorithm = "mle", initial_values = list(list(theta = -3), list(theta = 4)))
  expect_lt(max(abs(sapply(l$optimum, function(p) p$theta) - mean(op_y))), 1e-6)
  expect_equal(as.numeric(l$hessian), -10, tolerance = 1e-10)
  expect_equal(l$factors, 2L)
  expect_equal(length(unique(l$path$Chain)), 2)
  expect_equal(l$objective[1], ilike::evaluate_log(r, parameters = list(theta = l$optimum[[1]]$theta), index = 2L, algorithm = "mle"))
  # not converged: the iterations' limit
  s = ilike::maximise(r, algorithm = "slow", initial_values = list(list(theta = -3)))
  expect_equal(s$iterations, 50L)
  expect_error(ilike::maximise(r, algorithm = "sample", initial_values = list(list(theta = 0))), "must be optimisers")
})

# (L) Laplace(): the posterior approximated by N(m, Sigma) at its mode, on the unconstrained scale by default, with
# the Laplace evidence; draws through the importance sampler, weighted with correct = TRUE.
test_that("Laplace() is exact for a Gaussian posterior: mode, variance, evidence and draws", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "lp_gauss"), recursive = TRUE), add = TRUE)
  writeLines(op_lines, f)
  L = ilike::Laplace(ilike::compile(f), initial_values = list(theta = 0), draws = 2000, results_name = "lp_gauss")
  precision = 10 + 1/100
  S = diag(10) + 100*matrix(1, 10, 10)
  evidence = -0.5*(10*log(2*pi) + as.numeric(determinant(S)$modulus) + as.numeric(t(op_y) %*% solve(S, op_y)))
  expect_equal(L$mode$theta, op_mode, tolerance = 1e-10)
  expect_equal(as.numeric(L$covariance), 1/precision, tolerance = 1e-8)
  expect_equal(L$log_evidence, evidence, tolerance = 1e-8)
  expect_true(L$converged)
  o = ilike::load_smc_output("lp_gauss")
  theta = o$Value[o$ParameterName == "theta"]
  expect_equal(length(theta), 2000)
  expect_lt(abs(mean(theta) - op_mode), 4*sqrt(1/precision/2000))
})

test_that("Laplace() on a positive parameter: the unconstrained scale is far better; correct = TRUE; section settings; refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "lp_correct"), recursive = TRUE), add = TRUE)
  y = op_y[1:5]
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 1)", "  for (j in 1:5) y[j] ~ norm(0, s)", "}",
               "algorithm lap {", "  draws = 0", "}",
               "algorithm flat {", "  draws = 0", "  transform = none", "}",
               "algorithm opt {", "  move m = adam(s, rate = 0.05, transform = [log(s)])", "  termination = iterations(200)", "  draws = 0", "}"), f)
  r = ilike::compile(f)
  lp = function(s) dgamma(s, 2, 1, log = TRUE) + sum(dnorm(y, 0, s, log = TRUE))
  exact = log(integrate(function(s) exp(sapply(s, lp)), 0, Inf)$value)
  auto = ilike::Laplace(r, algorithm = "lap", initial_values = list(s = 1))
  none = suppressWarnings(ilike::Laplace(r, algorithm = "flat", initial_values = list(s = 1)))
  expect_true(auto$transformed)
  expect_false(none$transformed)
  # (measured: errors 0.0037 on log s, 0.12 on s)
  expect_lt(abs(auto$log_evidence - exact), 0.01)
  expect_gt(abs(none$log_evidence - exact), 10*abs(auto$log_evidence - exact))
  expect_warning(ilike::Laplace(r, algorithm = "flat", initial_values = list(s = 1)), "bounded")
  # the mode on log s includes the Jacobian: the mode of log s's density, not of s's
  expect_gt(auto$mode$s, none$mode$s)
  # optimiser moves give the start
  opt = ilike::Laplace(r, algorithm = "opt", initial_values = list(s = 1))
  expect_equal(opt$mode$s, auto$mode$s, tolerance = 1e-8)
  # importance weights: the evidence close to the exact one (measured: error 0.0015 with 20000 draws)
  corrected = ilike::Laplace(r, algorithm = "lap", initial_values = list(s = 1), draws = 5000, correct = TRUE, results_name = "lp_correct")
  expect_lt(abs(corrected$importance_log_evidence - exact), 0.01)
  expect_error(ilike::Laplace(r, algorithm = "lap"), "initial_values")
})

# (I1) integrate x with laplace(…): the latent x integrated out by the Laplace approximation at each value of the
# other parameters. x[i] ~ N(0, s), y[i] ~ N(x[i], 1): x given y and s is Gaussian, so the approximation is exact,
# p(y[i] | s) = N(0, s^2 + 1).
la_y = local({ set.seed(2); round(rnorm(8, 0, 1.5), 3) })
la_lines = function(data_line, integrate) c(paste0("data { y = [", paste(la_y, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 1)",
                                          "  for (i in 1:8) x[i] ~ norm(0, s)", data_line, integrate, "}")

test_that("integrate x with laplace(): exact for a Gaussian latent field; close for a Poisson one; refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(la_lines("  for (i in 1:8) y[i] ~ norm(x[i], 1)", "  integrate x with laplace()"),
               "algorithm grad {", "  move m = metropolis_hastings(langevin(s, cov = 1, scale = 0.1))", "  termination = iterations(5)", "}"), f)
  r = ilike::compile(f)
  for (s in c(0.5, 1, 2))
    expect_equal(ilike::evaluate_log(r, parameters = list(s = s), algorithm = "grad"),
                 dgamma(s, 2, 1, log = TRUE) + sum(dnorm(la_y, 0, sqrt(s^2 + 1), log = TRUE)), tolerance = 1e-10)
  # (I4) gradient moves on s now run: the gradient through the inner mode
  expect_no_error(suppressMessages(ilike::MCMC(r, results_name = "la_grad", seed = 1, initial_values = list(list(s = 1)), algorithm = "grad")))
  unlink("la_grad", recursive = TRUE)
  # y[i] ~ pois(exp(x[i])): the Laplace approximation against quadrature, element by element (measured errors 0.026
  # at s = 0.5 and 0.027 at s = 1)
  counts = c(0, 2, 1, 4, 0, 3, 1, 1)
  writeLines(c(paste0("data { y = [", paste(counts, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 1)",
               "  for (i in 1:8) x[i] ~ norm(0, s)", "  for (i in 1:8) y[i] ~ pois(exp(x[i]))", "  integrate x with laplace(tolerance = 1e-10)", "}"), f)
  p = ilike::compile(f)
  for (s in c(0.5, 1))
  {
    exact = dgamma(s, 2, 1, log = TRUE) + sum(sapply(counts, function(k) log(integrate(function(x) dpois(k, exp(x))*dnorm(x, 0, s), -Inf, Inf)$value)))
    expect_lt(abs(ilike::evaluate_log(p, parameters = list(s = s)) - exact), 0.05)
  }
  writeLines(la_lines("  for (i in 1:8) y[i] ~ norm(x[i], 1)", "  integrate x with laplace(points = 10)"), f)
  expect_error(ilike::compile(f), "tolerance")
})

test_that("integrate x with laplace(): MCMC on the outer parameter gives its exact posterior, and sample_path(x) the latent field's", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "la_mcmc"), recursive = TRUE), add = TRUE)
  writeLines(c(la_lines("  for (i in 1:8) y[i] ~ norm(x[i], 1)", "  integrate x with laplace()"),
               "algorithm a {", "  move m = metropolis(norm_rw(s, 0.5))", "  move p = sample_path(x)", "  termination = iterations(20000)", "}"), f)
  ilike::MCMC(ilike::compile(f), results_name = "la_mcmc", seed = 1, initial_values = list(list(s = 1, x = rep(0, 8))))
  o = ilike::load_mcmc_output("la_mcmc")
  o = o[o$Iteration > 2000, ]
  s = o$Value[o$ParameterName == "s"]
  x1 = o$Value[(o$ParameterName == "x") & (o$Dimension == 1)]
  post = function(s) exp(dgamma(s, 2, 1, log = TRUE) + sapply(s, function(t) sum(dnorm(la_y, 0, sqrt(t^2 + 1), log = TRUE))))
  Z = integrate(post, 0, Inf)$value
  # (measured 0.920 against 0.930; the posterior sd is about 0.5)
  expect_lt(abs(mean(s) - integrate(function(s) s*post(s), 0, Inf)$value/Z), 0.05)
  # x[1] given y: E[x1 | y] = E[s^2/(s^2 + 1) | y] y[1] (measured -0.564 against -0.568)
  expect_lt(abs(mean(x1) - integrate(function(t) t^2/(t^2 + 1)*post(t), 0, Inf)$value/Z*la_y[1]), 0.03)
})

# (I2) INLA(): theta's posterior at design points around its mode, the latent field's marginals as mixtures of the
# points' Gaussians. With the Gaussian latent field above every piece is exact but the integration over s.
test_that("INLA() on a Gaussian latent field: theta's moments, the latent marginals and the evidence", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(la_lines("  for (i in 1:8) y[i] ~ norm(x[i], 1)", "  integrate x with laplace()"), f)
  I = ilike::INLA(ilike::compile(f), initial_values = list(s = 1), draws = 1000, theta_derivatives = "differences")
  expect_equal(I$design, "grid")
  post = function(t) exp(dgamma(t, 2, 1, log = TRUE) + sapply(t, function(u) sum(dnorm(la_y, 0, sqrt(u^2 + 1), log = TRUE))))
  Z = integrate(post, 0, Inf)$value
  E = function(g) integrate(function(t) g(t)*post(t), 0, Inf)$value/Z
  m = E(function(t) t)
  shrink = E(function(t) t^2/(t^2 + 1))
  x1 = shrink*la_y[1]
  sd1 = sqrt(shrink + E(function(t) (t^2/(t^2 + 1))^2)*la_y[1]^2 - x1^2)
  # (measured: 0.93043 against 0.93033, sd 0.4917 against 0.4920; x1 -0.56757 against -0.56751, sd 0.71281;
  # evidence -13.8113 against -13.8111)
  expect_lt(abs(I$theta_summary$mean - m), 0.002)
  expect_lt(abs(I$theta_summary$sd - sqrt(E(function(t) t^2) - m^2)), 0.005)
  expect_lt(abs(I$latent$mean[1] - x1), 0.001)
  expect_lt(abs(I$latent$sd[1] - sd1), 0.001)
  expect_lt(abs(I$log_evidence - log(Z)), 0.002)
  expect_equal(nrow(I$draws), 1000)
  expect_lt(abs(mean(I$draws[["x[1]"]]) - x1), 4*sd1/sqrt(1000))
  # a model with nothing integrated by Laplace
  writeLines(op_lines, f)
  expect_error(ilike::INLA(ilike::compile(f), initial_values = list(theta = 0), theta_derivatives = "differences"), "integrate x with laplace")
})

test_that("INLA() with three hyperparameters: the CCD agrees with a fine grid", {
  set.seed(5)
  xs = rnorm(10, 1, 1)
  Y = round(cbind(xs + rnorm(10, 0, 0.7), xs + rnorm(10, 0, 0.7)), 3)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(paste0("data { y = [", paste(apply(Y, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "] }"),
               "model {", "  mu ~ norm(0, 5)", "  s ~ gamma(2, 1)", "  t ~ gamma(2, 1)",
               "  for (i in 1:10) x[i] ~ norm(mu, s)", "  for (i in 1:10) for (j in 1:2) y[i, j] ~ norm(x[i], t)", "  integrate x with laplace()", "}"), f)
  r = ilike::compile(f)
  C = ilike::INLA(r, initial_values = list(mu = 0, s = 1, t = 1), theta_derivatives = "differences")
  G = ilike::INLA(r, initial_values = list(mu = 0, s = 1, t = 1), design = "grid", step = 0.5, theta_derivatives = "differences")
  expect_equal(C$design, "ccd")
  expect_equal(nrow(C$theta), 15)
  # (measured: theta's means within 0.03; over the ten latent elements, means within 0.033 and sds within 0.026;
  # the CCD's 15 points give theta's sds about 13% small on these skewed scales, and the evidence 0.11 off)
  expect_lt(max(abs(C$theta_summary$mean - G$theta_summary$mean)), 0.05)
  expect_lt(max(abs(C$latent$mean - G$latent$mean)), 0.05)
  expect_lt(max(abs(C$latent$sd - G$latent$sd)), 0.04)
  expect_lt(abs(C$log_evidence - G$log_evidence), 0.2)
})

# (I3a) structured priors of latent fields, lowered into statements: iid, rw1, rw2, ar1 (s a scale, an sd; n the
# length); rw1 and rw2 with a soft sum-to-zero term by default.
test_that("iid, rw1, rw2 and ar1 priors: their log densities; refusals", {
  x = c(0.3, -0.2, 0.5, 0.1, -0.4, 0.2)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  density = function(prior)
  {
    writeLines(c("constants { int n = 6 }", "model {", paste0("  x ~ ", prior), "}"), f)
    ilike::evaluate_log(ilike::compile(f), parameters = list(x = x))
  }
  expect_equal(density("iid(0.7, n)"), sum(dnorm(x, 0, 0.7, log = TRUE)), tolerance = 1e-12)
  expect_equal(density("rw1(0.7, n, constraint = none)"), sum(dnorm(diff(x), 0, 0.7, log = TRUE)), tolerance = 1e-12)
  expect_equal(density("rw1(0.7, n)"), sum(dnorm(diff(x), 0, 0.7, log = TRUE)) - 0.5*(sum(x)/(0.001*sqrt(6)))^2, tolerance = 1e-12)
  expect_equal(density("rw2(0.7, n, constraint = none)"), sum(dnorm(diff(x, differences = 2), 0, 0.7, log = TRUE)), tolerance = 1e-12)
  expect_equal(density("ar1(0.6, 0.7, n)"),
               dnorm(x[1], 0, 0.7/sqrt(1 - 0.36), log = TRUE) + sum(dnorm(x[-1], 0.6*x[-6], 0.7, log = TRUE)), tolerance = 1e-12)
  expect_error(density("rw1(0.7)"), "n is needed")
  expect_error(density("rw1(0.7, n, constraint = hard)"), "soft")
  expect_error(density("iid(0.7, n, constraint = soft)"), "constraint")
})

test_that("integrate x with laplace() on an rw1 smoother is exact (Gaussian data), and INLA runs on it", {
  set.seed(3)
  y = round(cumsum(rnorm(20, 0, 0.3)) + rnorm(20, 0, 0.5), 3)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 4)", "  mu ~ norm(0, 5)",
               "  x ~ rw1(s, 20)", "  for (i in 1:20) y[i] ~ norm(mu + x[i], 0.5)", "  integrate x with laplace()", "}"), f)
  r = ilike::compile(f)
  # the Gaussian integral over x of the prior's terms (with the soft constraint), the data and the priors of s and mu
  exact = function(s, mu)
  {
    D = diff(diag(20))
    A = t(D) %*% D/s^2 + matrix(1, 20, 20)/(0.001*sqrt(20))^2 + diag(20)/0.25
    b = (y - mu)/0.25
    at0 = sum(dnorm(rep(0, 19), 0, s, log = TRUE)) + sum(dnorm(y, mu, 0.5, log = TRUE)) + dgamma(s, 2, 4, log = TRUE) + dnorm(mu, 0, 5, log = TRUE)
    at0 + 0.5*sum(b*solve(A, b)) + 10*log(2*pi) - 0.5*as.numeric(determinant(A)$modulus)
  }
  for (p in list(c(0.2, -0.5), c(0.4, 0)))
    expect_equal(ilike::evaluate_log(r, parameters = list(s = p[1], mu = p[2])), exact(p[1], p[2]), tolerance = 1e-9)
  I = ilike::INLA(r, initial_values = list(s = 0.3, mu = 0), theta_derivatives = "differences")
  expect_equal(nrow(I$latent), 20)
  expect_true(all(is.finite(I$latent$sd)))
})

# (I3b) the sparse route: the Hessian in x from differences of the exact gradient along the colours of its pattern,
# a sparse Cholesky factor, and a soft sum-to-zero term as a rank-one part (Sherman-Morrison, the determinant lemma).
test_that("integrate x with laplace(sparse = …): the sparse route gives the dense route's values, with and without the constraint", {
  set.seed(4)
  n = 300
  y = round(sin(6*(1:n)/n) + rnorm(n, 0, 0.3), 3)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  value = function(prior, sparse)
  {
    writeLines(c(paste0("constants { int n = ", n, " }"), paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {",
                 "  s ~ gamma(2, 50)", "  mu ~ norm(0, 5)", paste0("  x ~ ", prior), "  for (i in 1:n) y[i] ~ norm(mu + x[i], 0.3)",
                 paste0("  integrate x with laplace(sparse = ", sparse, ")"), "}"), f)
    ilike::evaluate_log(ilike::compile(f), parameters = list(s = 0.01, mu = 0.1))
  }
  for (prior in c("rw2(s, n, constraint = none)", "rw2(s, n)", "rw1(s, n)", "ar1(0.9, s, n)"))
    expect_equal(value(prior, "true"), value(prior, "false"), tolerance = 1e-8, label = prior)
  expect_error(value("rw2(s, n)", "maybe"), "auto, true or false")
})

test_that("INLA() with a 300-element rw2 field: the sparse and dense routes agree", {
  skip_on_cran()
  set.seed(4)
  n = 300
  y = round(sin(6*(1:n)/n) + rnorm(n, 0, 0.3), 3)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  run = function(sparse)
  {
    writeLines(c(paste0("constants { int n = ", n, " }"), paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {",
                 "  s ~ gamma(2, 50)", "  mu ~ norm(0, 5)", "  x ~ rw2(s, n)", "  for (i in 1:n) y[i] ~ norm(mu + x[i], 0.3)",
                 paste0("  integrate x with laplace(sparse = ", sparse, ")"), "}"), f)
    ilike::INLA(ilike::compile(f), initial_values = list(s = 0.01, mu = 0), theta_derivatives = "differences")
  }
  a = run("true")
  b = run("false")
  # (theta's mode and Hessian come from finite differences of the two routes'
  # values, which agree only to rounding (1e-8): the differences amplify that.
  # Measured 3.5e-6 here (macOS, R 4.6); above 1e-4 on ubuntu R oldrel-1, CI
  # 2026-12-13, a different BLAS. So 1e-3, not 1e-4.)
  expect_equal(a$theta_summary$mean, b$theta_summary$mean, tolerance = 1e-3)
  expect_equal(a$latent$mean, b$latent$mean, tolerance = 1e-4)
  # (measured: -89.95193 against -89.95203: theta's mode and Hessian by differences of the two routes' values)
  expect_equal(a$log_evidence, b$log_evidence, tolerance = 1e-5)
})


# (I3b) besag(edges, s, n) and gmrf(Q, s) as distributions, with exact second derivatives; exact sparse Hessians
# (one directional dual pass per colour); finite differences only when asked for.
test_that("besag and gmrf: densities, integrated fields (exact, sparse = dense), refusals and explicit differences", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  edges = rbind(c(1, 2), c(2, 3), c(3, 4), c(1, 3), c(5, 6))
  x = c(0.3, -0.2, 0.5, 0.1, -0.4, 0.2)
  rows = function(M) paste0("[", paste(apply(M, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
  writeLines(c(paste0("data { E = ", rows(edges), " }"), "model {", "  x ~ besag(E, 0.7, 6)", "}"), f)
  q = sum((x[edges[, 1]] - x[edges[, 2]])^2)
  # two connected parts: rank 4
  expect_equal(ilike::evaluate_log(ilike::compile(f), parameters = list(x = x)), -4*log(0.7) - 2*log(2*pi) - 0.5*q/0.49, tolerance = 1e-12)
  Q = matrix(c(2, -1, 0, -1, 2, -1, 0, -1, 2), 3)
  y3 = c(0.4, -0.2, 0.9)
  writeLines(c(paste0("data { Q = ", rows(Q), "\n y = [", paste(y3, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 2)",
               "  x ~ gmrf(Q, s)", "  for (i in 1:3) y[i] ~ norm(x[i], 0.5)", "  integrate x with laplace()", "}"), f)
  S = 0.64*solve(Q) + 0.25*diag(3)
  expect_equal(ilike::evaluate_log(ilike::compile(f), parameters = list(s = 0.8)),
               dgamma(0.8, 2, 2, log = TRUE) - 0.5*(3*log(2*pi) + as.numeric(determinant(S)$modulus) + sum(y3*solve(S, y3))), tolerance = 1e-10)
  # a 250-node chain, integrated: the exact sparse route equals the exact dense one
  set.seed(2)
  m = 250
  chain = cbind(1:(m - 1), 2:m)
  y = round(cumsum(rnorm(m, 0, 0.2)) + rnorm(m, 0, 0.5), 3)
  value = function(prior, options)
  {
    writeLines(c(paste0("constants { int m = ", m, " }"), paste0("data { y = [", paste(y, collapse = ", "), "]\n E = ", rows(chain), " }"),
                 "model {", "  s ~ gamma(2, 4)", "  mu ~ norm(0, 5)", paste0("  x ~ ", prior), "  for (i in 1:m) y[i] ~ norm(mu + x[i], 0.5)",
                 paste0("  integrate x with laplace(", options, ")"), "}"), f)
    ilike::evaluate_log(ilike::compile(f), parameters = list(s = 0.2, mu = 0.1))
  }
  expect_equal(value("besag(E, s, m)", "sparse = true"), value("besag(E, s, m)", "sparse = false"), tolerance = 1e-9)
  # no automatic differences: a term without second derivatives is refused, and differences are taken when asked for
  writeLines(c("data { y = [0.4, -0.2, 0.9] }", "model {", "  s ~ gamma(2, 2)", "  x ~ mvt(3, [0, 0, 0], [[1, 0, 0], [0, 1, 0], [0, 0, 1]])",
               "  for (i in 1:3) y[i] ~ norm(x[i], s)", "  integrate x with laplace()", "}"), f)
  expect_error(ilike::evaluate_log(ilike::compile(f), parameters = list(s = 0.5)), "no second derivatives")
  writeLines(sub("laplace()", "laplace(hessian = differences)", readLines(f), fixed = TRUE), f)
  expect_true(is.finite(ilike::evaluate_log(ilike::compile(f), parameters = list(s = 0.5))))
  writeLines(la_lines("  for (i in 1:8) y[i] ~ norm(x[i], 1)", "  integrate x with laplace()"), f)
  r = ilike::compile(f)
  expect_error(ilike::INLA(r, initial_values = list(s = 1)), "theta_derivatives")
  expect_error(ilike::Laplace(r, initial_values = list(s = 1), draws = 0), "derivatives")
})

# (I3b, C558) constraint = exact: the inner Gaussian conditioned on A x = 0 (sum 0; for besag, over each connected part),
# and the integral against a point mass at A x = 0. With Gaussian data the value is exact: the closed form is the
# Gaussian integral over the subspace, divided by sqrt|A A'|.
test_that("constraint = exact: rw1, rw2 and besag against the closed form, dense and sparse; draws keep the constraint", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "la_exact"), recursive = TRUE), add = TRUE)
  rows = function(M) paste0("[", paste(apply(M, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
  closed = function(K, rank, A, y, s, mu, sigma)
  {
    n = length(y)
    B = eigen(diag(n) - t(A) %*% solve(A %*% t(A)) %*% A, symmetric = TRUE)$vectors[, 1:(n - nrow(A)), drop = FALSE]
    r = y - mu
    M = t(B) %*% (K/s^2 + diag(n)/sigma^2) %*% B
    b = t(B) %*% r/sigma^2
    -rank/2*log(2*pi*s^2) - n/2*log(2*pi*sigma^2) - sum(r^2)/(2*sigma^2) + (n - nrow(A))/2*log(2*pi) -
      0.5*as.numeric(determinant(M)$modulus) + 0.5*sum(b*solve(M, b)) - 0.5*as.numeric(determinant(A %*% t(A))$modulus)
  }
  set.seed(3)
  n = 30
  y = round(cumsum(rnorm(n, 0, 0.3)) + rnorm(n, 0, 0.5), 3)
  E = rbind(cbind(1:11, 2:12), cbind(13:29, 14:30)) # two connected parts
  value = function(prior, options)
  {
    writeLines(c(paste0("constants { int m = ", n, " }"), paste0("data { y = [", paste(y, collapse = ", "), "]\n E = ", rows(E), " }"),
                 "model {", "  s ~ gamma(2, 4)", "  mu ~ norm(0, 5)", paste0("  x ~ ", prior), "  for (i in 1:m) y[i] ~ norm(mu + x[i], 0.5)",
                 paste0("  integrate x with laplace(", options, ")"), "}"), f)
    ilike::evaluate_log(ilike::compile(f), parameters = list(s = 0.3, mu = 0.2))
  }
  outer = dgamma(0.3, 2, 4, log = TRUE) + dnorm(0.2, 0, 5, log = TRUE)
  D1 = diff(diag(n))
  D2 = diff(diag(n), differences = 2)
  KB = crossprod(sapply(1:nrow(E), function(r) { v = rep(0, n); v[E[r, 1]] = 1; v[E[r, 2]] = -1; v }) |> t())
  one = matrix(1, 1, n)
  rw1 = value("rw1(s, m, constraint = exact)", "")
  expect_equal(rw1, outer + closed(crossprod(D1), n - 1, one, y, 0.3, 0.2, 0.5), tolerance = 1e-10)
  expect_equal(value("rw1(s, m, constraint = exact)", "sparse = true"), rw1, tolerance = 1e-10)
  expect_equal(value("rw2(s, m, constraint = exact)", "sparse = true"), outer + closed(crossprod(D2), n - 2, one, y, 0.3, 0.2, 0.5), tolerance = 1e-10)
  parts = rbind(rep(c(1, 0), c(12, 18)), rep(c(0, 1), c(12, 18)))
  besag = outer + closed(KB, n - 2, parts, y, 0.3, 0.2, 0.5)
  expect_equal(value("besag(E, s, m, constraint = exact)", ""), besag, tolerance = 1e-10)
  expect_equal(value("besag(E, s, m, constraint = exact)", "sparse = true"), besag, tolerance = 1e-10)
  # the soft term exp(-(sum x / sd)^2 / 2), sd = 0.001 sqrt(n), tends to sd sqrt(2 pi) times the point mass
  expect_equal(rw1 - value("rw1(s, m)", ""), -log(0.001*sqrt(n)*sqrt(2*pi)), tolerance = 1e-3)
  # imposed only by conditioning in the Laplace approximation
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 4)", paste0("  x ~ rw1(s, ", n, ", constraint = exact)"),
               paste0("  for (i in 1:", n, ") y[i] ~ norm(x[i], 0.5)"), "}"), f)
  expect_error(ilike::compile(f), "integrate x with laplace")
  # sample_path(x) draws from the conditioned (singular) Gaussian: every draw sums to 0. (C565) The chain starts
  # without x: its first x is drawn from the Laplace approximation at the starting s, and sums to 0 too.
  writeLines(c(paste0("constants { int m = ", n, " }"), paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 4)",
               "  x ~ rw1(s, m, constraint = exact)", "  for (i in 1:m) y[i] ~ norm(0.2 + x[i], 0.5)", "  integrate x with laplace()", "}",
               "algorithm a {", "  move m = metropolis(norm_rw(s, 0.1))", "  move p = sample_path(x)", "  termination = iterations(50)", "}"), f)
  ilike::MCMC(ilike::compile(f), results_name = "la_exact", seed = 1, initial_values = list(list(s = 0.3)))
  o = ilike::load_mcmc_output("la_exact")
  x = o[o$ParameterName == "x", ]
  expect_equal(length(unique(x$Iteration)), 50)
  sums = tapply(x$Value, x$Iteration, sum)
  # (rounding: the square root of the singular covariance from its eigenvalues; measured 1.1e-7)
  expect_lt(max(abs(sums)), 1e-6)
  expect_gt(sd(x$Value[x$Dimension == 1]), 0.01)
})

# (I3b, C559) selected inversion: the latent variances from the sparse Cholesky factor (Takahashi), with the low-rank
# part (a soft constraint) and an exact constraint as corrections, against the dense inverse
test_that("selected inversion gives the dense inverse's diagonal, with low-rank and constraint corrections", {
  set.seed(1)
  n = 300
  D2 = diff(diag(n), differences = 2)
  P = crossprod(D2)/0.09 + diag(runif(n, 0.5, 4))
  expect_equal(as.vector(ilike:::do_selected_variances(P, matrix(0, n, 0), matrix(0, 0, n))), diag(solve(P)), tolerance = 1e-10)
  # a 2-d grid: the factor fills in
  g = 15
  idx = matrix(1:(g*g), g)
  G = diag(runif(g*g))
  link = function(G, a, b) { G[a, a] = G[a, a] + 1; G[b, b] = G[b, b] + 1; G[a, b] = G[b, a] = -1; G }
  for (i in 1:g) for (j in 1:g) { if (i < g) G = link(G, idx[i, j], idx[i + 1, j]); if (j < g) G = link(G, idx[i, j], idx[i, j + 1]) }
  expect_equal(as.vector(ilike:::do_selected_variances(G, matrix(0, g*g, 0), matrix(0, 0, g*g))), diag(solve(G)), tolerance = 1e-10)
  u = matrix(sqrt(5), n, 1)
  A = matrix(1, 1, n)
  S = solve(P + u %*% t(u) + t(A) %*% A)
  W = S %*% t(A)
  expect_equal(as.vector(ilike:::do_selected_variances(P, cbind(u, t(A)), A)), diag(S - W %*% solve(A %*% W) %*% t(W)), tolerance = 1e-10)
})

# (I4) the exact gradient through the inner mode: df/dtheta (the envelope theorem), plus (1/2) tr(Sigma T_j), T_j the
# derivative of the inner Hessian along (dxhat/dtheta_j, e_j), from generated third derivatives (hyper-dual passes, one
# per colour of the Hessian's pattern). Against central differences of the value (measured errors 1e-12 to 5e-7,
# the differences' own: at n = 4000 they converge to the exact value as O(h^2)).
test_that("integrate x with laplace(): the exact gradient in theta through the inner mode, dense and sparse, with constraints", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  rows = function(M) paste0("[", paste(apply(M, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
  fd = function(r, p, v, h = 1e-5) {
    up = p; up[[v]] = up[[v]] + h; dn = p; dn[[v]] = dn[[v]] - h
    (ilike::evaluate_log(r, parameters = up) - ilike::evaluate_log(r, parameters = dn))/(2*h)
  }
  check = function(lines, p, label)
  {
    writeLines(lines, f)
    r = ilike::compile(f)
    for (v in names(p))
      expect_equal(as.vector(ilike:::evaluate_gradient_log(r, p, v)), fd(r, p, v), tolerance = 1e-5, label = paste(label, v))
  }
  set.seed(5)
  k = rpois(30, exp(0.5 + sin((1:30)/5)))
  pois = function(prior, options, kk) c(paste0("constants { int n = ", length(kk), " }"), paste0("data { k = [", paste(kk, collapse = ", "), "] }"),
                                         "model {", "  s ~ gamma(2, 4)", "  mu ~ norm(0, 5)", paste0("  x ~ ", prior),
                                         "  for (i in 1:n) k[i] ~ pois(exp(mu + x[i]))", paste0("  integrate x with laplace(", options, ")"), "}")
  check(pois("rw1(s, n, constraint = exact)", "", k), list(s = 0.4, mu = 0.3), "rw1, dense, exact constraint")
  check(pois("ar1(0.6, s, n)", "", k), list(s = 0.4, mu = 0.3), "ar1, dense")
  set.seed(6)
  m = 250
  kb = rpois(m, exp(0.3 + sin(6*(1:m)/m)))
  check(pois("rw2(s, n)", "sparse = true", kb), list(s = 0.05, mu = 0.3), "rw2, sparse, soft constraint")
  writeLines(c(paste0("constants { int n = ", m, " }"), paste0("data { k = [", paste(kb, collapse = ", "), "]\n E = ", rows(cbind(1:(m - 1), 2:m)), " }"),
               "model {", "  s ~ gamma(2, 4)", "  mu ~ norm(0, 5)", "  x ~ besag(E, s, n, constraint = exact)",
               "  for (i in 1:n) k[i] ~ pois(exp(mu + x[i]))", "  integrate x with laplace(sparse = true)", "}"), f)
  check(readLines(f), list(s = 0.1, mu = 0.3), "besag, sparse, exact constraint")
  Q = matrix(c(2, -1, 0, -1, 2, -1, 0, -1, 2), 3)
  check(c(paste0("data { Q = ", rows(Q), "\n y = [0.4, -0.2, 0.9] }"), "model {", "  s ~ gamma(2, 2)", "  x ~ gmrf(Q, s)",
          "  for (i in 1:3) y[i] ~ norm(x[i], 0.5)", "  integrate x with laplace()", "}"), list(s = 0.8), "gmrf")
  # a term without (second or third) derivatives: the gradient is refused, not differenced
  writeLines(c("data { y = [0.4, -0.2, 0.9] }", "model {", "  s ~ gamma(2, 2)", "  x ~ mvt(3, [0, 0, 0], [[1, 0, 0], [0, 1, 0], [0, 0, 1]])",
               "  for (i in 1:3) y[i] ~ norm(x[i], s)", "  integrate x with laplace(hessian = differences)", "}"), f)
  expect_error(ilike:::evaluate_gradient_log(ilike::compile(f), list(s = 0.5), "s"), "through the inner mode")
})

test_that("MALA on theta with an integrated Gaussian field targets theta's exact posterior", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "la_mala"), recursive = TRUE), add = TRUE)
  writeLines(c(la_lines("  for (i in 1:8) y[i] ~ norm(x[i], 1)", "  integrate x with laplace()"),
               "algorithm grad {", "  move m = metropolis_hastings(langevin(s, cov = 1, scale = 0.3))", "  termination = iterations(10000)", "}"), f)
  suppressMessages(ilike::MCMC(ilike::compile(f), results_name = "la_mala", seed = 1, initial_values = list(list(s = 1)), algorithm = "grad"))
  o = ilike::load_mcmc_output("la_mala")
  s = tail(o$Value[o$ParameterName == "s"], 9000)
  post = function(s) exp(dgamma(s, 2, 1, log = TRUE) + sapply(s, function(t) sum(dnorm(la_y, 0, sqrt(t^2 + 1), log = TRUE))))
  # (measured: 0.9309 against 0.9277)
  expect_equal(mean(s), integrate(function(s) s*post(s), 0, 50)$value/integrate(post, 0, 50)$value, tolerance = 0.02)
})

# (C561) joint draws: INLA's in C++ at each chosen point (they were made in R by chol, which failed on the singular
# covariance of an exact constraint), and above 3000 elements from the sparse factor, x = mode + Sigma (Perm' L e1 + U e2),
# conditioned by kriging; the same draws serve sample_path(x).
test_that("INLA's joint draws keep an exact constraint and match the latent marginals; above 3000 elements from the sparse factor", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "la_big"), recursive = TRUE), add = TRUE)
  model = function(n, y) c(paste0("constants { int n = ", n, " }"), paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {",
                           "  s ~ gamma(2, 20)", "  mu ~ norm(0, 5)", "  x ~ rw1(s, n, constraint = exact)",
                           "  for (i in 1:n) y[i] ~ norm(mu + x[i], 0.5)", "  integrate x with laplace()", "}")
  set.seed(3)
  writeLines(model(20, round(cumsum(rnorm(20, 0, 0.3)) + rnorm(20, 0, 0.5), 3)), f)
  I = ilike::INLA(ilike::compile(f), initial_values = list(s = 0.3, mu = 0), theta_derivatives = "differences", draws = 500)
  X = as.matrix(I$draws[, grep("^x\\[", names(I$draws))])
  expect_equal(dim(X), c(500L, 20L))
  # (the dense root from the eigenvalues: measured 4.9e-8)
  expect_lt(max(abs(rowSums(X))), 1e-6)
  skip_on_cran()
  set.seed(8)
  n = 3200
  y = round(sin(6*(1:n)/n) + rnorm(n, 0, 0.5), 3)
  writeLines(model(n, y), f)
  r = ilike::compile(f)
  I = ilike::INLA(r, initial_values = list(s = 0.02, mu = 0), theta_derivatives = "differences", draws = 2000)
  X = as.matrix(I$draws[, grep("^x\\[", names(I$draws))])
  # (measured: sums 9e-12; sd ratios 1.0002 on average, 0.950 to 1.044; means within 0.068 sd)
  expect_lt(max(abs(rowSums(X))), 1e-8)
  expect_equal(mean(apply(X, 2, sd)/I$latent$sd), 1, tolerance = 0.01)
  expect_lt(max(abs(colMeans(X) - I$latent$mean)/I$latent$sd), 0.15)
  # sample_path(x) above 3000 elements
  writeLines(c(model(n, y), "algorithm a {", "  move p = sample_path(x)", "  termination = iterations(3)", "}"), f)
  ilike::MCMC(ilike::compile(f), results_name = "la_big", seed = 1, initial_values = list(list(s = 0.02, mu = 0, x = rep(0, n))))
  o = ilike::load_mcmc_output("la_big")
  x = o[(o$ParameterName == "x") & (o$Iteration > 1), ]
  expect_lt(max(abs(tapply(x$Value, x$Iteration, sum))), 1e-8)
})

# (I4 (b)) the simplified Laplace marginals: per element, the inner density's cubic term integrated over the rest of the
# field (gamma1 = (b'g - Sigma_ii T[b,b,b])/2, gamma3 = T[b,b,b]) gives a mean shift and a skewness, and a skew-normal is
# fitted. Checked against the exact marginals at INLA's own points and weights (an iid prior with Poisson data: given
# theta each element's marginal is a one-dimensional integral), so only the latent approximation's error is measured.
test_that("INLA(latent = \"simplified\"): skew-normal marginals closer to the exact ones than the Gaussian; Gaussian data unchanged", {
  for (a in c(-8, 0.5, 20)) for (v in c(-2, 0.3, 1.7))
    expect_equal(ilike:::skew_normal_cdf(v, 0, 1, a), integrate(function(t) 2*dnorm(t)*pnorm(a*t), -Inf, v)$value, tolerance = 1e-8)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  set.seed(11)
  n = 25
  k = rpois(n, exp(-0.5 + rnorm(n, 0, 0.8)))
  writeLines(c(paste0("constants { int n = ", n, " }"), paste0("data { k = [", paste(k, collapse = ", "), "] }"), "model {",
               "  s ~ gamma(2, 2)", "  mu ~ norm(0, 2)", "  x ~ iid(s, n)", "  for (i in 1:n) k[i] ~ pois(exp(mu + x[i]))",
               "  integrate x with laplace()", "}"), f)
  r = ilike::compile(f)
  S = ilike::INLA(r, initial_values = list(s = 0.8, mu = 0), theta_derivatives = "differences")
  G = ilike::INLA(r, initial_values = list(s = 0.8, mu = 0), theta_derivatives = "differences", latent = "gaussian")
  expect_true(all(S$latent$method == "simplified"))
  expect_true(all(G$latent$method == "gaussian"))
  th = S$theta
  exact = t(sapply(seq_len(n), function(i) {
    grid = seq(-6, 6, length.out = 4001)
    pdf = rowSums(sapply(seq_len(nrow(th)), function(j) { d = dnorm(grid, 0, th$s[j])*dpois(k[i], exp(th$mu[j] + grid)); th$weight[j]*d/sum(d) }))
    m = sum(grid*pdf)
    c(mean = m, q025 = approx(cumsum(pdf), grid, 0.025)$y, q975 = approx(cumsum(pdf), grid, 0.975)$y)
  }))
  # (measured max errors, Gaussian against simplified: mean 0.077 and 0.004; q025 0.147 and 0.048; q975 0.284 and 0.040)
  expect_lt(max(abs(S$latent$mean - exact[, "mean"])), 0.01)
  expect_lt(max(abs(S$latent$q025 - exact[, "q025"])), 0.07)
  expect_lt(max(abs(S$latent$q975 - exact[, "q975"])), 0.06)
  expect_gt(max(abs(G$latent$mean - exact[, "mean"])), 0.05)
  # elements: the others stay Gaussian
  E = ilike::INLA(r, initial_values = list(s = 0.8, mu = 0), theta_derivatives = "differences", elements = c(2, 5))
  expect_equal(E$latent$method[c(1, 2, 5)], c("gaussian", "simplified", "simplified"))
  expect_equal(E$latent$mean[c(2, 5)], S$latent$mean[c(2, 5)], tolerance = 1e-10)
  expect_equal(E$latent$mean[1], G$latent$mean[1], tolerance = 1e-10)
  # Gaussian data: T = 0, so the two agree
  set.seed(1)
  writeLines(c(paste0("constants { int n = ", n, " }"), paste0("data { y = [", paste(round(rnorm(n), 3), collapse = ", "), "] }"), "model {",
               "  s ~ gamma(2, 2)", "  x ~ rw1(s, n)", "  for (i in 1:n) y[i] ~ norm(x[i], 0.5)", "  integrate x with laplace()", "}"), f)
  r = ilike::compile(f)
  expect_equal(ilike::INLA(r, initial_values = list(s = 0.5), theta_derivatives = "differences")$latent[, 3:7],
               ilike::INLA(r, initial_values = list(s = 0.5), theta_derivatives = "differences", latent = "gaussian")$latent[, 3:7], tolerance = 1e-12)
  # a term without third derivatives: refused when asked for, a note under auto
  writeLines(c("data { y = [0.4, -0.2, 0.9] }", "model {", "  s ~ gamma(2, 2)", "  x ~ mvt(3, [0, 0, 0], [[1, 0, 0], [0, 1, 0], [0, 0, 1]])",
               "  for (i in 1:3) y[i] ~ norm(x[i], s)", "  integrate x with laplace(hessian = differences)", "}"), f)
  r = ilike::compile(f)
  expect_error(ilike::INLA(r, initial_values = list(s = 0.5), theta_derivatives = "differences", latent = "simplified"), "third derivatives")
  A = ilike::INLA(r, initial_values = list(s = 0.5), theta_derivatives = "differences")
  expect_true(all(A$latent$method == "gaussian"))
  expect_match(A$latent_note, "simplified Laplace")
})

test_that("INLA(latent = \"simplified\") with terms reading two elements (a non-diagonal third derivative) against long MCMC", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "i4b_mcmc"), recursive = TRUE), add = TRUE)
  set.seed(11)
  k = rpois(25, exp(-0.5 + rnorm(25, 0, 0.8)))[1:11]
  lines = c("constants { int n = 12 }", paste0("data { k = [", paste(k, collapse = ", "), "] }"), "model {",
            "  s ~ gamma(2, 2)", "  x ~ iid(s, n)", "  for (i in 1:11) k[i] ~ pois(exp(x[i] + x[i + 1]))")
  writeLines(c(lines, "  integrate x with laplace()", "}"), f)
  S = ilike::INLA(ilike::compile(f), initial_values = list(s = 0.8), theta_derivatives = "differences")
  writeLines(c(lines, "}", "algorithm a {", "  move m = metropolis_hastings(hmc([s, x], step = 0.1, steps = 10))", "  termination = iterations(60000)", "}"), f)
  suppressMessages(ilike::MCMC(ilike::compile(f), results_name = "i4b_mcmc", seed = 3, initial_values = list(list(s = 0.8, x = rep(0, 12)))))
  o = ilike::load_mcmc_output("i4b_mcmc")
  X = o[o$ParameterName == "x" & o$Iteration > 5000, ]
  means = sapply(1:12, function(j) mean(X$Value[X$Dimension == j]))
  # (measured: 0.0065 simplified, 0.086 Gaussian; the rest is theta's grid and Monte Carlo error)
  expect_lt(max(abs(S$latent$mean - means)), 0.03)
})

# (I4 (c)) INLA(check = M): at each design point, M draws of x from its Gaussian weighted by the inner density over the
# Gaussian's (in the evidence's convention), giving each point's ESS and an importance estimate of log p(y | theta).
test_that("INLA(check = …): equal weights for Gaussian data; against exact integrals for Poisson data", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  set.seed(3)
  y = round(cumsum(rnorm(20, 0, 0.3)) + rnorm(20, 0, 0.5), 3)
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 4)", "  mu ~ norm(0, 5)",
               "  x ~ rw1(s, 20, constraint = exact)", "  for (i in 1:20) y[i] ~ norm(mu + x[i], 0.5)", "  integrate x with laplace()", "}"), f)
  I = ilike::INLA(ilike::compile(f), initial_values = list(s = 0.3, mu = 0), theta_derivatives = "differences", check = 50)
  # (measured: differences 4e-9; the inner Laplace approximation is exact here)
  expect_equal(I$check$ess, rep(50, nrow(I$check)), tolerance = 1e-8)
  expect_lt(max(abs(I$check$difference)), 1e-6)
  expect_equal(I$check_log_evidence, I$log_evidence, tolerance = 1e-8)
  set.seed(11)
  n = 8
  k = rpois(n, exp(-0.5 + rnorm(n, 0, 0.8)))
  writeLines(c(paste0("constants { int n = ", n, " }"), paste0("data { k = [", paste(k, collapse = ", "), "] }"), "model {",
               "  s ~ gamma(2, 2)", "  mu ~ norm(0, 2)", "  x ~ iid(s, n)", "  for (i in 1:n) k[i] ~ pois(exp(mu + x[i]))", "  integrate x with laplace()", "}"), f)
  I = ilike::INLA(ilike::compile(f), initial_values = list(s = 0.8, mu = 0), theta_derivatives = "differences", check = 2000)
  exact = sapply(seq_len(nrow(I$check)), function(j) sum(sapply(seq_len(n), function(i)
    log(integrate(function(x) dnorm(x, 0, I$check$s[j])*dpois(k[i], exp(I$check$mu[j] + x)), -Inf, Inf)$value))))
  # (measured: Laplace errors up to 0.87 at the outer points, importance errors up to 0.082, mean -0.002)
  expect_lt(max(abs(I$check$importance - exact)), 0.15)
  expect_lt(abs(mean(I$check$importance - exact)), 0.02)
  expect_gt(max(abs(I$check$laplace - exact)), 0.3)
  expect_true(all(I$check$ess > 50))
  expect_equal(nrow(I$check_latent), n)
})

# (E) exact optimisers: newton(hessian = model, line_search = true) and lbfgs take their step length from a
# backtracking line search (Armijo) instead of the gain, sharing the search with Laplace()'s Newton's method.
test_that("exact optimisers: lbfgs and newton with line_search reach exact optima; the line search rescues Newton; refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  set.seed(1)
  n = 40
  X = round(cbind(1, matrix(rnorm(n*4), n, 4)), 4)
  y = round(drop(X %*% c(1, -2, 0.5, 3, 0) + rnorm(n, 0, 0.7)), 4)
  optimiser = function(name, move, iterations = 500)
    c(paste0("algorithm ", name, " {"), paste0("  move m = ", move), paste0("  termination = converged(gradient = 1e-8, max_iterations = ", iterations, ")"), "}")
  writeLines(c("constants { int n = 40 }", paste0("data { y = [", paste(y, collapse = ", "), "]"),
               paste0("  X = [", paste(apply(X, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "] }"), "model {",
               "  for (j in 1:5) b[j] ~ norm(0, 10)",
               "  for (i in 1:n) y[i] ~ norm(X[i, 1]*b[1] + X[i, 2]*b[2] + X[i, 3]*b[3] + X[i, 4]*b[4] + X[i, 5]*b[5], 0.7)", "}",
               optimiser("lb", "lbfgs(b)"), optimiser("nt", "newton(b, hessian = model, line_search = true)")), f)
  r = ilike::compile(f)
  exact = drop(solve(crossprod(X)/0.49 + diag(5)/100, crossprod(X, y)/0.49))
  # (measured: lbfgs 14 iterations, error 3e-12; newton 3, 2e-15; sgd with a tuned rate 358)
  lb = ilike::maximise(r, algorithm = "lb", initial_values = list(list(b = rep(0, 5))))
  expect_lt(max(abs(lb$optimum[[1]]$b - exact)), 1e-8)
  expect_lt(lb$iterations, 50)
  nt = ilike::maximise(r, algorithm = "nt", initial_values = list(list(b = rep(0, 5))))
  expect_lt(max(abs(nt$optimum[[1]]$b - exact)), 1e-10)
  expect_lt(nt$iterations, 10)
  # -sqrt(1 + x^2): Newton's step x (1 + x^2) overshoots from |x| > 1 (plain newton, rate 1: measured x = 4349 after 200
  # iterations from 2); the line search converges (6 iterations), as lbfgs does (7)
  writeLines(c("model {", "  x ~ norm(0, 1000)", "  factor pot += -sqrt(1 + x^2)", "}",
               optimiser("plain", "newton(x, hessian = model)", 200), optimiser("nt", "newton(x, hessian = model, line_search = true)", 200),
               optimiser("lb", "lbfgs(x)", 200)), f)
  r = ilike::compile(f)
  plain = ilike::maximise(r, algorithm = "plain", initial_values = list(list(x = 2)))
  expect_gt(abs(plain$optimum[[1]]$x), 100)
  for (a in c("nt", "lb"))
  {
    m = ilike::maximise(r, algorithm = a, initial_values = list(list(x = 2)))
    expect_lt(abs(m$optimum[[1]]$x), 1e-6)
    expect_lt(m$iterations, 20)
  }
  # a banana, -(a - 1)^2 - 100 (c - a^2)^2, from (-1.2, 1), on a stacked variable; the Hessian over a stacked move's
  # variables (C567: its name "a;c" was looked up as one variable)
  writeLines(c("model {", "  a ~ norm(1, sqrt(0.5))", "  c ~ norm(a^2, sqrt(0.005))", "}", optimiser("lb", "lbfgs([a, c])", 1000)), f)
  m = ilike::maximise(ilike::compile(f), algorithm = "lb", initial_values = list(list(a = -1.2, c = 1)))
  expect_equal(unname(unlist(m$optimum[[1]][c("a", "c")])), c(1, 1), tolerance = 1e-6)
  expect_equal(dim(m$hessian), c(2L, 2L))
  # the maximum of a posterior with x integrated out by Laplace (lang_inla.ilike's model), by lbfgs on (s, mu) with
  # C560's exact gradient through the inner mode, against Laplace()'s Newton's method (measured: equal to 7 digits;
  # lbfgs 10 iterations); a stacked variable with a transform (C567: refused before for every optimiser)
  lines = readLines(system.file("extdata", "lang_inla.ilike", package = "ilike"))
  lines = lines[seq_len(grep("^algorithm", lines)[1] - 1)]
  writeLines(lines, f)
  L = suppressWarnings(ilike::Laplace(ilike::compile(f), initial_values = list(s = 0.2, mu = 0), transform = "none", derivatives = "differences"))
  writeLines(c(lines, "algorithm opt {", "  move m = lbfgs([s, mu], transform = [log(s)])",
               "  termination = converged(gradient = 1e-6, max_iterations = 200)", "}"), f)
  m = suppressWarnings(ilike::maximise(ilike::compile(f), algorithm = "opt", initial_values = list(list(s = 0.2, mu = 0))))
  expect_equal(unname(unlist(m$optimum[[1]][c("s", "mu")])), unname(unlist(L$mode[c("s", "mu")])), tolerance = 1e-5)
  # refusals
  writeLines(c("model {", "  x ~ norm(0, 1)", "}", optimiser("a", "lbfgs(x, rate = 0.5)")), f)
  expect_error(suppressMessages(ilike::maximise(ilike::compile(f), algorithm = "a", initial_values = list(list(x = 1)))), "no argument called rate")
  writeLines(c("model {", "  x ~ norm(0, 1)", "}", optimiser("a", "lbfgs(x, gradient = spsa(c = 0.1, factors = all))")), f)
  expect_error(ilike::compile(f), "gradient = spsa")
  writeLines(c("model {", "  x ~ norm(0, 1)", "}", optimiser("a", "newton(x, hessian = spsa(c = 0.1), line_search = true)")), f)
  expect_error(suppressMessages(ilike::maximise(ilike::compile(f), algorithm = "a", initial_values = list(list(x = 1)))), "needs hessian = model")
  writeLines(c("model {", "  x ~ norm(0, 1)", "}", optimiser("a", "newton(x, hessian = model, line_search = true, rate = 0.5)")), f)
  expect_error(suppressMessages(ilike::maximise(ilike::compile(f), algorithm = "a", initial_values = list(list(x = 1)))), "rate, decay and offset do not apply")
  files = pf_files()
  on.exit(unlink(files$dir, recursive = TRUE), add = TRUE)
  expect_error(pf_run(files, "lbfgs(a, transform = [logit(a)])", "pf_lbfgs", 5), "factor 2 is an estimate")
})

# (G) global optimisation by annealing: SMC following exp(power l) beyond power 1 (annealed SMC; one particle and a
# fixed schedule: simulated annealing); annealing(…, objective = likelihood | posterior | whole_posterior, steps = n);
# maximise() runs such a section and returns the best particle of the last generation, refine = a local section.
test_that("annealing beyond power 1: the three objectives, steps, maximise() with refine, simulated annealing; refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  y = c(1.2, 0.4, 2.1, 1.7, 0.9)
  sec = function(name, objective, schedule = "[0, 1, 1000]", extra = character(0)) c(paste0("algorithm ", name, " {"),
    "  move = metropolis(norm_rw(theta, 0.5), smc_adapt = gaussian(2.38))", "  termination = iterations(2)",
    paste0("  sequence = annealing(power, ", schedule, if (objective == "") "" else paste0(", objective = ", objective), ")"),
    "  target = cess(0.9)", "  particles = 500", extra, "}")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 0.5)", "  for (j in 1:5) y[j] ~ norm(theta, 1)", "}",
               sec("lik", ""), sec("post", "posterior"), sec("whole", "whole_posterior"), sec("postq", "posterior", extra = "  proposal = norm(theta, 0, 3)"),
               sec("half_post", "posterior", "[0, 0.5]"), sec("half_whole", "whole_posterior", "[0, 0.5]")), f)
  r = ilike::compile(f)
  final_moments = function(a) {
    d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE))
    suppressMessages(ilike::SMC_with_MCMC(r, algorithm = a, results_name = "x", results_path = d, seed = 1))
    o = ilike::load_smc_output(file.path(d, "x"))
    o = o[o$Target == max(o$Target) & o$Iteration == max(o$Iteration[o$Target == max(o$Target)]) & o$ParameterName == "theta", ]
    w = exp(o$LogWeight - max(o$LogWeight)); w = w/sum(w)
    c(sum(w*o$Value), sqrt(sum(w*o$Value^2) - sum(w*o$Value)^2))
  }
  # normal-normal: the MLE is mean(y) = 1.26 and the posterior mode 6.3/9 = 0.7; at power 1000 the sd is about
  # 1/sqrt(5000) (likelihood) or 1/sqrt(9000) (posterior) (measured: 1.259, 0.7003, 0.7007, and 0.7007 with a proposal)
  expect_equal(final_moments("lik")[1], mean(y), tolerance = 0.02)
  for (a in c("post", "whole", "postq"))
    expect_equal(final_moments(a)[1], sum(y)/9, tolerance = 0.02)
  # below 1 the objectives differ: posterior is p L^0.5 (precision 4 + 2.5), whole_posterior (p L)^0.5 (precision 4.5)
  # (Monte Carlo error with 500 particles: six seeds gave means 0.64 to 0.71 for whole_posterior's 0.70; with 5000
  # particles and a fixed schedule 0.705, sd 0.476 against 0.471)
  expect_equal(final_moments("half_post"), c(0.5*sum(y)/6.5, 1/sqrt(6.5)), tolerance = 0.1)
  expect_equal(final_moments("half_whole"), c(sum(y)/9, 1/sqrt(4.5)), tolerance = 0.1)
  # a wide local peak at -3 and a narrow global one at 4 (heights 1 and 7)
  writeLines(c("model {", "  theta ~ norm(0, 10)", "  factor bumps += log(exp(-0.5*((theta + 3)/0.3)^2) + 7*exp(-0.5*((theta - 4)/0.1)^2))", "}",
               "algorithm local {", "  move m = lbfgs(theta, factors = [bumps])", "  termination = converged(gradient = 1e-8, max_iterations = 200)", "}",
               "algorithm smc {", "  move = metropolis(norm_rw(theta, 1), smc_adapt = gaussian(2.38))", "  termination = iterations(5)",
               "  sequence = annealing(power, [0, 1, 1000])", "  target = cess(0.9)", "  particles = 200", "}",
               "algorithm sa {", "  move = metropolis(norm_rw(theta, 0.3))", "  termination = iterations(1)",
               "  sequence = annealing(power, [0, 1, 1000], steps = 2000)", "  particles = 1", "}",
               "algorithm sacess {", "  move = metropolis(norm_rw(theta, 0.3))", "  termination = iterations(1)",
               "  sequence = annealing(power, [0, 1, 1000])", "  target = cess(0.9)", "  particles = 1", "}",
               "algorithm below {", "  move = metropolis(norm_rw(theta, 1))", "  termination = iterations(1)", "  sequence = annealing(power, [0, 1])", "  particles = 10", "}"), f)
  r = ilike::compile(f)
  local = ilike::maximise(r, algorithm = "local", initial_values = list(list(theta = -2)))
  expect_equal(local$optimum[[1]]$theta, -3, tolerance = 0.01)
  # (measured: 3.999998, 0.36 s, 5 of 5 seeds; refined to 4 to 1e-8)
  global = suppressMessages(ilike::maximise(r, algorithm = "smc", seed = 1))
  expect_lt(abs(global$optimum[[1]]$theta - 4), 1e-3)
  expect_equal(global$method, "annealing")
  refined = suppressMessages(ilike::maximise(r, algorithm = "smc", seed = 1, refine = "local"))
  expect_lt(abs(refined$optimum[[1]]$theta - 4), 1e-8)
  expect_equal(refined$annealed_optimum, global$optimum)
  # simulated annealing: 2002 targets of one particle (measured 0.09 s with the output written once, 20 s when written
  # at each target), the schedule from steps: equal steps to 1, geometric above
  sa = suppressMessages(ilike::maximise(r, algorithm = "sa", seed = 1))
  expect_equal(sa$iterations, 2002)
  expect_true(abs(abs(sa$optimum[[1]]$theta - 0.5) - 3.5) < 0.05) # one of the two peaks
  # refusals
  expect_error(suppressMessages(ilike::maximise(r, algorithm = "sacess")), "cannot choose the next target")
  expect_error(suppressMessages(ilike::maximise(r, algorithm = "below")), "needs powers above 1")
  expect_error(ilike::maximise(r, algorithm = "smc", initial_values = list(list(theta = 0))), "initial_values do not apply")
  writeLines(c("model {", "  theta ~ norm(0, 1)", "}", "algorithm a {", "  move = metropolis(norm_rw(theta, 1))", "  termination = iterations(1)",
               "  sequence = parameter(theta, [0, 1], objective = posterior)", "  particles = 10", "}"), f)
  expect_error(ilike::compile(f), "objective = … is an option of sequence = annealing")
  writeLines(c("model {", "  theta ~ norm(0, 1)", "}", "algorithm a {", "  move = metropolis(norm_rw(theta, 1))", "  termination = iterations(1)",
               "  sequence = annealing(power, [0, 1], objective = mode)", "  particles = 10", "}"), f)
  expect_error(ilike::compile(f), "objective = likelihood \\| posterior \\| whole_posterior")
  skip_on_cran()
  # simulated annealing's chance of the narrow global peak is low with this move (measured: 2 of 20 seeds), annealed
  # SMC's high (5 of 5)
  hits = sapply(1:20, function(s) abs(suppressMessages(ilike::maximise(r, algorithm = "sa", seed = s))$optimum[[1]]$theta - 4) < 0.05)
  expect_gt(sum(hits), 0)
  expect_lt(sum(hits), 20)
})

# (R) root-finding: move m = robbins_monro(x, h = cpp::h, …), Robbins-Monro on a user's function h, with
# jacobian = spsa(c = …) Spall's root-finding 2SG; find_root() runs such a section.
test_that("robbins_monro and find_root: exact, rotating and noisy h; refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  sec = function(name, move, term = "converged(gradient = 1e-10, max_iterations = 5000)")
    c(paste0("algorithm ", name, " {"), paste0("  move m = ", move), paste0("  termination = ", term), "}")
  h_file = function(model, body, sections)
    writeLines(c(model, sections, "cpp {", "Parameters h(RandomNumberGenerator &rng, const Parameters &parameters) {", body, "}", "}"), f)
  # h = 2 - theta^3, root 2^(1/3) (measured: 41 iterations; 2SG 20)
  h_file(c("model {", "  theta ~ norm(0, 10)", "}"),
         c("  double t = parameters[\"theta\"][0];", "  Parameters out;", "  out[\"theta\"] = arma::mat(1, 1, arma::fill::value(2.0 - t*t*t));", "  return out;"),
         c(sec("rm", "robbins_monro(theta, h = cpp::h, rate = 0.1, decay = 0)"),
           sec("sg", "robbins_monro(theta, h = cpp::h, rate = 1, decay = 0, jacobian = spsa(c = 0.01))"),
           sec("opt", "lbfgs(theta)")))
  r = ilike::compile(f)
  for (a in c("rm", "sg"))
  {
    m = ilike::find_root(r, algorithm = a, initial_values = list(list(theta = 0.5)))
    expect_equal(m$root[[1]]$theta, 2^(1/3), tolerance = 1e-9)
    expect_lt(m$h_norm, 1e-9)
  }
  expect_error(ilike::find_root(r, algorithm = "opt", initial_values = list(list(theta = 0.5))), "must be robbins_monro")
  expect_error(ilike::maximise(r, algorithm = "rm", initial_values = list(list(theta = 0.5))), "use find_root")
  # h = A (target - theta) with A = [[1, 3], [-3, 1]] (a rotating, non-symmetric Jacobian): Robbins-Monro with a scalar
  # gain spirals in (measured: 524 iterations), 2SG converges in a few dozen once Jbar has a few estimates
  h_file(c("model {", "  for (j in 1:2) theta[j] ~ norm(0, 10)", "}"),
         c("  arma::colvec t = parameters[\"theta\"];", "  arma::mat A = {{1.0, 3.0}, {-3.0, 1.0}};", "  arma::colvec target = {1.0, -2.0};",
           "  Parameters out;", "  out[\"theta\"] = A*(target - t);", "  return out;"),
         c(sec("rm", "robbins_monro(theta, h = cpp::h, rate = 0.05, decay = 0)", "converged(gradient = 1e-8, max_iterations = 5000)"),
           sec("sg", "robbins_monro(theta, h = cpp::h, rate = 1, decay = 0, jacobian = spsa(c = 0.01), warmup = 20, warmup_rate = 0.05)",
               "converged(gradient = 1e-8, max_iterations = 5000)")))
  r = ilike::compile(f)
  rm = ilike::find_root(r, algorithm = "rm", initial_values = list(list(theta = c(0, 0))))
  sg = ilike::find_root(r, algorithm = "sg", initial_values = list(list(theta = c(0, 0))))
  expect_equal(rm$root[[1]]$theta, c(1, -2), tolerance = 1e-7)
  expect_equal(sg$root[[1]]$theta, c(1, -2), tolerance = 1e-7)
  expect_lt(sg$iterations, rm$iterations/4)
  # refusals
  h_file(c("model {", "  theta ~ norm(0, 10)", "}"), c("  Parameters out;", "  out[\"theta\"] = arma::mat(1, 1, arma::fill::value(1.0));", "  return out;"),
         sec("a", "robbins_monro(theta, h = cpp::h, factors = [theta])"))
  expect_error(ilike::compile(f), "factors = … does not apply")
  h_file(c("model {", "  theta ~ norm(0, 10)", "}"), c("  Parameters out;", "  return out;"), sec("a", "robbins_monro(theta, rate = 0.1)"))
  expect_error(ilike::compile(f), "give h")
  h_file(c("model {", "  theta ~ norm(0, 10)", "}"), c("  Parameters out;", "  out[\"theta\"] = arma::mat(1, 1, arma::fill::value(1.0));", "  return out;"),
         sec("a", "robbins_monro(theta, h = cpp::h, warmup = 5, warmup_rate = 0.1)"))
  expect_error(suppressMessages(ilike::find_root(ilike::compile(f), algorithm = "a", initial_values = list(list(theta = 0)))), "warmup goes with jacobian")
  skip_on_cran()
  # the method of simulated moments: theta the location of a lognormal simulator, h = 5 - the mean of 20 draws,
  # root log(5) - 0.5; the Polyak average of 4000 iterations over 10 seeds (measured: RMS error 0.0064 for Robbins-
  # Monro with gain 0.2/k, 0.0077 for 2SG: with a well-chosen gain, plain Robbins-Monro is as good in one dimension)
  h_file(c("model {", "  theta ~ norm(0, 10)", "}"),
         c("  double t = parameters[\"theta\"][0], s = 0.0;", "  for (int i = 0; i < 20; ++i) s += std::exp(t + rnorm(rng, 0.0, 1.0));",
           "  Parameters out;", "  out[\"theta\"] = arma::mat(1, 1, arma::fill::value(5.0 - s/20.0));", "  return out;"),
         sec("rm", "robbins_monro(theta, h = cpp::h, rate = 0.2, decay = 1)", "iterations(4000)"))
  r = ilike::compile(f)
  err = sapply(1:10, function(s) ilike::find_root(r, algorithm = "rm", seed = s, initial_values = list(list(theta = 0)))$average[[1]]$theta - (log(5) - 0.5))
  expect_lt(sqrt(mean(err^2)), 0.015)
})

# (A) INLA(check = M, check_method = "annealed"): an SMC sampler of M particles at each design point from the Laplace
# Gaussian to the inner density (cess 0.9, pCN moves about the Gaussian), its evidence in place of the importance
# estimate of log p(y | theta)
test_that("the annealed check: exact for Gaussian data; against exact integrals; a large field; refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  set.seed(3)
  y = round(cumsum(rnorm(20, 0, 0.3)) + rnorm(20, 0, 0.5), 3)
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 4)", "  mu ~ norm(0, 5)",
               "  x ~ rw1(s, 20, constraint = exact)", "  for (i in 1:20) y[i] ~ norm(mu + x[i], 0.5)", "  integrate x with laplace()", "}"), f)
  r = ilike::compile(f)
  # (the inner density is the Gaussian: one step, the exact evidence; measured differences 5e-9)
  I = ilike::INLA(r, initial_values = list(s = 0.3, mu = 0), theta_derivatives = "differences", check = 50, check_method = "annealed")
  expect_true(all(I$check$steps == 1))
  expect_lt(max(abs(I$check$difference)), 1e-6)
  expect_true(all(is.na(I$check$ess)))
  expect_error(ilike::INLA(r, initial_values = list(s = 0.3, mu = 0), theta_derivatives = "differences", check_method = "annealed"),
               "uses check = M particles")
  expect_error(ilike::INLA(r, initial_values = list(s = 0.3, mu = 0), theta_derivatives = "differences", check = 10, check_method = "tempered"),
               "check_method is")
  set.seed(11)
  n = 8
  k = rpois(n, exp(-0.5 + rnorm(n, 0, 0.8)))
  writeLines(c(paste0("constants { int n = ", n, " }"), paste0("data { k = [", paste(k, collapse = ", "), "] }"), "model {",
               "  s ~ gamma(2, 2)", "  mu ~ norm(0, 2)", "  x ~ iid(s, n)", "  for (i in 1:n) k[i] ~ pois(exp(mu + x[i]))", "  integrate x with laplace()", "}"), f)
  # (measured with 500: largest error 0.041 with rho fixed at 0.5, 0.066 with rho tuned by esjd (L1, C578), against
  # 0.223 for importance sampling, about 1 s against 0.06 s)
  r = ilike::compile(f)
  I = ilike::INLA(r, initial_values = list(s = 0.8, mu = 0), theta_derivatives = "differences", check = 200, check_method = "annealed")
  exact = sapply(seq_len(nrow(I$check)), function(j) sum(sapply(seq_len(n), function(i)
    log(integrate(function(x) dnorm(x, 0, I$check$s[j])*dpois(k[i], exp(I$check$mu[j] + x)), -Inf, Inf)$value))))
  expect_lt(max(abs(I$check$importance - exact)), 0.15)
  expect_gt(max(abs(I$check$laplace - exact)), 0.3)
  # (L1) rho fixed: also within the error; and different from the tuned run (the tuning acts in an inner SMC)
  J = ilike::INLA(r, initial_values = list(s = 0.8, mu = 0), theta_derivatives = "differences", check = 200, check_method = "annealed", check_rho = 0.5)
  expect_lt(max(abs(J$check$importance - exact)), 0.15)
  expect_false(isTRUE(all.equal(I$check$importance, J$check$importance)))
  expect_error(ilike::INLA(r, initial_values = list(s = 0.8, mu = 0), theta_derivatives = "differences", check = 20, check_method = "annealed", check_rho = 1.5),
               "check_rho is NULL")
  skip_on_cran()
  # 2000 Poisson counts, 92% zeros: importance weights degenerate (measured ESS 1 to 11 of 100, estimates at the first
  # point -14.37 to -14.96 over four seeds, at the last -52.5 to -64.7); annealed 8 to 19 steps, -13.98 to -14.27 and
  # -52.0 to -54.9 (1.25 minutes against 21 s)
  set.seed(5)
  n = 2000
  k = rpois(n, exp(-3 + rnorm(n, 0, 1)))
  writeLines(c(paste0("constants { int n = ", n, " }"), paste0("data { k = [", paste(k, collapse = ", "), "] }"), "model {",
               "  s ~ gamma(4, 4)", "  x ~ iid(s, n)", "  for (i in 1:n) k[i] ~ pois(exp(-3 + x[i]))", "  integrate x with laplace()", "}"), f)
  r = ilike::compile(f)
  first = sapply(1:2, function(seed) {
    I = ilike::INLA(r, initial_values = list(s = 1), theta_derivatives = "differences", check = 100, check_method = "annealed", seed = seed)
    expect_true(all(I$check$steps > 3))
    I$check$importance[1]
  })
  expect_lt(abs(diff(first)), 0.5)
})

# (L3, L4, C577) Laplace()'s fit searches by L-BFGS when its Hessian would be by differences of an exact gradient
# (the Hessian then made once, at the mode); maximise()'s annealing search keeps the best point of all generations
test_that("fit searches by L-BFGS without second derivatives; the best point of an annealing search", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("model {", "  for (i in 1:50) theta[i] ~ norm(0, 1000)", "  factor lik = density(log = cpp::lp, gradient = cpp::gp)", "}", "cpp {",
    "const int d = 50;",
    "arma::mat precision() { arma::mat P(d, d, arma::fill::zeros); for (int i = 0; i < d; ++i) { P(i, i) = 2.0 + 0.1*i; if (i > 0) { P(i, i - 1) = -0.9; P(i - 1, i) = -0.9; } } return P; }",
    "arma::colvec centre() { arma::colvec m(d); for (int i = 0; i < d; ++i) m(i) = std::sin(0.3*i); return m; }",
    "double lp(const Parameters &parameters, const Data &data) { arma::colvec z = arma::vectorise(parameters[\"theta\"]) - centre(); return -0.5*arma::dot(z, precision()*z); }",
    "arma::mat gp(const std::string &variable, const Parameters &parameters, const Data &data) { arma::colvec z = arma::vectorise(parameters[\"theta\"]) - centre(); return arma::mat(-(precision()*z)); }",
    "}"), f)
  # (measured: 35 iterations, 0.02 s, mode within 1.4e-9 and covariance within 3.5e-12 of the closed form)
  L = ilike::Laplace(ilike::compile(f), initial_values = list(theta = rep(0, 50)), transform = "none", derivatives = "differences")
  expect_equal(L$search, "lbfgs")
  P = matrix(0, 50, 50)
  for (i in 1:50) { P[i, i] = 2 + 0.1*(i - 1); if (i > 1) { P[i, i - 1] = -0.9; P[i - 1, i] = -0.9 } }
  Q = P + diag(50)/1e6
  expect_lt(max(abs(unlist(L$mode) - solve(Q, P %*% sin(0.3*(0:49))))), 1e-7)
  expect_lt(max(abs(L$covariance - solve(Q))), 1e-8)
  # the best point of all generations: its objective, evaluated again, is the one reported (a flat generation's
  # point is its chain's final state), and it is at least the last generation's best
  writeLines(c("model {", "  theta ~ norm(0, 10)", "  factor bumps += log(exp(-0.5*((theta + 3)/0.3)^2) + 7*exp(-0.5*((theta - 4)/0.1)^2))", "}",
               "algorithm smc {", "  move = metropolis(norm_rw(theta, 1), smc_adapt = gaussian(2.38))", "  termination = iterations(5)",
               "  sequence = annealing(power, [0, 1, 1000])", "  target = cess(0.9)", "  particles = 100", "}"), f)
  r = ilike::compile(f)
  m = suppressMessages(ilike::maximise(r, algorithm = "smc", seed = 3))
  expect_gte(m$best_objective, m$objective)
  expect_equal(ilike::evaluate_log(r, parameters = m$best[[1]], index = m$factors, algorithm = "smc"), m$best_objective, tolerance = 1e-8)
})

# (B2 stage 1) integrate [beta, x] with laplace(): a list of variables integrated together, z = (beta, x), with the cross
# terms between them; exact for a Gaussian model, dense and sparse; per-variable constraints; INLA's labels; sample_path
test_that("integrate [beta, x] with laplace(): the joint field", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  set.seed(3)
  n = 12
  y = round(rnorm(n, 1, 1), 2)
  model = function(prior, integrate, extra = character(0)) c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 2)",
    "  beta ~ norm(0, 2)", paste0("  ", prior), paste0("  for (i in 1:", n, ") y[i] ~ norm(beta + x[i], 0.5)"), paste0("  ", integrate), "}", extra)
  # y ~ N(0, 4 11' + (s^2 + 0.25) I) given s (measured: equal to 1e-5 or better, dense and sparse, at s = 0.3, 0.8, 1.5)
  exact = function(s) { S = 4*matrix(1, n, n) + (s^2 + 0.25)*diag(n)
    -0.5*n*log(2*pi) - 0.5*determinant(S)$modulus[1] - 0.5*sum(y*solve(S, y)) + dgamma(s, 2, 2, log = TRUE) }
  iid = paste0("for (i in 1:", n, ") x[i] ~ norm(0, s)")
  writeLines(model(iid, "integrate [beta, x] with laplace()"), f)
  r = ilike::compile(f)
  writeLines(model(iid, "integrate [beta, x] with laplace(sparse = true)"), f)
  rs = ilike::compile(f)
  for (s in c(0.3, 1.5))
  {
    expect_equal(ilike::evaluate_log(r, parameters = list(s = s)), exact(s), tolerance = 1e-7)
    expect_equal(ilike::evaluate_log(rs, parameters = list(s = s)), exact(s), tolerance = 1e-7)
  }
  # an rw1 field beside the intercept: exact (sum 0) and soft constraints, dense = sparse; exact - soft is the soft
  # term's normaliser, log(0.001 sqrt(2 pi n)) negated (as C558)
  rw1 = function(constraint) paste0("x ~ rw1(s, ", n, ", constraint = ", constraint, ")")
  value = function(constraint, sparse) {
    writeLines(model(rw1(constraint), paste0("integrate [beta, x] with laplace(sparse = ", sparse, ")")), f)
    ilike::evaluate_log(ilike::compile(f), parameters = list(s = 0.3))
  }
  expect_equal(value("exact", "false"), value("exact", "true"), tolerance = 1e-8)
  expect_equal(value("soft", "false"), value("soft", "true"), tolerance = 1e-8)
  expect_equal(value("exact", "false") - value("soft", "false"), -log(0.001*sqrt(2*pi*n)), tolerance = 1e-3)
  # INLA: each element labelled with its variable; the constraint holds
  writeLines(model(rw1("exact"), "integrate [beta, x] with laplace()"), f)
  re = ilike::compile(f)
  m = suppressMessages(ilike::INLA(re, initial_values = list(s = 0.3), theta_derivatives = "differences", latent = "gaussian", seed = 1, draws = 3))
  expect_equal(m$latent$variable, c("beta", rep("x", n)))
  expect_equal(m$latent$element, c(1L, seq_len(n)))
  expect_lt(abs(sum(m$latent$mean[m$latent$variable == "x"])), 1e-8)
  expect_equal(names(m$draws)[2:3], c("beta[1]", "x[1]"))
  # sample_path([beta, x]) draws both, keeping the constraint
  writeLines(model(rw1("exact"), "integrate [beta, x] with laplace()",
                   c("algorithm m {", "  move = metropolis(norm_rw(s, 0.05))", "  move = sample_path([beta, x])", "  termination = iterations(50)", "}")), f)
  d = tempfile()
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(ilike::compile(f), algorithm = "m", initial_values = list(list(s = 0.3)), results_name = "x", results_path = d, seed = 1))
  o = ilike::load_mcmc_output(file.path(d, "x"))
  expect_true(all(c("s", "beta", "x") %in% o$ParameterName))
  xs = o[o$ParameterName == "x", ]
  expect_lt(max(abs(tapply(xs$Value, xs$Iteration, sum))), 1e-6)
  # (B2 stage 2, C583) with Poisson data: the list equals the same model written as one stacked variable z = (beta, x),
  # in the value, the gradient through the mode (dense and sparse), the simplified marginals and both checks
  # (measured: all equal to every printed digit; the simplified marginals differ by exactly 0)
  yp = c(1, 3, 0, 2, 5, 1, 0, 2)
  data = paste0("data { y = [", paste(yp, collapse = ", "), "] }")
  joint = function(sparse) c(data, "model {", "  s ~ gamma(2, 2)", "  m ~ norm(0, 1)", "  beta ~ norm(m, 1)", "  for (i in 1:8) x[i] ~ norm(0, s)",
    "  for (i in 1:8) y[i] ~ pois(exp(beta + x[i]))", paste0("  integrate [beta, x] with laplace(sparse = ", sparse, ")"), "}")
  stack = function(sparse) c(data, "model {", "  s ~ gamma(2, 2)", "  m ~ norm(0, 1)", "  z[1] ~ norm(m, 1)", "  for (i in 2:9) z[i] ~ norm(0, s)",
    "  for (i in 1:8) y[i] ~ pois(exp(z[1] + z[i + 1]))", paste0("  integrate z with laplace(sparse = ", sparse, ")"), "}")
  p = list(s = 0.6, m = 0.2)
  for (sparse in c("false", "true"))
  {
    writeLines(joint(sparse), f)
    rj = ilike::compile(f)
    writeLines(stack(sparse), f)
    rz = ilike::compile(f)
    expect_equal(ilike::evaluate_log(rj, parameters = p), ilike::evaluate_log(rz, parameters = p), tolerance = 1e-10)
    for (v in c("s", "m"))
      expect_equal(ilike:::evaluate_gradient_log(rj, p, v), ilike:::evaluate_gradient_log(rz, p, v), tolerance = 1e-8)
  }
  inla = function(r, ...) suppressMessages(ilike::INLA(r, initial_values = p, theta_derivatives = "differences", seed = 1, ...))
  a = inla(rj, check = 50)
  b = inla(rz, check = 50)
  expect_equal(unique(a$latent$method), "simplified")
  expect_equal(a$latent$mean, b$latent$mean, tolerance = 1e-10)
  expect_equal(a$latent$q025, b$latent$q025, tolerance = 1e-10)
  expect_equal(a$check_log_evidence, b$check_log_evidence, tolerance = 1e-10)
  expect_equal(inla(rj, check = 20, check_method = "annealed")$check_log_evidence, inla(rz, check = 20, check_method = "annealed")$check_log_evidence,
               tolerance = 1e-10)
  # (C587) two variables with soft sum-to-zero terms in one list: a column each in the sparse route's low-rank part;
  # dense (the exact Hessian, the soft terms in it) = sparse when the precision without them is definite (data on x too)
  two = function(sparse, extra) c(paste0("data { y = [", paste(y, collapse = ", "), "]; z = [", paste(rev(y), collapse = ", "), "] }"), "model {",
    "  s ~ gamma(2, 2)", paste0("  x ~ rw1(s, ", n, ")"), paste0("  w ~ rw1(s, ", n, ")"), paste0("  for (i in 1:", n, ") y[i] ~ norm(x[i] + w[i], 0.5)"),
    if (extra) paste0("  for (i in 1:", n, ") z[i] ~ norm(x[i], 1)"), paste0("  integrate [x, w] with laplace(sparse = ", sparse, ")"), "}")
  writeLines(two("false", TRUE), f)
  dense = ilike::evaluate_log(ilike::compile(f), parameters = list(s = 0.4))
  writeLines(two("true", TRUE), f)
  expect_equal(ilike::evaluate_log(ilike::compile(f), parameters = list(s = 0.4)), dense, tolerance = 1e-8)
  # without the data on x the precision without the soft terms is singular (x up, w down): the sparse route gave wrong
  # numbers silently before C587 (measured: -53.97 against the dense -46.95); now refused when forced, and on auto
  # above 200 elements the dense route is used
  writeLines(two("true", FALSE), f)
  expect_error(ilike::evaluate_log(ilike::compile(f), parameters = list(s = 0.4)), "the sparse route cannot be used here")
  # refusals: one name; another method
  writeLines(model(iid, "integrate [x] with laplace()"), f)
  expect_error(ilike::compile(f), "two or more variables")
  writeLines(model(iid, "integrate [beta, x] with is(points = 10)"), f)
  expect_error(ilike::compile(f), "conjugate \\(in closed form\\) or with laplace")
})

# (C584, B) x ~ bym2(E, s, phi, n): the total effect s (sqrt(1 - phi) v + sqrt(phi) u*), u* the scaled Besag field
# (besag(E, 1, n, scaled = true): each connected part scaled to geometric-mean marginal variance 1, an isolated node
# N(0, 1)); lowered into (x, x_structured), integrated together by integrate x with laplace()
test_that("bym2: the scaled Besag density; exact for Gaussian data; the gradient; INLA against MCMC", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  edges_text = function(E) c("  E = [", paste0("    [", E[, 1], ", ", E[, 2], "]", c(rep(",", nrow(E) - 1), "")), "  ]")
  laplacian = function(E, n) { L = matrix(0, n, n)
    for (r in seq_len(nrow(E))) { a = E[r, 1]; b = E[r, 2]; L[a, a] = L[a, a] + 1; L[b, b] = L[b, b] + 1; L[a, b] = L[a, b] - 1; L[b, a] = L[b, a] - 1 }
    L }
  # the scaled precision in R: per part of two or more nodes, g L with g the geometric mean of diag((L + J/m)^-1 - J/m)
  scaled = function(E, n, parts) { L = laplacian(E, n); Q = matrix(0, n, n)
    for (idx in parts) { m = length(idx); if (m == 1) { Q[idx, idx] = 1; next }
      J = matrix(1/m, m, m); g = exp(mean(log(diag(solve(L[idx, idx] + J) - J)))); Q[idx, idx] = g*L[idx, idx] }
    Q }
  # two parts and an isolated node (measured: equal to R's, also on a chain and a 4 x 4 grid)
  E = rbind(cbind(1:3, 2:4), cbind(5:6, 6:7))
  writeLines(c("data {", edges_text(E), "}", "model {", "  u ~ besag(E, 1, 8, scaled = true)", "}"), f)
  set.seed(1)
  u = rnorm(8)
  Q = scaled(E, 8, list(1:4, 5:7, 8))
  expect_equal(ilike::evaluate_log(ilike::compile(f), parameters = list(u = u)), -0.5*6*log(2*pi) - 0.5*sum(u*(Q %*% u)), tolerance = 1e-10)
  # bym2 with Gaussian data on a 4 x 4 grid: the integral over (x, u*) in closed form (constraint = none: x ties u* down)
  n = 16
  G = rbind(do.call(rbind, lapply(1:4, function(i) cbind((i - 1)*4 + 1:3, (i - 1)*4 + 2:4))), do.call(rbind, lapply(1:3, function(i) cbind((i - 1)*4 + 1:4, i*4 + 1:4))))
  set.seed(2)
  y = round(rnorm(n, 0.5, 1), 2)
  model = function(constraint, sparse) c("data {", edges_text(G), paste0("  y = [", paste(y, collapse = ", "), "]"), "}", "model {",
    "  s ~ gamma(2, 2)", "  phi ~ beta(2, 2)", "  mu ~ norm(0, 1)", paste0("  x ~ bym2(E, s, phi, ", n, ", constraint = ", constraint, ")"),
    paste0("  for (i in 1:", n, ") y[i] ~ norm(mu + x[i], 0.5)"), paste0("  integrate x with laplace(sparse = ", sparse, ")"), "}")
  QG = scaled(G, n, list(1:n))
  exact = function(s, phi, mu) { a = 1/(s^2*(1 - phi)); c = s*sqrt(phi)
    P = rbind(cbind(a*diag(n) + diag(n)/0.25, -a*c*diag(n)), cbind(-a*c*diag(n), QG + a*c^2*diag(n)))
    z = solve(P, c((y - mu)/0.25, rep(0, n))); x = z[1:n]; v = z[-(1:n)]
    sum(dnorm(x, c*v, s*sqrt(1 - phi), log = TRUE)) - 0.5*(n - 1)*log(2*pi) - 0.5*sum(v*(QG %*% v)) + sum(dnorm(y, mu + x, 0.5, log = TRUE)) +
      n*log(2*pi) - 0.5*determinant(P)$modulus[1] + dgamma(s, 2, 2, log = TRUE) + dbeta(phi, 2, 2, log = TRUE) + dnorm(mu, 0, 1, log = TRUE) }
  # (measured: equal to every printed digit, dense and sparse)
  for (sparse in c("false", "true"))
  {
    writeLines(model("none", sparse), f)
    r = ilike::compile(f)
    expect_equal(ilike::evaluate_log(r, parameters = list(s = 0.5, phi = 0.3, mu = 0.2)), exact(0.5, 0.3, 0.2), tolerance = 1e-8)
    expect_equal(ilike::evaluate_log(r, parameters = list(s = 1.2, phi = 0.8, mu = -0.1)), exact(1.2, 0.8, -0.1), tolerance = 1e-8)
  }
  # the exact constraint: dense = sparse; the gradient through the mode against differences (measured: 7 digits)
  writeLines(model("exact", "false"), f)
  re = ilike::compile(f)
  writeLines(model("exact", "true"), f)
  p = list(s = 0.5, phi = 0.3, mu = 0.2)
  expect_equal(ilike::evaluate_log(re, parameters = p), ilike::evaluate_log(ilike::compile(f), parameters = p), tolerance = 1e-8)
  for (v in c("s", "phi"))
  {
    q = p; q[[v]] = q[[v]] + 1e-5; w = p; w[[v]] = w[[v]] - 1e-5
    expect_equal(as.numeric(ilike:::evaluate_gradient_log(re, p, v)), (ilike::evaluate_log(re, parameters = q) - ilike::evaluate_log(re, parameters = w))/2e-5, tolerance = 1e-5)
  }
  # refusals
  writeLines(c("data {", edges_text(G), "}", "model {", "  s ~ gamma(2, 2)", "  phi ~ beta(2, 2)", paste0("  x ~ bym2(E, s, phi, ", n, ", constraint = soft)"), "}"), f)
  expect_error(ilike::compile(f), "constraint = none \\| exact")
  writeLines(c("data {", edges_text(G), "}", "model {", "  s ~ gamma(2, 2)", "  phi ~ beta(2, 2)", "  x ~ bym2(E, s, phi)", "}"), f)
  expect_error(ilike::compile(f), "the number of areas n")
  skip_on_cran()
  # Poisson counts with offsets on an 8 x 8 grid, mu in the latent field (integrate [mu, x]: x_structured added); INLA
  # against MCMC on (s, phi) with the same Laplace integration (measured: s 0.669 and 0.668, phi 0.711 and 0.714;
  # mu's Gaussian marginal 0.3521 and MCMC's 0.3520, the simplified one 0.323; INLA 1.4 s, MCMC 6000 iterations 37 s)
  k = 8
  n = k*k
  G = rbind(do.call(rbind, lapply(1:k, function(i) cbind((i - 1)*k + 1:(k - 1), (i - 1)*k + 2:k))), do.call(rbind, lapply(1:(k - 1), function(i) cbind((i - 1)*k + 1:k, i*k + 1:k))))
  set.seed(5)
  V = { L = laplacian(G, n); J = matrix(1/n, n, n); M = solve(L + J) - J; M/exp(mean(log(diag(M)))) }
  ev = eigen(V, symmetric = TRUE)
  x = 0.7*(sqrt(0.4)*rnorm(n) + sqrt(0.6)*(ev$vectors %*% (sqrt(pmax(ev$values, 0))*rnorm(n))))
  off = round(runif(n, 5, 20), 1)
  yy = rpois(n, off*exp(0.3 + x))
  writeLines(c("data {", edges_text(G), paste0("  y = [", paste(yy, collapse = ", "), "]"), paste0("  off = [", paste(off, collapse = ", "), "]"), "}", "model {",
    "  s ~ gamma(2, 2)", "  phi ~ beta(1, 1)", "  mu ~ norm(0, 2)", paste0("  x ~ bym2(E, s, phi, ", n, ", constraint = exact)"),
    paste0("  for (i in 1:", n, ") y[i] ~ pois(off[i] * exp(mu + x[i]))"), "  integrate [mu, x] with laplace()", "}",
    "algorithm m {", "  move = metropolis(norm_rw(s, 0.15))", "  move = metropolis(norm_rw(phi, 0.2))", "  move = sample_path([mu, x])", "  termination = iterations(3000)", "}"), f)
  r = ilike::compile(f)
  m = suppressMessages(ilike::INLA(r, initial_values = list(s = 0.7, phi = 0.5), theta_derivatives = "differences", latent = "gaussian", seed = 1))
  expect_equal(unique(m$latent$variable), c("mu", "x", "x_structured"))
  d = tempfile()
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(r, algorithm = "m", initial_values = list(list(s = 0.7, phi = 0.5)), results_name = "o", results_path = d, seed = 1))
  o = ilike::load_mcmc_output(file.path(d, "o"))
  o = o[o$Iteration > 500, ]
  expect_equal(mean(o$Value[o$ParameterName == "s"]), m$theta_summary$mean[1], tolerance = 0.05)
  expect_equal(mean(o$Value[o$ParameterName == "phi"]), m$theta_summary$mean[2], tolerance = 0.1)
  expect_equal(mean(o$Value[o$ParameterName == "mu"]), m$latent$mean[1], tolerance = 0.05)
  us = o[o$ParameterName == "x_structured", ]
  expect_lt(max(abs(tapply(us$Value, us$Iteration, sum))), 1e-5)
})

# (C586, PC) phi ~ pc_bym2_phi(E, n[, u, alpha]): Riebler et al.'s PC prior for bym2's phi, d(phi) = sqrt(2 KLD) ~ Exp(lambda)
# with P(phi < u) = alpha; KLD from the eigenvalues of the scaled structure's generalised inverse
test_that("pc_bym2_phi: the density against the paper's formula; P(phi < u) = alpha; the gradient; INLA against MCMC", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  G = rbind(do.call(rbind, lapply(1:4, function(i) cbind((i - 1)*4 + 1:3, (i - 1)*4 + 2:4))), do.call(rbind, lapply(1:3, function(i) cbind((i - 1)*4 + 1:4, i*4 + 1:4))))
  n = 16
  L = matrix(0, n, n)
  for (r in seq_len(nrow(G))) { a = G[r, 1]; b = G[r, 2]; L[a, a] = L[a, a] + 1; L[b, b] = L[b, b] + 1; L[a, b] = L[a, b] - 1; L[b, a] = L[b, a] - 1 }
  V = solve(L + matrix(1/n, n, n)) - matrix(1/n, n, n)
  gamma = eigen(V/exp(mean(log(diag(V)))), symmetric = TRUE)$values
  gamma[abs(gamma) < 1e-10] = 0
  # the paper's KLD(phi) = (1/2) sum [phi (gamma - 1) - log(1 - phi + phi gamma)], d = sqrt(2 KLD), lambda = -log(1 - alpha)/d(u)
  reference = function(phi, u, alpha) {
    d = function(p) sqrt(sum(p*(gamma - 1) - log(1 - p + p*gamma)))
    lambda = -log(1 - alpha)/d(u)
    log(lambda) - lambda*d(phi) + log((d(phi + 1e-6) - d(phi - 1e-6))/2e-6) }
  edges = c("  E = [", paste0("    [", G[, 1], ", ", G[, 2], "]", c(rep(",", nrow(G) - 1), "")), "  ]")
  writeLines(c("data {", edges, "}", "model {", "  phi ~ pc_bym2_phi(E, 16, 0.3, 0.9)", "}"), f)
  r = ilike::compile(f)
  # (measured: equal to every printed digit at 0.05, 0.3, 0.7, 0.95, also with the defaults and on a disconnected graph)
  for (phi in c(0.05, 0.7))
    expect_equal(ilike::evaluate_log(r, parameters = list(phi = phi)), reference(phi, 0.3, 0.9), tolerance = 1e-6)
  dens = function(p) sapply(p, function(q) exp(ilike::evaluate_log(r, parameters = list(phi = q))))
  expect_equal(integrate(dens, 1e-10, 0.3, rel.tol = 1e-6, subdivisions = 1000)$value, 0.9, tolerance = 1e-4)
  # the gradient against differences, near 0 (the series) and inside
  for (phi in c(1e-7, 0.3))
  {
    h = 1e-6*max(phi, 1e-3)
    expect_equal(as.numeric(ilike:::evaluate_gradient_log(r, list(phi = phi), "phi")),
                 (ilike::evaluate_log(r, parameters = list(phi = phi + h)) - ilike::evaluate_log(r, parameters = list(phi = phi - h)))/(2*h), tolerance = 1e-5)
  }
  writeLines(c("data {", edges, "}", "model {", "  phi ~ pc_bym2_phi(E, 16, 0.3)", "}"), f)
  expect_error(ilike::compile(f), "pc_bym2_phi takes the edges")
  skip_on_cran()
  # the bym2 example with the PC prior: INLA against MCMC (measured: s 0.208 and 0.205, phi 0.410 and 0.392)
  lines = readLines(system.file("extdata", "lang_bym2.ilike", package = "ilike"))
  writeLines(sub("  phi ~ beta(1, 1)", "  phi ~ pc_bym2_phi(E, 9)", lines, fixed = TRUE), f)
  r = ilike::compile(f)
  m = suppressMessages(ilike::INLA(r, initial_values = list(s = 0.5, phi = 0.3), theta_derivatives = "differences", seed = 1))
  d = tempfile()
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(r, algorithm = "mcmc", initial_values = list(list(s = 0.5, phi = 0.3)), results_name = "o", results_path = d, seed = 1))
  o = ilike::load_mcmc_output(file.path(d, "o"))
  o = o[o$Iteration > 500, ]
  expect_equal(mean(o$Value[o$ParameterName == "s"]), m$theta_summary$mean[1], tolerance = 0.1)
  expect_equal(mean(o$Value[o$ParameterName == "phi"]), m$theta_summary$mean[2], tolerance = 0.15)
})

# (T, C585) INLA(simplified_cutoff = c): the simplified terms' sums truncated where the correlation is below c, and
# elements whose truncated sums no term links share one pass of the third derivatives
test_that("simplified_cutoff: one pass for an iid field, exact; fewer passes and small changes for an ar1 field", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  set.seed(1)
  y = rpois(8, exp(rnorm(8, 0.3, 0.8)))
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 2)", "  x ~ iid(s, 8)",
               "  for (i in 1:8) y[i] ~ pois(exp(x[i]))", "  integrate x with laplace()", "}"), f)
  r = ilike::compile(f)
  inla = function(r, init, ...) suppressMessages(ilike::INLA(r, initial_values = init, theta_derivatives = "differences", seed = 1, ...))
  a = inla(r, list(s = 0.8))
  expect_equal(a$simplified_passes, 1)
  # (each element alone: one pass each, the computation before C585)
  for (k in c(2, 7))
    expect_equal(a$latent[k, c("mean", "q025")], inla(r, list(s = 0.8), elements = k)$latent[k, c("mean", "q025")], tolerance = 1e-10)
  # an ar1(0.5) field (measured at n = 200: 200 passes at 0, 12 at 1e-2 with means within 9e-4; at n = 1000: 20.4 s
  # before C585 read Sigma's columns, 5.3 s at 0, 4.1 s at 1e-2)
  n = 60
  set.seed(2)
  y = rpois(n, exp(sin((1:n)/20) + 0.5))
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 2)", "  mu ~ norm(0, 2)",
               paste0("  x ~ ar1(0.5, s, ", n, ")"), paste0("  for (i in 1:", n, ") y[i] ~ pois(exp(mu + x[i]))"), "  integrate x with laplace()", "}"), f)
  r = ilike::compile(f)
  exact = inla(r, list(s = 0.5, mu = 0.5))
  cut = inla(r, list(s = 0.5, mu = 0.5), simplified_cutoff = 0.01)
  expect_equal(exact$simplified_passes, n)
  expect_lt(cut$simplified_passes, n/3)
  expect_lt(max(abs(cut$latent$mean - exact$latent$mean)), 0.005)
  expect_match(cut$latent_note, "truncated at correlation 0.01")
  expect_error(inla(r, list(s = 0.5, mu = 0.5), simplified_cutoff = 1), "simplified_cutoff is a correlation")
})

# (X) the cross-entropy method as SMC on level sets: sequence = level_set(gamma) with target = cess(rho), targets
# p(theta) 1{l(theta) >= gamma}, gamma rising; run by maximise()
test_that("level_set: the cross-entropy method finds global maxima; gamma rises with the elite fraction surviving; refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  ce = function(move, rho, particles, extra = character(0)) c("algorithm ce {", paste0("  move = ", move), "  termination = iterations(5)",
    "  sequence = level_set(gamma)", paste0("  target = cess(", rho, ")"), "  termination = stable(1e-6, 3)", paste0("  particles = ", particles), extra, "}")
  writeLines(c("model {", "  theta ~ norm(0, 10)", "  factor bumps += log(exp(-0.5*((theta + 3)/0.3)^2) + 7*exp(-0.5*((theta - 4)/0.1)^2))", "}",
               ce("metropolis(norm_rw(theta, 1), smc_adapt = gaussian(2.38))", 0.1, 200)), f)
  r = ilike::compile(f)
  # (measured: 4 exactly, objective log 7, with 5 of 5 seeds, 8 or 9 steps, 0.13 s; lbfgs from -2 ends at -3)
  m = suppressMessages(ilike::maximise(r, algorithm = "ce", seed = 1))
  expect_equal(m$optimum[[1]]$theta, 4, tolerance = 1e-6)
  expect_equal(m$method, "level_set")
  # gamma rises; about rho N = 20 survive each step (measured 19 to 25)
  d = tempfile()
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::SMC_with_MCMC(r, algorithm = "ce", results_name = "x", results_path = d, seed = 1, smc_iterations_to_store = 100))
  o = ilike::load_smc_output(file.path(d, "x"))
  gamma = sapply(split(o$TargetParameters, o$Target), function(v) as.numeric(sub(".*gamma=([^;]*);.*", "\\1", v[1])))
  expect_true(all(diff(gamma) >= 0))
  expect_equal(max(gamma), log(7), tolerance = 1e-4)
  survivors = sapply(split(o, o$Target), function(x) { x = x[(x$Iteration == min(x$Iteration)) & (x$ParameterName == "theta"), ]; sum(is.finite(x$LogWeight)) })
  middle = survivors[2:(length(survivors) - 2)]
  expect_true(all((middle >= 15) & (middle <= 30)))
  # refusals: a gradient move; an objective that is not a set of factors
  writeLines(c("model {", "  theta ~ norm(0, 10)", "  factor bumps += -theta^2", "}",
               ce("metropolis_hastings(langevin(theta, 1, 0.5))", 0.1, 50)), f)
  expect_error(suppressMessages(ilike::maximise(ilike::compile(f), algorithm = "ce")), "has no gradient")
  writeLines(c("model {", "  theta ~ norm(0, 10)", "  factor bumps += -theta^2", "}", "algorithm ce {", "  move = metropolis(norm_rw(theta, 1))",
               "  termination = iterations(1)", "  sequence = level_set(gamma, objective = mode)", "  target = cess(0.1)", "  particles = 50", "}"), f)
  expect_error(ilike::compile(f), "objective = likelihood \\| posterior")
  skip_on_cran()
  # a 5-dimensional Rastrigin-type function, many local maxima, the global one 0 at the origin (measured: within
  # 5e-10 of 0 with 3 of 3 seeds, 41 or 42 steps, 0.4 s)
  writeLines(c("model {", "  for (j in 1:5) x[j] ~ unif(-5, 5)", "  for (j in 1:5) factor rastrigin += -(x[j]^2 - cos(6.283185307 * x[j]) + 1)", "}",
               "algorithm ce {", "  move = metropolis(mvnorm_rw(x, diag(5)), smc_adapt = gaussian(2.38))", "  termination = iterations(5)",
               "  sequence = level_set(gamma)", "  target = cess(0.2)", "  termination = stable(1e-8, 3)", "  particles = 500", "}"), f)
  m = suppressMessages(ilike::maximise(ilike::compile(f), algorithm = "ce", seed = 1))
  expect_lt(max(abs(m$optimum[[1]]$x)), 1e-3)
  expect_gt(m$objective, -1e-6)
})

# (I4 (c2)) INLA(check_joint = M): theta from a t5 at INLA's posterior mean and covariance (standardised scale), x from
# the inner Gaussian refitted there; the weight is the continuous Laplace density over q times C563's inner correction.
test_that("INLA(check_joint = ...): equal weights for Gaussian data; a design too tight is caught; against the exact posterior", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  set.seed(3)
  y = round(cumsum(rnorm(20, 0, 0.3)) + rnorm(20, 0, 0.5), 3)
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 4)", "  mu ~ norm(0, 5)",
               "  x ~ rw1(s, 20, constraint = exact)", "  for (i in 1:20) y[i] ~ norm(mu + x[i], 0.5)", "  integrate x with laplace()", "}"), f)
  r = ilike::compile(f)
  I = ilike::INLA(r, initial_values = list(s = 0.3, mu = 0), theta_derivatives = "differences", check_joint = 300)
  # (inner Laplace exact: measured inner log weights 9e-8, so the continuous Laplace and exact columns agree)
  expect_lt(max(abs(I$joint$draws$log_weight_inner)), 1e-6)
  expect_equal(I$joint$theta_summary$laplace_mean, I$joint$theta_summary$exact_mean, tolerance = 1e-6)
  expect_equal(unname(I$joint$log_evidence["laplace"]), unname(I$joint$log_evidence["exact"]), tolerance = 1e-6)
  # (measured with 2000 draws: INLA's grid within 0.003 of the continuous Laplace means, evidence within 0.003)
  expect_equal(I$joint$theta_summary$inla_mean, I$joint$theta_summary$laplace_mean, tolerance = 0.05)
  expect_equal(nrow(I$joint$draws), 300)
  expect_equal(nrow(I$joint$latent), 20)
  expect_error(ilike::INLA(r, initial_values = list(s = 0.3, mu = 0), theta_derivatives = "differences", check_joint = 2.5),
               "check_joint is a number of draws")
  set.seed(11)
  n = 8
  k = rpois(n, exp(-0.5 + rnorm(n, 0, 0.8)))
  writeLines(c(paste0("constants { int n = ", n, " }"), paste0("data { k = [", paste(k, collapse = ", "), "] }"), "model {",
               "  s ~ gamma(2, 2)", "  mu ~ norm(0, 2)", "  x ~ iid(s, n)", "  for (i in 1:n) k[i] ~ pois(exp(mu + x[i]))", "  integrate x with laplace()", "}"), f)
  r = ilike::compile(f)
  # a design too tight (cut = 1): INLA's sds too small (measured 0.30 for s, against 0.54 from the check and 0.56 exact)
  I = ilike::INLA(r, initial_values = list(s = 0.8, mu = 0), theta_derivatives = "differences", check_joint = 1000, cut = 1)
  expect_true(all(I$joint$theta_summary$inla_sd < 0.7*I$joint$theta_summary$exact_sd))
  skip_on_cran()
  # against the exact posterior: log p(y | s, mu) a product of 1-d integrals, on a grid in (log s, mu)
  # (measured: exact s 0.830 (sd 0.562), mu -2.184 (0.909), log evidence -4.678; the check 0.832 (0.566), -2.180
  # (0.924), -4.690; INLA 0.877 (0.594), -2.193 (0.905), -4.615)
  I = ilike::INLA(r, initial_values = list(s = 0.8, mu = 0), theta_derivatives = "differences", check_joint = 4000, check = 20)
  log_s = seq(-5, 2.5, length = 61)
  mus = seq(-8, 3, length = 89)
  G = expand.grid(log_s = log_s, mu = mus)
  G$lp = mapply(function(l, m) sum(sapply(seq_len(n), function(i)
    log(integrate(function(x) dnorm(x, 0, exp(l))*dpois(k[i], exp(m + x)), -Inf, Inf)$value))) +
      dgamma(exp(l), 2, 2, log = TRUE) + l + dnorm(m, 0, 2, log = TRUE), G$log_s, G$mu)
  w = exp(G$lp - max(G$lp))
  w = w/sum(w)
  exact_mean = c(sum(w*exp(G$log_s)), sum(w*G$mu))
  exact_evidence = max(G$lp) + log(sum(exp(G$lp - max(G$lp)))) + log(diff(log_s)[1]) + log(diff(mus)[1])
  expect_equal(I$joint$theta_summary$exact_mean, exact_mean, tolerance = 0.02)
  expect_lt(abs(I$joint$log_evidence[["exact"]] - exact_evidence), 0.05)
  # the inner Laplace error in s's mean (measured 0.05) is larger than the check's error
  expect_gt(abs(I$joint$theta_summary$laplace_mean[1] - exact_mean[1]), 2*abs(I$joint$theta_summary$exact_mean[1] - exact_mean[1]))
})

# (item 5) The worked INLA example in inst/extdata: it compiles and runs as its comments say. Its posterior means of
# s and mu agree with those of the file's MCMC section (HMC on (s, mu) with sample_path(x), 2000 iterations, burn-in
# 500: 0.245 and 0.870 (0.248 and 0.867 from x = 0); INLA measured 0.2455 and 0.869).
test_that("the INLA example lang_inla.ilike runs and agrees with its MCMC section", {
  r = ilike::compile(system.file("extdata", "lang_inla.ilike", package = "ilike"))
  I = ilike::INLA(r, initial_values = list(s = 0.2, mu = 0), theta_derivatives = "differences", check = 100)
  expect_equal(I$theta_summary$mean, c(0.248, 0.867), tolerance = 0.05)
  expect_true(all(I$latent$method == "simplified"))
  expect_true(all(I$check$ess > 50))
})

# (Z, dev/algorithms/optimisation.md; Liu et al. 2020) gradient = zeroth_order(mu, directions, difference,
# repeats, decay, common): the family of zeroth-order estimates around spsa (spsa is its Rademacher case);
# sgd(…, sign = true); newton's hessian = stein(…). x[1] ~ N(1, 1), x[2] ~ N(-1, 0.5): at (0, 0) the
# gradient is (1, -4), |g|^2 = 17.
zo_lines = c("model {", "  x[1] ~ norm(1, 1)", "  x[2] ~ norm(-1, 0.5)", "}")

test_that("zeroth_order: every direction and difference is unbiased on a quadratic; Gaussian spread", {
  for (setting in c("directions = gaussian", "directions = gaussian, difference = forward", "directions = sphere",
                    "directions = rademacher, difference = forward", "directions = gaussian, repeats = 3"))
  {
    g = op_estimates(zo_lines, paste0("sgd(x, rate = 1e-7, gradient = zeroth_order(mu = 0.1, ", setting, ", factors = all))"), "zo_unbiased", 4000,
                     list(x = c(0, 0)), 1e-7)
    expect_true(all(abs(colMeans(g) - c(1, -4)) < 4*apply(g, 2, sd)/sqrt(nrow(g))), info = setting)
  }
  # central differences along u ~ N(0, I) are (g'u) u here: element i has variance |g|^2 + g_i^2 = (18, 33)
  g = op_estimates(zo_lines, "sgd(x, rate = 1e-7, gradient = zeroth_order(mu = 0.1, factors = all))", "zo_spread", 4000, list(x = c(0, 0)), 1e-7)
  expect_equal(unname(apply(g, 2, var)), c(18, 33), tolerance = 0.1)
})

test_that("zeroth_order: the coordinates are exact central differences; spsa is its Rademacher case; refusals", {
  g = op_estimates(zo_lines, "sgd(x, rate = 1e-7, gradient = zeroth_order(mu = 0.1, directions = coordinates, factors = all))", "zo_coordinates", 3,
                   list(x = c(0, 0)), 1e-7)
  expect_lt(max(abs(t(g) - c(1, -4))), 1e-5)
  a = op_run(zo_lines, "sgd(x, rate = 0.05, gradient = spsa(c = 0.1, factors = all))", "zo_spsa", 50, list(x = c(0, 0)))
  b = op_run(zo_lines, "sgd(x, rate = 0.05, gradient = zeroth_order(mu = 0.1, directions = rademacher, factors = all))", "zo_rademacher", 50, list(x = c(0, 0)))
  expect_identical(a$Value, b$Value)
  o = op_run(zo_lines, "adam(x, rate = 0.05, gradient = zeroth_order(mu = 0.01, difference = forward, repeats = 4, factors = all))", "zo_adam", 3000,
             list(x = c(3, 3)))
  expect_lt(max(abs(op_last(o) - c(1, -1))), 0.05)
  expect_error(op_run(zo_lines, "sgd(x, gradient = zeroth_order(mu = 0.1, directions = coordinates, repeats = 2, factors = all))", "zo_refused", 5,
                      list(x = c(0, 0))), "repeats does not apply")
  expect_error(op_run(zo_lines, "sgd(x, gradient = zeroth_order(c = 0.1, factors = all))", "zo_refused", 5, list(x = c(0, 0))), "not one of its settings")
  expect_error(op_run(zo_lines, "sgd(x, gradient = zeroth_order(directions = gaussian, factors = all))", "zo_refused", 5, list(x = c(0, 0))), "mu, the size")
  expect_error(op_run(zo_lines, "sgd(x, gradient = zeroth_order(mu = 0.1, directions = cube, factors = all))", "zo_refused", 5, list(x = c(0, 0))),
               "gaussian, sphere, rademacher or coordinates")
  expect_error(op_run(zo_lines, "unadjusted(barker(x, 1, 0.1, gradient = zeroth_order(mu = 0.1, decay = 0.5, factors = all)))", "zo_refused", 5,
                      list(x = c(0, 0))), "decay is for sgd, adam and newton")
})

test_that("sgd(sign = true) steps along the sign of the gradient", {
  # curvatures 1 and 100 (nt_lines): each element moves by the rate whatever its gradient's size
  r = op_run(nt_lines, "sgd(x, rate = 0.01, sign = true)", "zo_sign", 600, list(x = c(4, 3)))
  expect_lt(max(abs(op_last(r) - c(1, -1))), 0.011)
  steps = abs(diff(r$Value[r$Dimension == 1]))
  expect_true(all(abs(steps[1:250] - 0.01) < 1e-12))
  # ZO-signSGD: x[1]'s sign is noisy (its estimate carries the steep x[2]'s gradient through u_1 u_2), so it
  # needs a larger travel, sum of rate (k + 1)^-0.5 (measured: (1.0022, -1.0017); at rate 0.05 x[1] had reached 2.3)
  z = op_run(nt_lines, "sgd(x, rate = 0.1, decay = 0.5, sign = true, gradient = zeroth_order(mu = 0.01, repeats = 2, factors = all))", "zo_sign_zo", 3000,
             list(x = c(4, 3)))
  expect_lt(max(abs(op_last(z) - c(1, -1))), 0.05)
  expect_error(op_run(nt_lines, "adam(x, sign = true)", "zo_refused", 5, list(x = c(0, 0))), "sign")
})

test_that("newton with hessian = stein(): the Gaussian Stein Hessian from the gradient's points, or its own", {
  r = op_run(nt_lines, "newton(x, gradient = zeroth_order(mu = 0.01, repeats = 2, factors = all), hessian = stein(), decay = 0.602)", "zo_stein", 2000,
             list(x = c(4, 3)), diagnostics = TRUE)
  expect_lt(max(abs(op_last(r$o) - c(1, -1))), 0.01)
  expect_equal(tail(r$d$curvature_max, 1), 100, tolerance = 0.1)
  s = op_run(nt_lines, "newton(x, hessian = stein(mu = 0.1, repeats = 2), decay = 0.602)", "zo_stein_own", 2000, list(x = c(4, 3)),
             diagnostics = TRUE)
  expect_lt(max(abs(op_last(s$o) - c(1, -1))), 1e-3)
  expect_equal(c(tail(s$d$curvature_min, 1), tail(s$d$curvature_max, 1)), c(1, 100), tolerance = 0.1)
  expect_error(op_run(nt_lines, "newton(x, gradient = spsa(c = 0.1, factors = all), hessian = stein())", "zo_refused", 5, list(x = c(0, 0))),
               "reuses the gradient's points")
  expect_error(op_run(nt_lines, "newton(x, gradient = zeroth_order(mu = 0.1, factors = all), hessian = stein(repeats = 2))", "zo_refused", 5, list(x = c(0, 0))),
               "takes no settings")
  expect_error(op_run(nt_lines, "newton(x, gradient = zeroth_order(mu = 0.1, factors = all), hessian = spsa(c = 0.1))", "zo_refused", 5, list(x = c(0, 0))),
               "2SPSA")
  expect_error(op_run(op_lines, "sgd(theta, hessian = stein())", "zo_refused", 5, list(theta = 0)), "argument of newton")
})

test_that("adam with Gaussian forward differences reaches the Kalman filter's maximum from the particle filter's estimates", {
  skip_on_cran()
  files = pf_files()
  on.exit(unlink(files$dir, recursive = TRUE), add = TRUE)
  kf = file.path(files$dir, "zo_kf.ilike")
  writeLines(sub("pf\\(inner\\)", "kf(inner)", files$pf), kf)
  recipe = ilike::compile(kf)
  best = optimize(function(a) ilike::evaluate_log(recipe, parameters = list(a = a)), c(0.01, 0.99), maximum = TRUE, tol = 1e-8)$maximum
  a = pf_run(files, "adam(a, rate = 0.1, decay = 0.5, gradient = zeroth_order(mu = 0.1, difference = forward, repeats = 4), transform = [logit(a)])",
             "zo_pf", 2000)
  expect_lt(abs(mean(a[1001:2000]) - best), 0.01)
})

# (Z2, C593) from 0.0.39.0 gradient = spsa(…) and zeroth_order(…) difference only the factors without an exact
# gradient (factors = estimated, the default); older files keep factors = all (a version step)
test_that("the version step: older gradient = spsa(...) and zeroth_order(...) keep factors = all", {
  old = c("  move m1 = sgd(x, gradient = spsa(c = 0.1), hessian = spsa(c = 0.2))",
          "  move m2 = adam(x, gradient = zeroth_order(mu = 0.1, directions = sphere))",
          "  move m3 = metropolis(norm_rw(x, 1), adapt = spsa())",
          "  move m4 = sgd(x, gradient = spsa(c = 0.1, factors = all))")
  up = ilike:::convert_ilike_version_lines(old, "0.0.38.0", "0.0.39.0")
  expect_equal(up, c("  move m1 = sgd(x, gradient = spsa(c = 0.1, factors = all), hessian = spsa(c = 0.2))",
                     "  move m2 = adam(x, gradient = zeroth_order(mu = 0.1, directions = sphere, factors = all))",
                     old[3], old[4]))
  expect_equal(ilike:::convert_ilike_version_lines(up, "0.0.39.0", "0.0.38.0"),
               c(old[1:3], "  move m4 = sgd(x, gradient = spsa(c = 0.1))"))
  expect_error(ilike:::convert_ilike_version_lines(c("  move m = sgd(x, gradient = spsa(c = 0.1))"), "0.0.39.0", "0.0.38.0"),
               "no earlier form")
})

# (Z2, Z3) a prior with a generated gradient and a C++ likelihood with none: theta[j] ~ N(0, 0.5^2), y_i ~ N(theta[1], 1)
# and y_i ~ N(theta[2], 0.5^2). Exact posterior: precisions (9, 24), means (0.7, 1.05).
z_y = c(1.2, 0.4, 2.1, 1.7, 0.9)
z_lines = c(paste0("data { y = [", paste(z_y, collapse = ", "), "] }"), "model {", "  for (j in 1:2) theta[j] ~ norm(0, 0.5)",
            "  factor lik = density(log = cpp::log_lik)", "}", "cpp {",
            "double log_lik(const Parameters &parameters, const Data &data)",
            "{ double out = 0; arma::colvec y = data[\"y\"];",
            "  for (size_t i = 0; i < y.n_elem; ++i) out += dnorm(y(i), parameters[\"theta\"][0], 1.0) + dnorm(y(i), parameters[\"theta\"][1], 0.5);",
            "  return out; }", "}")
z_prec = c(5 + 4, 5/0.25 + 4)
z_mean = c(sum(z_y), sum(z_y)/0.25)/z_prec
z_draws = function(move, name, iterations, initial = list(theta = c(0, 0)))
{
  o = op_run(z_lines, move, name, iterations, initial)
  sapply(1:2, function(k) o$Value[o$Dimension == k])
}

test_that("factors = estimated: the prior's exact gradient plus the likelihood's estimate; refusals", {
  # at (3, 3) the gradient is (sum(y - 3) - 12, sum(y - 3)/0.25 - 12) = (-20.7, -46.8); the prior's part (-12, -12)
  # adds to the Gaussian estimate's variance (|g|^2 + g_i^2) when differenced too (measured: 1380 and 2710 against
  # 3099 and 5229)
  g = op_estimates(z_lines, "sgd(theta, rate = 1e-7, gradient = zeroth_order(mu = 0.1))", "z_estimated", 3000, list(theta = c(3, 3)), 1e-7)
  a = op_estimates(z_lines, "sgd(theta, rate = 1e-7, gradient = zeroth_order(mu = 0.1, factors = all))", "z_all", 3000, list(theta = c(3, 3)), 1e-7)
  exact = c(sum(z_y - 3) - 12, sum(z_y - 3)/0.25 - 12)
  expect_true(all(abs(colMeans(g) - exact) < 4*apply(g, 2, sd)/sqrt(nrow(g))))
  expect_true(all(apply(g, 2, var) < 0.6*apply(a, 2, var)))
  # adam reaches the posterior mode
  o = z_draws("adam(theta, rate = 0.05, decay = 0.5, gradient = zeroth_order(mu = 0.01, repeats = 2))", "z_adam", 3000)
  expect_lt(max(abs(o[nrow(o), ] - z_mean)), 0.02)
  expect_error(op_run(op_lines, "sgd(theta, gradient = zeroth_order(mu = 0.1))", "z_refused", 5, list(theta = 0)), "nothing to estimate")
  expect_error(op_run(z_lines, "newton(theta, gradient = spsa(c = 0.1), hessian = spsa(c = 0.1))", "z_refused", 5, list(theta = c(0, 0))),
               "2SPSA")
  expect_error(op_run(z_lines, "newton(theta, gradient = zeroth_order(mu = 0.1), hessian = stein())", "z_refused", 5, list(theta = c(0, 0))),
               "differenced factors only")
  expect_error(op_run(z_lines, "sgd(theta, gradient = spsa(c = 0.1, factors = some))", "z_refused", 5, list(theta = c(0, 0))), "estimated")
})

test_that("zeroth-order gradients under an accept step: refusals and a short run", {
  x = z_draws("metropolis_hastings(langevin(theta, cov = [[1, 0], [0, 1]], scale = 0.1, gradient = zeroth_order(mu = 0.01)))", "z_mala_short", 200)
  expect_true(all(is.finite(x)))
  files = pf_files()
  on.exit(unlink(files$dir, recursive = TRUE), add = TRUE)
  expect_error(pf_run(files, "metropolis_hastings(langevin(a, cov = [[1]], scale = 0.01, gradient = zeroth_order(mu = 0.01)))", "z_pf", 5),
               "needs exact factors")
})

test_that("MALA, Barker and HMC with zeroth-order gradients target the exact posterior", {
  skip_on_cran()
  # (measured, 20,000 iterations (HMC 10,000): means (0.7010, 1.0477), (0.6845, 1.0479), (0.6900, 1.0479); sds
  # (0.331, 0.206), (0.334, 0.207), (0.336, 0.209); exact (0.7, 1.05) and (0.333, 0.204))
  for (move in c("metropolis_hastings(langevin(theta, cov = [[1, 0], [0, 1]], scale = 0.1, gradient = zeroth_order(mu = 0.01, repeats = 2)))",
                 "metropolis_hastings(barker(theta, [[1, 0], [0, 1]], 0.1, gradient = zeroth_order(mu = 0.01, repeats = 2)))",
                 "metropolis_hastings(hmc(theta, step = 0.1, steps = 5, gradient = zeroth_order(mu = 0.01, repeats = 2)))"))
  {
    x = z_draws(move, "z_exact", 20000)[-(1:1000), ]
    expect_lt(max(abs(colMeans(x) - z_mean)*sqrt(z_prec)), 0.1)
    expect_lt(max(abs(apply(x, 2, sd)*sqrt(z_prec) - 1)), 0.06)
  }
})

# (AM, dev/algorithms/optimisation.md; Reddi, Kale & Kumar 2018) adam(…, amsgrad = true): the running maximum
# of v in the denominator, so the step never grows.
test_that("amsgrad = false is today's adam; amsgrad with zeroth-order gradients; refusals", {
  a = op_run(op_lines, "adam(theta, rate = 0.1)", "am_default", 200, list(theta = -3))
  b = op_run(op_lines, "adam(theta, rate = 0.1, amsgrad = false)", "am_false", 200, list(theta = -3))
  expect_identical(a$Value, b$Value)
  t = op_run(op_lines, "adam(theta, rate = 0.1, amsgrad = true)", "am_true", 2000, list(theta = -3))
  expect_lt(abs(op_last(t) - op_mode), 1e-3)
  expect_false(identical(head(a$Value, 200), head(t$Value, 200)))
  o = op_run(zo_lines, "adam(x, rate = 0.05, amsgrad = true, gradient = zeroth_order(mu = 0.01, difference = forward, repeats = 4, factors = all))",
             "am_zo", 3000, list(x = c(3, 3)))
  expect_lt(max(abs(op_last(o) - c(1, -1))), 0.05)
  expect_error(op_run(op_lines, "sgd(theta, amsgrad = true)", "am_refused", 5, list(theta = 0)), "amsgrad")
  expect_error(op_run(op_lines, "newton(theta, hessian = model, amsgrad = true)", "am_refused", 5, list(theta = 0)), "amsgrad")
})

test_that("Reddi et al.'s stochastic example: adam drifts the wrong way, amsgrad does not", {
  skip_on_cran()
  # one datum in 100 gives the log density's gradient about -1010, the others +10 (y = -101000 or 1000, sd 10):
  # the expected gradient is -0.2 - x/100, so the maximum is at -20. With minibatches of one and beta2 = 0.99,
  # adam's v forgets the rare large gradients between them and it climbs (to 330-440 over five seeds, measured);
  # amsgrad heads for -20 (-20 to -11 on four seeds, +37 on the fifth: a constant rate leaves much noise)
  y = c(-101000, rep(1000, 99))
  lines = c(paste0("data { y = [", paste(y, collapse = ", "), "] }"),
            "model {", "  x ~ norm(0, 100)", "  for (j in 1:100) y[j] ~ norm(x, 10)", "}")
  move = "adam(x, rate = 0.1, beta2 = 0.99, amsgrad = %s, subsample = 1, factors = [y])"
  a = op_run(lines, sprintf(move, "false"), "am_reddi_adam", 200000, list(x = 0))$Value
  m = op_run(lines, sprintf(move, "true"), "am_reddi_ams", 200000, list(x = 0))$Value
  expect_gt(mean(a[100001:200000]), 200)
  expect_lt(abs(mean(m[100001:200000]) + 20), 15)
})

# (TE, dev/algorithms/optimisation.md) estimated gradients on a transformed scale: minibatches mapped by the
# transform's gradient map (D g + grad log|dx/dz|), zeroth-order estimates on z plus the exact gradient of
# log|dx/dz| in samplers (not in optimisers). y[j] ~ N(0, s), s ~ gamma(2, 1), moved on log(s): the posterior
# of s by quadrature has mean 1.7954 and sd 0.4250.
te_lines = c(paste0("data { y = [", paste(op_y, collapse = ", "), "] }"),
             "model {", "  s ~ gamma(2, 1)", "  for (j in 1:10) y[j] ~ norm(0, s)", "}")
test_that("transforms with estimated gradients: the maps are exact; the optimiser's objective has no Jacobian", {
  exact = op_run(te_lines, "unadjusted(langevin(s, [[1]], 0.01), transform = [log(s)])", "te_exact", 200, list(s = 1))$Value
  # every datum in the minibatch: the same sum (measured: identical)
  all_terms = op_run(te_lines, "unadjusted(langevin(s, [[1]], 0.01, subsample = 10), transform = [log(s)])", "te_all", 200, list(s = 1))$Value
  expect_equal(all_terms, exact, tolerance = 1e-10)
  # central differences along the coordinates draw no random numbers: O(mu^2) from the exact chain (measured 8e-9)
  zo = op_run(te_lines, "unadjusted(langevin(s, [[1]], 0.01, gradient = zeroth_order(mu = 1e-4, directions = coordinates, factors = all)), transform = [log(s)])",
              "te_zo", 200, list(s = 1))$Value
  expect_lt(max(abs(zo - exact)), 1e-6)
  # adam with minibatches on log(s) ends at the likelihood's maximum s = sqrt(mean(y^2)), not log s's (measured 1.6466 against 1.6516)
  a = op_run(te_lines, "adam(s, rate = 0.05, decay = 0.5, subsample = 2, factors = [y], transform = [log(s)])", "te_adam", 5000, list(s = 0.5))$Value
  expect_lt(abs(mean(a[2501:5000]) - sqrt(mean(op_y^2))), 0.02)
})

test_that("transforms with estimated gradients: SGLD, MALA, Barker and HMC on log(s) against the posterior", {
  skip_on_cran()
  # (measured: SGLD with minibatches of 2, step 0.002, 200,000 iterations: 1.7956, 0.4198; MALA 1.8018, 0.4285; Barker 1.7992,
  # 0.4301; HMC 1.7984, 0.4268, 184 divergent transitions, from the heavy tail of a Gaussian direction's estimate g u^2 in one dimension)
  x = op_run(te_lines, "unadjusted(langevin(s, [[1]], 0.002, subsample = 2), transform = [log(s)])", "te_sgld", 200000, list(s = 1))$Value[-(1:2000)]
  expect_lt(abs(mean(x) - 1.7954), 0.03)
  expect_lt(abs(sd(x) - 0.4250), 0.03)
  zo = "gradient = zeroth_order(mu = 0.01, repeats = 2, factors = all)"
  moves = c(mala = paste0("metropolis_hastings(langevin(s, [[1]], 0.3, ", zo, "), transform = [log(s)])"),
            barker = paste0("metropolis_hastings(barker(s, [[1]], 0.3, ", zo, "), transform = [log(s)])"),
            hmc = paste0("metropolis_hastings(hmc(s, step = 0.2, steps = 5, ", zo, "), transform = [log(s)])"))
  for (kind in names(moves))
  {
    # (hmc warns of its divergent transitions)
    run = function() op_run(te_lines, moves[[kind]], "te_mh", 20000, list(s = 1))
    x = (if (kind == "hmc") suppressWarnings(run()) else run())$Value[-(1:1000)]
    expect_lt(abs(mean(x) - 1.7954), 0.03)
    expect_lt(abs(sd(x) - 0.4250), 0.03)
  }
  # Reddi et al.'s example with its bound x in (-1, 1) (logit(x, -1, 1)): adam ends at the wrong end, 1; amsgrad heads
  # for the maximum at -1 (measured: mean of the last half 1.0000 and -0.1695)
  y = c(-101000, rep(1000, 99))
  lines = c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  x ~ unif(-1, 1)", "  for (j in 1:100) y[j] ~ norm(x, 10)", "}")
  move = "adam(x, rate = 0.01, beta2 = 0.99, amsgrad = %s, subsample = 1, factors = [y], transform = [logit(x, -1, 1)])"
  a = op_run(lines, sprintf(move, "false"), "te_reddi_adam", 50000, list(x = 0))$Value
  m = op_run(lines, sprintf(move, "true"), "te_reddi_ams", 50000, list(x = 0))$Value
  expect_gt(mean(a[25001:50000]), 0.99)
  expect_lt(mean(m[25001:50000]), 0)
})

# (C1763) an unadjusted move's chain stored every iteration without
# evaluating the factors the move gave new outputs, so an inner SMC in a
# stored state had never run, and writing the output stopped ("output for
# SMC iteration 1 is incomplete"); only the final state was evaluated
test_that("sgd with spsa on a model with an inner SMC writes every stored iteration", {
  lines = c("data { y = [-2, 1, 2] }",
            "model {",
            "  theta ~ unif(-10, 10)",
            "  for (i in 1:3) x[i] ~ gamma(2, 2)",
            "  for (i in 1:3) y[i] ~ norm(theta, 1 / sqrt(x[i]))",
            "  integrate x with smc(particles = 20, move = metropolis(norm_rw(x, 1)), sequence = annealing(power, [0, 0.5, 1]))",
            "}")
  o = suppressMessages(op_run(lines, "sgd(theta, rate = 0.01, gradient = spsa(c = 0.05, factors = all))", "op_spsa_inner_smc", 4,
                              list(theta = 0)))
  expect_equal(sort(unique(o$Iteration)), 1:4)
  expect_true(all(is.finite(o$Value[o$ParameterName == "theta"])))
})
