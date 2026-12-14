# zero_variance(results, f, degree, gradients) (C534; dev/algorithms/mcmc-kernels.md Q4 T4; Mira, Solgi & Imparato 2013;
# Baker, Fearnhead, Fox & Nemeth 2019, section 4): control variates from the log posterior's gradient.

zv_run = function(lines, move, name, iterations, initial)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(lines, "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  recipe = ilike::compile(f)
  ilike::MCMC(recipe, results_name = name, seed = 1, initial_values = list(initial))
  recipe
}
# a normal posterior: theta | y ~ N(m, v), with v = 1/(1/100 + 10) and m = v * sum(y)
zv_y = c(0.8, -0.4, 1.5, 0.3, 1.1, 0.2, -0.6, 0.9, 1.4, 0.5)
zv_v = 1/(1/100 + 10)
zv_m = zv_v*sum(zv_y)
zv_lines = c(paste0("data { y = [", paste(zv_y, collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 10)",
             "  for (j in 1:10) y[j] ~ norm(theta, 1)", "}")

test_that("on a normal posterior degree 1 gives the mean exactly and degree 2 the second moment", {
  on.exit(unlink("zv_normal", recursive = TRUE), add = TRUE)
  recipe = zv_run(zv_lines, "metropolis(norm_rw(theta, 0.4))", "zv_normal", 2000, list(theta = 0))
  z = ilike::zero_variance("zv_normal", recipe = recipe)
  expect_equal(names(z), c("Element", "Mean", "ZeroVariance", "Reduction"))
  expect_equal(z$ZeroVariance, zv_m, tolerance = 1e-8)
  expect_lt(z$Reduction, 1e-10)
  # (degree 1 cannot make theta^2 exact; degree 2 can)
  z2 = ilike::zero_variance("zv_normal", f = function(p) c(second = p$theta^2), degree = 2, recipe = recipe)
  expect_equal(z2$Element, "second")
  expect_equal(z2$ZeroVariance, zv_m^2 + zv_v, tolerance = 1e-8)
  expect_error(ilike::zero_variance("zv_normal"), "give the compiled model as recipe")
  expect_error(ilike::zero_variance("zv_normal", recipe = recipe, variables = "phi"), "unknown variables")
  expect_error(ilike::zero_variance("zv_normal", gradients = "stored"), "holds no stored gradients")
  expect_error(ilike::zero_variance("zv_normal", recipe = recipe, degree = 3), "degree is 1 or 2")
})

test_that("zero_variance = true is refused outside unadjusted moves", {
  on.exit(unlink("zv_refused", recursive = TRUE), add = TRUE)
  expect_error(zv_run(zv_lines, "metropolis_hastings(langevin(theta, [[0.1]], 0.5, zero_variance = true))", "zv_refused", 5, list(theta = 0)),
               "unadjusted moves only")
})

test_that("on a skewed posterior both degrees reduce the variance and agree with a long run; stored gradients after SGLD-CV", {
  skip_on_cran()
  on.exit(unlink(c("zv_skew", "zv_skew_ref", "zv_sgld"), recursive = TRUE), add = TRUE)
  skew = c("data { y = [0.8, -0.4, 1.5] }", "model {", "  theta ~ norm(0, 1)", "  for (j in 1:3) y[j] ~ norm(exp(theta), 0.5)", "}")
  recipe = zv_run(skew, "metropolis(norm_rw(theta, 0.5))", "zv_skew", 4000, list(theta = 0))
  zv_run(skew, "metropolis(norm_rw(theta, 0.5))", "zv_skew_ref", 400000, list(theta = 0))
  reference = mean(ilike::load_mcmc_output("zv_skew_ref")$Value)
  z1 = ilike::zero_variance("zv_skew", recipe = recipe, burn_in = 100)
  z2 = ilike::zero_variance("zv_skew", recipe = recipe, degree = 2, burn_in = 100)
  expect_lt(z1$Reduction, 0.5)
  expect_lt(z2$Reduction, z1$Reduction)
  plain_error = sd(ilike::load_mcmc_output("zv_skew")$Value)/sqrt(4000)
  expect_lt(abs(z2$ZeroVariance - reference), 3*plain_error)
  # stored minibatch gradients after SGLD with control variates (their Theorem 2: a large reduction)
  th_y = local({ set.seed(7); c(rnorm(500, 0.3, 1), rnorm(500, 0.3, 2)) })
  precision = 1/100 + 500 + 500/4
  mean_exact = (sum(th_y[1:500]) + sum(th_y[501:1000])/4)/precision
  big = c(paste0("data { y = [", paste(format(th_y, digits = 15), collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 10)",
          "  for (j in 1:500) y[j] ~ norm(theta, 1)", "  for (j in 501:1000) y[j] ~ norm(theta, 2)", "}")
  zv_run(big, paste0("unadjusted(langevin(theta, [[", 1/precision, "]], 0.1, subsample = 50, zero_variance = true), ",
                     "adapt = control_variate(until = iterations(1000)))"), "zv_sgld", 11000, list(theta = mean_exact))
  z = ilike::zero_variance("zv_sgld", gradients = "stored", burn_in = 1000)
  expect_lt(z$Reduction, 0.1)
  expect_lt(abs(z$ZeroVariance - mean_exact)*sqrt(precision), 0.1)
})

# (C542, mcmc-kernels.md L1) the final generation of an SMC run, its weights in a weighted least-squares fit: on the
# normal posterior the corrected values are constant whatever the weights, so degree 1 gives the mean exactly
test_that("zero-variance estimates from SMC output: exact on a normal posterior", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "zv_smc"), recursive = TRUE), add = TRUE)
  writeLines(c(zv_lines, "algorithm smc {", "  move = metropolis(norm_rw(theta, 0.3))", "  termination = iterations(3)",
               "  sequence = annealing(power, [0, 0.01, 0.1, 0.4, 1])", "  particles = 500", "}"), f)
  unlink("zv_smc", recursive = TRUE)
  recipe = ilike::compile(f)
  ilike::SMC_with_MCMC(recipe, results_name = "zv_smc", seed = 1)
  z = ilike::zero_variance("zv_smc", recipe = recipe, sampler = "smc")
  expect_equal(names(z), c("Element", "Mean", "ZeroVariance", "Reduction", "ESS"))
  expect_equal(z$ZeroVariance, zv_m, tolerance = 1e-8)
  expect_lt(z$Reduction, 1e-10)
  expect_gt(z$ESS, 1)
  z2 = ilike::zero_variance("zv_smc", f = function(p) c(second = p$theta^2), degree = 2, recipe = recipe, sampler = "smc")
  expect_equal(z2$ZeroVariance, zv_m^2 + zv_v, tolerance = 1e-8)
  expect_error(ilike::zero_variance("zv_smc", gradients = "stored", sampler = "smc"), "no stored gradients")
})

# (C597) a move with a transform: the control variates on the move's scale z (record tgradient_<v>), f at the variable
# itself. With s ~ lnorm(0, 1) and y[j] ~ N(log s, 1), the target on z = log s is Gaussian, N(m, v) with v = 1/11 and
# m = v sum(y), so degree 1 on z gives E[log s] exactly, from any chain
test_that("stored gradients on a transformed scale: exact for a Gaussian target on z; f sees the variable itself", {
  on.exit(unlink("zv_transformed", recursive = TRUE), add = TRUE)
  lines = c(paste0("data { y = [", paste(zv_y, collapse = ", "), "] }"), "model {", "  s ~ lnorm(0, 1)",
            "  for (j in 1:10) y[j] ~ norm(log(s), 1)", "}")
  zv_run(lines, "unadjusted(langevin(s, [[1]], 0.05, zero_variance = true), transform = [log(s)])", "zv_transformed", 500, list(s = 1))
  z = ilike::zero_variance("zv_transformed", f = function(p) log(p$s), gradients = "stored")
  expect_equal(z$ZeroVariance, sum(zv_y)/11, tolerance = 1e-8)
  expect_lt(z$Reduction, 1e-10)
  # the default f is s itself (not log s), named s
  d = ilike::zero_variance("zv_transformed", gradients = "stored")
  expect_equal(d$Element, "s")
  expect_gt(d$Mean, 1)
})

test_that("stored gradients on a transformed scale: ULA and SGHMC on log(s) against the posterior", {
  skip_on_cran()
  # y[j] ~ N(0, s), s ~ gamma(2, 1): E[s] = 1.7954 by quadrature. Measured with degree 2 (50,000 iterations, 1000 left out):
  # ULA 1.7954 (reduction 0.0065), SGHMC 1.7955 (0.0067). Before C597, SGHMC recorded z = log s as if it were s.
  y = local({ set.seed(3); round(rnorm(10, 1.5, 1), 4) })
  lines = c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  s ~ gamma(2, 1)", "  for (j in 1:10) y[j] ~ norm(0, s)", "}")
  on.exit(unlink("zv_scale", recursive = TRUE), add = TRUE)
  for (move in c("unadjusted(langevin(s, [[1]], 0.002, zero_variance = true), transform = [log(s)])",
                 "unadjusted(sghmc(s, step = 0.02, friction = 1, zero_variance = true), transform = [log(s)])"))
  {
    zv_run(lines, move, "zv_scale", 50000, list(s = 1))
    z = ilike::zero_variance("zv_scale", degree = 2, gradients = "stored", burn_in = 1000)
    expect_lt(abs(z$ZeroVariance - 1.7954), 0.003)
    expect_lt(z$Reduction, 0.02)
  }
})
