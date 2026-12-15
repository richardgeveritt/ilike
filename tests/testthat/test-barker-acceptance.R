# accept = barker (mcmc-kernels.md BA-1; Barker 1965): a move's proposal accepted with probability r/(1 + r)
# instead of min(1, r). The shared accept step's threshold is logit u instead of log u; the default
# (accept = metropolis) draws and computes what it did before.

ba_lines = c("data { y = [0.8, -0.4, 1.5] }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)",
             "  for (j in 1:3) y[j] ~ norm(theta[j], 0.5)", "}")
ba_run = function(moves, name, iterations, seed = 1)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(ba_lines, "algorithm mcmc {", paste0("  ", moves), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = seed, initial_values = list(list(theta = c(0, 0, 0))))
  o = ilike::load_mcmc_output(name)
  sapply(1:3, function(k) o$Value[o$Dimension == k])
}
ba_walk = "mvnorm_rw(theta, [[0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5]])"
ba_moved = function(x) mean(rowSums(abs(diff(x))) > 0)

test_that("accept = metropolis is the default, and Barker's rule accepts less often", {
  plain = ba_run(paste0("move m = metropolis(", ba_walk, ")"), "ba_plain", 2000)
  metropolis = ba_run(paste0("move m = metropolis(", ba_walk, ", accept = metropolis)"), "ba_metropolis", 2000)
  expect_identical(plain, metropolis)
  barker = ba_run(paste0("move m = metropolis(", ba_walk, ", accept = barker)"), "ba_barker", 2000)
  # min(1, r)/2 <= r/(1 + r) <= min(1, r)
  expect_lt(ba_moved(barker), ba_moved(plain))
  expect_gt(ba_moved(barker), 0.4*ba_moved(plain))
})

test_that("accept = barker is refused where the accept step is not the shared one", {
  run = function(move) ba_run(move, "ba_refused", 5)
  expect_error(run(paste0("move m = metropolis(", ba_walk, ", accept = glauber)")), "accept = metropolis")
  expect_error(run(paste0("move m = delayed_rejection(", ba_walk, ", ", ba_walk, ", accept = barker)")), "Metropolis rule")
  expect_error(run("move m = nuts(theta, step = 0.3, accept = barker)"), "no accept step")
  expect_error(run("move m = metropolis_hastings(hmc(theta, step = 0.3, steps = 3, chances = 2), accept = barker)"), "extra chances")
  expect_error(run("for (j in 1:3) move m = gibbs(theta[j], accept = barker)"), "accept")
})

test_that("Barker's rule has the exact posterior, in whole and element moves, MALA and multiple-try", {
  skip_on_cran()
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  for (moves in c(paste0("move m = metropolis(", ba_walk, ", accept = barker)"),
                  "for (j in 1:3) move m = metropolis(norm_rw(theta[j], 0.8), accept = barker)",
                  "move m = metropolis_hastings(langevin(theta, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.4), accept = barker)",
                  paste0("move m = multiple_try(", ba_walk, ", tries = 3, accept = barker)")))
  {
    x = ba_run(moves, "ba_exact", 20000)
    expect_lt(max(abs(colMeans(x) - m)/s), 0.1, label = moves)
    expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1, label = moves)
  }
})

test_that("under Barker's rule a random walk's adaptor targets an acceptance of 0.158 by default", {
  skip_on_cran()
  x = ba_run(paste0("move m = metropolis(", ba_walk, ", adapt = scale(), accept = barker)"), "ba_adapted", 20000)
  expect_equal(ba_moved(x[-(1:5000), ]), 0.158, tolerance = 0.15)
})

# (mcmc-kernels.md BA-2) factor f = bernoulli_factory(flip = cpp::f, log_bound = cpp::b, bound = upper | lower): a likelihood
# known only as coin flips; the move's Bernoulli factory (two-coin, Goncalves, Latuszynski & Roberts 2017; portkey and
# flipped portkey, Vats et al. 2022) decides with Barker's probability exactly.

# The first paper's Poisson mixture: pi(theta) = E[Poisson(theta; eta)], eta ~ Gamma(100, 5), bounded by the Poisson
# density at eta = theta; exactly negative binomial with mean 20 and variance 24. An integer random walk written in C++.
bf_poisson = function(accept, iterations, name, seed = 1)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c("model {",
               "  prior p = density(log = cpp::nonnegative)",
               "  factor f = bernoulli_factory(flip = cpp::flip, log_bound = cpp::log_bound)",
               "}",
               "cpp {",
               "double nonnegative(const Parameters &parameters) { return (parameters[\"theta\"][0] >= 0.0) ? 0.0 : -arma::datum::inf; }",
               "double log_bound(const Parameters &parameters, const Data &data)",
               "{ double t = parameters[\"theta\"][0]; return (t > 0.0) ? (-t + t*std::log(t) - std::lgamma(t + 1.0)) : 0.0; }",
               "bool flip(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)",
               "{",
               "  double t = parameters[\"theta\"][0];",
               "  double eta = rgamma(rng, 100.0, 5.0);",
               "  return std::log(runif(rng)) <= dpois(t, eta) - log_bound(parameters, data);",
               "}",
               "Parameters step(RandomNumberGenerator &rng, const Parameters &parameters)",
               "{",
               "  int k = (int)std::floor(runif(rng)*12.0);",
               "  double jump = (k < 6) ? double(k - 6) : double(k - 5);",
               "  return Parameters(\"theta\", parameters[\"theta\"][0] + jump);",
               "}",
               "}",
               "algorithm mcmc {",
               paste0("  move m = metropolis(cpp::step, accept = ", accept, ")"),
               paste0("  termination = iterations(", iterations, ")"),
               "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = seed, initial_values = list(list(theta = 20)))
  list(theta = ilike::load_mcmc_output(name)$Value, loops = ilike::load_mcmc_diagnostics(name)$factory_loops)
}

# A 1-D version of the second paper's constrained prior: x[i] ~ N(eta, 1) truncated to [0, 1], eta ~ N(0, 1). The
# normaliser Z(eta) is treated as unknown: the factor 1/Z(eta)^3 >= 1 is a coin with lower bound 1, heads with
# probability Z(eta)^3 (three draws from N(eta, 1) all in [0, 1]): flipped portkey. Its exact posterior by quadrature.
bf_truncated = function(accept, iterations, name, bound = "lower")
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c("data { x = [0.2, 0.5, 0.9] }",
               "model {",
               "  eta ~ norm(0, 1)",
               "  for (i in 1:3) x[i] ~ norm(eta, 1)",
               paste0("  factor z = bernoulli_factory(flip = cpp::inside, log_bound = cpp::zero, bound = ", bound, ")"),
               "}",
               "cpp {",
               "double zero(const Parameters &parameters, const Data &data) { return 0.0; }",
               "bool inside(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)",
               "{",
               "  for (int i = 0; i < 3; ++i)",
               "  {",
               "    double z = rnorm(rng, parameters[\"eta\"][0], 1.0);",
               "    if ((z < 0.0) || (z > 1.0))",
               "      return false;",
               "  }",
               "  return true;",
               "}",
               "}",
               "algorithm mcmc {",
               paste0("  move m = metropolis(norm_rw(eta, 1), accept = ", accept, ")"),
               paste0("  termination = iterations(", iterations, ")"),
               "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(eta = 0)))
  ilike::load_mcmc_output(name)$Value
}

test_that("portkey with beta = 1 is Barker's rule, with and without a Bernoulli factory", {
  barker = bf_poisson("barker", 300, "bf_barker")
  portkey = bf_poisson("portkey(beta = 1)", 300, "bf_portkey")
  expect_identical(barker, portkey)
  expect_true(all(barker$loops >= 1))
  plain = ba_run(paste0("move m = metropolis(", ba_walk, ", accept = barker)"), "ba_plain_barker", 300)
  no_coins = ba_run(paste0("move m = metropolis(", ba_walk, ", accept = portkey(1))"), "ba_portkey_one", 300)
  expect_identical(plain, no_coins)
})

test_that("bernoulli_factory and portkey are refused where they do not apply", {
  expect_error(bf_poisson("metropolis", 5, "bf_refused"), "Metropolis's acceptance rule")
  expect_error(bf_poisson("portkey(beta = 1.5)", 5, "bf_refused"), "portkey")
  expect_error(bf_truncated("portkey(0.9)", 5, "bf_refused", bound = "sideways"), "upper or lower")
  run = function(move) ba_run(move, "ba_refused", 5)
  expect_error(run(paste0("move m = multiple_try(", ba_walk, ", tries = 3, accept = portkey(0.9))")), "portkey")
  expect_error(run("for (j in 1:3) move m = metropolis(norm_rw(theta[j], 0.8), accept = portkey(0.9))"), "portkey")
  # (only MCMC() runs its moves' factories: other algorithms would weight by the bound)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("model {", "  theta ~ norm(0, 1)", "  factor c = bernoulli_factory(flip = cpp::heads, log_bound = cpp::zero)", "}",
               "cpp {", "double zero(const Parameters &parameters, const Data &data) { return 0.0; }",
               "bool heads(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data) { return true; }", "}",
               "algorithm smc {", "  move = metropolis(norm_rw(theta, 1), accept = barker)", "  termination = iterations(2)",
               "  sequence = annealing(power, [0, 1])", "}"), f)
  expect_error(ilike::SMC_with_MCMC(ilike::compile(f), results_name = "bf_smc", seed = 1, number_of_particles = 10),
               "only by MCMC")
  unlink("bf_smc", recursive = TRUE)
})

test_that("the two-coin algorithm has the exact Poisson mixture, and portkey shortens its loops", {
  skip_on_cran()
  r = bf_poisson("barker", 50000, "bf_two_coin")
  theta = r$theta[-(1:1000)]
  expect_lt(abs(mean(theta) - 20), 0.1*sqrt(24))
  expect_lt(abs(sd(theta)/sqrt(24) - 1), 0.1)
  p = bf_poisson("portkey(beta = 0.5)", 5000, "bf_portkey_half")
  # (each loop stops with probability 1 - beta, so at most 2 loops on average)
  expect_lt(mean(p$loops), 2)
  expect_gt(max(r$loops), max(p$loops))
})

test_that("flipped portkey has the exact posterior with an unknown normaliser", {
  skip_on_cran()
  x = c(0.2, 0.5, 0.9)
  e = seq(-8, 9, by = 0.001)
  lp = dnorm(e, log = TRUE) + sapply(e, function(t) sum(dnorm(x, t, log = TRUE))) - 3*log(pnorm(1 - e) - pnorm(-e))
  w = exp(lp - max(lp))
  w = w/sum(w)
  cw = cumsum(w)
  probs = c(0.1, 0.25, 0.5, 0.75, 0.9)
  exact = sapply(probs, function(p) e[which(cw >= p)[1]])
  # Quantiles, not the sd: from a state in the tails the coin almost never comes up heads, so portkey rejects there
  # for long stretches, and the rare long stays in the tails make the sample sd converge slowly (and from below).
  # 200,000 iterations take about a second.
  eta = bf_truncated("portkey(beta = 0.99)", 200000, "bf_flipped")[-(1:1000)]
  expect_lt(max(abs(quantile(eta, probs) - exact)), 0.1)
})

# (mcmc-kernels.md BA-3) the ABC coin: bernoulli_factory(sbi(…)) flips one ABC estimate, heads with probability
# estimate / kernel height, so Barker's rule targets the ABC posterior with no simulations carried in the state.
# y_i ~ N(theta, 1), five points, the mean as the summary, theta ~ N(0, 3). With the uniform kernel of tolerance
# e the ABC likelihood is P(|mean of 5 draws - 0.9| <= e); with the Gaussian kernel it is N(0.9; theta, 1/5 + e^2).
abc_coin = function(kernel, accept, iterations, name)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = [1.3, 0.2, 0.9, 1.7, 0.4] }",
               "model {",
               "  theta ~ norm(0, 3)",
               paste0("  factor sim = bernoulli_factory(sbi(", kernel, ", simulate = cpp::simulate_y, data = y, summaries = cpp::summaries))"),
               "}",
               "cpp {",
               "Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)",
               "{",
               "  arma::colvec y(5);",
               "  for (arma::uword i = 0; i < 5; ++i)",
               "    y[i] = rnorm(rng, parameters[\"theta\"][0], 1.0);",
               "  return Data(\"y\", y);",
               "}",
               "Data summaries(const Data &data)",
               "{",
               "  arma::colvec s(1);",
               "  s[0] = arma::mean(arma::vectorise(data[\"y\"]));",
               "  return Data(\"y\", s);",
               "}",
               "}",
               "algorithm mcmc {",
               paste0("  move m = metropolis(norm_rw(theta, 0.5), accept = ", accept, ")"),
               paste0("  termination = iterations(", iterations, ")"),
               "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = 1)))
  ilike::load_mcmc_output(name)$Value
}

abc_coin_quantiles = function(log_likelihood, probs)
{
  e = seq(-6, 8, by = 0.0005)
  lp = dnorm(e, 0, 3, log = TRUE) + log_likelihood(e)
  w = exp(lp - max(lp))
  cw = cumsum(w/sum(w))
  sapply(probs, function(p) e[which(cw >= p)[1]])
}

test_that("bernoulli_factory(sbi(…)) refuses an estimator with no known bound and Metropolis's rule", {
  expect_error(abc_coin("ienki_abc(number_of_points = 10)", "barker", 5, "abc_coin_refused"), "known height")
  expect_error(abc_coin("euclidean_uniform_abc(number_of_points = 1, tolerance_variable = epsilon, tolerance = 0.5)",
                        "metropolis", 5, "abc_coin_metropolis"), "Metropolis")
})

test_that("the ABC coin has the exact ABC posterior, with the uniform and the Gaussian kernel", {
  skip_on_cran()
  probs = c(0.1, 0.25, 0.5, 0.75, 0.9)
  uniform = abc_coin("euclidean_uniform_abc(number_of_points = 1, tolerance_variable = epsilon, tolerance = 0.5)",
                     "barker", 20000, "abc_coin_uniform")[-(1:1000)]
  exact = abc_coin_quantiles(function(t) log(pnorm((0.9 + 0.5 - t)*sqrt(5)) - pnorm((0.9 - 0.5 - t)*sqrt(5))), probs)
  expect_lt(max(abs(quantile(uniform, probs) - exact)), 0.1)
  # two simulations per flip: heads with probability (mean kernel) / height, the same coin
  gaussian = abc_coin("gaussian_abc(number_of_points = 2, tolerance_variable = epsilon, tolerance = 0.5)",
                      "portkey(beta = 0.99)", 20000, "abc_coin_gaussian")[-(1:1000)]
  exact = abc_coin_quantiles(function(t) dnorm(0.9, t, sqrt(1/5 + 0.25), log = TRUE), probs)
  expect_lt(max(abs(quantile(gaussian, probs) - exact)), 0.1)
})
