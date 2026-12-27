# Bernoulli factories (coins) in unbiased_MCMC(), and pro(...) over a debiased scoring rule.

# A coin with a known posterior: theta ~ N(0, 10^2); the coin draws eta ~ N(1, 1) and is heads with probability
# exp(-(theta - eta)^2/2), so its likelihood E[exp(-(theta - eta)^2/2)] = exp(-(theta - 1)^2/4)/sqrt(2) is
# proportional to N(theta; 1, 2), and the posterior is normal with precision 1/100 + 1/2 and mean (1/2)/(that
# precision): mean 0.98039, variance 1.96078. The coin is heads with probability p(theta) = exp(-(theta - 1)^2/4)/sqrt(2):
# 0.7 at the mode, 1e-63 at theta = 25.
zc_coin_file = function(accept)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("model {", "  theta ~ norm(0, 10)", "  factor c = bernoulli_factory(flip = cpp::flip, log_bound = cpp::zero)", "}",
               "cpp {", "double zero(const Parameters &parameters, const Data &data) { return 0.0; }",
               "bool flip(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)",
               "{ double d = parameters[\"theta\"][0] - rnorm(rng, 1.0, 1.0); return std::log(runif(rng)) <= -0.5*d*d; }", "}",
               "algorithm u {", paste0("  move m = metropolis(norm_rw(theta, 1.5), accept = ", accept, ")"),
               "  estimator = unbiased(burn_in = 20, length = 100, lag = 20)", "}"), f)
  f
}

# pro(...) over a scoring rule: y ~ N(mu, 1) simulated, two copies of mu, the energy score with 10 simulations a copy
zc_pro_y = c(0.3, 1.1, -0.4, 2.0, 0.9, 1.6)
zc_pro_file = function(lines)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(zc_pro_y, collapse = ", "), "] }"), "constants { int n = 6 }", "model {", "  mu ~ norm(0, 2)", lines, "}",
               "cpp {", "Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)",
               "{ arma::colvec y(1); y(0) = rnorm(rng, parameters[\"mu\"][0], 1.0); return Data(\"y\", y); }", "}"), f)
  f
}

test_that("unbiased MCMC with a Bernoulli factory's accept step (barker and portkey): every pair meets, and the mean and second moment are the exact posterior's", {
  skip_on_cran() # 4000 pairs for each rule (about 1 s each after compiling)
  precision = 1/100 + 1/2
  exact_mean = (1/2)/precision
  exact_second = 1/precision + exact_mean^2
  for (accept in c("barker", "portkey(beta = 0.99)"))
  {
    f = zc_coin_file(accept)
    results = tempfile("zc_coin")
    dir.create(results)
    recipe = suppressMessages(ilike::compile(f))
    # every chain starts at theta = 1, near the mode, where the coins are heads about 7 times in 10 (far from the
    # mode both points' coins are nearly always tails, and one decision's loop is very long)
    suppressMessages(ilike::unbiased_MCMC(recipe, results_name = "u", results_path = results, pairs = 4000, seed = 11,
                                          initial_values = list(list(theta = 1))))
    o = ilike::load_unbiased_mcmc_output(file.path(results, "u"))
    times = ilike::meeting_times(o)
    expect_true(all(times$Met), label = accept)
    # the pairs do run coupled steps: the chains start 20 steps apart and meet later than the lag
    expect_gt(mean(times$MeetingTime), 21)
    # standard errors over the 4000 pairs: about 0.0085 for the mean and 0.03 for the second moment. A move that took
    # the factor's value (the bound, 1) for the likelihood would sample the prior: mean 0, second moment 100
    e = ilike::unbiased_estimate(o, "theta")
    expect_lt(abs(e$Estimate - exact_mean), 4*e$StandardError, label = accept)
    expect_lt(e$StandardError, 0.02)
    e2 = ilike::unbiased_estimate(o, "theta", h = function(x) x^2)
    expect_lt(abs(e2$Estimate - exact_second), 4*e2$StandardError, label = accept)
    expect_lt(e2$StandardError, 0.08)
    unlink(c(f, results), recursive = TRUE)
  }
})

test_that("pro over a debiased scoring rule: exp(factor) is unbiased for exp(-rate x the mixture's exact energy score)", {
  skip_on_cran() # a model of its own to compile; the 400 evaluations of the factor take 0.1 s
  f = zc_pro_file(c("  factor s = sbi(energy_score(10), simulate = cpp::simulate_y, data = y, debias = block_poisson(blocks = 10))",
                    "  factor f = pro(s, copies = 2, rate = 2)"))
  on.exit(unlink(f), add = TRUE)
  recipe = suppressMessages(ilike::compile(f))
  # the exact energy score of the predictive 0.5 N(mu1, 1) + 0.5 N(mu2, 1), the loss of y being 2 E|X - y| - E|X - X'|:
  # E|N(m, 1)| = A(m) = 2 dnorm(m) + m (2 pnorm(m) - 1), and X - X' is N(0, 2) within a copy, N(mu1 - mu2, 2) between
  A = function(z) 2*dnorm(z) + z*(2*pnorm(z) - 1)
  mu = c(0.1, 1.2)
  between = 0.5*(2/sqrt(pi)) + 0.5*sqrt(2)*A((mu[1] - mu[2])/sqrt(2))
  loss = sum(sapply(zc_pro_y, function(v) 2*mean(A(v - mu)))) - length(zc_pro_y)*between
  exact = -2*loss
  values = sapply(1:400, function(s) as.numeric(suppressMessages(ilike::evaluate_log(recipe, parameters = list(mu = mu), index = 2, seed = s))))
  # exp(value - exact) has mean 1 if the factor is unbiased; its sd over seeds is about 0.5, so the mean of 400 has
  # standard error 0.025 (the tolerance is 4 of them). Without debiasing (the plain score in the exponent) the mean is
  # 1.45 (measured on 1500 seeds, sd 1.05): exp of an unbiased score is biased upwards
  ratio = exp(values - exact)
  expect_lt(abs(mean(ratio) - 1), 0.1)
  # the values do vary (the simulator is noisy), so the check above is of an estimate
  expect_gt(sd(values), 0.1)
})

test_that("pro itself takes no debias argument", {
  f = zc_pro_file(c("  for (i in 1:n) y[i] ~ norm(mu, 1)", "  factor f = pro(y, copies = 2, debias = block_poisson(blocks = 10))"))
  on.exit(unlink(f), add = TRUE)
  expect_error(ilike::compile(f), "pro: no argument called debias (it takes copies, factor, rate)", fixed = TRUE)
})

# A decision by the Bernoulli factory loops until a coin shows heads: about 1/p loops when both points' coins are
# heads with probability p. Started at theta = 15 (p = 4e-22) the first decision does not end. With a cap, the pair
# must stop as a pair that did not meet. The run is made in a child R process with a time limit, since without the
# limit on the loops it does not return (and an interrupt condition would stop the tests).
test_that("unbiased MCMC with a cap returns when a Bernoulli factory's decision does not end", {
  skip_on_cran() # a child R process (about 5 s; 30 s when it fails)
  # (the child would start without the sanitizer runtime: Rscript drops DYLD_INSERT_LIBRARIES)
  skip_if(nzchar(Sys.getenv("ASAN_OPTIONS")), "not under AddressSanitizer")
  skip_on_os("windows")
  f = zc_coin_file("barker")
  results = tempfile("zc_cap")
  dir.create(results)
  script = tempfile(fileext = ".R")
  on.exit(unlink(c(f, results, script), recursive = TRUE), add = TRUE)
  writeLines(c("suppressMessages(library(ilike))",
               paste0("recipe = suppressMessages(ilike::compile(", deparse(f), "))"),
               "warned = character(0)",
               paste0("r = tryCatch(withCallingHandlers({ suppressMessages(ilike::unbiased_MCMC(recipe, results_name = 'u', results_path = ", deparse(results),
                      ", pairs = 2, cap = 200, seed = 2, initial_values = list(list(theta = 15)))); 'returned' },"),
               "  warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart('muffleWarning') }), error = function(e) conditionMessage(e))",
               "cat('RESULT', r, '\\n')",
               "cat('WARNED', warned, '\\n')",
               paste0("cat('MET', ilike::meeting_times(", deparse(file.path(results, "u")), ")$Met, '\\n')")), script)
  output = suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), script, stdout = TRUE, stderr = TRUE, timeout = 30))
  child_output = paste(c("child process output:", output), collapse = "\n")
  expect_true(any(grepl("^RESULT returned", output)), info = child_output)
  expect_true(any(grepl("^WARNED .*2 of 2 pairs did not meet by the cap", output)), info = child_output)
  expect_true(any(grepl("^MET FALSE FALSE", output)), info = child_output)
})

# a decision or a pair that does not end says so while it runs (each run is
# stopped here at the message)
until_message = function(expr, pattern)
  tryCatch(withCallingHandlers(expr, message = function(m) if (grepl(pattern, conditionMessage(m))) stop("seen: ", conditionMessage(m)) else invokeRestart("muffleMessage")),
           error = function(e) conditionMessage(e))

test_that("a Bernoulli factory's decision and an unbiased pair that do not end give a message", {
  directory = tempfile(); dir.create(directory)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, directory), recursive = TRUE), add = TRUE)
  # coins that are heads with probability 1e-9
  writeLines(c("model {", "  x ~ norm(0, 1)", "  factor c = bernoulli_factory(flip = cpp::flip, log_bound = cpp::bound, bound = upper)", "}",
               "algorithm a {", "  move m = metropolis(norm_rw(x, 0.1), accept = barker)", "  termination = iterations(5)", "}", "cpp {",
               "bool flip(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data) { return runif(rng) < 1e-9; }",
               "double bound(const Parameters &parameters, const Data &data) { return 0.0; }", "}"), f)
  said = until_message(ilike::MCMC(f, results_name = "r", results_path = directory, seed = 1, number_of_chains = 1, initial_values = list(list(x = 0))), "nearly always tails")
  expect_match(said, "seen: One decision of accept = barker or portkey has taken 10 million loops")
  # two chains far apart for their steps
  writeLines(c("model {", "  x ~ norm(0, 1)", "}", "algorithm u {", "  move m = metropolis(norm_rw(x, 0.0001))", "}"), f)
  said = until_message(ilike::unbiased_MCMC(f, pairs = 1, burn_in = 1, length = 10, results_name = "u", results_path = directory, seed = 1), "have not met")
  expect_match(said, "seen: unbiased_MCMC: the two chains of a pair have not met after 100000 steps")
})
