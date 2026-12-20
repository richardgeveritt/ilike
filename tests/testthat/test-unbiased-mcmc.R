# Unbiased MCMC (dev/algorithms/unbiased-mcmc.md; Jacob, O'Leary & Atchade 2020; Atchade & Jacob 2024):
# pairs of coupled chains with a lag; each pair gives an unbiased estimate of a posterior expectation.
# The model: theta[j] ~ N(0, 1), y[j] ~ N(theta[j], 0.5^2), so theta[j] | y ~ N(4 y[j]/5, 1/5).

um_lines = c("data { y = [0.8, -0.4, 1.5] }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)",
             "  for (j in 1:3) y[j] ~ norm(theta[j], 0.5)", "}")
um_walk = "mvnorm_rw(theta, [[0.3, 0, 0], [0, 0.3, 0], [0, 0, 0.3]])"
um_mean = c(0.8, -0.4, 1.5)*4/5
# a random walk with small steps, to make chains brought close by hmc or nuts meet (Heng & Jacob 2019)
um_small_walk = "move r = metropolis(mvnorm_rw(theta, [[0.01, 0, 0], [0, 0.01, 0], [0, 0, 0.01]]))"
um_recipes = new.env()
um_recipe = function(moves, settings = character(0))
{
  key = paste(c(moves, settings), collapse = "\n")
  if (is.null(um_recipes[[key]]))
  {
    f = tempfile(fileext = ".ilike")
    on.exit(unlink(f), add = TRUE)
    writeLines(c(um_lines, "algorithm u {", paste0("  ", moves), paste0("  ", settings), "}"), f)
    um_recipes[[key]] = ilike::compile(f)
  }
  um_recipes[[key]]
}
um_run = function(moves, name, ..., settings = character(0))
{
  unlink(name, recursive = TRUE)
  tau = ilike::unbiased_MCMC(um_recipe(moves, settings), results_name = name, ...)
  list(tau = tau, output = ilike::load_unbiased_mcmc_output(name), all = ilike::load_unbiased_mcmc_output(name, nonzero = FALSE))
}

test_that("each pair's chains run to their meeting time, and its weights sum to one", {
  on.exit(unlink("um_small", recursive = TRUE), add = TRUE)
  r = um_run(paste0("move m = metropolis(", um_walk, ")"), "um_small", pairs = 4, burn_in = 3, length = 20, lag = 2, seed = 1)
  tau = r$tau$MeetingTime
  expect_equal(nrow(r$tau), 4)
  expect_true(all(tau >= 2))
  expect_identical(ilike::meeting_times(r$output)$MeetingTime, tau)
  expect_identical(ilike::meeting_times("um_small")$MeetingTime, tau)
  for (p in 1:4)
  {
    a = r$all[(r$all$Pair == p) & (r$all$ParameterName == "theta") & (r$all$Dimension == 1), ]
    # X_0, …, X_max(l, tau) and Y_0, …, Y_(tau - lag)
    expect_identical(sort(a$Time[a$Chain == "X"]), 0:max(20L, tau[p]))
    expect_identical(sort(a$Time[a$Chain == "Y"]), 0:(tau[p] - 2L))
    expect_equal(sum(a$Weight), 1)
    # the chains have met: X at tau is Y at tau - lag
    expect_identical(a$Value[(a$Chain == "X") & (a$Time == tau[p])], a$Value[(a$Chain == "Y") & (a$Time == tau[p] - 2L)])
  }
  # each pair's estimate is the sum of its atoms' weighted values
  e = ilike::unbiased_estimate(r$output, "theta", 2)
  H = sapply(1:4, function(p) { a = r$output[(r$output$Pair == p) & (r$output$ParameterName == "theta") & (r$output$Dimension == 2), ]
                                sum(a$Weight*a$Value) })
  expect_equal(attr(e, "per_pair"), H)
  expect_equal(e$Estimate, mean(H))
})

test_that("a run is repeated by its seed, in parallel too, and the settings come from the section", {
  on.exit(unlink(c("um_a", "um_b", "um_c"), recursive = TRUE), add = TRUE)
  moves = c("move m1 = metropolis(norm_rw(theta, 0.5), coupling = maximal(eta = 0.9))",
            "move m2 = independent_mh(mvnorm(theta, [0.6, -0.3, 1.2], [[0.3, 0, 0], [0, 0.3, 0], [0, 0, 0.3]]))")
  settings = c("estimator = unbiased(burn_in = 2, length = 10, lag = 3)", "pairs = 5")
  a = um_run(moves, "um_a", seed = 4, settings = settings)
  b = um_run(moves, "um_b", seed = 4, settings = settings)
  expect_identical(a$tau, b$tau)
  expect_identical(a$all$Value, b$all$Value)
  # pairs in parallel threads: the sequential run's results
  c = um_run(moves, "um_c", seed = 4, settings = settings, parallel = TRUE)
  expect_identical(a$all$Value, c$all$Value)
  expect_equal(nrow(a$tau), 5)
  expect_identical(c(attr(a$tau, "burn_in"), attr(a$tau, "length"), attr(a$tau, "lag")), c(2L, 10L, 3L))
})

test_that("moves and settings that unbiased MCMC cannot use are refused", {
  on.exit(unlink("um_refused", recursive = TRUE), add = TRUE)
  run = function(moves, settings = character(0)) um_run(moves, "um_refused", pairs = 2, burn_in = 1, length = 2, settings = settings)
  expect_error(run(paste0("move m = metropolis(", um_walk, ", coupling = common)")), "never meet")
  expect_error(run(paste0("move m = metropolis(", um_walk, ", adapt = scale())")), "adapts")
  expect_error(run("move m = unadjusted(langevin(theta, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.1))"), "cannot be coupled")
  # hmc and nuts couple by common random numbers, which bring the chains closer but cannot make them meet
  expect_error(run("move m = metropolis_hastings(hmc(theta, step = 0.3, steps = 3))"), "never meet")
  expect_error(run("move m = nuts(theta, step = 0.3)"), "never meet")
  expect_error(run("move m = metropolis_hastings(hmc(theta, step = 0.3, steps = 3), coupling = maximal)"), "drawn from a density")
  expect_error(run("move m = metropolis_hastings(langevin(theta, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.3), adapt = scale())"), "adapts")
  expect_error(run("move m = metropolis(norm_rw(theta, 0.5), coupling = sideways)"), "coupling = automatic")
  expect_error(run("move m = slice(theta, coupling = maximal)"), "coupling = ")
  expect_error(run("move m = metropolis(norm_rw(theta, 0.5))", "termination = iterations(10)"), "termination")
  expect_error(ilike::MCMC(um_recipe("move m = metropolis(norm_rw(theta, 0.5))", "estimator = unbiased(burn_in = 1, length = 2, lag = 1)")),
               "unbiased_MCMC")
  expect_error(run("move m = metropolis(norm_rw(theta, 0.5))", "estimator = unbiased(burn_in = 1.5)"), "whole numbers")
})

test_that("hmc and nuts with a random walk in the cycle make the chains meet", {
  on.exit(unlink("um_hmc", recursive = TRUE), add = TRUE)
  for (moves in list(c("move h = metropolis_hastings(hmc(theta, step = 0.2, steps = 5))", um_small_walk, "weights = [0.9, 0.1]"),
                     c("move n = nuts(theta, step = 0.2)", um_small_walk)))
  {
    r = um_run(moves, "um_hmc", pairs = 3, burn_in = 0, length = 2, lag = 1, seed = 7)
    a = r$all[r$all$ParameterName == "theta", ]
    for (p in 1:3)
    {
      tau = r$tau$MeetingTime[p]
      expect_identical(a$Value[(a$Pair == p) & (a$Chain == "X") & (a$Time == tau)], a$Value[(a$Pair == p) & (a$Chain == "Y") & (a$Time == tau - 1L)])
    }
  }
})

# a pseudo-marginal model: theta ~ N(0, 1), u ~ N(theta, 1), y ~ N(u, 1), with u integrated out by importance
# sampling; y | theta ~ N(theta, 2), so theta | y ~ N(y/3, 2/3)
um_pm = function(points)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = 1.2 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)", "  y ~ norm(u, 1)",
               paste0("  integrate u with is(points = ", points, ")"), "}",
               "algorithm u {", "  move m = metropolis(norm_rw(theta, 0.8))", "}"), f)
  suppressMessages(ilike::compile(f))
}

test_that("estimated likelihoods meet: both chains' estimates draw the same random numbers", {
  on.exit(unlink("um_pm", recursive = TRUE), add = TRUE)
  unlink("um_pm", recursive = TRUE)
  tau = ilike::unbiased_MCMC(um_pm(5), results_name = "um_pm", pairs = 5, burn_in = 0, length = 2, lag = 1, seed = 3)
  expect_true(all(tau$MeetingTime >= 1))
  o = ilike::load_unbiased_mcmc_output("um_pm", nonzero = FALSE)
  for (p in 1:5)
    expect_identical(o$Value[(o$Pair == p) & (o$Chain == "X") & (o$Time == tau$MeetingTime[p])],
                     o$Value[(o$Pair == p) & (o$Chain == "Y") & (o$Time == tau$MeetingTime[p] - 1L)])
  # a move whose step makes a new state is refused
  expect_error(um_run("move m = multiple_try(norm_rw(theta, 0.5), tries = 3)", "um_pm", pairs = 2, burn_in = 0, length = 1),
               "makes a new state")
})

# a discrete model: z[j] ~ categorical([0.3, 0.5, 0.2]), y[j] ~ N(z[j], 1), so z[j] | y is known exactly
um_z_y = c(0.4, 2.6, 1.9)
um_z_mean = sapply(um_z_y, function(y) { w = c(0.3, 0.5, 0.2)*dnorm(y, 1:3, 1); sum((1:3)*w)/sum(w) })
um_z_recipe = function()
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(paste0("data { y = [", paste(um_z_y, collapse = ", "), "] }"), "model {",
               "  for (j in 1:3) z[j] ~ categorical([0.3, 0.5, 0.2])", "  for (j in 1:3) y[j] ~ norm(z[j], 1)", "}",
               "algorithm u {", "  for (j in 1:3) move g = gibbs(z[j])", "}"), f)
  suppressMessages(ilike::compile(f))
}

test_that("moves on elements couple: gibbs over states and on a normal conditional, and random walks", {
  on.exit(unlink("um_elements", recursive = TRUE), add = TRUE)
  met = function(tau, o, variable)
    for (p in seq_along(tau))
      expect_identical(o$Value[(o$Pair == p) & (o$ParameterName == variable) & (o$Chain == "X") & (o$Time == tau[p])],
                       o$Value[(o$Pair == p) & (o$ParameterName == variable) & (o$Chain == "Y") & (o$Time == tau[p] - 1L)])
  unlink("um_elements", recursive = TRUE)
  tau = ilike::unbiased_MCMC(um_z_recipe(), results_name = "um_elements", pairs = 4, burn_in = 0, length = 1, lag = 1, seed = 3)
  met(tau$MeetingTime, ilike::load_unbiased_mcmc_output("um_elements", nonzero = FALSE), "z")
  for (moves in c("for (j in 1:3) move g = gibbs(theta[j])", "for (j in 1:3) move r = metropolis(norm_rw(theta[j], 0.5))"))
  {
    r = um_run(moves, "um_elements", pairs = 4, burn_in = 0, length = 1, lag = 1, seed = 4)
    met(r$tau$MeetingTime, r$all, "theta")
  }
  expect_error(um_run("for (j in 1:3) move r = metropolis(norm_rw(theta[j], 0.5), adapt = scale())", "um_elements", pairs = 2,
                      burn_in = 0, length = 1), "adapt")
})

# conditional SMC on the latent path of a linear-Gaussian state-space model (lang_algorithmic_inner.ilike:
# x_1 ~ N(0, 1), x_t = a x_(t-1) + N(0, 0.5), y_t ~ N(x_t, 1)), with a held at 0.7: the target is the smoothing
# distribution, whose means the Kalman smoother gives
um_ssm_y = c(0.5, 1.0, 0.2, -0.3, 0.8)
um_ssm_mean = function(a = 0.7, Q = 0.5, R = 1)
{
  y = um_ssm_y; T = length(y); m = P = mp = Pp = numeric(T)
  for (t in 1:T) { if (t == 1) { mp[t] = 0; Pp[t] = 1 } else { mp[t] = a*m[t - 1]; Pp[t] = a^2*P[t - 1] + Q }
    K = Pp[t]/(Pp[t] + R); m[t] = mp[t] + K*(y[t] - mp[t]); P[t] = (1 - K)*Pp[t] }
  ms = m
  for (t in (T - 1):1) { J = P[t]*a/Pp[t + 1]; ms[t] = m[t] + J*(ms[t + 1] - mp[t + 1]) }
  ms
}
um_ssm = function(move)
{
  dir = tempfile("um_ssm")
  dir.create(dir)
  file.copy(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(um_ssm_y, collapse = ", "), "] }"),
               "model {", "  a ~ unif(0, 1)", "  factor latent = ssm(inner, path = x)", "}", "algorithm u {", paste0("  move m = ", move), "}"), f)
  suppressMessages(ilike::compile(f))
}
um_ssm_start = list(list(a = 0.7, x = matrix(c(2, -2, 2, -2, 2), 5, 1)))

test_that("coupled conditional particle filters meet; other resampling schemes are refused", {
  on.exit(unlink("um_csmc", recursive = TRUE), add = TRUE)
  for (path in c("ancestral", "backward"))
  {
    unlink("um_csmc", recursive = TRUE)
    tau = suppressMessages(ilike::unbiased_MCMC(um_ssm(paste0("conditional_smc(x, particles = 10, path = ", path, ", resampling_scheme = multinomial)")),
                                                results_name = "um_csmc", pairs = 3, burn_in = 0, length = 1, seed = 5,
                                                initial_values = um_ssm_start))
    o = ilike::load_unbiased_mcmc_output("um_csmc", nonzero = FALSE)
    for (p in 1:3)
    {
      # (a failure once in a full verification, c1021, not reproduced since: the label shows what differed)
      met_x = o$Value[(o$Pair == p) & (o$ParameterName == "x") & (o$Chain == "X") & (o$Time == tau$MeetingTime[p])]
      met_y = o$Value[(o$Pair == p) & (o$ParameterName == "x") & (o$Chain == "Y") & (o$Time == tau$MeetingTime[p] - 1L)]
      expect_identical(met_x, met_y,
                       label = paste0(path, ", pair ", p, ", tau ", tau$MeetingTime[p], ": X = (", paste(format(met_x, digits = 17), collapse = ", "),
                                      "), Y = (", paste(format(met_y, digits = 17), collapse = ", "), "), all meeting times ",
                                      paste(tau$MeetingTime, collapse = ", ")))
    }
  }
  # (refused at the start of every pair, before any move: a pair can meet without a coupled step)
  expect_error(suppressMessages(ilike::unbiased_MCMC(um_ssm("conditional_smc(x, particles = 10)"), pairs = 2, burn_in = 0, length = 1,
                                                     seed = 6, initial_values = um_ssm_start)), "multinomial")
})

test_that("the convergence bounds are those of the meeting times and of the chains' distances", {
  on.exit(unlink("um_bounds", recursive = TRUE), add = TRUE)
  L = 3
  r = um_run(paste0("move m = metropolis(", um_walk, ")"), "um_bounds", pairs = 5, burn_in = 0, length = 0, lag = L, seed = 2)
  tau = r$tau$MeetingTime
  b = ilike::coupling_bounds("um_bounds")
  expect_identical(b$k, 0:(max(tau) - L))
  expect_equal(b$TV, sapply(b$k, function(k) mean(pmax(0, ceiling((tau - L - k)/L)))))
  expect_equal(b$TVBound, pmin(1, b$TV))
  # from the meeting times alone, the same total variation bound and no W1
  only = ilike::coupling_bounds(r$tau)
  expect_equal(only$TV, b$TV)
  expect_false("W1" %in% names(only))
  # W1 by hand: |X_(k + jL) - Y_(k + (j - 1)L)| summed over j >= 1 with k + jL < tau, averaged over pairs
  value = function(p, chain, t) { a = r$all[(r$all$Pair == p) & (r$all$Chain == chain) & (r$all$Time == t), ]
                                  a$Value[order(a$Dimension)] }
  by_hand = sapply(b$k, function(k) mean(sapply(1:5, function(p) {
    t = k + L*(1:100)
    t = t[t < tau[p]]
    sum(vapply(t, function(tt) sqrt(sum((value(p, "X", tt) - value(p, "Y", tt - L))^2)), numeric(1)))
  })))
  expect_equal(b$W1, by_hand)
  expect_equal(tail(b$W1, 1), 0)
  expect_true(all(diff(b$TV) <= 0))
})

test_that("the pilot suggests the guideline's settings", {
  moves = c("move m1 = metropolis(norm_rw(theta, 0.5), coupling = maximal(eta = 0.9))",
            "move m2 = independent_mh(mvnorm(theta, [0.6, -0.3, 1.2], [[0.3, 0, 0], [0, 0.3, 0], [0, 0, 0.3]]))")
  t = ilike::tune_unbiased_MCMC(um_recipe(moves), pairs = 20, quantile = 0.9, seed = 3)
  expect_identical(t$burn_in, as.integer(ceiling(quantile(t$meeting_times$MeetingTime - 1, 0.9, names = FALSE))))
  expect_identical(t$lag, max(t$burn_in, 1L))
  expect_identical(t$length, 10L*t$burn_in)
  expect_identical(attr(t$meeting_times, "lag"), 1L)
  expect_equal(t$bounds$TV, ilike::coupling_bounds(t$meeting_times)$TV)
  expect_error(ilike::tune_unbiased_MCMC(um_recipe(moves), lag = 2), "set by the pilot")
})

test_that("averages over independent pairs are unbiased for the posterior mean and second moment", {
  skip_on_cran()
  on.exit(unlink("um_exact", recursive = TRUE), add = TRUE)
  check = function(r, largest_se)
  {
    for (j in 1:3)
    {
      e = ilike::unbiased_estimate(r$output, "theta", j)
      expect_lt(abs(e$Estimate - um_mean[j]), 4*e$StandardError)
      expect_lt(e$StandardError, largest_se)
      e2 = ilike::unbiased_estimate(r$output, "theta", j, h = function(x) x^2)
      expect_lt(abs(e2$Estimate - (um_mean[j]^2 + 0.2)), 4*e2$StandardError)
    }
  }
  # the reflection-maximal coupling of a random walk, every chain started at a point far from the posterior,
  # with the settings of the guideline (burn_in near the 99% quantile of the meeting times, lag = burn_in,
  # length = 10 burn_in): close to MCMC's efficiency
  check(um_run(paste0("move m = metropolis(", um_walk, ")"), "um_exact", pairs = 1000, burn_in = 30, length = 300, lag = 30,
               seed = 11, initial_values = list(list(theta = c(4, 4, 4)))), 0.006)
  # MALA (reflection-maximal) and an independent proposal in a sweep, with the basic estimator (burn_in = length = 0, lag 1)
  check(um_run(c("move m1 = metropolis_hastings(langevin(theta, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.3))",
                 "move m2 = independent_mh(mvnorm(theta, [0.6, -0.3, 1.2], [[0.3, 0, 0], [0, 0.3, 0], [0, 0, 0.3]]))"),
               "um_exact", pairs = 4000, burn_in = 0, length = 0, lag = 1, seed = 12), 0.04)
  # an estimated likelihood (pseudo-marginal), against theta | y ~ N(0.4, 2/3)
  t = ilike::tune_unbiased_MCMC(um_pm(5), pairs = 100, seed = 15)
  unlink("um_exact", recursive = TRUE)
  ilike::unbiased_MCMC(um_pm(5), results_name = "um_exact", pairs = 1000, burn_in = t$burn_in, length = t$length, lag = t$lag, seed = 16)
  o = ilike::load_unbiased_mcmc_output("um_exact")
  e = ilike::unbiased_estimate(o, "theta")
  expect_lt(abs(e$Estimate - 0.4), 4*e$StandardError)
  e2 = ilike::unbiased_estimate(o, "theta", h = function(x) x^2)
  expect_lt(abs(e2$Estimate - (0.4^2 + 2/3)), 4*e2$StandardError)
  # the exchange algorithm on a 3 x 3 Potts model with exact draws, against the posterior by enumeration
  g = lattice(3); edges = unnormalised_edges(g)
  states = as.matrix(expand.grid(rep(list(1:3), 9))); A = apply(states, 1, function(x) sum(x[edges[, 1]] == x[edges[, 2]]))
  x = c(1, 1, 2, 1, 1, 2, 3, 3, 2); ax = sum(x[edges[, 1]] == x[edges[, 2]])
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(paste0("data { ", g$data, "; x = [", paste(x, collapse = ", "), "] }"), "model {", "  beta ~ unif(0, 3)",
               "  x ~ potts(beta, 3, nb, nn)", "}", "algorithm u {", "  move b = exchange(norm_rw(beta, 0.8), simulate = exact)", "}"), f)
  r = suppressMessages(ilike::compile(f))
  t = ilike::tune_unbiased_MCMC(r, pairs = 100, seed = 17)
  unlink("um_exact", recursive = TRUE)
  ilike::unbiased_MCMC(r, results_name = "um_exact", pairs = 1000, burn_in = t$burn_in, length = t$length, lag = t$lag, seed = 18)
  grid = seq(0.0005, 2.9995, by = 0.001)
  lp = sapply(grid, function(b) { a = b*A; b*ax - (max(a) + log(sum(exp(a - max(a))))) })
  w = exp(lp - max(lp))
  e = ilike::unbiased_estimate(ilike::load_unbiased_mcmc_output("um_exact"), "beta")
  expect_lt(abs(e$Estimate - sum(grid*w)/sum(w)), 4*e$StandardError)
  # moves on elements: gibbs over states (maximal couplings of the categorical conditionals), gibbs on normal
  # conditionals and a random walk on each element
  t = ilike::tune_unbiased_MCMC(um_z_recipe(), pairs = 100, seed = 19)
  unlink("um_exact", recursive = TRUE)
  ilike::unbiased_MCMC(um_z_recipe(), results_name = "um_exact", pairs = 2000, burn_in = t$burn_in, length = 10*max(1, t$burn_in),
                       lag = t$lag, seed = 20)
  o = ilike::load_unbiased_mcmc_output("um_exact")
  for (j in 1:3)
  {
    e = ilike::unbiased_estimate(o, "z", j)
    expect_lt(abs(e$Estimate - um_z_mean[j]), 4*e$StandardError)
  }
  for (moves in c("for (j in 1:3) move g = gibbs(theta[j])", "for (j in 1:3) move r = metropolis(norm_rw(theta[j], 0.5))"))
  {
    t = ilike::tune_unbiased_MCMC(um_recipe(moves), pairs = 100, seed = 21)
    check(um_run(moves, "um_exact", pairs = 1000, burn_in = t$burn_in, length = 10*max(1, t$burn_in), lag = t$lag, seed = 22), 0.01)
  }
  # coupled conditional particle filters (index-coupled resampling; with backward sampling, coupled backward draws),
  # against the Kalman smoother's means, from every chain started at a path far from them
  for (path in c("ancestral", "backward"))
  {
    unlink("um_exact", recursive = TRUE)
    suppressMessages(ilike::unbiased_MCMC(um_ssm(paste0("conditional_smc(x, particles = 10, path = ", path, ", resampling_scheme = multinomial)")),
                                          results_name = "um_exact", pairs = 2000, burn_in = 6, length = 60, lag = 6, seed = 23,
                                          initial_values = um_ssm_start))
    o = ilike::load_unbiased_mcmc_output("um_exact")
    exact = um_ssm_mean()
    for (t in 1:5)
    {
      e = ilike::unbiased_estimate(o, "x", t)
      expect_lt(abs(e$Estimate - exact[t]), 4*e$StandardError, label = paste(path, t))
    }
  }
  # particle Gibbs (a random walk on a, coupled conditional SMC with backward sampling on the path), the example
  # lang_unbiased_smoothing.ilike, against a's posterior mean from the Kalman filter's likelihood on a grid
  y = um_ssm_y
  ll = function(a) { m = 0; P = 1; l = 0
    for (t in 1:5) { if (t > 1) { m = a*m; P = a^2*P + 0.5 }; S = P + 1; l = l + dnorm(y[t], m, sqrt(S), log = TRUE)
                     K = P/S; m = m + K*(y[t] - m); P = (1 - K)*P }
    l }
  grid = seq(0.0005, 0.9995, by = 0.001); w = exp(sapply(grid, ll))
  unlink("um_exact", recursive = TRUE)
  suppressMessages(ilike::unbiased_MCMC(suppressMessages(ilike::compile(system.file("extdata", "lang_unbiased_smoothing.ilike", package = "ilike"))),
                                        results_name = "um_exact", pairs = 1000, seed = 24))
  e = ilike::unbiased_estimate(ilike::load_unbiased_mcmc_output("um_exact"), "a")
  expect_lt(abs(e$Estimate - sum(grid*w)/sum(w)), 4*e$StandardError)
  # hmc with common momenta in a mixture with the small random walk (Heng & Jacob 2019, with gamma = 1/10), and nuts
  # in a sweep with it; settings from a pilot
  for (moves in list(c("move h = metropolis_hastings(hmc(theta, step = 0.2, steps = 5))", um_small_walk, "weights = [0.9, 0.1]"),
                     c("move n = nuts(theta, step = 0.2)", um_small_walk)))
  {
    t = ilike::tune_unbiased_MCMC(um_recipe(moves), pairs = 100, seed = 13)
    check(um_run(moves, "um_exact", pairs = 1000, burn_in = t$burn_in, length = t$length, lag = t$lag, seed = 14), 0.01)
  }
})
