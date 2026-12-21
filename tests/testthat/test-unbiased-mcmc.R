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
  # h of the whole state: one element gives the same as naming it; a product of elements, against the sum by hand
  s = ilike::unbiased_estimate(r$output, h = function(s) s$theta[2])
  expect_equal(attr(s, "per_pair"), H)
  p = ilike::unbiased_estimate(r$output, h = function(s) s$theta[1]*s$theta[3])
  by_hand = sapply(1:4, function(q) {
    a = r$output[(r$output$Pair == q) & (r$output$ParameterName == "theta"), ]
    states = split(a, paste(a$Chain, a$Time))
    sum(sapply(states, function(st) st$Weight[1]*st$Value[st$Dimension == 1]*st$Value[st$Dimension == 3]))
  })
  expect_equal(attr(p, "per_pair"), by_hand)
  expect_error(ilike::unbiased_estimate(r$output), "function of the whole state")
  expect_error(ilike::unbiased_estimate(r$output, h = function(s) s$theta, dimension = 2), "dimension goes with parameter")
  expect_error(ilike::unbiased_estimate(r$output, h = function(s) s$theta), "one number")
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

test_that("a variable that no move changes, started apart in a pair's chains, is refused", {
  on.exit(unlink("um_unmoved", recursive = TRUE), add = TRUE)
  # s is in the model (its prior) but no move changes it: chains started at prior draws keep different values of s
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = [0.8, -0.4, 1.5] }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)", "  s ~ norm(0, 1)",
               "  for (j in 1:3) y[j] ~ norm(theta[j], 0.5)", "}",
               "algorithm u {", paste0("  move m = metropolis(", um_walk, ")"), "}",
               "algorithm both {", paste0("  move m = metropolis(", um_walk, ")"), "  move t = metropolis(norm_rw(s, 0.5))", "}"), f)
  recipe = ilike::compile(f)
  run = function(...)
  {
    unlink("um_unmoved", recursive = TRUE)
    ilike::unbiased_MCMC(recipe, results_name = "um_unmoved", pairs = 2, burn_in = 1, length = 3, seed = 2, ...)
  }
  expect_error(run(algorithm = "u"), "no move changes s")
  # every chain started at the same s: the pairs meet
  expect_equal(nrow(run(algorithm = "u", initial_values = list(list(theta = c(0, 0, 0), s = 0.5)))), 2)
  # a move on s: nothing to refuse
  expect_equal(nrow(run(algorithm = "both")), 2)
})

test_that("a move with a proposal written by the user can say what it changes, which turns the check on", {
  on.exit(unlink("um_changes", recursive = TRUE), add = TRUE)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  imh = "independent_mh(density(simulate = r::list(theta = rnorm(3, 0.5, 1)), log = r::sum(dnorm(proposed_parameters$theta, 0.5, 1, log = TRUE))))"
  writeLines(c("data { y = [0.8, -0.4, 1.5] }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)", "  s ~ norm(0, 1)",
               "  for (j in 1:3) y[j] ~ norm(theta[j], 0.5)", "}",
               "algorithm silent {", paste0("  move m = ", imh), "}",
               "algorithm declared {", paste0("  move m = ", sub("\\)$", ", changes = [theta])", imh)), "}"), f)
  recipe = ilike::compile(f)
  run = function(...)
  {
    unlink("um_changes", recursive = TRUE)
    ilike::unbiased_MCMC(recipe, results_name = "um_changes", pairs = 2, burn_in = 1, length = 3, seed = 3, ...)
  }
  start = list(list(theta = c(0, 0, 0), s = 0.5))
  # without changes: the check is off, and the run says so (s is given one value, so the pairs meet)
  expect_message(run(algorithm = "silent", initial_values = start), "not say which variables")
  # with changes = [theta]: s is checked
  expect_error(run(algorithm = "declared"), "no move changes s")
  expect_no_message(r <- run(algorithm = "declared", initial_values = start), message = "not say which variables")
  expect_equal(nrow(r), 2)
  # refused: on a built-in proposal; a name that is not a variable
  refused = function(move)
  {
    g = tempfile(fileext = ".ilike")
    on.exit(unlink(g), add = TRUE)
    writeLines(c("model {", "  theta ~ norm(0, 1)", "}", "algorithm a {", paste0("  move m = ", move), "}"), g)
    ilike::compile(g)
  }
  expect_error(refused("metropolis(norm_rw(theta, 0.5), changes = [theta])"), "already says what it changes")
  expect_error(refused("metropolis(cpp::f, changes = [phi])"), "phi is not a variable")
})

test_that("moves built around a proposal, and a proposal written in C++, record what they change", {
  # s is in the model and no move changes it: it is listed when every move says what it changes
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = [0.8, -0.4, 1.5] }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)", "  s ~ norm(0, 1)",
               "  for (j in 1:3) y[j] ~ norm(theta[j], 0.5)", "}",
               "algorithm tries {", "  move m = multiple_try(norm_rw(theta, 0.5), tries = 3)", "}",
               "algorithm stages {", "  move m = delayed_rejection(norm_rw(theta, 1), norm_rw(theta, 0.1))", "}",
               "algorithm own {", "  move m = independent_mh(density(simulate = cpp::draw, log = cpp::log_q))", "}",
               "algorithm declared {", "  move m = independent_mh(density(simulate = cpp::draw, log = cpp::log_q), changes = [theta])", "}",
               "cpp {",
               "Parameters draw(RandomNumberGenerator &rng) { arma::colvec t(3); for (int j = 0; j < 3; ++j) t[j] = rnorm(rng, 0.5, 1.0); return Parameters(\"theta\", t); }",
               "double log_q(const Parameters &p) { double l = 0.0; for (int j = 0; j < 3; ++j) l += dnorm(p[\"theta\"][j], 0.5, 1.0); return l; }",
               "}"), f)
  recipe = ilike::compile(f)
  for (a in c("tries", "stages", "declared"))
    expect_identical(unlist(recipe$algorithms[[a]]$unmoved_variables), "s", label = a)
  # a proposal written in C++ is not known (its function's name is not a variable): no list, and the run says so
  expect_null(recipe$algorithms$own$unmoved_variables)
  expect_identical(unlist(recipe$algorithms$own$unknown_changes), "m")
})

test_that("a cap stops pairs that have not met; their estimate is refused, or truncated on request", {
  on.exit(unlink(c("um_cap", "um_nocap"), recursive = TRUE), add = TRUE)
  walk = paste0("move m = metropolis(", um_walk, ")")
  # chains started far apart cannot meet in a few steps (the X chains and the Y chains from the same values, in
  # another order)
  apart = rep(list(list(theta = c(4, 4, 4)), list(theta = c(-4, -4, -4)), list(theta = c(-4, -4, -4)), list(theta = c(4, 4, 4))), 2)
  # (unbiased_MCMC itself: um_run loads the output, which is refused here)
  capped_run = function(settings = character(0), ...)
  {
    unlink("um_cap", recursive = TRUE)
    ilike::unbiased_MCMC(um_recipe(walk, settings), results_name = "um_cap", seed = 5, initial_values = apart, ...)
  }
  expect_warning(tau <- capped_run(pairs = 4, burn_in = 1, length = 2, lag = 1, cap = 4), "did not meet by the cap")
  expect_identical(tau$MeetingTime, rep(NA_integer_, 4))
  expect_identical(tau$Met, rep(FALSE, 4))
  expect_identical(tau$Cost, rep(7L, 4))
  expect_identical(ilike::meeting_times("um_cap")$Met, rep(FALSE, 4))
  expect_error(ilike::load_unbiased_mcmc_output("um_cap"), "did not meet by the cap")
  expect_error(ilike::unbiased_estimate("um_cap", "theta"), "capped")
  expect_error(ilike::coupling_bounds("um_cap"), "did not meet by the cap")
  # truncated: each pair treated as met at the cap, its weights still summing to one
  expect_warning(o <- ilike::load_unbiased_mcmc_output("um_cap", capped = "truncate"), "biased")
  expect_true(attr(o, "truncated"))
  for (p in 1:4)
    expect_equal(sum(o$Weight[(o$Pair == p) & (o$ParameterName == "theta") & (o$Dimension == 1)]), 1)
  expect_equal(max(o$Time[o$Chain == "Y"]), 4 - 1 - 1)
  expect_warning(e <- ilike::unbiased_estimate("um_cap", "theta", capped = "truncate"), "biased")
  expect_true(attr(e, "truncated"))
  # a cap the pairs never reach changes nothing
  a = um_run(walk, "um_nocap", pairs = 3, burn_in = 1, length = 3, lag = 1, seed = 6)
  b = um_run(walk, "um_cap", pairs = 3, burn_in = 1, length = 3, lag = 1, seed = 6, cap = 100000)
  expect_identical(a$all$Value, b$all$Value)
  expect_identical(a$tau$MeetingTime, b$tau$MeetingTime)
  expect_false(attr(ilike::unbiased_estimate(b$output, "theta"), "truncated"))
  # from the file, and refused below the length or at the lag
  expect_warning(capped_run(c("estimator = unbiased(burn_in = 1, length = 2, lag = 1, cap = 4)", "pairs = 4")), "did not meet by the cap")
  expect_error(um_run(walk, "um_cap", pairs = 2, burn_in = 1, length = 5, cap = 4), "cap is at least length")
  expect_error(um_run(walk, "um_cap", pairs = 2, burn_in = 0, length = 0, lag = 3, cap = 3), "more than lag")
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
um_z_recipe = function(coupling = NULL)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(paste0("data { y = [", paste(um_z_y, collapse = ", "), "] }"), "model {",
               "  for (j in 1:3) z[j] ~ categorical([0.3, 0.5, 0.2])", "  for (j in 1:3) y[j] ~ norm(z[j], 1)", "}",
               "algorithm u {", paste0("  for (j in 1:3) move g = gibbs(z[j]", if (is.null(coupling)) "" else paste0(", coupling = ", coupling),
                                       ")"), "}"), f)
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

# (UM-27.3) moves on elements whose conditionals depend on another variable: (normal) theta[j] ~ N(mu, 1),
# y[j] ~ N(theta[j], 1), mu ~ N(0, 3^2); (gamma) v[j] ~ Gamma(2, rate b), n[j] ~ Poisson(v[j]), b ~ U(0.5, 3);
# mu and b by random walks, the elements by gibbs
um_crn_y = c(0.9, -0.4, 1.6, 0.3, 1.1)
um_crn_n = c(3, 0, 5, 2, 1)
um_crn_recipe = function(kind, coupling = NULL)
{
  option = if (is.null(coupling)) "" else paste0(", coupling = ", coupling)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  if (kind %in% c("normal", "block"))
    lines = c(paste0("data { y = [", paste(um_crn_y, collapse = ", "), "] }"), "model {", "  mu ~ norm(0, 3)",
              "  for (j in 1:5) theta[j] ~ norm(mu, 1)", "  for (j in 1:5) y[j] ~ norm(theta[j], 1)", "}", "algorithm u {",
              "  move m = metropolis(norm_rw(mu, 0.8))",
              if (kind == "block") "  move g = gibbs(theta)" else paste0("  for (j in 1:5) move g = gibbs(theta[j]", option, ")"), "}")
  else
    lines = c(paste0("data { n = [", paste(um_crn_n, collapse = ", "), "] }"), "model {", "  b ~ unif(0.5, 3)",
              "  for (j in 1:5) v[j] ~ gamma(2, b)", "  for (j in 1:5) n[j] ~ pois(v[j])", "}", "algorithm u {",
              "  move m = metropolis(norm_rw(b, 0.5))", paste0("  for (j in 1:5) move g = gibbs(v[j]", option, ")"), "}")
  writeLines(lines, f)
  suppressMessages(ilike::compile(f))
}

test_that("moves on elements couple by common random numbers, and maximally until the first difference", {
  on.exit(unlink("um_crn", recursive = TRUE), add = TRUE)
  for (kind in c("normal", "gamma"))
    for (coupling in c("common", "maximal_then_common"))
    {
      unlink("um_crn", recursive = TRUE)
      tau = ilike::unbiased_MCMC(um_crn_recipe(kind, coupling), results_name = "um_crn", pairs = 6, burn_in = 0, length = 2, lag = 1,
                                 seed = 5, cap = 5000)
      expect_true(all(tau$Met), label = paste(kind, coupling))
      o = ilike::load_unbiased_mcmc_output("um_crn", nonzero = FALSE)
      for (p in 1:6)
        expect_identical(o$Value[(o$Pair == p) & (o$Chain == "X") & (o$Time == tau$MeetingTime[p])],
                         o$Value[(o$Pair == p) & (o$Chain == "Y") & (o$Time == tau$MeetingTime[p] - 1L)], label = paste(kind, coupling, p))
    }
  # gibbs over states by common random numbers
  tau = ilike::unbiased_MCMC(um_z_recipe("common"), pairs = 4, burn_in = 0, length = 1, lag = 1, seed = 3)
  expect_true(all(tau$Met))
  # gibbs on the whole vector theta (its normal conditional as one block): common numbers while the conditionals
  # differ, maximal once mu has met; the chains meet with equal states
  unlink("um_crn", recursive = TRUE)
  tau = ilike::unbiased_MCMC(um_crn_recipe("block"), results_name = "um_crn", pairs = 6, burn_in = 0, length = 2, lag = 1, seed = 5, cap = 5000)
  expect_true(all(tau$Met))
  o = ilike::load_unbiased_mcmc_output("um_crn", nonzero = FALSE)
  for (p in 1:6)
    expect_identical(o$Value[(o$Pair == p) & (o$Chain == "X") & (o$Time == tau$MeetingTime[p])],
                     o$Value[(o$Pair == p) & (o$Chain == "Y") & (o$Time == tau$MeetingTime[p] - 1L)], label = paste("block", p))
  # refused: a coupling moves on elements do not take, and maximal_then_common on a move that is not on elements
  expect_error(ilike::unbiased_MCMC(um_crn_recipe("normal", "gcrn"), pairs = 1, seed = 1), "moves on elements take")
  expect_error(um_run(paste0("move m = metropolis(", um_walk, ", coupling = maximal_then_common)"), "um_crn", pairs = 1, seed = 1),
               "moves on elements")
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
um_ssm = function(move, factor = "ssm(inner, path = x)")
{
  dir = tempfile("um_ssm")
  dir.create(dir)
  file.copy(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(um_ssm_y, collapse = ", "), "] }"),
               "model {", "  a ~ unif(0, 1)", paste0("  factor latent = ", factor), "}", "algorithm u {", paste0("  move m = ", move), "}"), f)
  suppressMessages(ilike::compile(f))
}
um_ssm_start = list(list(a = 0.7, x = matrix(c(2, -2, 2, -2, 2), 5, 1)))

test_that("coupled conditional particle filters meet, with every resampling scheme", {
  on.exit(unlink("um_csmc", recursive = TRUE), add = TRUE)
  # (multinomial: each ancestor coupled maximally; the others: common uniforms and a common order; stratified is the default)
  for (setting in list(c("ancestral", ", resampling_scheme = multinomial"), c("backward", ", resampling_scheme = multinomial"),
                       c("ancestral", ""), c("backward", ", resampling_scheme = systematic"), c("ancestral", ", resampling_scheme = residual")))
  {
    path = paste0(setting[1], setting[2])
    unlink("um_csmc", recursive = TRUE)
    tau = suppressMessages(ilike::unbiased_MCMC(um_ssm(paste0("conditional_smc(x, particles = 10, path = ", path, ")")),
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
})

# conditional_smc on a variable in the model (a conditional SMC sampler with bridges, its kernel the move g):
# theta ~ N(0, 1), u ~ N(theta, 1), y = 1.5 ~ N(u, 1), so E(theta | y) = 0.5 and E(u | y) = 1
um_csmc_variable = function()
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)", "  y ~ norm(u, 1)", "}",
               "algorithm u {", "  move t = metropolis(norm_rw(theta, 1))", "  move g = metropolis(norm_rw(u, 1))",
               "  move c = conditional_smc(u, particles = 3, bridges = 2, kernel = g, resampling_scheme = multinomial)", "}",
               "algorithm stratified {", "  move t = metropolis(norm_rw(theta, 1))", "  move g = metropolis(norm_rw(u, 1))",
               "  move c = conditional_smc(u, particles = 3, bridges = 2, kernel = g)", "}",
               # (waste-free chains: 2 chains of 3 states; multinomial is their default)
               unlist(lapply(c("", ", resampling_scheme = stratified", ", resampling_scheme = systematic"), function(scheme)
                 c(paste0("algorithm wf", sub(", resampling_scheme = ", "_", scheme, fixed = TRUE), " {"),
                   "  move t = metropolis(norm_rw(theta, 1))", "  move g = metropolis(norm_rw(u, 1))",
                   paste0("  move c = conditional_smc(u, particles = 6, bridges = 2, kernel = g, waste_free = 2", scheme, ")"), "}")))), f)
  suppressMessages(ilike::compile(f))
}
# conditional_smc on a kept pseudo-marginal run: the factor pf(inner, …, path = x), a fixed at 0.7
um_csmc_kept = function() um_ssm("conditional_smc(x, path = backward, resampling_scheme = multinomial)",
                                 factor = "pf(inner, particles = 10, path = x)")

test_that("conditional_smc on a model variable and on a kept run couple: the chains meet", {
  on.exit(unlink("um_csmc2", recursive = TRUE), add = TRUE)
  meets = function(tau, variables, label)
  {
    o = ilike::load_unbiased_mcmc_output("um_csmc2", nonzero = FALSE)
    for (p in seq_len(nrow(tau)))
      for (v in variables)
        expect_identical(o$Value[(o$Pair == p) & (o$Chain == "X") & (o$ParameterName == v) & (o$Time == tau$MeetingTime[p])],
                         o$Value[(o$Pair == p) & (o$Chain == "Y") & (o$ParameterName == v) & (o$Time == tau$MeetingTime[p] - 1L)],
                         label = paste(label, p, v))
  }
  unlink("um_csmc2", recursive = TRUE)
  tau = ilike::unbiased_MCMC(um_csmc_variable(), algorithm = "u", results_name = "um_csmc2", pairs = 3, burn_in = 0, length = 1, seed = 12)
  meets(tau, c("theta", "u"), "variable")
  unlink("um_csmc2", recursive = TRUE)
  tau = suppressMessages(ilike::unbiased_MCMC(um_csmc_kept(), results_name = "um_csmc2", pairs = 3, burn_in = 0, length = 1, seed = 13,
                                              initial_values = um_ssm_start))
  meets(tau, "x", "kept")
  # (with the stratified default)
  unlink("um_csmc2", recursive = TRUE)
  tau = ilike::unbiased_MCMC(um_csmc_variable(), algorithm = "stratified", results_name = "um_csmc2", pairs = 3, burn_in = 0, length = 1,
                             seed = 12)
  meets(tau, c("theta", "u"), "variable, stratified")
  unlink("um_csmc2", recursive = TRUE)
  tau = suppressMessages(ilike::unbiased_MCMC(um_ssm("conditional_smc(x, path = backward)", factor = "pf(inner, particles = 10, path = x)"),
                                              results_name = "um_csmc2", pairs = 3, burn_in = 0, length = 1, seed = 13,
                                              initial_values = um_ssm_start))
  meets(tau, "x", "kept, stratified")
  # (waste-free chains: multinomial, coupled maximally; stratified and systematic, common uniforms and a common order)
  for (algorithm in c("wf", "wf_stratified", "wf_systematic"))
  {
    unlink("um_csmc2", recursive = TRUE)
    tau = ilike::unbiased_MCMC(um_csmc_variable(), algorithm = algorithm, results_name = "um_csmc2", pairs = 3, burn_in = 0, length = 1,
                               cap = 500, seed = 12)
    expect_true(all(tau$Met), label = algorithm)
    meets(tau, c("theta", "u"), algorithm)
  }
})

# conditional_smc on a kept SMC sampler's run: integrate u with smc(…, keep = true) (theta ~ N(0, 1), u ~ N(theta, 1),
# y = 1.5 ~ N(u, 1), so E(theta | y) = 0.5 and E(u | y) = 1)
um_csmc_sampler = function(scheme = ", resampling_scheme = multinomial")
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)",
               "  integrate u with smc(particles = 5, move = metropolis(norm_rw(u, 1)), sequence = annealing(power, [0, 0.25, 0.5, 1]), termination = iterations(1), keep = true)",
               "  u ~ norm(theta, 1)", "  y ~ norm(u, 1)", "}",
               "algorithm u {", "  move t = metropolis(norm_rw(theta, 1))", paste0("  move c = conditional_smc(u", scheme, ")"), "}"), f)
  suppressMessages(ilike::compile(f))
}
um_csmc_sampler_start = list(list(theta = 0.5, u = matrix(0, 1, 1)))

test_that("conditional_smc on a kept SMC sampler's run couples: the chains meet", {
  on.exit(unlink("um_csmc3", recursive = TRUE), add = TRUE)
  unlink("um_csmc3", recursive = TRUE)
  # (a cap: chains not given common random numbers would never meet; multinomial, then the stratified default)
  for (scheme in c(", resampling_scheme = multinomial", ""))
  {
    unlink("um_csmc3", recursive = TRUE)
    tau = suppressMessages(ilike::unbiased_MCMC(um_csmc_sampler(scheme), results_name = "um_csmc3", pairs = 3, burn_in = 0, length = 1,
                                                cap = 500, seed = 16, initial_values = um_csmc_sampler_start))
    expect_true(all(tau$Met), label = scheme)
    o = ilike::load_unbiased_mcmc_output("um_csmc3", nonzero = FALSE)
    for (p in 1:3)
      for (v in c("theta", "u"))
        expect_identical(o$Value[(o$Pair == p) & (o$Chain == "X") & (o$ParameterName == v) & (o$Time == tau$MeetingTime[p])],
                         o$Value[(o$Pair == p) & (o$Chain == "Y") & (o$ParameterName == v) & (o$Time == tau$MeetingTime[p] - 1L)],
                         label = paste(scheme, p, v))
  }
})

# moves on a transformed scale: tau ~ Gamma(2, 1), y[i] ~ N(0, 1/sqrt(tau)), so tau | y ~ Gamma(2 + 5/2, 1 + sum(y^2)/2)
um_tau_y = c(0.5, -1.2, 0.8, 2.0, -0.3)
um_tau_mean = (2 + 5/2)/(1 + sum(um_tau_y^2)/2)
um_transformed = function()
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(paste0("data { y = [", paste(um_tau_y, collapse = ", "), "] }"), "model {", "  tau ~ gamma(2, 1)",
               "  for (i in 1:5) y[i] ~ norm(0, 1/sqrt(tau))", "}",
               "algorithm reflection {", "  move m = metropolis(norm_rw(tau, 0.5), transform = log(tau))", "}",
               "algorithm maximal {", "  move m = metropolis(norm_rw(tau, 0.5), transform = log(tau), coupling = maximal)", "}",
               "algorithm uniform {", "  move m = metropolis(unif_rw(tau, 0.5), transform = log(tau))", "}"), f)
  suppressMessages(ilike::compile(f))
}

test_that("moves on a transformed scale couple there: the chains meet", {
  on.exit(unlink("um_transform", recursive = TRUE), add = TRUE)
  recipe = um_transformed()
  for (a in c("reflection", "maximal", "uniform"))
  {
    unlink("um_transform", recursive = TRUE)
    tau = ilike::unbiased_MCMC(recipe, algorithm = a, results_name = "um_transform", pairs = 3, burn_in = 0, length = 1, cap = 1000, seed = 18)
    expect_true(all(tau$Met), label = a)
    o = ilike::load_unbiased_mcmc_output("um_transform", nonzero = FALSE)
    for (p in 1:3)
      expect_identical(o$Value[(o$Pair == p) & (o$Chain == "X") & (o$Time == tau$MeetingTime[p])],
                       o$Value[(o$Pair == p) & (o$Chain == "Y") & (o$Time == tau$MeetingTime[p] - 1L)], label = paste(a, p))
  }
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
  # standard errors: the pairs' standard deviation over sqrt(5)
  J = lapply(b$k, function(k) pmax(0, ceiling((tau - L - k)/L)))
  expect_equal(b$TVStandardError, sapply(J, function(j) sd(j)/sqrt(5)))
  per_pair = function(d) sapply(b$k, function(k) sapply(1:5, function(p) {
    t = k + L*(1:100)
    t = t[t < tau[p]]
    sum(vapply(t, function(tt) d(value(p, "X", tt), value(p, "Y", tt - L)), numeric(1)))
  }))
  euclidean = function(x, y) sqrt(sum((x - y)^2))
  expect_equal(b$W1StandardError, apply(per_pair(euclidean), 2, sd)/sqrt(5))
  # Craiu and Meng's bound: their Algorithm 2, each pair's median from the other pairs
  cm = sapply(J, function(j) {
    m = sapply(1:5, function(q) floor(median(j[-q])))
    mean(abs(j - m)) + mean(j > 0) - max(mean(j > m), mean(j < m))
  })
  expect_equal(b$TVCraiuMeng, cm)
  expect_equal(only$TVCraiuMeng, cm)
  # the distance of the Wasserstein bound: l1, or a function of two states
  expect_equal(ilike::coupling_bounds("um_bounds", metric = "l1")$W1, colMeans(per_pair(function(x, y) sum(abs(x - y)))))
  expect_equal(ilike::coupling_bounds("um_bounds", metric = euclidean)$W1, b$W1)
  expect_error(ilike::coupling_bounds("um_bounds", metric = "l2"), "metric")
  expect_error(ilike::coupling_bounds("um_bounds", metric = function(x, y) -1), "0 or more")
})

test_that("the X chains and the Y chains start from the same values, in any order, or the run is refused", {
  walk = paste0("move m = metropolis(", um_walk, ")")
  a = list(theta = c(1, 1, 1))
  b = list(theta = c(-1, -1, -1))
  run = function(starts) ilike::unbiased_MCMC(um_recipe(walk), pairs = 2, burn_in = 0, length = 0, seed = 1, initial_values = starts)
  expect_error(run(list(a, b, a, b)), "same values")
  expect_identical(nrow(run(list(a, b, b, a))), 2L)
  expect_identical(nrow(run(list(a, a, b, b))), 2L)
})

test_that("unbiased_estimate gives the median of means, and unbiased estimates of functions of expectations", {
  on.exit(unlink("um_estimates", recursive = TRUE), add = TRUE)
  r = um_run(paste0("move m = metropolis(", um_walk, ")"), "um_estimates", pairs = 40, burn_in = 2, length = 6, lag = 1, seed = 4)
  H1 = attr(ilike::unbiased_estimate(r$output, "theta", 1), "per_pair")
  H3 = attr(ilike::unbiased_estimate(r$output, "theta", 3), "per_pair")
  # median of means at level 0.5: ceiling(8 log 2) = 6 blocks of 6 pairs, the last 4 pairs left out
  mom = ilike::unbiased_estimate(r$output, "theta", 1, method = "median_of_means", level = 0.5)
  expect_identical(c(mom$Blocks, mom$Used), c(6L, 36L))
  expect_equal(mom$Estimate, median(colMeans(matrix(H1[1:36], nrow = 6))))
  expect_equal(mom$Upper - mom$Estimate, sd(H1[1:36])*sqrt(32*log(2)/36))
  expect_error(ilike::unbiased_estimate(r$output, "theta", 1, method = "median_of_means", level = 0.9999), "at least 74 pairs")
  expect_error(ilike::unbiased_estimate(r$output, "theta", 1, method = "median"), "method")
  # g of expectations, by hand: the groups' sizes from the seed, then W = Delta_N/p_N + g(H_1) for each group
  p = 1 - 2^-1.5
  g = function(m) m[1]/m[2]
  e = ilike::unbiased_estimate(r$output, h = function(s) c(s$theta[1], s$theta[3]), g = g, groups = 3, seed = 2)
  set.seed(2)
  N = rgeom(3, p) + 1
  start = c(0, cumsum(2^N))
  W = sapply(1:3, function(i) {
    rows = start[i] + seq_len(2^N[i])
    G = cbind(H1, H3)[rows, , drop = FALSE]
    odd = G[seq(1, 2^N[i], 2), , drop = FALSE]
    even = G[seq(2, 2^N[i], 2), , drop = FALSE]
    (g(colMeans(G)) - (g(colMeans(odd)) + g(colMeans(even)))/2)/(p*(1 - p)^(N[i] - 1)) + g(G[1, ])
  })
  expect_equal(attr(e, "per_group"), unname(W))
  expect_equal(e$Estimate, mean(W))
  expect_identical(c(e$Groups, e$Used), c(3L, as.integer(sum(2^N))))
  # a linear g: each group's estimate is its first pair's H
  lin = ilike::unbiased_estimate(r$output, "theta", 1, g = function(m) 2*m, groups = 3, seed = 2)
  expect_equal(attr(lin, "per_group"), 2*H1[start[1:3] + 1])
  # R's own random numbers are not changed
  set.seed(9); u = runif(1); set.seed(9)
  ilike::unbiased_estimate(r$output, "theta", 1, g = function(m) m^2, groups = 3, seed = 2)
  expect_identical(runif(1), u)
  expect_error(ilike::unbiased_estimate(r$output, "theta", 1, g = function(m) m^2, groups = 1000), "Run at least")
  expect_error(ilike::unbiased_estimate(r$output, "theta", 1, g = function(m) m^2, p = 0.4), "between 1/2 and 1")
  expect_error(ilike::unbiased_estimate(r$output, h = function(s) c(s$theta[1], s$theta[3]), g = function(m) m), "one number")
})

test_that("gcrn and gcrefl couple a random walk along the target's gradient, and switch to reflection-maximal to meet", {
  on.exit(unlink(c("um_gcrn", "um_gcrn_ref"), recursive = TRUE), add = TRUE)
  move = function(coupling) paste0("move m = metropolis(", um_walk, ", coupling = ", coupling, ")")
  # chains started apart (the X and the Y chains from the same values, in another order)
  a = list(theta = c(3, 3, 3))
  b = list(theta = c(-3, -3, -3))
  apart = rep(list(a, b, b, a), 3)
  # within a switch distance that is never exceeded, the reflection-maximal coupling with the same random numbers
  ref = um_run(move("reflection"), "um_gcrn_ref", pairs = 6, burn_in = 1, length = 4, lag = 1, seed = 21, initial_values = apart)
  far = um_run(move("gcrn(switch = 1e9)"), "um_gcrn", pairs = 6, burn_in = 1, length = 4, lag = 1, seed = 21, initial_values = apart)
  expect_identical(far$all$Value, ref$all$Value)
  expect_identical(far$tau$MeetingTime, ref$tau$MeetingTime)
  # gcrn and gcrefl: far apart they couple along the gradients, then meet
  for (coupling in c("gcrn", "gcrefl", "gcrn(switch = 0.5)", "gcrefl(0.5)"))
  {
    r = um_run(move(coupling), "um_gcrn", pairs = 6, burn_in = 1, length = 4, lag = 1, seed = 22, initial_values = apart)
    expect_true(all(r$tau$Met), label = coupling)
    expect_false(identical(r$all$Value, ref$all$Value), label = coupling)
  }
  # refused: other proposals, a ratio-estimating move, a distance that is not positive
  expect_error(ilike::unbiased_MCMC(um_recipe("move m = metropolis_hastings(langevin(theta, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.3), coupling = gcrn)"),
                                    pairs = 1, seed = 1), "Gaussian random walk")
  expect_error(um_recipe(move("gcrn(switch = 0)")), "gcrn")
  expect_error(um_recipe(move("gcrefl(eta = 1)")), "gcrefl")
})

# (UM-27.6) particle independent MH on the path x of the linear-Gaussian model of lang_algorithmic_inner.ilike
# (x_1 ~ N(0, 1), x_t = a x_(t-1) + N(0, 0.5), y_t ~ N(x_t, 1)), with a held at 0.7 (no move changes it, every
# chain started there), and the exact smoother of x
um_pimh_y = c(0.5, 1.0, 0.2, -0.3, 0.8)
um_pimh_start = list(list(a = 0.7, x = matrix(0, 5, 1)))
um_pimh_model = function(moves, factor = "  factor latent = pf(inner, particles = 20, path = x)")
{
  dir = tempfile("pimh")
  dir.create(dir)
  file.copy(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner', paste0("data { y = [", paste(um_pimh_y, collapse = ", "), "] }"),
               "model {", "  a ~ unif(0, 1)", factor, "}", "algorithm u {", paste0("  move m", seq_along(moves), " = ", moves), "}"), f)
  f
}
um_pimh_smoother = function(a = 0.7, y = um_pimh_y, Q = 0.5, R = 1)
{
  T = length(y); m = P = mp = Pp = numeric(T)
  for (t in 1:T) {
    if (t == 1) { mp[t] = 0; Pp[t] = 1 } else { mp[t] = a*m[t - 1]; Pp[t] = a^2*P[t - 1] + Q }
    K = Pp[t]/(Pp[t] + R); m[t] = mp[t] + K*(y[t] - mp[t]); P[t] = (1 - K)*Pp[t]
  }
  ms = m; Ps = P
  for (t in (T - 1):1) { J = P[t]*a/Pp[t + 1]; ms[t] = m[t] + J*(ms[t + 1] - mp[t + 1]); Ps[t] = P[t] + J^2*(Ps[t + 1] - Pp[t + 1]) }
  list(mean = ms, var = Ps)
}

test_that("pimh couples: the chains share each new run and its accept uniform, and meet; sample_path couples by common numbers", {
  on.exit(unlink("um_pimh", recursive = TRUE), add = TRUE)
  r = suppressMessages(ilike::compile(um_pimh_model("pimh(x)")))
  unlink("um_pimh", recursive = TRUE)
  tau = suppressMessages(ilike::unbiased_MCMC(r, results_name = "um_pimh", pairs = 20, burn_in = 1, length = 4, lag = 1, seed = 3,
                                              initial_values = um_pimh_start))
  expect_true(all(tau$Met))
  o = ilike::load_unbiased_mcmc_output("um_pimh", nonzero = FALSE)
  for (p in 1:5)
    expect_identical(o$Value[(o$Pair == p) & (o$Chain == "X") & (o$Time == tau$MeetingTime[p]) & (o$ParameterName == "x")],
                     o$Value[(o$Pair == p) & (o$Chain == "Y") & (o$Time == tau$MeetingTime[p] - 1L) & (o$ParameterName == "x")])
  # a pseudo-marginal sweep: a by a random walk (its estimates from common random numbers), then x drawn from the run
  r2 = suppressMessages(ilike::compile(um_pimh_model(c("metropolis(unif_rw(a, 0.3))", "sample_path(x, path = backward)"))))
  tau2 = suppressMessages(ilike::unbiased_MCMC(r2, pairs = 10, burn_in = 0, length = 0, lag = 1, seed = 4, cap = 5000,
                                               initial_values = list(list(a = 0.3, x = matrix(0, 5, 1)), list(a = 0.8, x = matrix(0, 5, 1)),
                                                                     list(a = 0.8, x = matrix(0, 5, 1)), list(a = 0.3, x = matrix(0, 5, 1)))[rep(1:4, 5)]))
  expect_true(all(tau2$Met))
  # the Rao-Blackwellised estimate needs the runs, a folder, one element
  expect_error(ilike::unbiased_estimate("um_pimh", "x", 5, rao_blackwell = TRUE), "write_factor_output = TRUE")
  # with the runs written: chains that keep their starting path for some steps (lag 3), and each state's run found
  unlink("um_pimh", recursive = TRUE)
  suppressMessages(ilike::unbiased_MCMC(r, results_name = "um_pimh", pairs = 20, burn_in = 3, length = 10, lag = 3, seed = 1,
                                        write_factor_output = TRUE, initial_values = um_pimh_start))
  rb = ilike::unbiased_estimate("um_pimh", "x", 5, rao_blackwell = TRUE)
  expect_true(is.finite(rb$Estimate))
  expect_identical(length(attr(rb, "per_pair")), 20L)
  expect_error(ilike::unbiased_estimate(o, "x", 5, rao_blackwell = TRUE), "give the folder")
  expect_error(ilike::unbiased_estimate("um_pimh", h = function(s) s$x[1], rao_blackwell = TRUE), "give parameter")
  # refused: a path not kept by a particle filter, a path another factor reads
  expect_error(suppressMessages(ilike::compile(um_pimh_model("pimh(x)", "  factor latent = ssm(inner, path = x)"))), "pimh")
  expect_error(suppressMessages(ilike::compile(um_pimh_model("pimh(z)"))), "no factor keeps a run")
  expect_error(suppressMessages(ilike::compile(um_pimh_model("pimh(x)", c("  factor latent = pf(inner, particles = 20, path = x)",
                                                                          "  x[1] ~ norm(0, 1)")))), "reads")
})

test_that("bps and boomerang couple at their refreshments (state matching), and meet with equal velocities", {
  on.exit(unlink("um_pdmp", recursive = TRUE), add = TRUE)
  for (move in c("move m = bps(theta, time = 3, refresh = 1)", "move m = boomerang(theta, time = 3, refresh = 1)"))
  {
    r = um_run(move, "um_pdmp", pairs = 8, burn_in = 0, length = 2, lag = 1, seed = 6, cap = 2000)
    expect_true(all(r$tau$Met), label = move)
    for (p in 1:8)
      expect_identical(r$all$Value[(r$all$Pair == p) & (r$all$Chain == "X") & (r$all$Time == r$tau$MeetingTime[p])],
                       r$all$Value[(r$all$Pair == p) & (r$all$Chain == "Y") & (r$all$Time == r$tau$MeetingTime[p] - 1L)], label = paste(move, p))
  }
  # refused: no known coupling, or no refreshment to meet at
  expect_error(um_run("move m = zig_zag(theta, time = 1)", "um_pdmp", pairs = 1, seed = 1), "zig_zag cannot be coupled")
  expect_error(um_run("move m = bps(theta, time = 1, refresh = 0)", "um_pdmp", pairs = 1, seed = 1), "refresh = r > 0")
})

test_that("accept = maximal couples the accept decisions so that the whole step's coupling is maximal", {
  on.exit(unlink("um_amax", recursive = TRUE), add = TRUE)
  for (coupling in c("reflection(accept = maximal)", "maximal(accept = maximal)"))
  {
    r = um_run(paste0("move m = metropolis(", um_walk, ", coupling = ", coupling, ")"), "um_amax", pairs = 6, burn_in = 1, length = 4,
               lag = 1, seed = 8)
    expect_true(all(r$tau$Met), label = coupling)
    for (p in 1:6)
      expect_identical(r$all$Value[(r$all$Pair == p) & (r$all$Chain == "X") & (r$all$Time == r$tau$MeetingTime[p])],
                       r$all$Value[(r$all$Pair == p) & (r$all$Chain == "Y") & (r$all$Time == r$tau$MeetingTime[p] - 1L)], label = paste(coupling, p))
  }
  # refused: another accept rule, a coupling that is not maximal, hmc
  expect_error(um_run(paste0("move m = metropolis(", um_walk, ", accept = barker, coupling = reflection(accept = maximal))"), "um_amax",
                      pairs = 1, seed = 1), "Metropolis accept rule")
  expect_error(um_run(paste0("move m = metropolis(", um_walk, ", coupling = maximal(eta = 0.5, accept = maximal))"), "um_amax",
                      pairs = 1, seed = 1), "eta = 1")
  expect_error(um_recipe(paste0("move m = metropolis(", um_walk, ", coupling = reflection(accept = common))")), "accept = maximal")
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

# conditional importance sampling on a latent u (the example lang_unbiased_latent.ilike, algorithms block and
# element): theta ~ N(0, 9), u[t] ~ N(theta, 1), y[t] ~ N(u[t], 1), t = 1, 2, 3
um_cis_y = c(1.1, 2.3, 0.4)
um_cis_recipe = NULL
um_cis = function()
{
  if (is.null(um_cis_recipe))
    um_cis_recipe <<- suppressMessages(ilike::compile(system.file("extdata", "lang_unbiased_latent.ilike", package = "ilike")))
  um_cis_recipe
}

test_that("conditional_is couples: common candidates and coupled choices make the chains meet", {
  on.exit(unlink("um_cis", recursive = TRUE), add = TRUE)
  for (by in c("block", "element"))
  {
    unlink("um_cis", recursive = TRUE)
    tau = ilike::unbiased_MCMC(um_cis(), algorithm = by, results_name = "um_cis", pairs = 3, burn_in = 0, length = 2, lag = 1, seed = 8)
    o = ilike::load_unbiased_mcmc_output("um_cis", nonzero = FALSE)
    for (p in 1:3)
      for (v in c("theta", "u"))
        expect_identical(o$Value[(o$Pair == p) & (o$Chain == "X") & (o$ParameterName == v) & (o$Time == tau$MeetingTime[p])],
                         o$Value[(o$Pair == p) & (o$Chain == "Y") & (o$ParameterName == v) & (o$Time == tau$MeetingTime[p] - 1L)],
                         label = paste(by, p, v))
  }
})

# conditional_is with an estimated factor reading u: theta ~ N(0, 1), u ~ N(theta, 1), and y = 0.9 ~ abc_uniform(z, 0.5)
# with z ~ N(u, 1) integrated out by importance sampling (each candidate of u gets its own estimate)
um_cis_estimated = function()
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = 0.9 }", "model {", "  theta ~ norm(0, 1)", "  u ~ norm(theta, 1)", "  integrate z with is(points = 3)",
               "  z ~ norm(u, 1)", "  y ~ abc_uniform(z, 0.5)", "}",
               "algorithm u {", "  move c = conditional_is(u, points = 5)", "  move m = metropolis(norm_rw(theta, 1))", "}"), f)
  suppressMessages(ilike::compile(f))
}

test_that("conditional_is with an estimated factor couples: each candidate's estimate from common random numbers", {
  on.exit(unlink("um_cis_est", recursive = TRUE), add = TRUE)
  unlink("um_cis_est", recursive = TRUE)
  tau = ilike::unbiased_MCMC(um_cis_estimated(), results_name = "um_cis_est", pairs = 3, burn_in = 0, length = 2, lag = 1, seed = 10)
  o = ilike::load_unbiased_mcmc_output("um_cis_est", nonzero = FALSE)
  for (p in 1:3)
    for (v in c("theta", "u"))
      expect_identical(o$Value[(o$Pair == p) & (o$Chain == "X") & (o$ParameterName == v) & (o$Time == tau$MeetingTime[p])],
                       o$Value[(o$Pair == p) & (o$Chain == "Y") & (o$ParameterName == v) & (o$Time == tau$MeetingTime[p] - 1L)],
                       label = paste(p, v))
})

# multinomial hmc (Xu et al. 2021): a common momentum and split of the steps, and the chosen point of the trajectory
# coupled maximally; with the small random walk the chains meet
test_that("multinomial hmc couples: its chosen points coupled maximally, and with a small random walk the chains meet", {
  on.exit(unlink("um_mhmc", recursive = TRUE), add = TRUE)
  moves = c("move h = metropolis_hastings(hmc(theta, step = 0.3, steps = 5, sampling = multinomial))", um_small_walk,
            "weights = [0.9, 0.1]")
  r = um_run(moves, "um_mhmc", pairs = 3, burn_in = 0, length = 1, cap = 2000, seed = 41)
  expect_true(all(r$tau$Met))
  for (p in 1:3)
  {
    a = r$all[(r$all$Pair == p) & (r$all$ParameterName == "theta"), ]
    tau = r$tau$MeetingTime[p]
    expect_identical(a$Value[(a$Chain == "X") & (a$Time == tau)], a$Value[(a$Chain == "Y") & (a$Time == tau - 1L)])
  }
})

# coupling = w2 (Xu et al. 2021, section 3.2): multinomial hmc's points coupled by optimal transport
test_that("the transport plan is optimal with the right marginals, and coupling = w2 makes multinomial hmc's chains meet", {
  on.exit(unlink("um_w2", recursive = TRUE), add = TRUE)
  set.seed(1)
  # in one dimension with cost |x - y|^2 the sorted (monotone) plan is optimal
  monotone = function(mu, nu)
  {
    P = matrix(0, length(mu), length(nu)); i = 1; j = 1; a = mu; b = nu
    while ((i <= length(mu)) && (j <= length(nu)))
    {
      t = min(a[i], b[j]); P[i, j] = P[i, j] + t; a[i] = a[i] - t; b[j] = b[j] - t
      if (a[i] <= 1e-15) i = i + 1
      if (b[j] <= 1e-15) j = j + 1
    }
    P
  }
  for (k in 1:20)
  {
    n = sample(2:12, 1); m = sample(2:12, 1)
    x = sort(rnorm(n)); y = sort(rnorm(m))
    mu = rexp(n); mu = mu/sum(mu); nu = rexp(m); nu = nu/sum(nu)
    if (k %% 4 == 0) { mu[2] = 0; mu = mu/sum(mu) }
    D = outer(x, y, function(a, b) (a - b)^2)
    P = ilike:::ilike_transport_plan(mu, nu, D)
    expect_true(all(P >= 0))
    expect_equal(rowSums(P), mu, tolerance = 1e-10)
    expect_equal(colSums(P), nu, tolerance = 1e-10)
    expect_equal(sum(P*D), sum(monotone(mu, nu)*D), tolerance = 1e-10)
  }
  # the chains meet with the small random walk; X at tau is Y at tau - 1
  moves = c("move h = metropolis_hastings(hmc(theta, step = 0.3, steps = 5, sampling = multinomial), coupling = w2)", um_small_walk,
            "weights = [0.9, 0.1]")
  r = um_run(moves, "um_w2", pairs = 3, burn_in = 0, length = 1, cap = 2000, seed = 43)
  expect_true(all(r$tau$Met))
  for (p in 1:3)
  {
    a = r$all[(r$all$Pair == p) & (r$all$ParameterName == "theta"), ]
    tau = r$tau$MeetingTime[p]
    expect_identical(a$Value[(a$Chain == "X") & (a$Time == tau)], a$Value[(a$Chain == "Y") & (a$Time == tau - 1L)])
  }
  # refused: w2 on a proposal with no choice among points
  expect_error(um_run(c(paste0("move m = metropolis(", um_walk, ", coupling = w2)")), "um_w2", pairs = 2, burn_in = 0, length = 1,
                      seed = 43), "w2")
})

# a budget (Glynn & Heidelberger): workers run pairs one after another; a worker keeps the pairs that end within
# the budget, and always its first; the estimate is the average of the workers' averages
test_that("a run with a budget keeps each worker's pairs that end in time, and averages per worker", {
  on.exit(unlink(c("um_budget", "um_budget2"), recursive = TRUE), add = TRUE)
  walk = paste0("move m = metropolis(", um_walk, ")")
  unlink(c("um_budget", "um_budget2"), recursive = TRUE)
  b = ilike::unbiased_MCMC(um_recipe(walk), results_name = "um_budget", workers = 5, budget = 40, burn_in = 2, length = 6, seed = 3)
  expect_identical(sort(unique(b$Worker)), 1:5)
  for (w in 1:5)
  {
    a = b[b$Worker == w, ]
    expect_identical(a$Round, seq_len(nrow(a)))
    # the first pair always kept; the kept pairs come first; after the first, the kept ones end within the budget
    expect_true(a$Kept[1])
    expect_identical(a$Kept, seq_len(nrow(a)) <= sum(a$Kept))
    if (sum(a$Kept) > 1)
      expect_lte(sum(a$Cost[a$Kept]), 40)
    # a worker stops after a pair left out, or when it cannot afford another
    if (!all(a$Kept))
      expect_identical(sum(!a$Kept), 1L)
    if (any(!a$Kept))
      expect_gt(sum(a$Cost[a$Kept]) + a$Cost[!a$Kept], 40, label = paste("worker", w))
  }
  # the same seed, the same run
  b2 = ilike::unbiased_MCMC(um_recipe(walk), results_name = "um_budget2", workers = 5, budget = 40, burn_in = 2, length = 6, seed = 3)
  expect_identical(b2, b)
  o = ilike::load_unbiased_mcmc_output("um_budget")
  expect_identical(attr(o, "meeting_times"), b$MeetingTime[b$Kept])
  expect_identical(attr(o, "worker"), b$Worker[b$Kept])
  e = ilike::unbiased_estimate(o, "theta", 1)
  H = attr(e, "per_pair")
  expect_equal(e$Estimate, mean(tapply(H, b$Worker[b$Kept], mean)))
  expect_equal(e$Workers, 5)
  expect_equal(e$Pairs, sum(b$Kept))
  expect_identical(ilike::meeting_times("um_budget")$Kept, b$Kept)
  # a later round is loaded by opening its output alone: the same as loading it in full
  if (max(b$Round) > 1)
  {
    full = ilike::load_mcmc_output("um_budget/round_2")
    attributes(full)[c("burn_in", "thin")] = NULL
    expect_equal(ilike:::load_smc_output(results_directory = "um_budget/round_2", ggmcmc = FALSE, ggsmc = FALSE, as.mcmc = TRUE), full)
  }
  # the standard error for few workers with large budgets, by hand
  C = b$Cost[b$Kept]
  w = b$Worker[b$Kept]
  expect_equal(e$StandardErrorLargeBudget,
               sqrt(mean(tapply(C, w, mean))*(mean(tapply(H^2, w, mean)) - e$Estimate^2)/(5*40)))
  # the bounds from each worker's first pair (a worker's later pairs are kept only when they end in time)
  first = b$MeetingTime[b$Round == 1]
  cb = ilike::coupling_bounds("um_budget")
  expect_equal(cb$TV, sapply(cb$k, function(kk) mean(pmax(0, ceiling((first - 1 - kk)/1)))))
  expect_true("W1" %in% names(cb))
  expect_equal(ilike::coupling_bounds(b)$TV, cb$TV)
  expect_equal(ilike::coupling_bounds(ilike::load_unbiased_mcmc_output("um_budget", nonzero = FALSE))$W1, cb$W1)
  # the median of means and g over the workers' averages
  expect_error(ilike::unbiased_estimate(o, "theta", 1, method = "median_of_means", level = 0.5), "at least 6 workers")
  # refused: a budget without workers, with pairs or with a cap
  expect_error(ilike::unbiased_MCMC(um_recipe(walk), budget = 40, seed = 3), "workers")
  expect_error(ilike::unbiased_MCMC(um_recipe(walk), workers = 2, budget = 40, pairs = 3, seed = 3), "pairs")
  expect_error(ilike::unbiased_MCMC(um_recipe(walk), workers = 2, budget = 40, cap = 50, seed = 3), "cap")
  # a budget in the call overrides pairs from the file; both in the file are refused
  expect_identical(nrow(ilike::unbiased_MCMC(um_recipe(walk, "pairs = 3"), workers = 2, budget = 1, seed = 3)), 2L)
  expect_error(ilike::unbiased_MCMC(um_recipe(walk, c("pairs = 3", "workers = 2", "budget = 40")), seed = 3), "pairs")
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
    # functions of several elements (the posterior's elements are independent): a product and a probability
    e3 = ilike::unbiased_estimate(r$output, h = function(s) s$theta[1]*s$theta[2])
    expect_lt(abs(e3$Estimate - um_mean[1]*um_mean[2]), 4*e3$StandardError)
    e4 = ilike::unbiased_estimate(r$output, h = function(s) all(s$theta[c(1, 3)] > 0))
    expect_lt(abs(e4$Estimate - stats::pnorm(um_mean[1]/sqrt(0.2))*stats::pnorm(um_mean[3]/sqrt(0.2))), 4*e4$StandardError)
    # a ratio of expectations (Wang and Wang's g), and the median of means
    e5 = ilike::unbiased_estimate(r$output, h = function(s) c(s$theta[1], s$theta[3]), g = function(m) m[1]/m[2], groups = 40)
    expect_lt(abs(e5$Estimate - um_mean[1]/um_mean[3]), 4*e5$StandardError)
    e6 = ilike::unbiased_estimate(r$output, "theta", 1, method = "median_of_means")
    expect_lt(abs(e6$Estimate - um_mean[1]), e6$Upper - e6$Estimate)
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
  # coupled conditional particle filters (index-coupled resampling; with backward sampling, coupled backward draws;
  # the other schemes with common uniforms and a common order), against the Kalman smoother's means, from every chain
  # started at a path far from them
  for (path in c("ancestral, resampling_scheme = multinomial", "backward, resampling_scheme = multinomial", "ancestral",
                 "backward, resampling_scheme = systematic", "ancestral, resampling_scheme = residual"))
  {
    unlink("um_exact", recursive = TRUE)
    suppressMessages(ilike::unbiased_MCMC(um_ssm(paste0("conditional_smc(x, particles = 10, path = ", path, ")")),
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

test_that("conditional_is in unbiased MCMC is unbiased for the posterior of theta and u", {
  skip_on_cran()
  on.exit(unlink("um_cis_long", recursive = TRUE), add = TRUE)
  # y[t] | theta ~ N(theta, 2): theta | y normal; E(u[1] | y) = (E(theta | y) + y[1])/2
  precision = 1/9 + 3/2
  m = (sum(um_cis_y)/2)/precision
  for (by in c("block", "element"))
  {
    unlink("um_cis_long", recursive = TRUE)
    ilike::unbiased_MCMC(um_cis(), algorithm = by, results_name = "um_cis_long", pairs = 3000, seed = 9)
    o = ilike::load_unbiased_mcmc_output("um_cis_long")
    e = ilike::unbiased_estimate(o, "theta")
    expect_lt(abs(e$Estimate - m), 4*e$StandardError)
    e = ilike::unbiased_estimate(o, "u", 1)
    expect_lt(abs(e$Estimate - (m + um_cis_y[1])/2), 4*e$StandardError)
  }
})

test_that("conditional_is with an estimated factor in unbiased MCMC is unbiased for the posterior of u", {
  skip_on_cran()
  on.exit(unlink("um_cis_est_long", recursive = TRUE), add = TRUE)
  # u | y has density proportional to N(u; 0, 2) P(|z - 0.9| < 0.5 | u), z ~ N(u, 1)
  g = seq(-8, 8, length.out = 4001)
  w = dnorm(g, 0, sqrt(2))*(pnorm(0.9 + 0.5 - g) - pnorm(0.9 - 0.5 - g))
  w = w/sum(w)
  unlink("um_cis_est_long", recursive = TRUE)
  ilike::unbiased_MCMC(um_cis_estimated(), results_name = "um_cis_est_long", pairs = 3000, burn_in = 0, length = 0, lag = 1, seed = 11)
  o = ilike::load_unbiased_mcmc_output("um_cis_est_long")
  e = ilike::unbiased_estimate(o, "u")
  expect_lt(abs(e$Estimate - sum(w*g)), 4*e$StandardError)
  e = ilike::unbiased_estimate(o, "theta")
  expect_lt(abs(e$Estimate - sum(w*g)/2), 4*e$StandardError)
})

test_that("conditional_smc on a model variable and on a kept run in unbiased MCMC are unbiased", {
  skip_on_cran()
  on.exit(unlink("um_csmc2_long", recursive = TRUE), add = TRUE)
  # (multinomial, then the stratified default: three particles, where a wrong order of the particles would show)
  for (algorithm in c("u", "stratified", "wf_stratified"))
  {
    unlink("um_csmc2_long", recursive = TRUE)
    ilike::unbiased_MCMC(um_csmc_variable(), algorithm = algorithm, results_name = "um_csmc2_long", pairs = 2000, burn_in = 0, length = 0, lag = 1,
                         seed = 14)
    o = ilike::load_unbiased_mcmc_output("um_csmc2_long")
    e = ilike::unbiased_estimate(o, "theta")
    expect_lt(abs(e$Estimate - 0.5), 4*e$StandardError, label = algorithm)
    e = ilike::unbiased_estimate(o, "u")
    expect_lt(abs(e$Estimate - 1), 4*e$StandardError, label = algorithm)
  }
  # the kept run, a fixed at 0.7: the smoothing means of x
  unlink("um_csmc2_long", recursive = TRUE)
  suppressMessages(ilike::unbiased_MCMC(um_csmc_kept(), results_name = "um_csmc2_long", pairs = 1000, burn_in = 0, length = 0, lag = 1, seed = 15,
                                        initial_values = um_ssm_start))
  o = ilike::load_unbiased_mcmc_output("um_csmc2_long")
  m = um_ssm_mean()
  for (t in c(1, 3, 5))
  {
    e = ilike::unbiased_estimate(o, "x", t)
    expect_lt(abs(e$Estimate - m[t]), 4*e$StandardError, label = paste("x", t))
  }
})

test_that("conditional_smc on a kept SMC sampler's run in unbiased MCMC is unbiased", {
  skip_on_cran()
  on.exit(unlink("um_csmc3_long", recursive = TRUE), add = TRUE)
  for (scheme in c(", resampling_scheme = multinomial", ""))
  {
    unlink("um_csmc3_long", recursive = TRUE)
    suppressMessages(ilike::unbiased_MCMC(um_csmc_sampler(scheme), results_name = "um_csmc3_long", pairs = 2000, burn_in = 0, length = 0, lag = 1,
                                          seed = 17, initial_values = um_csmc_sampler_start))
    o = ilike::load_unbiased_mcmc_output("um_csmc3_long")
    e = ilike::unbiased_estimate(o, "theta")
    expect_lt(abs(e$Estimate - 0.5), 4*e$StandardError, label = scheme)
    e = ilike::unbiased_estimate(o, "u")
    expect_lt(abs(e$Estimate - 1), 4*e$StandardError, label = scheme)
  }
})

test_that("a run with a budget in unbiased MCMC is unbiased", {
  skip_on_cran()
  on.exit(unlink("um_budget_long", recursive = TRUE), add = TRUE)
  unlink("um_budget_long", recursive = TRUE)
  # a budget of a few pairs' costs, so that workers often leave out their last pair (where averaging all kept pairs
  # together would be biased)
  b = ilike::unbiased_MCMC(um_recipe(paste0("move m = metropolis(", um_walk, ")")), results_name = "um_budget_long", workers = 2000,
                           budget = 60, burn_in = 2, length = 6, seed = 25)
  expect_gt(mean(!b$Kept), 0.2)
  o = ilike::load_unbiased_mcmc_output("um_budget_long")
  for (j in 1:3)
  {
    e = ilike::unbiased_estimate(o, "theta", j)
    expect_lt(abs(e$Estimate - um_mean[j]), 4*e$StandardError, label = paste("theta", j))
  }
  # few workers with large budgets: the standard error for a fixed number of workers as the budget grows
  unlink("um_budget_long", recursive = TRUE)
  ilike::unbiased_MCMC(um_recipe(paste0("move m = metropolis(", um_walk, ")")), results_name = "um_budget_long", workers = 20,
                       budget = 3000, burn_in = 2, length = 6, seed = 26)
  o = ilike::load_unbiased_mcmc_output("um_budget_long")
  for (j in 1:3)
  {
    e = ilike::unbiased_estimate(o, "theta", j)
    expect_lt(abs(e$Estimate - um_mean[j]), 4*e$StandardErrorLargeBudget, label = paste("large budget, theta", j))
    # the two standard errors agree roughly when both limits are fair
    expect_lt(abs(log(e$StandardErrorLargeBudget/e$StandardError)), log(2), label = paste("standard errors, theta", j))
  }
})

test_that("multinomial hmc in unbiased MCMC is unbiased", {
  skip_on_cran()
  on.exit(unlink("um_mhmc_long", recursive = TRUE), add = TRUE)
  moves = c("move h = metropolis_hastings(hmc(theta, step = 0.3, steps = 5, sampling = multinomial))", um_small_walk,
            "weights = [0.9, 0.1]")
  r = um_run(moves, "um_mhmc_long", pairs = 1000, burn_in = 20, length = 100, lag = 20, seed = 42)
  for (j in 1:3)
  {
    e = ilike::unbiased_estimate(r$output, "theta", j)
    expect_lt(abs(e$Estimate - um_mean[j]), 4*e$StandardError, label = paste("theta", j))
  }
  # with coupling = w2
  moves[1] = "move h = metropolis_hastings(hmc(theta, step = 0.3, steps = 5, sampling = multinomial), coupling = w2)"
  r = um_run(moves, "um_mhmc_long", pairs = 1000, burn_in = 20, length = 100, lag = 20, seed = 44)
  for (j in 1:3)
  {
    e = ilike::unbiased_estimate(r$output, "theta", j)
    expect_lt(abs(e$Estimate - um_mean[j]), 4*e$StandardError, label = paste("w2, theta", j))
  }
})

test_that("moves on a transformed scale in unbiased MCMC are unbiased", {
  skip_on_cran()
  on.exit(unlink("um_transform_long", recursive = TRUE), add = TRUE)
  recipe = um_transformed()
  for (a in c("reflection", "maximal", "uniform"))
  {
    unlink("um_transform_long", recursive = TRUE)
    ilike::unbiased_MCMC(recipe, algorithm = a, results_name = "um_transform_long", pairs = 2000, burn_in = 0, length = 0, lag = 1, seed = 19)
    e = ilike::unbiased_estimate("um_transform_long", "tau")
    expect_lt(abs(e$Estimate - um_tau_mean), 4*e$StandardError, label = a)
  }
})

test_that("gcrn and gcrefl in unbiased MCMC are unbiased; gcrn contracts, and gcrefl meets sooner on a stretched target", {
  skip_on_cran()
  on.exit(unlink("um_gcrn_long", recursive = TRUE), add = TRUE)
  # unbiased for the posterior mean of the shared model
  for (coupling in c("gcrn", "gcrefl"))
  {
    r = um_run(paste0("move m = metropolis(", um_walk, ", coupling = ", coupling, ")"), "um_gcrn_long", pairs = 1000, burn_in = 10,
               length = 100, lag = 10, seed = 31, initial_values = list(list(theta = c(2, 2, 2))))
    for (j in 1:3)
    {
      e = ilike::unbiased_estimate(r$output, "theta", j)
      expect_lt(abs(e$Estimate - um_mean[j]), 4*e$StandardError, label = paste(coupling, j))
    }
  }
  # theta ~ N(0, I_50), a random walk with step 2.38/sqrt(50): with the switch never reached, gcrn contracts the
  # chains towards each other exponentially (Papp and Sherlock, Proposition 4.4), which reflection does not
  stretched = function(d, sds, coupling, pairs, ...)
  {
    f = tempfile(fileext = ".ilike")
    on.exit(unlink(f), add = TRUE)
    writeLines(c(paste0("data { s = [", paste(sds, collapse = ", "), "] }"), "model {",
                 paste0("  for (j in 1:", d, ") theta[j] ~ norm(0, s[j])"), "}", "algorithm u {",
                 paste0("  move m = metropolis(norm_rw(theta, ", 2.38/sqrt(d)*min(sds), "), coupling = ", coupling, ")"), "}"), f)
    starts = list(list(theta = sds), list(theta = -sds))
    unlink("um_gcrn_long", recursive = TRUE)
    suppressWarnings(ilike::unbiased_MCMC(ilike::compile(f), results_name = "um_gcrn_long", lag = 1, pairs = pairs,
                                          initial_values = rep(list(starts[[1]], starts[[2]], starts[[2]], starts[[1]]), pairs/2), ...))
  }
  stretched(50, rep(1, 50), "gcrn(switch = 1e-9)", pairs = 4, burn_in = 0, length = 1000, cap = 1000, seed = 3)
  o = suppressWarnings(ilike::load_unbiased_mcmc_output("um_gcrn_long", nonzero = FALSE, capped = "truncate"))
  for (p in 1:4)
  {
    x = o$Value[(o$Pair == p) & (o$Chain == "X") & (o$Time == 999)]
    y = o$Value[(o$Pair == p) & (o$Chain == "Y") & (o$Time == 998)]
    expect_lt(sum((x - y)^2), 1e-6)
  }
  # standard deviations from 1 down to 0.2 in 100 dimensions: gcrefl meets in well under the time of the
  # reflection-maximal coupling (capped pairs counted at the cap)
  sds = exp(seq(0, log(0.2), length.out = 100))
  tau = function(coupling) { m = stretched(100, sds, coupling, pairs = 20, burn_in = 0, length = 0, cap = 20000, seed = 1)
                             mean(ifelse(m$Met, m$MeetingTime, 20000)) }
  expect_lt(tau("gcrefl"), 0.6*tau("reflection"))
})

test_that("pimh in unbiased MCMC is unbiased for the smoothing distribution, and its Rao-Blackwellised estimate more precise", {
  skip_on_cran()
  on.exit(unlink("um_pimh_long", recursive = TRUE), add = TRUE)
  exact = um_pimh_smoother()
  r = suppressMessages(ilike::compile(um_pimh_model("pimh(x)")))
  unlink("um_pimh_long", recursive = TRUE)
  suppressMessages(ilike::unbiased_MCMC(r, results_name = "um_pimh_long", pairs = 2000, burn_in = 3, length = 10, lag = 3, seed = 7,
                                        write_factor_output = TRUE, initial_values = um_pimh_start))
  for (t in 1:5)
  {
    plain = ilike::unbiased_estimate("um_pimh_long", "x", t)
    rb = ilike::unbiased_estimate("um_pimh_long", "x", t, rao_blackwell = TRUE)
    expect_lt(abs(plain$Estimate - exact$mean[t]), 4*plain$StandardError, label = paste("plain", t))
    expect_lt(abs(rb$Estimate - exact$mean[t]), 4*rb$StandardError, label = paste("rao-blackwellised", t))
    expect_lt(rb$StandardError, plain$StandardError, label = t)
  }
  # at the last time the path drawn is one of few: the run's average is far more precise
  expect_lt(rb$StandardError, 0.5*plain$StandardError)
  second = ilike::unbiased_estimate("um_pimh_long", "x", 5, h = function(x) x^2, rao_blackwell = TRUE)
  expect_lt(abs(second$Estimate - (exact$mean[5]^2 + exact$var[5])), 4*second$StandardError)
})

test_that("moves on elements coupled by common random numbers, or maximally until the first difference, and gibbs blocks are unbiased", {
  skip_on_cran()
  on.exit(unlink("um_crn_long", recursive = TRUE), add = TRUE)
  # normal: mu | y ~ N(m, v) with y[j] | mu ~ N(mu, 2), and E[theta[j] | y] = (y[j] + m)/2
  v = 1/(1/9 + 5/2)
  m = v*sum(um_crn_y)/2
  # gamma: the posterior of b on a grid (each n[j] given b negative binomial, size 2, probability b/(b + 1)),
  # and E[v[j] | n, b] = (2 + n[j])/(b + 1)
  b = seq(0.5, 3, length.out = 20001)
  w = sapply(b, function(bb) prod(dnbinom(um_crn_n, size = 2, prob = bb/(bb + 1))))
  w = w/sum(w)
  for (coupling in c("common", "maximal_then_common"))
  {
    unlink("um_crn_long", recursive = TRUE)
    ilike::unbiased_MCMC(um_crn_recipe("normal", coupling), results_name = "um_crn_long", pairs = 1000, burn_in = 5, length = 50, lag = 5,
                         seed = 21)
    o = ilike::load_unbiased_mcmc_output("um_crn_long")
    e = ilike::unbiased_estimate(o, "mu")
    expect_lt(abs(e$Estimate - m), 4*e$StandardError, label = paste(coupling, "mu"))
    e = ilike::unbiased_estimate(o, "theta", 3)
    expect_lt(abs(e$Estimate - (um_crn_y[3] + m)/2), 4*e$StandardError, label = paste(coupling, "theta[3]"))
    unlink("um_crn_long", recursive = TRUE)
    ilike::unbiased_MCMC(um_crn_recipe("gamma", coupling), results_name = "um_crn_long", pairs = 1000, burn_in = 5, length = 50, lag = 5,
                         seed = 22)
    o = ilike::load_unbiased_mcmc_output("um_crn_long")
    e = ilike::unbiased_estimate(o, "b")
    expect_lt(abs(e$Estimate - sum(w*b)), 4*e$StandardError, label = paste(coupling, "b"))
    e = ilike::unbiased_estimate(o, "v", 3)
    expect_lt(abs(e$Estimate - sum(w*(2 + um_crn_n[3])/(b + 1))), 4*e$StandardError, label = paste(coupling, "v[3]"))
  }
  # gibbs on the whole vector theta as one block
  unlink("um_crn_long", recursive = TRUE)
  ilike::unbiased_MCMC(um_crn_recipe("block"), results_name = "um_crn_long", pairs = 1000, burn_in = 5, length = 50, lag = 5, seed = 23)
  o = ilike::load_unbiased_mcmc_output("um_crn_long")
  e = ilike::unbiased_estimate(o, "mu")
  expect_lt(abs(e$Estimate - m), 4*e$StandardError, label = "block mu")
  for (j in c(1, 3))
  {
    e = ilike::unbiased_estimate(o, "theta", j)
    expect_lt(abs(e$Estimate - (um_crn_y[j] + m)/2), 4*e$StandardError, label = paste("block theta", j))
  }
})

test_that("bps and boomerang in unbiased MCMC are unbiased", {
  skip_on_cran()
  on.exit(unlink("um_pdmp_long", recursive = TRUE), add = TRUE)
  for (move in c("move m = bps(theta, time = 3, refresh = 1)", "move m = boomerang(theta, time = 3, refresh = 1)"))
  {
    r = um_run(move, "um_pdmp_long", pairs = 1000, burn_in = 10, length = 50, lag = 10, seed = 41)
    for (j in 1:3)
    {
      e = ilike::unbiased_estimate(r$output, "theta", j)
      expect_lt(abs(e$Estimate - um_mean[j]), 4*e$StandardError, label = paste(move, j))
      e2 = ilike::unbiased_estimate(r$output, "theta", j, h = function(x) x^2)
      expect_lt(abs(e2$Estimate - (um_mean[j]^2 + 0.2)), 4*e2$StandardError, label = paste(move, j, "second moment"))
    }
  }
})

test_that("smc_bias_bound bounds the bias of a sampler from its runs' log evidence", {
  # every run the same estimate (a perfect proposal): no bias
  b = ilike::smc_bias_bound(rep(-3, 20))
  expect_identical(c(b$Bound, b$TVBound, b$Runs), c(0, 0, 20))
  # by hand, lag 1: alpha from the other runs, (1 - alpha)/alpha averaged
  z = c(-3.1, -2.8, -3.4, -2.9, -3.0)
  terms = sapply(1:5, function(i) { a = mean(pmin(1, exp(z[-i] - z[i]))); (1 - a)/a })
  b = ilike::smc_bias_bound(z)
  expect_equal(b$Bound, mean(terms))
  expect_equal(b$StandardError, sd(terms)/sqrt(5))
  # a wider spread of the estimates, a larger bound; R's random numbers untouched by a lag above 1
  set.seed(1); wide = rnorm(200, -3, 1); narrow = rnorm(200, -3, 0.2)
  expect_gt(ilike::smc_bias_bound(wide)$Bound, ilike::smc_bias_bound(narrow)$Bound)
  set.seed(9); u = runif(1); set.seed(9)
  ilike::smc_bias_bound(wide, lag = 3)
  expect_identical(runif(1), u)
  # from importance sampling's runs
  recipe = um_recipe(paste0("move m = metropolis(", um_walk, ")"))
  runs = sapply(1:10, function(s) as.numeric(ilike::IS(recipe, number_of_importance_points = 50, seed = s)))
  b = ilike::smc_bias_bound(runs)
  expect_true(is.finite(b$Bound) && (b$Bound > 0))
  expect_error(ilike::smc_bias_bound(-3), "at least two")
  expect_error(ilike::smc_bias_bound(c(-3, -2), lag = 0), "lag")
})

test_that("accept = maximal in unbiased MCMC is unbiased", {
  skip_on_cran()
  on.exit(unlink("um_amax_long", recursive = TRUE), add = TRUE)
  for (coupling in c("reflection(accept = maximal)", "maximal(accept = maximal)"))
  {
    r = um_run(paste0("move m = metropolis(", um_walk, ", coupling = ", coupling, ")"), "um_amax_long", pairs = 1000, burn_in = 10,
               length = 100, lag = 10, seed = 51, initial_values = list(list(theta = c(2, 2, 2))))
    for (j in 1:3)
    {
      e = ilike::unbiased_estimate(r$output, "theta", j)
      expect_lt(abs(e$Estimate - um_mean[j]), 4*e$StandardError, label = paste(coupling, j))
      e2 = ilike::unbiased_estimate(r$output, "theta", j, h = function(x) x^2)
      expect_lt(abs(e2$Estimate - (um_mean[j]^2 + 0.2)), 4*e2$StandardError, label = paste(coupling, j, "second moment"))
    }
  }
})

# (C1810, C1765) a random walk on a whole padded vector leaves the entries
# beyond the model indicator unchanged, in coupled pairs as in one chain: each
# chain's coupled proposal is masked by its own indicator after the coupling
# of the unmasked laws. k is held at 2 (no move changes it), so mu[3] is in
# no factor; mu[j] given y is N(y_j/2, 1/2).
um_padded_walk = "metropolis(mvnorm_rw(mu, [[0.5, 0.1, 0.1], [0.1, 0.5, 0.1], [0.1, 0.1, 0.5]])"
# (C1766, C1830) Langevin on the padded vector: its step on the entries in use
# (the active block of the mass), coupled in the same way
um_padded_langevin = "metropolis_hastings(langevin(mu, [[1, 0.3, 0.3], [0.3, 1, 0.3], [0.3, 0.3, 1]], 0.6)"
# (UM-29) pcn and pcn_mala, coupled from their Gaussian proposals (reflection; maximal from the density)
um_padded_pcn = "metropolis_hastings(pcn(mu, mean = [0, 0, 0], cov = [[1, 0.3, 0.3], [0.3, 1, 0.3], [0.3, 0.3, 1]], rho = 0.5)"
um_padded_pcn_mala = "metropolis_hastings(pcn_mala(mu, mean = [0, 0, 0], cov = [[1, 0.3, 0.3], [0.3, 1, 0.3], [0.3, 0.3, 1]], delta = 0.5)"
# (UM-35) hop with a model indicator (it draws on the active block alone)
um_padded_hop = "metropolis_hastings(hop(mu, lambda = 1, kappa = 0.5)"
um_padded = function(coupling = "", move = um_padded_walk)
  c("data { y = [0.9, -0.4, 1.2] }", "model {", "  k ~ categorical([0.5, 0.3, 0.2])",
    "  for (j in 1:k) mu[j] ~ norm(0, 1)", "  for (j in 1:k) y[j] ~ norm(mu[j], 1)", "}", "algorithm u {",
    paste0("  move w = ", move, coupling, ")"),
    "  estimator = unbiased(burn_in = 20, length = 100, lag = 20)", "}")
um_padded_run = function(coupling, pairs, beyond, seed = 1, ..., move = um_padded_walk)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(um_padded(coupling, move), f)
  set.seed(seed)
  draws = lapply(seq_len(pairs), function(i) list(k = 2, mu = c(rnorm(2), beyond[i])))
  unlink("um_padded", recursive = TRUE)
  ilike::unbiased_MCMC(suppressMessages(ilike::compile(f)), results_name = "um_padded", seed = seed, pairs = pairs,
                       initial_values = c(draws, draws[c(2:pairs, 1)]), ...)
}

test_that("coupled random walks on a padded vector leave the entries beyond the model indicator unchanged", {
  on.exit(unlink("um_padded", recursive = TRUE), add = TRUE)
  for (move in c(um_padded_walk, um_padded_langevin, um_padded_pcn, um_padded_pcn_mala, um_padded_hop))
    for (coupling in c("", ", coupling = maximal"))
    {
      # the same entries beyond k in both chains: the pairs meet
      tau = um_padded_run(coupling, 4, rep(5, 4), move = move)
      expect_true(all(tau$Met), label = paste(move, coupling))
      # different ones: those entries never move, so the pairs cannot meet (a
      # coupling of the unmasked walk would bring them together)
      expect_warning(tau <- um_padded_run(coupling, 4, c(5, 6, 5, 6), cap = 200, move = move), "did not meet by the cap")
      expect_false(any(tau$Met), label = paste(move, coupling))
    }
  # accept = maximal compares the unmasked proposal densities: refused
  expect_error(um_padded_run(", coupling = reflection(accept = maximal)", 4, rep(5, 4)), "padded beyond a model indicator")
})

test_that("coupled random walks on a padded vector give the posterior of the entries in use", {
  skip_on_cran()
  on.exit(unlink("um_padded", recursive = TRUE), add = TRUE)
  for (move in c(um_padded_walk, um_padded_langevin, um_padded_pcn, um_padded_pcn_mala, um_padded_hop))
    for (coupling in c("", ", coupling = maximal"))
    {
      um_padded_run(coupling, 400, rep(5, 400), move = move)
      o = ilike::load_unbiased_mcmc_output("um_padded")
      for (j in 1:2)
      {
        e = ilike::unbiased_estimate(o, "mu", j)
        expect_lt(abs(e$Estimate - c(0.45, -0.2)[j]), 4*e$StandardError, label = paste(move, coupling, j))
      }
    }
})

# (C1830) the maximal coupling of a Langevin proposal: its density needs the
# gradient at the chain's point, which the coupling now reads from the chain's
# own particle (before, it failed with "gradient information not found")
test_that("the maximal coupling of a Langevin proposal runs and its pairs meet", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "um_langevin_maximal"), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = [0.9, -0.4, 1.2] }", "model {", "  for (j in 1:3) mu[j] ~ norm(0, 1)", "  for (j in 1:3) y[j] ~ norm(mu[j], 1)", "}",
               "algorithm u {", paste0("  move w = ", um_padded_langevin, ", coupling = maximal)"),
               "  estimator = unbiased(burn_in = 20, length = 100, lag = 20)", "}"), f)
  unlink("um_langevin_maximal", recursive = TRUE)
  tau = ilike::unbiased_MCMC(suppressMessages(ilike::compile(f)), results_name = "um_langevin_maximal", seed = 1, pairs = 4,
                             initial_values = rep(list(list(mu = c(0, 0, 0))), 8))
  expect_true(all(tau$Met))
})

# (C1767, C1840) hmc and nuts on the padded vector use the entries in use only
# (the bugs session's C1767); coupled by common random numbers, each chain
# runs its own masked trajectory, with a small random walk in the cycle so
# that the chains can meet
um_padded_hmc_moves = list(
  c("move h = metropolis_hastings(hmc(mu, step = 0.3, steps = 5))",
    "move r = metropolis(mvnorm_rw(mu, [[0.01, 0, 0], [0, 0.01, 0], [0, 0, 0.01]]))", "weights = [0.9, 0.1]"),
  c("move n = nuts(mu, step = 0.3)", "move r = metropolis(mvnorm_rw(mu, [[0.01, 0, 0], [0, 0.01, 0], [0, 0, 0.01]]))"))
um_padded_hmc_run = function(moves, pairs, beyond, seed = 1, ...)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  lines = um_padded()
  w = grep("^  move w = ", lines)
  writeLines(c(lines[seq_len(w - 1)], paste0("  ", moves), lines[(w + 1):length(lines)]), f)
  set.seed(seed)
  draws = lapply(seq_len(pairs), function(i) list(k = 2, mu = c(rnorm(2), beyond[i])))
  unlink("um_padded", recursive = TRUE)
  ilike::unbiased_MCMC(suppressMessages(ilike::compile(f)), results_name = "um_padded", seed = seed, pairs = pairs,
                       initial_values = c(draws, draws[c(2:pairs, 1)]), ...)
}

test_that("coupled hmc and nuts on a padded vector leave the entries beyond the model indicator unchanged", {
  on.exit(unlink("um_padded", recursive = TRUE), add = TRUE)
  for (moves in um_padded_hmc_moves)
  {
    tau = um_padded_hmc_run(moves, 4, rep(5, 4))
    expect_true(all(tau$Met), label = moves[1])
    expect_warning(tau <- um_padded_hmc_run(moves, 4, c(5, 6, 5, 6), cap = 200), "did not meet by the cap")
    expect_false(any(tau$Met), label = moves[1])
  }
})

test_that("coupled hmc and nuts on a padded vector give the posterior of the entries in use", {
  skip_on_cran()
  on.exit(unlink("um_padded", recursive = TRUE), add = TRUE)
  for (moves in um_padded_hmc_moves)
  {
    um_padded_hmc_run(moves, 300, rep(5, 300))
    o = ilike::load_unbiased_mcmc_output("um_padded")
    for (j in 1:2)
    {
      e = ilike::unbiased_estimate(o, "mu", j)
      expect_lt(abs(e$Estimate - c(0.45, -0.2)[j]), 4*e$StandardError, label = paste(moves[1], j))
    }
  }
})

# (UM-30) the Dirichlet and normal-inverse-gamma Gibbs blocks: common random
# numbers, then the maximal coupling once the two chains' conditionals agree
# (fitted at each chain's own point, so equal only up to rounding): with the
# block alone, the pairs meet at the first coupled step
um_block_run = function(lines, move, starts, pairs, seed, name = "um_block")
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(lines, "algorithm u {", paste0("  move g = ", move), "  estimator = unbiased(burn_in = 2, length = 20, lag = 1)", "}"), f)
  unlink(name, recursive = TRUE)
  ilike::unbiased_MCMC(suppressMessages(ilike::compile(f)), algorithm = "u", results_name = name, pairs = pairs, seed = seed,
                       initial_values = c(rbind(starts, starts[c(2:pairs, 1)]))) # (X_p, Y_p alternating)
}
um_dirichlet_lines = c("data { c = [1, 2, 2, 3, 2, 1]; m = [2, 5, 3] }", "model {", "  p ~ dirichlet([1, 2, 1.5])",
                       "  for (i in 1:6) c[i] ~ categorical(p)", "  m ~ multinom(10, p)", "}")
um_nig_y = c(0.8, 1.9, 1.2, 2.6, 1.5, 0.4)
um_nig_lines = c(paste0("data { y = [", paste(um_nig_y, collapse = ", "), "] }"), "model {", "  v ~ invgamma(3, 2)",
                 "  mu ~ norm(1, 2 * sqrt(v))", "  for (i in 1:6) y[i] ~ norm(mu, sqrt(v))", "}")
um_dirichlet_starts = function(n, seed) { set.seed(seed); lapply(seq_len(n), function(i) { x = rgamma(3, 1); list(p = x/sum(x)) }) }
um_nig_starts = function(n, seed) { set.seed(seed); lapply(seq_len(n), function(i) list(mu = rnorm(1, 1, 2), v = 1/rgamma(1, 3, 2))) }

test_that("the Dirichlet and normal-inverse-gamma Gibbs blocks are coupled and meet", {
  on.exit(unlink("um_block", recursive = TRUE), add = TRUE)
  tau = um_block_run(um_dirichlet_lines, "gibbs(p)", um_dirichlet_starts(5, 1), 5, 1)
  expect_identical(tau$MeetingTime, rep(2L, 5))
  tau = um_block_run(um_nig_lines, "gibbs([mu, v])", um_nig_starts(5, 2), 5, 2)
  expect_identical(tau$MeetingTime, rep(2L, 5))
})

test_that("the coupled Dirichlet and normal-inverse-gamma blocks give the exact posterior", {
  skip_on_cran()
  on.exit(unlink("um_block", recursive = TRUE), add = TRUE)
  um_block_run(um_dirichlet_lines, "gibbs(p)", um_dirichlet_starts(400, 1), 400, 1)
  o = ilike::load_unbiased_mcmc_output("um_block")
  a = c(1, 2, 1.5) + c(2, 3, 1) + c(2, 5, 3)
  for (k in 1:3)
  {
    e = ilike::unbiased_estimate(o, "p", k)
    expect_lt(abs(e$Estimate - a[k]/sum(a)), 4*e$StandardError, label = k)
  }
  um_block_run(um_nig_lines, "gibbs([mu, v])", um_nig_starts(400, 2), 400, 2)
  o = ilike::load_unbiased_mcmc_output("um_block")
  y = um_nig_y; n = 6; k0 = 1/4; kn = k0 + n
  e = ilike::unbiased_estimate(o, "mu")
  expect_lt(abs(e$Estimate - (k0*1 + n*mean(y))/kn), 4*e$StandardError)
  e = ilike::unbiased_estimate(o, "v")
  expect_lt(abs(e$Estimate - (2 + 0.5*sum((y - mean(y))^2) + k0*n*(mean(y) - 1)^2/(2*kn))/(3 + n/2 - 1)), 4*e$StandardError)
})

# (UM-31) hop: coupled maximally by default (its covariance depends on the
# point), or by gcrn with each chain's own square root of its covariance;
# gcrefl (a reflection in one metric) refused. In 20 dimensions the maximal
# coupling's pairs did not meet within 20,000 steps; gcrn's met in about 2,600
um_hop_recipe = function(coupling, d, hop_options = "")
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(paste0("data { y = [", paste(seq(0.5, by = 0.3, length.out = d), collapse = ", "), "] }"), "model {",
               paste0("  for (j in 1:", d, ") mu[j] ~ norm(0, 1)"), paste0("  for (j in 1:", d, ") y[j] ~ norm(mu[j], 0.5)"), "}",
               "algorithm u {", paste0("  move h = metropolis_hastings(hop(mu, lambda = 1, kappa = 0.5", hop_options, ")", coupling, ")"),
               "  estimator = unbiased(burn_in = 50, length = 200, lag = 50)", "}"), f)
  suppressMessages(ilike::compile(f))
}
um_hop_run = function(coupling, d, pairs, ...)
{
  set.seed(1)
  s = lapply(seq_len(pairs), function(i) list(mu = rnorm(d)))
  unlink("um_hop", recursive = TRUE)
  ilike::unbiased_MCMC(um_hop_recipe(coupling, d), algorithm = "u", results_name = "um_hop", pairs = pairs,
                       initial_values = c(rbind(s, s[c(2:pairs, 1)])), seed = 1, ...)
}

test_that("hop is coupled maximally or by gcrn, and gcrefl is refused", {
  on.exit(unlink("um_hop", recursive = TRUE), add = TRUE)
  expect_true(all(um_hop_run("", 3, 4)$Met))
  expect_true(all(um_hop_run(", coupling = gcrn", 3, 4)$Met))
  expect_error(um_hop_run(", coupling = gcrefl", 3, 2), "use gcrn or maximal")
})

test_that("gcrn makes hop's chains meet in 20 dimensions, with the right estimates", {
  skip_on_cran()
  on.exit(unlink("um_hop", recursive = TRUE), add = TRUE)
  tau = um_hop_run(", coupling = gcrn", 20, 10, cap = 20000)
  expect_true(all(tau$Met))
  expect_warning(tau <- um_hop_run("", 20, 3, cap = 5000), "did not meet by the cap")
  expect_false(any(tau$Met))
  um_hop_run(", coupling = gcrn", 3, 200)
  e = ilike::unbiased_estimate(ilike::load_unbiased_mcmc_output("um_hop"), "mu", 1)
  expect_lt(abs(e$Estimate - 0.4), 4*e$StandardError)
})

# (UM-33) the W2 bound: on pcn with no data (always accepted, an exact
# autoregression X' = rho X + sqrt(1 - rho^2) Z from x0), pi_k is
# N(rho^k x0, 1 - rho^(2k)), whose W2 to N(0, 1) is exact
um_ar_run = function(pairs, name = "um_ar")
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("model {", "  mu ~ norm(0, 1)", "}", "algorithm u {", "  move m = metropolis_hastings(pcn(mu, mean = [0], cov = [[1]], rho = 0.8))",
               "  estimator = unbiased(burn_in = 0, length = 30, lag = 5)", "}"), f)
  unlink(name, recursive = TRUE)
  ilike::unbiased_MCMC(suppressMessages(ilike::compile(f)), algorithm = "u", results_name = name, pairs = pairs,
                       initial_values = list(list(mu = 4)), seed = 1)
  ilike::load_unbiased_mcmc_output(name, nonzero = FALSE)
}

test_that("coupling_bounds gives a W2 bound with its standard error, zero once every pair has met", {
  on.exit(unlink("um_ar", recursive = TRUE), add = TRUE)
  o = um_ar_run(20)
  b = ilike::coupling_bounds(o)
  expect_true(all(c("W2", "W2StandardError") %in% names(b)))
  expect_true(all(b$W2 >= 0))
  expect_equal(b$W2[nrow(b)], 0)
})

test_that("the W2 bound is above the exact W2 of an autoregression", {
  skip_on_cran()
  on.exit(unlink("um_ar", recursive = TRUE), add = TRUE)
  b = ilike::coupling_bounds(um_ar_run(2000), k = 0:20)
  exact = sqrt((0.8^b$k*4)^2 + (sqrt(1 - 0.8^(2*b$k)) - 1)^2)
  expect_true(all(b$W2 + 2*b$W2StandardError >= exact))
})

# (UM-34) the Rao-Blackwellised estimate under a budget: each round's filter
# runs, each worker's average of its kept pairs, both standard errors
test_that("the Rao-Blackwellised estimate is available under a budget", {
  on.exit(unlink("um_pimh_budget", recursive = TRUE), add = TRUE)
  r = suppressMessages(ilike::compile(um_pimh_model("pimh(x)")))
  unlink("um_pimh_budget", recursive = TRUE)
  suppressMessages(ilike::unbiased_MCMC(r, results_name = "um_pimh_budget", workers = 6, budget = 60, burn_in = 3, length = 10, lag = 3,
                                        seed = 1, write_factor_output = TRUE, initial_values = um_pimh_start))
  rb = ilike::unbiased_estimate("um_pimh_budget", "x", 5, rao_blackwell = TRUE)
  expect_equal(rb$Workers, 6)
  expect_true(is.finite(rb$Estimate) && is.finite(rb$StandardError) && is.finite(rb$StandardErrorLargeBudget))
  expect_identical(length(attr(rb, "per_worker")), 6L)
})

test_that("under a budget, the Rao-Blackwellised estimate is unbiased for the smoothing distribution and more precise", {
  skip_on_cran()
  on.exit(unlink("um_pimh_budget", recursive = TRUE), add = TRUE)
  exact = um_pimh_smoother()
  r = suppressMessages(ilike::compile(um_pimh_model("pimh(x)")))
  unlink("um_pimh_budget", recursive = TRUE)
  suppressMessages(ilike::unbiased_MCMC(r, results_name = "um_pimh_budget", workers = 200, budget = 60, burn_in = 3, length = 10, lag = 3,
                                        seed = 2, write_factor_output = TRUE, initial_values = um_pimh_start))
  for (t in c(1, 5))
  {
    plain = ilike::unbiased_estimate("um_pimh_budget", "x", t)
    rb = ilike::unbiased_estimate("um_pimh_budget", "x", t, rao_blackwell = TRUE)
    expect_lt(abs(rb$Estimate - exact$mean[t]), 4*rb$StandardError, label = t)
    expect_lt(rb$StandardError, plain$StandardError, label = t)
  }
})

# (UM-35) hop with the Hessian metric (its proposal's covariance from the
# Hessian at the point), and with a model indicator whose value differs
# between the chains (proposals on different coordinates, drawn independently)
um_hop_hessian = function(coupling)
  um_hop_recipe(coupling, 3, ", metric = hessian, epsilon = 0.001")

test_that("hop with the Hessian metric is coupled, and with a model indicator that differs between the chains", {
  on.exit(unlink(c("um_hop", "um_hop_k"), recursive = TRUE), add = TRUE)
  for (coupling in c("", ", coupling = gcrn"))
  {
    set.seed(1)
    s = lapply(1:4, function(i) list(mu = rnorm(3)))
    unlink("um_hop", recursive = TRUE)
    tau = ilike::unbiased_MCMC(um_hop_hessian(coupling), algorithm = "u", results_name = "um_hop", pairs = 4,
                               initial_values = c(rbind(s, s[c(2:4, 1)])), seed = 1)
    expect_true(all(tau$Met), label = coupling)
  }
  # k moved by gibbs: the chains' indicators often differ along the way
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = [0.9, -0.4] }", "model {", "  k ~ categorical([0.5, 0.5])", "  for (j in 1:k) mu[j] ~ norm(0, 1)",
               "  for (j in 1:k) y[j] ~ norm(mu[j], 1)", "}", "algorithm u {",
               "  move h = metropolis_hastings(hop(mu, lambda = 1, kappa = 0.5), coupling = gcrn)", "  move g = gibbs(k)",
               "  estimator = unbiased(burn_in = 20, length = 50, lag = 20)", "}"), f)
  set.seed(1)
  d = lapply(1:10, function(i) list(k = sample(1:2, 1), mu = c(rnorm(1, 0.45, 0.5), rnorm(1, -0.2, 0.5))))
  unlink("um_hop_k", recursive = TRUE)
  tau = ilike::unbiased_MCMC(suppressMessages(ilike::compile(f)), algorithm = "u", results_name = "um_hop_k", pairs = 10,
                             initial_values = c(rbind(d, d[c(2:10, 1)])), seed = 1, cap = 20000)
  expect_true(all(tau$Met))
})

test_that("hop with the Hessian metric gives the right estimates under its couplings", {
  skip_on_cran()
  on.exit(unlink("um_hop", recursive = TRUE), add = TRUE)
  for (coupling in c("", ", coupling = gcrn"))
  {
    set.seed(1)
    s = lapply(1:200, function(i) list(mu = rnorm(3)))
    unlink("um_hop", recursive = TRUE)
    ilike::unbiased_MCMC(um_hop_hessian(coupling), algorithm = "u", results_name = "um_hop", pairs = 200,
                         initial_values = c(rbind(s, s[c(2:200, 1)])), seed = 1)
    e = ilike::unbiased_estimate(ilike::load_unbiased_mcmc_output("um_hop"), "mu", 1)
    expect_lt(abs(e$Estimate - 0.4), 4*e$StandardError, label = coupling)
  }
})

# (UM-36) bps and the Boomerang on a padded vector: each chain's process on its
# active entries; a pair couples a refreshment only when its two chains have
# the same active entries; the inactive entries' velocities are refreshed with
# the others (from the same numbers in a pair), so that they can become equal
um_padded_pdmp = c("bps(mu, time = 3, refresh = 1", "boomerang(mu, time = 3, refresh = 1")
um_pdmp_k_run = function(move, pairs, seed = 1, cap = 20000)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = [0.9, -0.4] }", "model {", "  k ~ categorical([0.5, 0.5])", "  for (j in 1:k) mu[j] ~ norm(0, 1)",
               "  for (j in 1:k) y[j] ~ norm(mu[j], 1)", "}", "algorithm u {", paste0("  move h = ", move, ")"), "  move g = gibbs(k)",
               "  estimator = unbiased(burn_in = 20, length = 50, lag = 20)", "}"), f)
  set.seed(seed)
  d = lapply(seq_len(pairs), function(i) list(k = sample(1:2, 1), mu = c(rnorm(1, 0.45, 0.5), rnorm(1, -0.2, 0.5))))
  unlink("um_pdmp_k", recursive = TRUE)
  ilike::unbiased_MCMC(suppressMessages(ilike::compile(f)), algorithm = "u", results_name = "um_pdmp_k", pairs = pairs,
                       initial_values = c(rbind(d, d[c(2:pairs, 1)])), seed = seed, cap = cap)
}

test_that("coupled bps and Boomerang runs on a padded vector meet, also when the chains' model indicators differ", {
  on.exit(unlink(c("um_padded", "um_pdmp_k"), recursive = TRUE), add = TRUE)
  for (move in um_padded_pdmp)
  {
    expect_true(all(um_padded_run("", 4, rep(5, 4), move = move)$Met), label = move)
    expect_warning(tau <- um_padded_run("", 4, c(5, 6, 5, 6), cap = 200, move = move), "did not meet by the cap")
    expect_false(any(tau$Met), label = move)
    expect_true(all(um_pdmp_k_run(move, 6)$Met), label = move)
  }
})

test_that("coupled bps and Boomerang runs on a padded vector give the posterior of the entries in use", {
  skip_on_cran()
  on.exit(unlink("um_padded", recursive = TRUE), add = TRUE)
  for (move in um_padded_pdmp)
  {
    um_padded_run("", 300, rep(5, 300), move = move)
    o = ilike::load_unbiased_mcmc_output("um_padded")
    for (j in 1:2)
    {
      e = ilike::unbiased_estimate(o, "mu", j)
      expect_lt(abs(e$Estimate - c(0.45, -0.2)[j]), 4*e$StandardError, label = paste(move, j))
    }
  }
})

# (UM-38; Deligiannidis, Jacob, Khribch and Wang 2024, Alg. 4) tau_one = TRUE:
# both chains start at draws from the independent proposal, and X's first
# step proposes Y_0, so that a pair can meet at the first step
um_tau_one_recipe = function(move = "independent_mh(mvnorm(mu, [0.45, -0.2, 0.6], [[0.6, 0, 0], [0, 0.6, 0], [0, 0, 0.6]]))", lag = 1)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = [0.9, -0.4, 1.2] }", "model {", "  for (j in 1:3) mu[j] ~ norm(0, 1)", "  for (j in 1:3) y[j] ~ norm(mu[j], 1)", "}",
               "algorithm u {", paste0("  move m = ", move), paste0("  estimator = unbiased(burn_in = 0, length = 5, lag = ", lag, ")"), "}"), f)
  suppressMessages(ilike::compile(f))
}

test_that("tau_one: the pairs of an independent MH move can meet at the first step, and other moves and lags are refused", {
  on.exit(unlink("um_tau_one", recursive = TRUE), add = TRUE)
  unlink("um_tau_one", recursive = TRUE)
  tau = suppressMessages(ilike::unbiased_MCMC(um_tau_one_recipe(), algorithm = "u", results_name = "um_tau_one", pairs = 50, seed = 1,
                                              tau_one = TRUE))
  expect_true(all(tau$Met))
  expect_gt(mean(tau$MeetingTime == 1), 0.5)
  expect_error(suppressMessages(ilike::unbiased_MCMC(um_tau_one_recipe(lag = 2), algorithm = "u", pairs = 1, tau_one = TRUE)), "the lag is 1")
  expect_error(suppressMessages(ilike::unbiased_MCMC(um_tau_one_recipe("metropolis(mvnorm_rw(mu, [[0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5]]))"),
                                                     algorithm = "u", pairs = 1, tau_one = TRUE)), "independent_mh")
})

test_that("tau_one is unbiased", {
  skip_on_cran()
  on.exit(unlink("um_tau_one", recursive = TRUE), add = TRUE)
  unlink("um_tau_one", recursive = TRUE)
  suppressMessages(ilike::unbiased_MCMC(um_tau_one_recipe("independent_mh(mvnorm(mu, [0, 0, 0], [[2, 0, 0], [0, 2, 0], [0, 0, 2]]))"),
                                        algorithm = "u", results_name = "um_tau_one", pairs = 2000, seed = 2, tau_one = TRUE))
  o = ilike::load_unbiased_mcmc_output("um_tau_one")
  for (j in 1:3)
  {
    e = ilike::unbiased_estimate(o, "mu", j)
    expect_lt(abs(e$Estimate - c(0.45, -0.2, 0.6)[j]), 4*e$StandardError, label = j)
  }
})

test_that("tau_one with pimh: X's first step proposes Y_0's run and path, so pairs can meet at the first step", {
  skip_on_cran()
  on.exit(unlink("um_pimh_tau_one", recursive = TRUE), add = TRUE)
  r = suppressMessages(ilike::compile(um_pimh_model("pimh(x)")))
  for (tau_one in c(FALSE, TRUE))
  {
    unlink("um_pimh_tau_one", recursive = TRUE)
    tau = suppressMessages(ilike::unbiased_MCMC(r, results_name = "um_pimh_tau_one", pairs = 1000, burn_in = 0, length = 3, lag = 1,
                                                seed = 4, initial_values = um_pimh_start, tau_one = tau_one))
    expect_true(all(tau$Met))
    if (tau_one)
      expect_gt(mean(tau$MeetingTime == 1), 0.3)
    else
      expect_true(all(tau$MeetingTime >= 2))
  }
  # unbiased: the smoothing means against the Kalman smoother
  exact = um_pimh_smoother()$mean
  o = ilike::load_unbiased_mcmc_output("um_pimh_tau_one")
  for (t in c(1, 5))
  {
    e = ilike::unbiased_estimate(o, "x", t)
    expect_lt(abs(e$Estimate - exact[t]), 4*e$StandardError, label = t)
  }
})
