# What a move needs of its factors is compared with what they are when the moves
# are built, before anything runs: every problem at once, about the move's own
# factors only.

fn_y = c(1, 2, 0.4, -0.6, 1.6)
# x_1 ~ N(0, 1), x_t ~ N(v x_{t-1}, 0.5), y_t ~ N(x_t, 1): log p(y | v)
fn_log_likelihood = function(v) vapply(v, function(a)
{
  A = diag(5)
  for (t in 2:5) A[t, t - 1] = -a
  S = solve(t(A) %*% diag(1/c(1, rep(0.5, 4))) %*% A) + diag(5)
  -0.5*(5*log(2*pi) + determinant(S)$modulus[1] + sum(fn_y*solve(S, fn_y)))
}, numeric(1))

fn_model = function(model, moves, coefficient = "a", iterations = 20, data = NULL)
{
  dir = tempfile("needs"); dir.create(dir)
  writeLines(c("model {", "  x ~ norm(0, 1)", paste0("  transition x = linear_gaussian(", coefficient, ", 0.5)"), "  factor obs = linear_gaussian(y, x, 1, 1)",
               "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)", "}", "algorithm filter { particles = 20 }"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  writeLines(c("import \"inner.ilike\" as inner", "data {", paste0("  y = [", paste(fn_y, collapse = ", "), "]"), data, "}",
               "model {", model, "}", "algorithm m {", moves, paste0("  termination = iterations(", iterations, ")"), "}"), f)
  suppressMessages(ilike::compile(f))
}
fn_pf = c("  a ~ norm(0, 0.5)", "  b ~ norm(0, 1)", "  factor f = pf(inner, particles = 20)")
fn_kf = sub("pf(inner, particles = 20)", "kf(inner)", fn_pf, fixed = TRUE)
fn_run = function(r, start = list(a = 0.3, b = 0.2), seed = 1)
{
  name = basename(tempfile("needs_"))
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(r, initial_values = list(start), seed = seed, results_name = name))
  ilike::load_mcmc_output(name)
}

test_that("a move that does not suit a factor is refused by name, with what to do", {
  message_of = function(model, moves) tryCatch({ fn_run(fn_model(model, moves)); "runs" }, error = conditionMessage)
  m = message_of(fn_pf, "  move m = slice(a, 1)")
  expect_match(m, "slice(a): slice sampling needs the exact target, but factor 3 is an estimate (a particle filter). Use a metropolis", fixed = TRUE)
  m = message_of(fn_pf, "  move m = metropolis_hastings(hmc(a, 0.1, 5))")
  expect_match(m, "hmc(a): the move uses the gradient of its factors, but factor 3 has no gradient (a particle filter).", fixed = TRUE)
  m = message_of(fn_kf, "  move m = metropolis_hastings(langevin(a, 1, 0.1))")
  expect_match(m, "langevin(a): the move uses the gradient of its factors, but factor 3 has no gradient (a Kalman filter).", fixed = TRUE)
  m = message_of(fn_pf, "  move m = metropolis_hastings(barker(a, 1, 0.1, gradient = zeroth_order(mu = 0.01, repeats = 2, common = true)))")
  expect_match(m, "barker(a): a zeroth-order gradient under an accept step needs exact factors", fixed = TRUE)
  m = message_of(fn_pf, "  move m = bps(a, 1)")
  expect_match(m, "bps(a): the move uses the gradient", fixed = TRUE)
})

test_that("every problem is reported at once", {
  r = fn_model(fn_pf, c("  move m = slice(a, 1)", "  move k = bps(a, 1)", "  move w = metropolis(norm_rw(b, 1))"))
  m = tryCatch({ fn_run(r); "runs" }, error = conditionMessage)
  expect_match(m, "Some moves do not suit the model's factors:", fixed = TRUE)
  expect_match(m, "- slice(a): ", fixed = TRUE)
  expect_match(m, "- bps(a): ", fixed = TRUE)
  expect_no_match(m, "norm_rw(b", fixed = TRUE)
})

test_that("a slice move beside an estimated factor that it does not read runs, and has the exact posterior", {
  # b has its prior N(0, 1) and z = 0.7 ~ N(b, 1), so b | z ~ N(0.35, 1/2),
  # independent of a | y (by the grid); f, the filter's estimate, reads a alone
  model = c("  a ~ norm(0, 0.5)", "  b ~ norm(0, 1)", "  z ~ norm(b, 1)", "  factor f = pf(inner, particles = 20)")
  moves = c("  move m = slice(b, 1, factors = [model_prior, z])", "  move n = metropolis(norm_rw(a, 0.5))")
  expect_error(fn_run(fn_model(model, moves, data = "  z = 0.7")), NA)
  # but not when f is among its factors
  expect_error(fn_run(fn_model(model, sub("[model_prior, z]", "[model_prior, z, f]", moves, fixed = TRUE), data = "  z = 0.7")), "slice(b): slice sampling needs the exact target", fixed = TRUE)
  skip_on_cran()
  o = fn_run(fn_model(model, moves, iterations = 40000, data = "  z = 0.7"))
  a = seq(-3, 3, length.out = 2001)
  w = exp(fn_log_likelihood(a) + dnorm(a, 0, 0.5, log = TRUE)); w = w/sum(w)
  b_draws = o$Value[o$ParameterName == "b"]; a_draws = o$Value[o$ParameterName == "a"]
  expect_lt(abs(mean(b_draws) - 0.35), 0.03)
  expect_lt(abs(sd(b_draws) - sqrt(0.5)), 0.03)
  expect_lt(abs(mean(a_draws) - sum(w*a)), 0.03)
  expect_lt(abs(sd(a_draws) - sqrt(sum(w*a^2) - sum(w*a)^2)), 0.03)
})

test_that("a gibbs move on a discrete variable takes an exact inner factor, and not an estimate", {
  model = c("  k ~ bern(0.5)", "  factor f = kf(inner)")
  l = fn_log_likelihood(c(0.4, 0.9))
  exact = 1/(1 + exp(l[1] - l[2]))
  o = fn_run(fn_model(model, "  move g = gibbs(k)", "0.4 + 0.5*k", iterations = 5000), start = list(k = 0))
  # (independent draws: sd of the mean 0.007)
  expect_lt(abs(mean(o$Value[o$ParameterName == "k"]) - exact), 0.03)
  r = fn_model(sub("kf(inner)", "pf(inner, particles = 5)", model, fixed = TRUE), "  move g = gibbs(k)", "0.4 + 0.5*k")
  expect_error(fn_run(r, start = list(k = 0)), "gibbs(k): a gibbs move draws from the exact conditional distribution, but factor 2 is an estimate (a particle filter)", fixed = TRUE)
  # nor under an SMC's power (it ran, and gave 0.447 for 0.474 with two particles)
  r = fn_model(sub("kf(inner)", "pf(inner, particles = 5)", model, fixed = TRUE), c("  move g = gibbs(k)", "  sequence = annealing(power, [0, 0.5, 1])"), "0.4 + 0.5*k")
  expect_error(suppressMessages(ilike::SMC_with_MCMC(r, number_of_particles = 20, seed = 1)), "gibbs(k): a gibbs move draws from the exact conditional", fixed = TRUE)
})
