# Priors against exact values: the order in which a variable's elements are
# drawn, a determinant kept from one evaluation to the next, the simple form of
# gamma and lnorm (a model of priors with fixed arguments), and annealing from
# proposals with gradient moves.

p_file = function(...)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c(...), f)
  f
}

p_quiet = function(expr) suppressMessages(expr)

# the elements of a variable that read each other were drawn in the order the
# statements are written, so x[2] read an x[1] not yet drawn (0)
test_that("the prior is drawn in the order the elements read each other, however the statements are written", {
  # x[1..4]: a chain from N(5, 1) with steps of sd 0.5, whose end is seen with sd 1
  exact = dnorm(6, 5, sqrt(1 + 3*0.25 + 1), log = TRUE)
  chains = list(
    after = c("  for (t in 2:4) x[t] ~ norm(x[t - 1], 0.5)", "  x[1] ~ norm(5, 1)", "  y ~ norm(x[4], 1)"),
    backward = c("  for (t in 1:3) x[t] ~ norm(x[t + 1], 0.5)", "  x[4] ~ norm(5, 1)", "  y ~ norm(x[1], 1)"),
    mixed = c("  x[3] ~ norm(x[2], 0.5)", "  x[4] ~ norm(x[3], 0.5)", "  x[2] ~ norm(x[1], 0.5)", "  x[1] ~ norm(5, 1)", "  y ~ norm(x[4], 1)"),
    matrix = c("  for (t in 2:4) for (j in 1:2) x[t, j] ~ norm(x[t - 1, j], 0.5)", "  for (j in 1:2) x[1, j] ~ norm(5, 1)", "  y ~ norm(x[4, 2], 1)"),
    rows = c("  for (t in 2:4) x[t, ] ~ mvnorm(x[t - 1, ], [[0.25, 0], [0, 0.25]])", "  x[1, ] ~ mvnorm([5, 5], [[1, 0], [0, 1]])", "  y ~ norm(x[4, 2], 1)"))
  f = p_file("data { y = 6 }", "model {", "  x[1] ~ norm(x[2], 1)", "  x[2] ~ norm(x[1], 1)", "  y ~ norm(x[1], 1)", "}")
  expect_error(p_quiet(ilike::IS(ilike::compile(f), number_of_importance_points = 10, seed = 1)), "depend on each other in a cycle")
  for (name in names(chains))
  {
    if (name == "backward")
      skip_on_cran()
    r = ilike::compile(p_file("data { y = 6 }", "model {", chains[[name]], "}"))
    expect_lt(abs(as.numeric(p_quiet(ilike::IS(r, number_of_importance_points = 20000, seed = 1))) - exact), 0.03, label = name)
  }
})

# the determinant of gmrf's matrix was kept by the matrix's address, which an
# expression's temporary value has at every evaluation
test_that("gmrf with an expression as its matrix follows the expression", {
  r = ilike::compile(p_file("data { Q = [[2, -1], [-1, 2]]; y = [1, 1] }", "model {", "  tau ~ gamma(2, 2)", "  y ~ gmrf(tau * Q, 1)", "}"))
  Q = matrix(c(2, -1, -1, 2), 2)
  exact = function(tau) dgamma(tau, 2, 2, log = TRUE) - log(2*pi) + 0.5*log(det(tau*Q)) - 0.5*tau*sum(Q)
  for (tau in c(1, 4, 0.5, 4))
    expect_equal(ilike::evaluate_log(r, parameters = list(tau = tau)), exact(tau), tolerance = 1e-10)
})

test_that("gamma and lnorm priors in the simple form: one number, and their derivatives", {
  f = p_file("model {", "  x ~ gamma(3, 2)", "  u ~ lnorm(0.3, 0.8)", "  v ~ mvlnorm([0.1, -0.2], [[1, 0.3], [0.3, 0.5]])", "}")
  r = ilike::compile(f)
  at = list(x = 1.3, u = 0.7, v = c(0.6, 1.9))
  z = log(at$v) - c(0.1, -0.2)
  S = matrix(c(1, 0.3, 0.3, 0.5), 2)
  expect_equal(ilike::evaluate_log(r, parameters = at),
               dgamma(1.3, 3, 2, log = TRUE) + dlnorm(0.7, 0.3, 0.8, log = TRUE) - log(2*pi) - 0.5*log(det(S)) - sum(log(at$v)) - 0.5*sum(z*solve(S, z)),
               tolerance = 1e-10)
  g = function(v) as.vector(ilike:::evaluate_gradient_log(r, at, v))
  expect_equal(g("x"), 2/1.3 - 2, tolerance = 1e-10)
  expect_equal(g("u"), -(1 + (log(0.7) - 0.3)/0.64)/0.7, tolerance = 1e-10)
  expect_equal(g("v"), -(1 + solve(S, z))/at$v, tolerance = 1e-10)
  expect_lt(max(ilike::check_hessian(r, at)$error), 1e-6)
  # (a vector had a prior on its first element only)
  expect_error(ilike::evaluate_log(ilike::compile(p_file("model { x ~ gamma(2, 3) }")), parameters = list(x = c(1, 2, 3))), "is of one number, but x has 3 elements")
})

# annealing from a proposal needs the gradient of its log density in a gradient move
test_that("SMC annealed from a gamma, log-normal or two normal proposals, with langevin moves", {
  skip_on_cran()
  smc = function(model, proposal, moves)
  {
    f = p_file("data { y = 2 }", "model {", model, "}", "algorithm a {", proposal, moves, "  termination = iterations(2)",
               "  sequence = annealing(power, [0, 0.5, 1])", "  particles = 10000", "}")
    as.numeric(p_quiet(ilike::SMC(f, seed = 1)))
  }
  counts = c("  theta ~ gamma(3, 2)", "  y ~ pois(theta)")
  exact = dnbinom(2, 3, 2/3, log = TRUE)
  move = "  move m = metropolis_hastings(langevin(theta, 1, 0.3))"
  expect_lt(abs(smc(counts, "  proposal = gamma(theta, 2, 1)", move) - exact), 0.03)
  expect_lt(abs(smc(counts, "  proposal = lnorm(theta, 0, 1)", move) - exact), 0.03)
  two = c("  a ~ norm(0, 1)", "  b ~ norm(0, 1)", "  y ~ norm(a + b, 1)")
  expect_lt(abs(smc(two, c("  proposal = norm(a, 0.5, 1.2)", "  proposal = norm(b, 0.5, 1.2)"), "  move m = metropolis_hastings(langevin([a, b], diag(2), 0.5))") -
                dnorm(2, 0, sqrt(3), log = TRUE)), 0.03)
  # a proposal of the user's has no gradient: refused before the run
  own = c("cpp {", "Parameters draw(RandomNumberGenerator &rng) { return Parameters(\"theta\", rgamma(rng, 2.0, 1.0)); }",
          "double log_q(const Parameters &p) { return dgamma(p[\"theta\"][0], 2.0, 1.0); }", "}")
  f = p_file(own, "data { y = 2 }", "model {", counts, "}", "algorithm a {", "  proposal = density(simulate = cpp::draw, log = cpp::log_q)", move,
             "  termination = iterations(2)", "  sequence = annealing(power, [0, 0.5, 1])", "  particles = 100", "}")
  expect_error(p_quiet(ilike::SMC(f, seed = 1)), "has no gradient")
})

# densities at the edge of a support, and outside the whole numbers, against R's
test_that("densities at the edge of a support are R's", {
  r = ilike::compile(p_file("model {", "  u ~ norm(0, 1)", "  a ~ gamma(1, 2)", "  b ~ weibull(1, 2)", "  c ~ chisq(2)", "  d ~ beta(1, 3)", "  e ~ beta(3, 1)",
                            "  f ~ pois(0)", "  g ~ pois(3)", "  h ~ beta(u, 2)", "}"))
  at = function(...) ilike::evaluate_log(r, parameters = utils::modifyList(list(u = 1.5, a = 0, b = 0, c = 0, d = 0, e = 1, f = 0, g = 2, h = 0.4), list(...)))
  rest = dnorm(1.5, log = TRUE) + dpois(2, 3, log = TRUE) + dbeta(0.4, 1.5, 2, log = TRUE)
  expect_equal(at(), rest + dgamma(0, 1, 2, log = TRUE) + dweibull(0, 1, 2, log = TRUE) + dchisq(0, 2, log = TRUE) + dbeta(0, 1, 3, log = TRUE) +
                 dbeta(1, 3, 1, log = TRUE), tolerance = 1e-10)
  expect_equal(at(g = 2.5), -Inf)  # (not a whole number)
  expect_equal(at(u = -0.5), -Inf) # (not a beta distribution)
})

# x[1] on (0, 1) and x[2] on (0, 10): the first's support was taken for both
test_that("bridge_sampling with elements of different supports", {
  skip_on_cran()
  f = p_file("data { y = 8 }", "model {", "  x[1] ~ unif(0, 1)", "  x[2] ~ unif(0, 10)", "  y ~ norm(x[2], 1)", "}",
             "algorithm a {", "  move m = metropolis(norm_rw(x, 0.8), transform = auto)", "  termination = iterations(20000)", "}")
  r = ilike::compile(f)
  exact = log((pnorm(2) - pnorm(-8))/10)
  b = p_quiet(suppressWarnings(ilike::bridge_sampling(r, algorithm = "a", initial_values = list(list(x = c(0.5, 5))), seed = 1)))
  expect_lt(abs(b$Estimate - exact), 0.05)
})

# the same order in the draws of metropolis_hastings(prior(x)). Exact: x[4] ~
# N(5, 1.75) and y = 6 ~ N(x[4], 1), so x[4] | y ~ N(5 + 1.75/2.75, 1.75/2.75)
test_that("prior(x) as a proposal draws x in the order its elements read each other", {
  skip_on_cran()
  f = p_file("data { y = 6 }", "model {", "  for (t in 2:4) x[t] ~ norm(x[t - 1], 0.5)", "  x[1] ~ norm(5, 1)", "  y ~ norm(x[4], 1)", "}",
             "algorithm a {", "  move m = metropolis_hastings(prior(x))", "  termination = iterations(40000)", "}")
  d = tempfile()
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE))
  p_quiet(ilike::MCMC(f, results_name = "r", results_path = d, seed = 1, number_of_chains = 1, initial_values = list(list(x = rep(5, 4)))))
  o = ilike::load_mcmc_output(file.path(d, "r"))
  last = o$Value[o$Dimension == 4]
  expect_lt(abs(mean(last) - (5 + 1.75/2.75)), 0.05)
  expect_lt(abs(var(last) - 1.75/2.75), 0.06)
})

# categorical(p) and multinom(n, p) divide p by its sum, as their simulators and
# R's dmultinom do: the density, its derivatives and the sum over the values
test_that("categorical and multinom divide their probabilities by the sum", {
  w = c(0.7, 2.5, 1.3)
  r = ilike::compile(p_file("data { y = [1, 2, 2, 3]; n = [2, 1, 4] }", "model {", "  for (k in 1:3) w[k] ~ gamma(2, 1)", "  for (i in 1:4) y[i] ~ categorical(w)",
                            "  n ~ multinom(7, w)", "}"))
  exact = function(w) sum(dgamma(w, 2, 1, log = TRUE)) + sum(log(w[c(1, 2, 2, 3)]/sum(w))) + dmultinom(c(2, 1, 4), prob = w, log = TRUE)
  expect_equal(ilike::evaluate_log(r, parameters = list(w = w)), exact(w), tolerance = 1e-10)
  expect_equal(ilike::evaluate_log(r, parameters = list(w = c(-0.1, 1, 1))), -Inf)
  counts = c(1, 2, 1) + c(2, 1, 4)
  expect_equal(as.vector(ilike:::evaluate_gradient_log(r, list(w = w), "w")), 1/w - 1 + counts/w - 11/sum(w), tolerance = 1e-10)
  # in expressions, with second derivatives
  r = ilike::compile(p_file("data { y = [1, 2, 2]; n = [2, 1] }", "model {", "  a ~ norm(0, 1)", "  b ~ norm(0, 1)", "  for (i in 1:3) y[i] ~ categorical([exp(a), exp(b)])",
                            "  n ~ multinom(3, [exp(a), exp(b)])", "}"))
  at = list(a = 0.3, b = -0.4)
  p = exp(c(0.3, -0.4))
  expect_equal(ilike::evaluate_log(r, parameters = at), sum(dnorm(c(0.3, -0.4), log = TRUE)) + sum(log(p[c(1, 2, 2)]/sum(p))) + dmultinom(c(2, 1), prob = p, log = TRUE), tolerance = 1e-10)
  expect_lt(max(ilike::check_gradient(r, at)$error), 1e-7)
  expect_lt(max(ilike::check_hessian(r, at)$error), 1e-6)
  # summed out
  r = ilike::compile(p_file("data { y = [0.5, 2.0] }", "model {", "  a ~ norm(0, 1)", "  integrate z with enumeration", "  for (i in 1:2) z[i] ~ categorical([exp(a), 3])",
                            "  for (i in 1:2) y[i] ~ norm(2*z[i], 1)", "}"))
  q = c(exp(0.3), 3)/(exp(0.3) + 3)
  expect_equal(ilike::evaluate_log(r, parameters = list(a = 0.3)), dnorm(0.3, log = TRUE) + sum(log(sapply(c(0.5, 2), function(y) sum(q*dnorm(y, 2*(1:2), 1))))), tolerance = 1e-10)
  expect_lt(max(ilike::check_gradient(r, list(a = 0.3))$error), 1e-7)
})

# the same when a loop's length is a parameter: the elements to be drawn are
# known only once it is. y sees x[2], which is 0 when k = 1
test_that("the prior is drawn in the right order when a loop's length is a parameter", {
  p = c(0.2, 0.3, 0.5); y = 5.5
  # after: a chain up from x[1]. backward: down from x[3], to x[4 - k]
  exact = c(after = log(p[1]*dnorm(y, 0, 1) + (p[2] + p[3])*dnorm(y, 5, sqrt(1 + 0.01 + 1))),
            before = log(p[1]*dnorm(y, 0, 1) + (p[2] + p[3])*dnorm(y, 5, sqrt(1 + 0.01 + 1))),
            backward = log(p[1]*dnorm(y, 0, 1) + (p[2] + p[3])*dnorm(y, 5, sqrt(1 + 0.01 + 1))),
            split = dnorm(y, 5, sqrt(1 + 0.01 + 1), log = TRUE))
  models = list(
    after = c("  for (j in 2:k) x[j] ~ norm(x[j - 1], 0.1)", "  x[1] ~ norm(5, 1)"),
    before = c("  x[1] ~ norm(5, 1)", "  for (j in 2:k) x[j] ~ norm(x[j - 1], 0.1)"),
    backward = c("  for (j in (4 - k):2) x[j] ~ norm(x[j + 1], 0.1)", "  x[3] ~ norm(5, 1)"),
    # (x[1] and x[2] read x[3], and k, here 3 to 5, is drawn between x[3] and x[4..k])
    split = c("  for (j in 1:2) x[j] ~ norm(x[j + 1], 0.1)", "  x[3] ~ norm(5, 1)", "  for (j in 4:k) x[j] ~ norm(x[j - 1], 0.1)"))
  for (name in names(models))
  {
    f = p_file(paste0("data { y = ", y, " }"), "model {", if (name == "split") "  k ~ categorical([0, 0, 0.2, 0.3, 0.5])" else "  k ~ categorical([0.2, 0.3, 0.5])", models[[name]], "  y ~ norm(x[2], 1)", "}")
    z = p_quiet(ilike::IS(ilike::compile(f), number_of_importance_points = 40000, seed = 1))
    expect_lt(abs(as.numeric(z) - exact[[name]]), 0.03, label = name)
    unlink(f)
  }
})

# x[1] is on the real line, x[2] positive, x[3] in (0, 1): each on its own
# unbounded scale. The mode there and the evidence, from optim() in R
test_that("Laplace() puts elements with different supports each on its own scale, and refuses a discrete parameter", {
  f = p_file("data { y = 3 }", "model {", "  x[1] ~ norm(0, 1)", "  x[2] ~ gamma(3, 1)", "  x[3] ~ beta(2, 3)", "  y ~ norm(x[1] + x[2] + x[3], 1)", "}")
  L = ilike::Laplace(ilike::compile(f), initial_values = list(x = c(0, 3, 0.5)), draws = 0)
  target = function(z) dnorm(z[1], log = TRUE) + dgamma(exp(z[2]), 3, 1, log = TRUE) + z[2] + dbeta(plogis(z[3]), 2, 3, log = TRUE) +
    plogis(z[3], log.p = TRUE) + plogis(-z[3], log.p = TRUE) + dnorm(3, z[1] + exp(z[2]) + plogis(z[3]), 1, log = TRUE)
  o = optim(c(0, 1, 0), target, method = "BFGS", control = list(fnscale = -1, reltol = 1e-15, maxit = 1000), hessian = TRUE)
  expect_equal(as.numeric(L$mode_transformed), o$par, tolerance = 1e-4)
  expect_equal(as.numeric(L$log_evidence), o$value + 1.5*log(2*pi) - 0.5*log(det(-o$hessian)), tolerance = 1e-4)
  expect_equal(as.numeric(L$mode$x), c(o$par[1], exp(o$par[2]), plogis(o$par[3])), tolerance = 1e-4)
  unlink(f)
  for (prior in c("pois(3)", "bern(0.4)", "categorical([0.2, 0.8])"))
  {
    f = p_file("data { y = 1.2 }", "model {", paste("  k ~", prior), "  m ~ norm(0, 1)", "  y ~ norm(m + k, 1)", "}")
    r = ilike::compile(f)
    expect_error(ilike::Laplace(r, initial_values = list(k = 1, m = 0)), "Laplace: k is discrete", fixed = TRUE)
    expect_error(ilike::INLA(r, initial_values = list(k = 1, m = 0)), "INLA: k is discrete", fixed = TRUE)
    unlink(f)
  }
})

test_that("draws of beta and dirichlet with tiny parameters, and of large binomials and multinomials", {
  f = p_file("model {", "  a ~ beta(0.001, 0.003)", "  d ~ dirichlet([0.001, 0.002, 0.001])", "  few ~ binom(30, 0.4)", "  many ~ binom(200, 0.03)", "  m ~ multinom(60, [0.2, 0, 0.5, 0.3])", "}")
  name = basename(tempfile("draws_"))
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  n = 20000
  suppressMessages(ilike::IS(f, number_of_importance_points = n, seed = 1, results_name = name))
  x = ilike::load_smc_output(name)
  of = function(v, k = 1) x$Value[(x$ParameterName == v) & (x$Dimension == k)]
  # a share of two gamma draws that can both be too small for a double: it was NaN for a good part of them
  expect_false(anyNA(x$Value))
  expect_lt(abs(mean(of("a")) - 0.25), 5*sqrt(0.25*0.75/n))
  for (k in 1:3) expect_lt(abs(mean(of("d", k)) - c(0.25, 0.5, 0.25)[k]), 5*0.5/sqrt(n))
  expect_equal(of("d", 1) + of("d", 2) + of("d", 3), rep(1, n))
  # the mean and the variance, where the draw is a sum of coins (30) and where it is not
  moments = function(y, size, p) { expect_lt(abs(mean(y) - size*p), 5*sqrt(size*p*(1 - p)/n)); expect_lt(abs(var(y)/(size*p*(1 - p)) - 1), 0.06) }
  moments(of("few"), 30, 0.4)
  moments(of("many"), 200, 0.03)
  for (k in c(1, 3, 4)) moments(of("m", k), 60, c(0.2, 0, 0.5, 0.3)[k])
  expect_true(all(of("m", 2) == 0))
  expect_identical(of("m", 1) + of("m", 3) + of("m", 4), rep(60, n))
  expect_lt(abs(cov(of("m", 1), of("m", 3)) + 60*0.2*0.5), 0.35)
})

test_that("draws of vonmises with a huge concentration end, and lkj with a tiny shape has no NaN", {
  f = p_file("model {", "  a ~ vonmises(0.5, 1e18)", "  R ~ lkj(0.001, 2)", "  S ~ lkj(0.002, 3)", "}")
  name = basename(tempfile("draws_"))
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  n = 5000
  suppressWarnings(suppressMessages(ilike::IS(f, number_of_importance_points = n, seed = 1, results_name = name)))
  x = ilike::load_smc_output(name)
  of = function(v, k = 1) x$Value[(x$ParameterName == v) & (x$Dimension == k)]
  expect_false(anyNA(x$Value))
  z = (of("a") - 0.5)*1e9
  expect_lt(abs(mean(z)), 5/sqrt(n))
  expect_equal(var(z), 1, tolerance = 0.1)
  # (a correlation that is nearly always close to -1 or 1, each half of the time)
  expect_identical(of("R", 1), rep(1, n))
  expect_gt(mean(abs(of("R", 2)) > 0.99), 0.95)
  expect_lt(abs(mean(of("R", 2))), 5/sqrt(n))
})
