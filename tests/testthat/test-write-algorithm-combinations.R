# write_algorithm(): the less usual combinations. Coins in the moves that estimate a ratio, exchange behind a screen, the
# transforms of covariance and correlation matrices, the expanded-mean Langevin move, an independent proposal set from the
# particles, Laplace factors by differences, several categorical states, conditional SMC in an annealed move, and the
# couplings of hop, pcn and multinomial hmc. Each is worked out again from what the text says.

wlc_file = function(lines) { f = tempfile(fileext = ".ilike"); writeLines(lines, f); f }
wlc_written = function(text, expected)
{
  expect_length(attr(text, "not_described"), 0)
  for (e in expected)
    expect_match(text, e, fixed = TRUE)
}
# the points after one use of the move, by n chains from the same point
wlc_one_step = function(f, start, n, seed = 1)
{
  name = basename(tempfile("wlc"))
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = name, seed = seed, number_of_chains = n, initial_values = rep(list(start), n))
  o = ilike::load_mcmc_output(name)
  o[o$Iteration == max(o$Iteration), ]
}
wlc_text = function(f, start) ilike::write_algorithm(ilike::MCMC(f, initial_values = list(start)), format = "markdown")
wlc_near = function(x, p, n, k = 4) expect_lt(abs(x - p), k * sqrt(p * (1 - p) / n))

test_that("coins in involutions and averaged moves are written, and the decision is that of the text", {
  skip_on_cran()
  coin = function(p) c("cpp {", "double zero(const Parameters &parameters, const Data &data) { return 0.0; }",
                       paste0("bool flip(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data) { double t = parameters[\"theta\"][0]; return runif(rng) < ", p, "; }"))
  L = function(t) 0.5 * (1 + exp(-t^2))
  f = wlc_file(c("model {", "  theta ~ norm(0, 1)", "  factor c = bernoulli_factory(flip = cpp::flip, log_bound = cpp::zero)", "}", coin("0.5*(1.0 + std::exp(-t*t))"),
                 "Parameters draw_v(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data) { return Parameters(\"v\", rnorm(rng, 0.0, 1.0)); }",
                 "double log_v(const Parameters &parameters, const Data &data) { return dnorm(parameters[\"v\"][0], 0.0, 1.0); }",
                 "Parameters walk(const Parameters &parameters, const Data &data) { double t = parameters[\"theta\"][0], v = parameters[\"v\"][0];",
                 "  Parameters out; out[\"theta\"] = arma::mat(1, 1, arma::fill::value(t + v)); out[\"v\"] = arma::mat(1, 1, arma::fill::value(-v)); return out; }", "}",
                 "algorithm mcmc {", "  move m = involution(theta, auxiliary = cpp::draw_v, log_auxiliary = cpp::log_v, map = cpp::walk, accept = barker)", "  termination = iterations(1)", "}"))
  wlc_written(wlc_text(f, list(theta = 0.3)), c("Accept or reject $\\theta'$ as described below", "two-coin algorithm", "If the proposal is accepted, $\\theta \\leftarrow \\theta'$"))
  n = 4000
  o = wlc_one_step(f, list(theta = 0.3), n)$Value
  R = function(v) dnorm(0.3 + v) * L(0.3 + v) / (dnorm(0.3) * L(0.3))
  accept = integrate(function(v) dnorm(v) * R(v) / (1 + R(v)), -8, 8)$value
  wlc_near(mean(o != 0.3), accept, n)
  expect_gt(abs(accept - integrate(function(v) dnorm(v) * { r = dnorm(0.3 + v) / dnorm(0.3); r / (1 + r) }, -8, 8)$value), 8 * sqrt(0.25 / n) / 4)

  y = c(0.4, 1.9)
  f = wlc_file(c("data { y = [0.4, 1.9] }", "model {", "  theta ~ norm(0, 2)", "  for (t in 1:2) z[t] ~ norm(theta, 1)", "  for (t in 1:2) y[t] ~ norm(z[t], 1)", "  factor c = bernoulli_factory(flip = cpp::flip, log_bound = cpp::zero)", "}",
                 coin("0.5*(1.0 + std::exp(-t*t))"), "}", "algorithm mcmc {", "  move m = averaged(norm_rw(theta, 1), latent = z, points = 3, accept = barker)", "  termination = iterations(1)", "}"))
  start = list(theta = 0.5, z = c(1, -0.5))
  wlc_written(wlc_text(f, start), c("two-coin algorithm", "If the proposal is accepted, $\\left(\\theta, z\\right) \\leftarrow \\left(\\theta', z'\\right)$"))
  o = wlc_one_step(f, start, n)
  moved = o$Value[o$ParameterName == "theta"] != 0.5
  # the text: candidates from the prior of z given psi, weights omega, and r; the coin then gives r L(theta') / L(theta)
  set.seed(3)
  one = function()
  {
    t1 = rnorm(1, 0.5, 1)
    psi = if (runif(1) < 0.5) t1 else 0.5
    log_r = dnorm(t1, 0, 2, TRUE) - dnorm(0.5, 0, 2, TRUE) + sum(dnorm(start$z, t1, 1, TRUE) - dnorm(start$z, 0.5, 1, TRUE))
    for (j in 1:2)
    {
      v = c(start$z[j], rnorm(2, psi, 1))
      w = function(b) sum(dnorm(v, b) * dnorm(y[j], v) / dnorm(v, psi)) / (dnorm(v[1], b) * dnorm(y[j], v[1]) / dnorm(v[1], psi))
      log_r = log_r + log(w(t1)) - log(w(0.5))
    }
    r = exp(log_r) * L(t1) / L(0.5)
    r / (1 + r)
  }
  p = mean(replicate(20000, one()))
  wlc_near(mean(moved), p, n)
  # moves that cannot use a coin
  g = sub("averaged\\(norm_rw\\(theta, 1\\), latent = z, points = 3", "multiple_try(norm_rw(theta, 1), tries = 3", readLines(f))
  expect_error(wlc_text(wlc_file(g), start), "would stop|sums the target")
})

test_that("an exchange move behind a screen, and one with a coin, accept as often as the text says", {
  skip_on_cran()
  # a field of three sites in a line
  S = as.matrix(expand.grid(rep(list(1:3), 3))); A = (S[, 1] == S[, 2]) + (S[, 2] == S[, 3])
  lines = function(extra, move, cpp) c("data { nb = [[2, 0], [1, 3], [2, 0]]; nn = [1, 2, 1]; x = [1, 1, 2] }", "model {", "  beta ~ unif(0, 3)", "  x ~ potts(beta, 3, nb, nn)", extra, "}", "cpp {", cpp, "}",
                                     "algorithm mcmc {", paste0("  move b = exchange(norm_rw(beta, 1), simulate = exact, ", move, ")"), "  termination = iterations(1)", "}")
  b0 = 1; n = 4000
  law = function(b) exp(b * A) / sum(exp(b * A))
  expected = function(alpha) integrate(Vectorize(function(b) if ((b <= 0) || (b >= 3)) 0 else dnorm(b, b0, 1) * alpha(b)), 0, 3)$value
  ratio = function(b) exp((b - b0) * 1 + (b0 - b) * A) # (e is q(u | b0) / q(u | b), unnormalised)
  f = wlc_file(lines("  surrogate approx = cpp::approx", "screen = [approx]", "double approx(const Parameters &parameters, const Data &data) { return dnorm(parameters[\"beta\"][0], 0.8, 0.6); }"))
  text = wlc_text(f, list(beta = b0))
  wlc_written(text, c("The exchange algorithm", "Delayed acceptance", "\\, e", "the draws for it are made only for a proposal that has passed the others"))
  G = function(b) dnorm(b, 0.8, 0.6) / dnorm(b0, 0.8, 0.6)
  p = expected(function(b) min(1, G(b)) * sum(law(b) * pmin(1, ratio(b) / G(b))))
  wlc_near(mean(wlc_one_step(f, list(beta = b0), n)$Value != b0), p, n)
  f = wlc_file(lines("  factor c = bernoulli_factory(flip = cpp::flip, log_bound = cpp::zero)", "accept = barker",
                     c("double zero(const Parameters &parameters, const Data &data) { return 0.0; }", "bool flip(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data) { return runif(rng) < std::exp(-parameters[\"beta\"][0]); }")))
  wlc_written(wlc_text(f, list(beta = b0)), c("The exchange algorithm", "two-coin algorithm"))
  p = expected(function(b) { r = ratio(b) * exp(b0 - b); sum(law(b) * r / (1 + r)) })
  wlc_near(mean(wlc_one_step(f, list(beta = b0), n)$Value != b0), p, n)
})

test_that("moves on the transformed scale of a covariance and a correlation matrix make the steps in the text", {
  skip_on_cran()
  n = 3000
  check = function(model, name, start, kind, target)
  {
    f = wlc_file(c("model {", paste0("  ", model), "}", "algorithm mcmc {", paste0("  move m = metropolis(mvnorm_rw(", name, ", [[0.09, 0, 0], [0, 0.09, 0], [0, 0, 0.09]], 1), transform = [", kind, "(", name, ")])"), "  termination = iterations(1)", "}"))
    text = wlc_text(f, setNames(list(start), name))
    wlc_written(text, c("\\text{ column by column}", if (kind == "cov") "l_{ii} = \\log L_{ii}" else "\\operatorname{artanh}"))
    o = wlc_one_step(f, setNames(list(start), name), n)
    p = nrow(start)
    X = array(o$Value[order(o$Chain, o$Dimension)], c(p, p, n))
    forward = function(M)
    {
      L = t(chol(M))
      if (kind == "cov") { diag(L) = log(diag(L)); return(L[lower.tri(L, TRUE)]) }
      z = numeric(0)
      for (j in 1:(p - 1)) for (i in (j + 1):p) z = c(z, atanh(L[i, j] / sqrt(1 - sum(L[i, seq_len(j - 1)]^2))))
      z
    }
    moved = apply(X, 3, function(M) max(abs(M - start)) > 1e-9)
    # accepted steps, seen on the scale of the text; the text's own chain beside them
    z0 = forward(start)
    back = function(z)
    {
      L = matrix(0, p, p)
      if (kind == "cov") { L[lower.tri(L, TRUE)] = z; diag(L) = exp(diag(L)) } else
      {
        k = 0
        for (j in 1:p) { L[j, j] = sqrt(1 - sum(L[j, seq_len(j - 1)]^2)); if (j < p) for (i in (j + 1):p) { k = k + 1; L[i, j] = tanh(z[k]) * sqrt(1 - sum(L[i, seq_len(j - 1)]^2)) } }
      }
      L %*% t(L)
    }
    free = if (kind == "cov") lower.tri(start, TRUE) else lower.tri(start)
    log_jacobian = function(z) { h = 1e-5; J = sapply(seq_along(z), function(i) { e = replace(numeric(length(z)), i, h); (back(z + e)[free] - back(z - e)[free]) / (2 * h) }); log(abs(det(matrix(J, length(z))))) }
    set.seed(5)
    own = replicate(6000, { z = z0 + rnorm(length(z0), 0, 0.3); c(min(1, exp(target(back(z)) - target(start) + log_jacobian(z) - log_jacobian(z0))), z) })
    wlc_near(mean(moved), mean(own[1, ]), n, 5)
    Z = matrix(apply(X[, , moved], 3, forward), length(z0))
    for (i in seq_along(z0))
      expect_lt(abs(mean(Z[i, ]) - weighted.mean(own[1 + i, ], own[1, ])), 5 * 0.3 / sqrt(sum(moved)) * 1.3)
  }
  Sigma = matrix(c(1.2, 0.4, 0.4, 0.8), 2)
  check("S ~ invwishart(5, [[1, 0], [0, 1]])", "S", Sigma, "cov", function(M) -0.5 * (5 + 2 + 1) * log(det(M)) - 0.5 * sum(diag(solve(M))))
  C = matrix(c(1, 0.3, -0.2, 0.3, 1, 0.4, -0.2, 0.4, 1), 3)
  check("R ~ lkj(2, 3)", "R", C, "corr", function(M) log(det(M)))
})

test_that("the expanded-mean Langevin step and its density are those in the text", {
  skip_on_cran()
  f = wlc_file(c("model {", "  for (k in 1:2) th[k] ~ gamma(1.5, 1)", "}", "algorithm mcmc {", "  move m = metropolis_hastings(langevin(th, 1, 0.8, metric = expanded_mean))", "  termination = iterations(1)", "}"))
  start = list(th = c(0.2, 1.5)); n = 4000
  wlc_written(wlc_text(f, start), c("\\left|\\mu\\left(\\mathrm{th}\\right)_{i}", "Patterson and Teh, 2013"))
  o = wlc_one_step(f, start, n)
  o = matrix(o$Value[order(o$Chain, o$Dimension)], ncol = 2, byrow = TRUE)
  s = 0.8
  g = function(x) 0.5 / x - 1
  mu = function(x) x + s / 2 * (x * g(x) + 1)
  log_q = function(y, x) sum(log(dnorm(y, mu(x), sqrt(s * x)) + dnorm(-y, mu(x), sqrt(s * x))))
  set.seed(2)
  own = replicate(20000, { x = start$th; y = abs(mu(x) + sqrt(s * x) * rnorm(2)); c(min(1, exp(sum(dgamma(y, 1.5, 1, log = TRUE) - dgamma(x, 1.5, 1, log = TRUE)) + log_q(x, y) - log_q(y, x))), y) })
  moved = o[, 1] != 0.2
  wlc_near(mean(moved), mean(own[1, ]), n, 5)
  keep = runif(ncol(own)) < own[1, ]
  for (i in 1:2)
    expect_gt(suppressWarnings(ks.test(o[moved, i], own[1 + i, keep]))$p.value, 1e-4)
})

test_that("an independent proposal is set from the particles as the text says", {
  f = wlc_file(c("model {", "  theta ~ norm(3, 0.5)", "  factor l += -0.001 * theta^2", "}", "algorithm smc {", "  move m = independent_mh(mvnorm(theta, 60, 1), smc_adapt = gaussian())", "  termination = iterations(1)", "  sequence = annealing(power, [0, 0.5, 1])", "}"))
  wlc_written(ilike::write_algorithm(ilike::SMC(f, number_of_particles = 500), format = "markdown"), c("$m$ is set to the weighted mean", "$C$ is set from the weighted particles"))
  name = basename(tempfile("wlc")); on.exit(unlink(name, recursive = TRUE))
  ilike::SMC(suppressMessages(ilike::compile(f)), results_name = name, number_of_particles = 500, seed = 1)
  o = ilike::load_smc_output(name)
  # with the proposal of the file, at 60, nothing would move: with that of the text nearly every particle does
  first = o$Value[o$Target == min(o$Target)]; last = o$Value[o$Target == max(o$Target)]
  expect_gt(mean(!(last %in% first)), 0.9)
  expect_lt(abs(mean(last) - 3), 0.1)
})

test_that("Laplace with second derivatives by differences, and several categorical states, are the text's", {
  y = c(1, 0, 3)
  dir = tempfile(); dir.create(dir)
  f = wlc_file(c("data { y = [1, 0, 3] }", "model {", "  s ~ norm(0, 1)", "  for (i in 1:3) x[i] ~ norm(s, 1)", "  for (i in 1:3) y[i] ~ pois(exp(x[i]))", "  integrate x with laplace(hessian = differences)", "}", "algorithm mcmc {", "  move m = metropolis(norm_rw(s, 0.5))", "  termination = iterations(1)", "}"))
  wlc_written(wlc_text(f, list(s = 0.2)), c("$H$ is found by differences of the gradient", "10^{-5}", "that of L-BFGS"))
  log_h = function(x) sum(dnorm(x, 0.2, 1, log = TRUE) + dpois(y, exp(x), log = TRUE))
  mode = vapply(y, function(v) uniroot(function(x) v - exp(x) - (x - 0.2), c(-5, 5), tol = 1e-12)$root, 1)
  gradient = function(x) y - exp(x) - (x - 0.2)
  h = 1e-5 * pmax(1, abs(mode))
  P = -(gradient(mode + h) - gradient(mode - h)) / (2 * h)
  value = log_h(mode) + 1.5 * log(2 * pi) - 0.5 * sum(log(P)) + dnorm(0.2, log = TRUE)
  expect_equal(suppressMessages(ilike::evaluate_log(ilike::compile(f), parameters = list(s = 0.2))), value, tolerance = 1e-7)

  writeLines(c("model {", "  x ~ categorical([0.6, 0.4])", "  v ~ categorical([0.5, 0.5])", "  transition x = categorical(matrix = [[1 - a, a], [a, 1 - a]])", "  transition v = categorical(matrix = [[0.8, 0.2], [0.3, 0.7]])",
               "  factor obs = density(log = cpp::e)", "  time = ssm(i, 0, 2, t, 0, dt, 1, 1)", "}", "cpp {", "double e(const Parameters &parameters, const Data &data) { return dnorm(data[\"y\"][0], parameters[\"x\"][0] + 2.0*parameters[\"v\"][0], 1.0); }", "}"), file.path(dir, "in.ilike"))
  writeLines(c('import "in.ilike" as inner', "data { y = [3.1, 4.4, 5.8] }", "model {", "  a ~ unif(0, 1)", "  factor lik = forward(inner)", "}", "algorithm mcmc {", "  move m = metropolis(norm_rw(a, 0.1))", "  termination = iterations(1)", "}"), file.path(dir, "out.ilike"))
  f = file.path(dir, "out.ilike")
  wlc_written(wlc_text(f, list(a = 0.2)), c("P^{\\left(1\\right)}_{jk}", "P^{\\left(2\\right)}_{jk}"))
  G = as.matrix(expand.grid(rep(list(1:2), 6))); X = G[, 1:3]; V = G[, 4:6]
  P1 = matrix(c(0.8, 0.2, 0.2, 0.8), 2); P2 = matrix(c(0.8, 0.3, 0.2, 0.7), 2); obs = c(3.1, 4.4, 5.8)
  l = c(0.6, 0.4)[X[, 1]] * 0.5 * P1[X[, 1:2]] * P1[X[, 2:3]] * P2[V[, 1:2]] * P2[V[, 2:3]]
  for (t in 1:3) l = l * dnorm(obs[t], X[, t] + 2 * V[, t])
  expect_equal(suppressMessages(ilike::evaluate_log(ilike::compile(f), parameters = list(a = 0.2))), log(sum(l)), tolerance = 1e-8)
})

test_that("conditional SMC as the kernel of an annealed move is written", {
  dir = tempfile(); dir.create(dir)
  file.copy(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"), file.path(dir, "inner.ilike"))
  writeLines(c('import "inner.ilike" as inner', "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ unif(0, 1)", "  factor latent = ssm(inner, path = x)", "}", "algorithm mcmc {", "  move m1 = conditional_smc(x, particles = 5, path = ancestor_sampling)",
               "  move m2 = annealed(norm_rw(a, 0.3), bridges = 2, kernel = m1)", "  termination = iterations(2)", "}"), file.path(dir, "out.ilike"))
  wlc_written(wlc_text(file.path(dir, "out.ilike"), list(a = 0.5, x = matrix(0, 5, 1))), c("move $x'$ by one use of move 1, with $\\rho_{k}$ as the target", "\\rho_{k}\\left(x\\right)"))
})

test_that("the couplings of hop, pcn, pcn_mala and multinomial hmc are written, and the chains meet as often as the text says", {
  skip_on_cran()
  # one element: the target is so flat that nearly every proposal is accepted, and the first coupled step is from (x_1, y_0)
  run = function(move, sd)
  {
    f = wlc_file(c("model {", paste0("  th ~ norm(0, ", sd, ")"), "}", "algorithm u {", paste0("  move m", seq_along(move), " = ", move), "}"))
    name = basename(tempfile("wlc")); on.exit(unlink(name, recursive = TRUE))
    text = ilike::write_algorithm(ilike::unbiased_MCMC(f, algorithm = "u", initial_values = list(list(th = 1))), format = "markdown")
    r = suppressWarnings(ilike::unbiased_MCMC(f, algorithm = "u", results_name = name, pairs = 3000, initial_values = list(list(th = 1)), seed = 4, cap = 2))
    o = suppressWarnings(ilike::load_unbiased_mcmc_output(name, nonzero = FALSE, capped = "truncate"))
    list(text = text, x1 = o$Value[(o$Chain == "X") & (o$Time == 1)], met = !is.na(r$MeetingTime))
  }
  # the probability that both chains take the same value: the integral of the smaller of q_x min(1, R) and q_y min(1, R)
  meet = function(x1, q, target)
  {
    grid = seq(-25, 25, length.out = 4001)
    acc = function(from) { r = exp(target(grid) - target(from) + log(q(from, grid)) - log(q(grid, from))); pmin(1, ifelse(is.finite(r), r, 0)) }
    y = acc(1)
    vapply(x1, function(x) if (x == 1) NA_real_ else sum(pmin(q(grid, x), q(grid, 1)) * pmin(acc(x), y)) * diff(grid[1:2]), 1)
  }
  check = function(r, q, target, expected)
  {
    wlc_written(r$text, expected)
    p = meet(r$x1, q, target)
    ok = !is.na(p)
    expect_gt(sum(ok), 500)
    expect_lt(abs(mean(r$met[ok]) - mean(p[ok])), 4 * sqrt(0.25 / sum(ok)))
  }
  normal = function(sd) function(v) dnorm(v, 0, sd, log = TRUE)
  check(run("metropolis_hastings(pcn(th, 0, 4, 0.6))", 3), function(to, from) dnorm(to, 0.6 * from, sqrt((1 - 0.36) * 4)), normal(3), c("by `reflection` (default)", "\\left(1 - \\rho^{2}\\right) C", "$\\nu$ the mean of the proposal above"))
  d = 0.7
  check(run("metropolis_hastings(pcn_mala(th, 0, 4, 0.7))", 3), function(to, from) dnorm(to, (2 - d) / (2 + d) * from + 2 * d / (2 + d) * (-4 * from / 9 + from), sqrt(8 * d * 4) / (2 + d)), normal(3), c("by `reflection` (default)", "\\frac{8 \\delta}{\\left(2 + \\delta\\right)^{2}} \\, S_{0}"))
  # (one element: e e' = 1, so the variance is lambda^2 / r^2)
  hop = function(to, from) dnorm(to, from, 2 / pmax(1, abs(from / 9)))
  check(run("metropolis_hastings(hop(th, 2, 1))", 3), hop, normal(3), "by `maximal` (default)")
  g = run("metropolis_hastings(hop(th, 2, 1), coupling = gcrn(switch = 0.5))", 3)
  wlc_written(g$text, c("by `gcrn`", "S_{x} = L_{x} L_{x}^{\\top}", "use the maximal coupling"))
  far = abs(g$x1 - 1) / 2 > 0.6
  expect_gt(sum(far), 200)
  expect_equal(sum(g$met[far]), 0)
  expect_gt(sum(g$met[!far & (g$x1 != 1)]), 100)
  wlc_written(run(c("metropolis_hastings(hmc(th, step = 0.5, steps = 4, sampling = multinomial), coupling = w2)", "metropolis(norm_rw(th, 1))"), 3)$text, c("by `w2`", "with probability $P_{ij} / p_{i}$"))
})

test_that("unadjusted hmc is written, and its steps have the distribution in the text", {
  skip_on_cran()
  f = wlc_file(c("model {", "  th ~ norm(0, 1)", "}", "algorithm mcmc {", "  move m = unadjusted(hmc(th, step = 1.3, steps = 2))", "  termination = iterations(1)", "}"))
  text = wlc_text(f, list(th = 1.5))
  wlc_written(text, c("The proposal is always taken", "x_{L}", "If a value along the way is not finite"))
  expect_false(grepl("H\\left(", text, fixed = TRUE))
  # the end of the trajectory is linear in x_0 and r_0
  M = matrix(c(1, 0, 0, 1), 2)
  half = matrix(c(1, -0.65, 0, 1), 2); drift = matrix(c(1, 0, 1.3, 1), 2)
  for (l in 1:2) M = half %*% drift %*% half %*% M
  x = wlc_one_step(f, list(th = 1.5), 4000)$Value
  expect_gt(ks.test(x, "pnorm", M[1, 1] * 1.5, abs(M[1, 2]))$p.value, 1e-4)
  # (not that of the exact flow, which has no error)
  expect_lt(ks.test(x, "pnorm", cos(2.6) * 1.5, abs(sin(2.6)))$p.value, 1e-4)
})

test_that("an importance sampling estimate outside a sequence of data is written, and drawn once for each point", {
  f = wlc_file(c("data { y = [0.3, 1.1]; u = [0.5] }", "model {", "  t ~ norm(0, 1)", "  for (i in 1:2) y[i] ~ norm(t, 1)", "  z ~ norm(t, 1)", "  u[1] ~ norm(z, 1)", "  integrate z with is(points = 50)", "}",
                 "algorithm smc {", "  move m = metropolis(norm_rw(t, 1))", "  termination = iterations(2)", "  sequence = data(fraction, [0, 0.5, 1], factors = [y])", "}"))
  text = ilike::write_algorithm(ilike::SMC(f, number_of_particles = 100), format = "markdown")
  wlc_written(text, c("The importance sampling that estimates", "n = 1, \\ldots, 50$"))
  expect_false(grepl("are drawn once and kept from one target to the next", text, fixed = TRUE))
})
