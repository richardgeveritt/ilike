# write_algorithm(): khat() and all_of() as the rules of SMC, the proximal Langevin
# proposal, choose([...]), adapted hug and hop, sums over hidden states of several
# parts, simulations that share their random numbers, and warm starts of a policy.
# Each is computed or simulated here from the text, and compared with the engine.

wao_text = function(call, expected)
{
  text = eval(substitute(ilike::write_algorithm(call, format = "markdown")), parent.frame())
  expect_length(attr(text, "not_described"), 0)
  for (e in expected)
    expect_match(text, e, fixed = TRUE)
  text
}
wao_file = function(lines) { f = tempfile(fileext = ".ilike"); writeLines(lines, f); f }
# a function run in a folder of its own
wao_in_folder = function(f) { d = tempfile(); dir.create(d); old = setwd(d); on.exit(setwd(old)); f() }
wao_distance = function(a, b)
{
  at = sort(unique(c(a, b)))
  max(abs(ecdf(a)(at) - ecdf(b)(at))) / sqrt(1 / length(a) + 1 / length(b))
}

# the Pareto shape as the section of the text defines it (NA: it does not exist)
wao_shape = function(v, p = rep(1, length(v)))
{
  keep = (v > 0) & (p > 0)
  v = v[keep]; p = p[keep] / sum(p[keep])
  S = 1 / sum(p^2)
  M = ceiling(min(0.2 * S, 3 * sqrt(S)) - 1e-9)
  if (M < 5) return(NA)
  o = order(-v); v = v[o]; p = p[o]
  N = which(cumsum(p) >= M / S - 1e-9)[1]
  if (is.na(N) || (N == length(v))) return(NA)
  x = rev(v[1:N] / v[1] - v[N + 1] / v[1]); q = rev(p[1:N] / sum(p[1:N])); n = 1 / sum(q^2)
  if (x[N] == 0) return(-Inf)
  m = 30 + floor(sqrt(n) + 1e-9)
  star = x[which(cumsum(q) >= floor(n / 4 + 1 / 2) / n - 1e-9)[1]]
  theta = 1 / x[N] + (1 - sqrt(m / (1:m - 1 / 2))) / (3 * star)
  kappa = vapply(theta, function(t) sum(q * log(1 - t * x)), 1)
  L = n * (log(-theta / kappa) - kappa - 1)
  e = exp(L - max(L))
  t = sum(theta * e) / sum(e)
  (n * sum(q * log(1 - t * x)) + 5) / (n + 10)
}

test_that("khat and all_of choose the targets and the resampling as in the text", {
  set.seed(4)
  for (r in 1:5)
  {
    v = exp(rnorm(300, 0, r / 2)); W = rexp(300)^2; W[1:9] = 0; v[20:25] = 0
    expect_equal(wao_shape(v), ilike:::do_pareto_k_hat(log(v)), tolerance = 1e-8)
    expect_equal(wao_shape(v, W), ilike:::do_weighted_pareto_k_hat(log(v), log(W / sum(W))), tolerance = 1e-8)
  }
  model = function(target, resampling) wao_file(c("data { y = [1.5, 2.1, 0.7, 1.9] }", "model {", "  t ~ norm(0, 6)", "  for (i in 1:4) y[i] ~ norm(t, 0.5)", "}",
    "algorithm smc {", "  move m = metropolis(norm_rw(t, 0.3))", "  sequence = annealing(power, [0, 1])", paste("  target =", target), paste("  resampling =", resampling), "}"))
  wao_text(SMC(model("khat(0.5)", "khat(0.6)"), number_of_particles = 400, results_name = "x"),
           c("the Pareto shape of the weights, $\\hat{k}\\left(W\\right)$, described below, is above $0.6$, or does not exist", "exists and is at most $0.5$", "## The Pareto shape"))
  both = model("all_of(khat(0.5), cess(0.6))", "all_of(ess(0.5), khat(0.6))")
  wao_text(SMC(both, number_of_particles = 400, results_name = "x"), c("is less than $0.5 \\, P$; or if the Pareto shape", "is at most $0.5$, and the conditional effective sample size"))
  expect_false(grepl("The Pareto shape", ilike::write_algorithm(SMC(model("cess(0.6)", "ess(0.5)"), number_of_particles = 400, results_name = "x"), format = "markdown")))

  # the run: each stored generation has the weights W after the reweighting, so the rule for resampling says what
  # weights the next one starts from, and the step to it gives both the shape and the conditional effective sample size
  y = c(1.5, 2.1, 0.7, 1.9)
  o = wao_in_folder(function() { ilike::SMC(both, number_of_particles = 400, results_name = "out", seed = 3); ilike::load_smc_output("out") })
  power = as.numeric(sub("power=([^;]*);", "\\1", vapply(split(o$TargetParameters, o$Target), function(x) x[1], "")))
  expect_gt(length(power), 3)
  reached = vapply(seq_along(power)[-1], function(k)
  {
    g = o[o$Target == sort(unique(o$Target))[k], ]
    W = exp(g$LogWeight - max(g$LogWeight)); W = W / sum(W)
    l = vapply(g$Value, function(t) sum(dnorm(y, t, 0.5, log = TRUE)), 1)
    # (the particles of this generation carry the weights of the step to it, times those before if it was not resampled)
    w = exp((power[k] - power[k - 1]) * (l - max(l)))
    before = W / w; before = before / sum(before)
    resampled = max(abs(before - 1 / 400)) < 1e-6
    p = sort(unique(o$Target))[k - 1]
    h = o[o$Target == p, ]; V = exp(h$LogWeight - max(h$LogWeight)); V = V / sum(V)
    shape = wao_shape(V)
    expect_equal(resampled, (1 / sum(V^2) < 200) || is.na(shape) || (shape > 0.6))
    # (both rules hold at the target, and one of them only just, unless it is the last)
    a = 0.5 - wao_shape(w, before); b = sum(before * w)^2 / sum(before * w^2) - 0.6
    expect_true((a > -1e-4) && (b > -1e-4))
    min(a, b)
  }, 1)
  expect_true(all(abs(reached[-length(reached)]) < 1e-3))
})

test_that("the proximal Langevin proposal is the one in the text", {
  skip_on_cran()
  f = wao_file(c("data { y = 0.8 }", "model {", "  t ~ laplace(0.1, 0.5)", "  y ~ norm(t, 1)", "}", "algorithm mcmc {", "  move m = metropolis_hastings(langevin(t, [[1.5]], 0.6, prox = prior))", "  termination = iterations(1)", "}"))
  recipe = suppressMessages(ilike::compile(f))
  wao_text(MCMC(recipe, initial_values = list(list(t = 0.6))), c("\\operatorname{prox}_{\\lambda}", "\\lambda_{i} &= \\frac{s}{2} \\, C_{i i}", "Pereyra, 2016"))
  C = 1.5; s = 0.6; h = function(u) abs(u - 0.1) / 0.5
  lp = function(t) -h(t) + dnorm(0.8, t, 1, log = TRUE)
  mean_of = function(t)
  {
    v = t + s / 2 * C * (0.8 - t); lambda = s / 2 * C
    optimize(function(u) h(u) + (u - v)^2 / (2 * lambda), c(-5, 5), tol = 1e-9)$minimum
  }
  grid = seq(-8, 8, length = 1601); m = vapply(grid, mean_of, 1); at = approxfun(grid, m)
  set.seed(2)
  simulate = function(mean_at) replicate(40000, { y = rnorm(1, mean_at(0.6), sqrt(s * C)); if (runif(1) < exp(lp(y) - lp(0.6) + dnorm(0.6, mean_at(y), sqrt(s * C), log = TRUE) - dnorm(y, mean_at(0.6), sqrt(s * C), log = TRUE))) y else 0.6 })
  engine = wao_in_folder(function() { ilike::MCMC(recipe, results_name = "out", number_of_chains = 40000, initial_values = rep(list(list(t = 0.6)), 40000), seed = 5)
    o = ilike::load_mcmc_output("out"); o$Value[(o$ParameterName == "t") & (o$Iteration == max(o$Iteration))] })
  expect_lt(wao_distance(engine, simulate(at)), 1.95)
  # (with the gradient of the whole target in its place it is another move)
  expect_gt(wao_distance(engine, simulate(function(t) t + s / 2 * C * (0.8 - t - sign(t - 0.1) / 0.5))), 3)
})

test_that("choose gives each particle a proposal as in the text", {
  skip_on_cran()
  f = wao_file(c("data { y = 1 }", "model {", "  t ~ norm(0, 1)", "  y ~ norm(t, 0.5)", "}", "algorithm smc {",
    "  move m = metropolis_hastings(choose([norm_rw(t, 0.4), langevin(t, 1, 0.8), hmc(t, step = 0.3, steps = 3)], change = 0.2))", "  termination = iterations(2)", "  sequence = annealing(power, [0, 0.3, 0.6, 1])", "}"))
  recipe = suppressMessages(ilike::compile(f))
  wao_text(SMC(recipe, number_of_particles = 300, results_name = "x"), c("The move has 3 proposals", "$d = \\left(1, 2, 4\\right)$", "with probability $0.2$, change $\\iota_{i}$"))
  P = 300; powers = c(0, 0.3, 0.6, 1)
  one = function(cost)
  {
    X = rnorm(P); W = rep(1 / P, P); share = NULL
    for (k in 2:3)
    {
      W = W * dnorm(1, X, 0.5)^(powers[k] - powers[k - 1]); W = W / sum(W)
      V = sum(W * (X - sum(W * X))^2)
      X = X[findInterval((1:P - 1 + runif(P)) / P, cumsum(W), left.open = TRUE) + 1]; W = rep(1 / P, P)
      if (k == 2) z = sample.int(3, P, TRUE) else
      {
        omega = Lambda / sum(Lambda)
        z = sample(z[findInterval((1:P - 1 + runif(1)) / P, cumsum(omega), left.open = TRUE) + 1])
        other = runif(P) < 0.2
        z[other] = (z[other] - 1 + sample.int(2, sum(other), TRUE)) %% 3 + 1
        share = tabulate(z, 3) / P
      }
      lp = function(x) dnorm(x, log = TRUE) + powers[k] * dnorm(1, x, 0.5, log = TRUE)
      g = function(x) -x + powers[k] * (1 - x) / 0.25
      jumps = numeric(P)
      for (r in 1:2)
      {
        y = rnorm(P, X, 0.4); R = lp(y) - lp(X)
        yl = rnorm(P, X + 0.4 * g(X), sqrt(0.8)); Rl = lp(yl) - lp(X) + dnorm(X, yl + 0.4 * g(yl), sqrt(0.8), log = TRUE) - dnorm(yl, X + 0.4 * g(X), sqrt(0.8), log = TRUE)
        x = X; p = rnorm(P); H = -lp(x) + p^2 / 2
        for (l in 1:3) { p = p + 0.15 * g(x); x = x + 0.3 * p; p = p + 0.15 * g(x) }
        y[z == 2] = yl[z == 2]; R[z == 2] = Rl[z == 2]; y[z == 3] = x[z == 3]; R[z == 3] = (H + lp(x) - p^2 / 2)[z == 3]
        alpha = pmin(1, exp(R)); jumps = jumps + alpha * (y - X)^2 / V
        X = ifelse(runif(P) < alpha, y, X)
      }
      Lambda = jumps / 2 / cost[z]
    }
    share
  }
  set.seed(6)
  engine = wao_in_folder(function() t(vapply(1:60, function(s) { ilike::SMC(recipe, number_of_particles = P, results_name = paste0("o", s), seed = s); u = ilike::load_smc_tuning(paste0("o", s)); as.numeric(tail(u[, paste0("kernel", 1:3, ".share")], 1)) }, numeric(3))))
  text = t(replicate(300, one(c(1, 2, 4))))
  z = function(a, b) max(abs(colMeans(a) - colMeans(b)) / sqrt(apply(a, 2, var) / nrow(a) + apply(b, 2, var) / nrow(b)))
  expect_lt(z(engine, text), 3.5)
  expect_gt(z(engine, t(replicate(300, one(c(1, 1, 1))))), 5)
})

test_that("adapted hug and hop follow the recursions in the text", {
  start = list(list(t = c(0.2, -0.1)))
  file = function(move) wao_file(c("data { y = [0.5, 1.2] }", "model {", "  t[1] ~ norm(0, 1)", "  t[2] ~ norm(0, 1)", "  y[1] ~ norm(t[1], 0.5)", "  y[2] ~ norm(t[1] + t[2], 0.5)", "}", "algorithm mcmc {", paste("  move m =", move), "  termination = iterations(400)", "}"))
  run = function(move, expected)
  {
    recipe = suppressMessages(ilike::compile(file(move)))
    wao_text(MCMC(recipe, initial_values = start), expected)
    wao_in_folder(function() { suppressWarnings(ilike::MCMC(recipe, results_name = "out", initial_values = start, seed = 2)); o = ilike::load_mcmc_output("out"); a = ilike::load_mcmc_adaptation("out")
      list(x = matrix(o$Value[order(o$Iteration, o$Dimension)], ncol = 2, byrow = TRUE), final = setNames(a$final$Value, a$final$Parameter), trace = a[[1]], alpha = tryCatch(ilike::load_mcmc_diagnostics("out")$accept_stat, error = function(e) NULL)) })
  }
  for (move in c("metropolis_hastings(hug(t, step = 0.3, steps = 5), adapt = am(refresh = 1))", "metropolis_hastings(hop(t, lambda = 2, kappa = 0.5), adapt = am(refresh = 1))"))
  {
    r = run(move, if (grepl("hug", move)) "The step size is not adapted" else "The scales $\\lambda$ and $\\kappa$ are not adapted")
    mu = c(0.2, -0.1); S = diag(2)
    for (n in seq_len(nrow(r$x))) { g = (n + 1)^(-0.6); d = r$x[n, ] - mu; mu = mu + g * d; S = S + g * (outer(d, d) - S) }
    expect_equal(unname(r$final[c("t.scale", "t.mean[1]", "t.mean[2]", "t.covariance[1,1]", "t.covariance[1,2]", "t.covariance[2,2]")]),
                 c(if (grepl("hug", move)) 0.3^2 else 2^2, mu, S[1, 1], S[1, 2], S[2, 2]), tolerance = 1e-6)
  }
  r = run("metropolis_hastings(hug(t, step = 0.3, steps = 5), adapt = scale(target = 0.7))", "Here $s = \\delta^{2}$")
  # (each use counts with its acceptance probability, or with 0 where the trajectory went too far round the contour)
  counted = diff(log(c(0.3^2, r$trace$Value[r$trace$Parameter == "t.scale"]))) / (2:401)^(-0.6) + 0.7
  expect_lt(max(pmin(abs(counted - r$alpha), abs(counted))), 1e-5)
  expect_gt(sum((abs(counted) < 1e-5) & (r$alpha > 0.5)), 20)
  expect_gt(sum(abs(counted - r$alpha) < 1e-5), 200)
  r = run("metropolis_hastings(hug(t, step = 0.3, length = 1.4), adapt = dual_averaging(until = iterations(100)))",
          c("a single bounce from the current point has $R > 1/2$", "$B$, the number of bounces, from the step at the start (it does not change with the step): $5$"))
  step = r$trace$Value[r$trace$Parameter == grep("[.]step$", unique(r$trace$Parameter), value = TRUE)]
  # the step found is 0.3 doubled or halved, so the first use counts with the value that gives such a step
  found = function(a) log2(exp(log(step[1]) + (0.8 - a) / (11 * 0.05)) / 10 / 0.3)
  whole = vapply(c(r$alpha[1], 0), function(a) abs(found(a) - round(found(a))), 1)
  expect_lt(min(whole), 1e-6)
  first = 0.3 * 2^round(found(c(r$alpha[1], 0)[which.min(whole)]))
  h = 0; average = 0; log_step = numeric(100)
  for (n in 1:100)
  {
    # (the last value in the trace is the average, where the adaptation stops)
    next_h = (1 - 1 / (n + 10)) * h + (0.8 - c(r$alpha[n], 0)) / (n + 10)
    away = if (n < 100) abs(log(step[n]) - log(10 * first) + sqrt(n) / 0.05 * next_h)
           else abs(log(step[n]) - (n^(-0.75) * (log(10 * first) - sqrt(n) / 0.05 * next_h) + (1 - n^(-0.75)) * average))
    expect_lt(min(away), 1e-6)
    h = next_h[which.min(away)]
    log_step[n] = -sqrt(n) / 0.05 * h
    average = n^(-0.75) * (log(10 * first) + log_step[n]) + (1 - n^(-0.75)) * average
  }
  expect_equal(log(step[length(step)]), average, tolerance = 1e-6)
  r = run("metropolis_hastings(hop(t, lambda = 2, kappa = 0.5), adapt = scale())", c("0.4 \\times 2 \\, \\Phi\\left(-\\kappa / 2\\right) = 0.321", "Here $s = \\lambda^{2}$."))
  expect_equal(mean(rowSums(abs(diff(r$x))) > 0), 0.321, tolerance = 0.2)
})

test_that("the forward algorithm with a measurement of two states, and with a state of two variables, is the one in the text", {
  y = c(-1.2, -0.7, 0.4, 2.1)
  sum_over = function(p, P, g, h)
  {
    phi = p * g(1); value = log(sum(phi)); phi = phi / sum(phi)
    for (t in 2:4) { new = g(t) * colSums(phi * P * h(t)); value = value + log(sum(new)); phi = new / sum(new) }
    value
  }
  # y_t reads x_t and x_{t-1}
  f = wao_file(c("data { y = [-1.2, -0.7, 0.4, 2.1]; m = [-1, 2]; I2 = [[1, 0], [0, 1]] }", "model {", "  a ~ unif(0, 1)", "  for (k in 1:2) P[k, ] <- a + (1 - 2 * a) * I2[k, ]", "  x[1] ~ categorical([0.3, 0.7])", "  for (t in 2:4) x[t] ~ categorical(P[x[t - 1], ])",
    "  for (t in 1:1) y[t] ~ norm(m[x[t]], 1)", "  for (t in 2:4) y[t] ~ norm(m[x[t]] + 0.5 * m[x[t - 1]], 1)", "  integrate x with forward", "}", "algorithm mcmc {", "  move m = metropolis(norm_rw(a, 0.3))", "  termination = iterations(5)", "}"))
  recipe = suppressMessages(ilike::compile(f))
  wao_text(MCMC(recipe, initial_values = list(list(a = 0.4))), c("Measurements that also read the state before, $h_{t}\\left(j, k\\right)$", "\\, h_{t}\\left(j, k\\right)"))
  m = c(-1, 2); P = matrix(c(0.6, 0.4, 0.4, 0.6), 2)
  expect_equal(as.numeric(ilike::evaluate_log(recipe, parameters = list(a = 0.4))),
               sum_over(c(0.3, 0.7), P, function(t) if (t == 1) dnorm(y[1], m) else c(1, 1), function(t) outer(1:2, 1:2, function(j, k) dnorm(y[t], m[k] + 0.5 * m[j]))), tolerance = 1e-8)
  # a state of x and v
  f = wao_file(c("data { y = [-1.2, -0.7, 0.4, 2.1]; m = [-1, 2]; c = [0, 1, 1.5]; Q = [[0.5, 0.3, 0.2], [0.1, 0.8, 0.1], [0.3, 0.3, 0.4]]; I2 = [[1, 0], [0, 1]] }", "model {", "  a ~ unif(0, 1)", "  for (k in 1:2) P[k, ] <- a + (1 - 2 * a) * I2[k, ]",
    "  x[1] ~ categorical([0.3, 0.7])", "  v[1] ~ categorical([0.2, 0.3, 0.5])", "  for (t in 2:4) x[t] ~ categorical(P[x[t - 1], ])", "  for (t in 2:4) v[t] ~ categorical(Q[v[t - 1], ])", "  for (t in 1:4) y[t] ~ norm(m[x[t]] + c[v[t]], 1)", "  integrate [x, v] with forward", "}",
    "algorithm mcmc {", "  move m = metropolis(norm_rw(a, 0.3))", "  termination = iterations(5)", "}"))
  recipe = suppressMessages(ilike::compile(f))
  wao_text(MCMC(recipe, initial_values = list(list(a = 0.4))), c("together. The $K = 6$ values", "(the product of their probabilities)"))
  Q = matrix(c(0.5, 0.3, 0.2, 0.1, 0.8, 0.1, 0.3, 0.3, 0.4), 3, byrow = TRUE)
  expect_equal(as.numeric(ilike::evaluate_log(recipe, parameters = list(a = 0.4))),
               sum_over(c(kronecker(c(0.3, 0.7), c(0.2, 0.3, 0.5))), kronecker(P, Q), function(t) dnorm(y[t], rep(m, each = 3) + rep(c(0, 1, 1.5), 2)), function(t) 1), tolerance = 1e-8)
})

test_that("two likelihoods that share their random numbers do so as in the text", {
  skip_on_cran()
  sim = function(name, n, y) paste0("Data ", name, "(RandomNumberGenerator &rng, const Parameters &parameters) { arma::colvec x(", n, "); for (arma::uword i = 0; i < ", n, "; ++i) x[i] = rnorm(rng, parameters[\"u\"][0], 1.0); return Data(\"", y, "\", x); }")
  file = function(seeds) wao_file(c("data { y = [0.6, 1.4, 0.2]", "  y1 = [0.6, 1.4] }", "model {", "  u ~ norm(0, 2)",
    "  surrogate first = sbi(euclidean_uniform_abc(number_of_points = 4, tolerance_variable = e1, tolerance = 1.5), simulate = cpp::sim_first, data = y1)",
    paste0("  factor lik = sbi(euclidean_uniform_abc(number_of_points = 4, tolerance_variable = e2, tolerance = 1.8), simulate = cpp::sim_full, data = y", seeds, ")"), "}",
    "cpp {", sim("sim_first", 2, "y1"), sim("sim_full", 3, "y"), "}", "algorithm mcmc {", "  move m = metropolis(norm_rw(u, 1.5), screen = [first])", "  termination = iterations(1)", "}"))
  engine = function(recipe) wao_in_folder(function() { ilike::MCMC(recipe, results_name = "out", number_of_chains = 40000, initial_values = rep(list(list(u = 0.8)), 40000), seed = 3)
    o = ilike::load_mcmc_output("out"); o$Value[(o$ParameterName == "u") & (o$Iteration == max(o$Iteration))] })
  recipe = suppressMessages(ilike::compile(file(", seeds = first")))
  wao_text(MCMC(recipe, initial_values = list(list(u = 0.8))), c("share their random numbers", "simulation $j$ of one starts from the same state"))
  y = c(0.6, 1.4, 0.2)
  estimates = function(u, shared)
  {
    x = matrix(rnorm(12, u), 4); z = if (shared) x[, 1:2] else matrix(rnorm(8, u), 4)
    c(mean(sqrt(colSums((t(z) - y[1:2])^2)) <= 1.5), mean(sqrt(colSums((t(x) - y)^2)) <= 1.8))
  }
  simulate = function(shared) replicate(40000, {
    now = estimates(0.8, shared)
    v = rnorm(1, 0.8, 1.5); new = estimates(v, shared)
    # (stage 1: the surrogate alone; stage 2: the target over the surrogate)
    first = new[1] / now[1]
    if (is.nan(first) || (runif(1) >= first)) 0.8
    else { R = dnorm(v, 0, 2) * new[2] / (dnorm(0.8, 0, 2) * now[2]) * now[1] / new[1]; if (!is.nan(R) && (runif(1) < R)) v else 0.8 } })
  set.seed(9)
  e = engine(recipe)
  expect_lt(wao_distance(e, simulate(TRUE)), 1.95)
  # (with random numbers of their own the law is another)
  expect_gt(wao_distance(e, simulate(FALSE)), 3)
})

test_that("warm starts of a policy are written out", {
  dir = tempfile(); dir.create(dir)
  writeLines(c("model {", "  x ~ norm(0, 1)", "  transition x = linear_gaussian(matrix = 0.8, covariance = 0.5)", "  factor obs = linear_gaussian(y, x, 1, 1)", "  time = ssm(index = i, first_index = 0, last_index = 4, time = t, initial_time = 0,",
               "             time_difference = dt, time_step = 1, predictions_per_update = 1)", "}"), file.path(dir, "inner.ilike"))
  text = function(warm)
  {
    writeLines(c(readLines(file.path(dir, "inner.ilike"))[1:7], "algorithm filter {", "  particles = 10", paste0("  twisting = controlled(iterations = 1, warm_start = \"", warm, "\")"), "}"), file.path(dir, "in.ilike"))
    writeLines(c('import "in.ilike" as inner', "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", "model {", "  a ~ unif(0, 1)", "  factor filt = pf(inner)", "}", "algorithm mcmc {", "  move m = metropolis(norm_rw(a, 0.2))", "  termination = iterations(3)", "}"), file.path(dir, "outer.ilike"))
    recipe = suppressMessages(ilike::compile(file.path(dir, "outer.ilike")))
    wao_text(MCMC(recipe, initial_values = list(list(a = 0.5))), character(0))
  }
  expect_match(text("fixed"), "This is done the first time only", fixed = TRUE)
  expect_match(text("previous"), "starts from the last policy found", fixed = TRUE)
  expect_false(grepl("warm start", text("none")))
})
