# write_algorithm() for path_sampling() and bridge_sampling(): the estimates are made here in R from the same draws, by
# the formulas in the text, and have to be those that the functions return.

evidence_y = c(1.3, 0.2, 0.9, 1.7, 0.4)
# mu ~ N(0, 9), y_i ~ N(mu, s^2) (algorithms with a path along s) or N(mu, 1) and z_i ~ N(mu, 1) (along a power)
evidence_files = local({
  made = NULL
  function()
  {
    if (is.null(made))
    {
      folder = tempfile()
      dir.create(folder)
      move = "  move m = metropolis(norm_rw(mu, 0.8))"
      s_file = file.path(folder, "s.ilike")
      writeLines(c("data { y = [1.3, 0.2, 0.9, 1.7, 0.4] }", "model {", "  mu ~ norm(0, 3)", "  for (i in 1:5) y[i] ~ norm(mu, s)", "}",
                   "algorithm g {", move, "  sequence = parameter(s, [4, 2.5, 1.5, 1], factors = [y])", "  termination = iterations(600)", "}",
                   "algorithm smc {", move, "  sequence = parameter(s, [4, 2.5, 1.5, 1], factors = [y])", "  particles = 400", "}",
                   "algorithm u {", move, "  sequence = parameter(s, [4, 2.5, 1.5, 1], factors = [y])", "  estimator = unbiased(burn_in = 20, length = 60, lag = 20)", "}"), s_file)
      p_file = file.path(folder, "p.ilike")
      writeLines(c("data { y = [1.3, 0.2, 0.9, 1.7, 0.4]; z = [-0.5, 0.3, 0.1] }", "model {", "  mu ~ norm(0, 3)", "  tau ~ gamma(2, 2)", "  for (i in 1:5) y[i] ~ norm(mu, tau)", "  for (i in 1:3) z[i] ~ norm(mu, 1)", "}",
                   "algorithm g {", move, "  move t = metropolis(norm_rw(tau, 0.4))", "  sequence = annealing(power, [0, 1], factors = [y], from = [z])", "  termination = iterations(3000)", "}",
                   "algorithm smc {", move, "  move t = metropolis(norm_rw(tau, 0.4))", "  sequence = annealing(power, [0.05, 0.2, 0.5, 0.9], factors = [y])", "  particles = 500", "}",
                   "algorithm u {", move, "  move t = metropolis(norm_rw(tau, 0.4))", "  sequence = annealing(power, [0, 1], factors = [y])", "  estimator = unbiased(burn_in = 5, length = 20, lag = 5)", "}",
                   "algorithm mc {", move, "  move t = metropolis(norm_rw(tau, 0.4))", "  termination = iterations(800)", "}"), p_file)
      made <<- list(s = s_file, p = p_file)
    }
    made
  }
})
evidence_folder = function(body) { folder = tempfile(); dir.create(folder); old = setwd(folder); on.exit({ setwd(old); unlink(folder, recursive = TRUE) }); suppressMessages(body) }
evidence_written = function(text, ...) { expect_length(attr(text, "not_described"), 0); for (part in c(...)) expect_match(text, part, fixed = TRUE) }

# the text's bridge between two points: log rho at the draws on both sides, their weights, and effective numbers
evidence_bridge = function(log_0, log_1, w_0, w_1, n_0, n_1)
{
  a_0 = n_0 / (n_0 + n_1); a_1 = 1 - a_0
  log_r = stats::median(c(log_0, log_1))
  f = function(r) exp(log_0 - r) / (a_1 * exp(log_0 - r) + a_0)
  g = function(r) 1 / (a_1 * exp(log_1 - r) + a_0)
  # (rho and r are divided by exp(log_r), which leaves f as it is and multiplies g)
  for (k in 1:1000)
  {
    new = log_r + log(sum(w_0 * f(log_r)) / sum(w_1 * g(log_r)))
    done = abs(new - log_r) < 1e-10
    log_r = new
    if (done) break
  }
  relative = function(v, w, n) sum(w * (v - sum(w * v))^2) / (n * sum(w * v)^2)
  c(log_r, relative(f(log_r), w_0, n_0) + relative(g(log_r), w_1, n_1))
}
evidence_effective = function(x)
{
  n = length(x); b = floor(sqrt(n)); B = floor(n / b)
  min(n, B * var(x) / var(colMeans(matrix(x[seq_len(b * B)], b))) )
}
log_likelihood = function(mu, s) vapply(mu, function(m) sum(dnorm(evidence_y, m, s, log = TRUE)), 1)
slope_in_s = function(mu, s) vapply(mu, function(m) sum((evidence_y - m)^2 / s^3 - 1 / s), 1)

test_that("along a parameter, with chains: the draws of the same chains give the estimates", {
  skip_on_cran()
  file = evidence_files()$s
  grid = c(4, 2.5, 1.5, 1)
  start = list(list(mu = 0.5))
  evidence_folder({
    evidence_written(ilike::write_algorithm(path_sampling(file, algorithm = "g", method = "mcmc", seed = 5, initial_values = start), format = "markdown"), "$s_{1}, \\ldots, s_{J}$: $4$, $2.5$, $1.5$, $1$", "seed $\\varsigma + j$", "\\pi_{s}\\left(X\\right) &\\propto")
    evidence_written(ilike::write_algorithm(bridge_sampling(file, algorithm = "g", bridge = "path", seed = 5, initial_values = start), format = "markdown"), "Meng and Wong (1996)", "\\sqrt{\\sum_{j} e_{j}}")
    path = ilike::path_sampling(file, algorithm = "g", method = "mcmc", seed = 5, initial_values = start)
    bridge = ilike::bridge_sampling(file, algorithm = "g", bridge = "path", seed = 5, initial_values = start)
    draws = lapply(1:4, function(j)
    {
      ilike::MCMC(file, algorithm = "g", number_of_chains = 1, initial_values = list(list(mu = 0.5, s = grid[j])), seed = 5 + j, results_name = paste0("c", j), progress = FALSE)
      o = ilike::load_mcmc_output(paste0("c", j))
      o = o[o$ParameterName == "mu", ]
      o$Value[order(o$Iteration)][-(1:floor(0.1 * nrow(o)))]
    })
  })
  E = vapply(1:4, function(j) mean(slope_in_s(draws[[j]], grid[j])), 1)
  expect_equal(path$Estimate, sum(diff(grid) * (E[-1] + E[-4]) / 2), tolerance = 1e-9)
  parts = sapply(1:3, function(j)
  {
    log_rho = function(mu) log_likelihood(mu, grid[j + 1]) - log_likelihood(mu, grid[j])
    a = log_rho(draws[[j]]); b = log_rho(draws[[j + 1]])
    evidence_bridge(a, b, rep(1 / length(a), length(a)), rep(1 / length(b), length(b)), evidence_effective(a), evidence_effective(b))
  })
  expect_equal(bridge$Estimate, sum(parts[1, ]), tolerance = 1e-8)
  expect_equal(bridge$StandardError, sqrt(sum(parts[2, ])), tolerance = 1e-6)
})

test_that("with one SMC run: its reweighted particles give the estimates", {
  skip_on_cran()
  files = evidence_files()
  generations = function(name)
  {
    o = ilike::load_smc_output(name, wide = TRUE)
    lapply(split(o, o$Target), function(x) { w = exp(x$LogWeight - max(x$LogWeight)); x$W = w / sum(w); x })
  }
  evidence_folder({
    evidence_written(ilike::write_algorithm(path_sampling(files$s, algorithm = "smc", method = "smc", seed = 2), format = "markdown"), "\\hat{E}_{j} = \\sum_{i} W_{i}")
    evidence_written(ilike::write_algorithm(path_sampling(files$p, algorithm = "smc", method = "smc", seed = 2), format = "markdown"), "less that of the target that the sequence starts from")
    evidence_written(ilike::write_algorithm(bridge_sampling(files$p, algorithm = "smc", bridge = "path", sampler = "smc", seed = 2), format = "markdown"), "the ends are added", "n_{j} = 1 / \\sum_{i} W_{i}^{2}")
    along_s = ilike::path_sampling(files$s, algorithm = "smc", method = "smc", seed = 2)
    bridges = ilike::bridge_sampling(files$p, algorithm = "smc", bridge = "path", sampler = "smc", seed = 2)
    ilike::SMC(files$s, algorithm = "smc", seed = 2, results_name = "a", smc_iterations_to_store = 50, progress = FALSE)
    ilike::SMC(files$p, algorithm = "smc", seed = 2, results_name = "b", smc_iterations_to_store = 50, progress = FALSE)
    a = generations("a"); b = generations("b")
  })
  s = attr(along_s, "curve")$Value
  expect_equal(length(a), length(s))
  E = mapply(function(x, v) sum(x$W * slope_in_s(x$mu_1, v)), a, s)
  expect_equal(along_s$Estimate, sum(diff(s) * (E[-1] + E[-length(E)]) / 2), tolerance = 1e-6)
  power = c(0.05, 0.2, 0.5, 0.9)
  power = power[seq(length(power) - length(b) + 1, length(power))]
  U = lapply(b, function(x) mapply(function(m, t) sum(dnorm(evidence_y, m, t, log = TRUE)), x$mu_1, x$tau_1))
  parts = sapply(seq_len(length(b) - 1), function(j)
  {
    d = power[j + 1] - power[j]
    evidence_bridge(d * U[[j]], d * U[[j + 1]], b[[j]]$W, b[[j + 1]]$W, 1 / sum(b[[j]]$W^2), 1 / sum(b[[j + 1]]$W^2))
  })
  K = length(b)
  # (in logs: at the first power some weights are 0 to the precision of the computer, where exp(-power U) is large)
  log_mean = function(l, x) max(l + x) + log(sum(exp(l + x - max(l + x)))) - max(l) - log(sum(exp(l - max(l))))
  ends = -log_mean(b[[1]]$LogWeight, -power[1] * U[[1]]) + log_mean(b[[K]]$LogWeight, (1 - power[K]) * U[[K]])
  expect_true(is.finite(bridges$Estimate))
  expect_equal(bridges$Estimate, sum(parts[1, ]) + ends, tolerance = 1e-6)
  expect_equal(bridges$StandardError, sqrt(sum(parts[2, ])), tolerance = 1e-4)
})

test_that("bridge = normal: from the draws given, on scales without bounds", {
  skip_on_cran()
  file = evidence_files()$p
  evidence_folder({
    ilike::MCMC(file, algorithm = "mc", initial_values = list(list(mu = 0.5, tau = 1)), seed = 3, results_name = "r", progress = FALSE)
    o = ilike::load_mcmc_output("r")
    evidence_written(ilike::write_algorithm(bridge_sampling(file, algorithm = "mc", seed = 7), format = "markdown"), "$z = \\log \\tau$ for $\\tau$", "The chain is this one.")
    evidence_written(ilike::write_algorithm(bridge_sampling(file, algorithm = "mc", samples = o, seed = 7), format = "markdown"), "Take the draws given")
    e = ilike::bridge_sampling(file, algorithm = "mc", samples = o, seed = 7)
  })
  value = function(v) o$Value[o$ParameterName == v][order(o$Iteration[o$ParameterName == v])]
  z = cbind(value("mu"), log(value("tau")))
  log_pi = function(z) apply(z, 1, function(v) dnorm(v[1], 0, 3, log = TRUE) + dgamma(exp(v[2]), 2, 2, log = TRUE) + v[2] + sum(dnorm(evidence_y, v[1], exp(v[2]), log = TRUE)) + sum(dnorm(c(-0.5, 0.3, 0.1), v[1], 1, log = TRUE)))
  odd = z[seq(1, nrow(z), by = 2), ]; a = z[seq(2, nrow(z), by = 2), ]
  n = nrow(a); m = colMeans(odd); V = cov(odd)
  set.seed(7)
  b = matrix(rnorm(2 * n), n) %*% chol(V) + rep(m, each = n)
  log_g = function(z) { d = sweep(z, 2, m); -log(2 * pi) - 0.5 * log(det(V)) - 0.5 * rowSums((d %*% solve(V)) * d) }
  la = log_pi(a) - log_g(a); lb = log_pi(b) - log_g(b)
  log_r = median(la)
  for (k in 1:200) log_r = log_r + log(mean(1 / (1 + exp(log_r - lb))) / mean(1 / (exp(la - log_r) + 1)))
  expect_equal(e$Estimate, log_r, tolerance = 1e-8)
  f = 1 / (1 + exp(log_r - lb)); g = 1 / (exp(la - log_r) + 1)
  size = floor(sqrt(n)); B = floor(n / size)
  expect_equal(e$StandardError, sqrt(var(f) / (n * mean(f)^2) + var(colMeans(matrix(g[seq_len(size * B)], size))) / B / mean(g)^2), tolerance = 1e-6)
})

test_that("powers: chains at fixed powers, pairs of chains, and a chain over the points too", {
  skip_on_cran()
  file = evidence_files()$p
  # mu given tau = 1 only enters the exact values, by quadrature over (mu, tau)
  G = expand.grid(mu = seq(-9, 9, by = 0.06), tau = seq(0.02, 8, by = 0.04))
  l_y = mapply(function(m, t) sum(dnorm(evidence_y, m, t, log = TRUE)), G$mu, G$tau)
  l_z = vapply(G$mu, function(m) sum(dnorm(c(-0.5, 0.3, 0.1), m, 1, log = TRUE)), 1)
  l_p = dnorm(G$mu, 0, 3, log = TRUE) + dgamma(G$tau, 2, 2, log = TRUE)
  at = function(q) { l = l_p + (1 - q) * l_z + q * l_y; w = exp(l - max(l)); list(E = sum(w * (l_y - l_z)) / sum(w), log_z = max(l) + log(sum(w))) }
  grid = c(0, 0.2, 0.6, 1)
  evidence_folder({
    evidence_written(ilike::write_algorithm(path_sampling(file, algorithm = "g", method = "mcmc", grid = c(0, 0.2, 0.6, 1)), format = "markdown"), "f_{\\mathrm{z}}\\left(X\\right)^{1 - \\lambda} \\, f_{\\mathrm{y}}\\left(X\\right)^{\\lambda}", "\\log f_{\\mathrm{y}}\\left(X\\right) - \\log f_{\\mathrm{z}}\\left(X\\right)")
    evidence_written(ilike::write_algorithm(path_sampling(file, algorithm = "g", method = "tempering", grid = c(0, 0.2, 0.6, 1), rounds = 2), format = "markdown"), "Propose $j' = j + 1$ or $j' = j - 1$", "$\\hat{c}_{J}$")
    evidence_written(ilike::write_algorithm(bridge_sampling(file, algorithm = "g", bridge = "path", sampler = "tempering", grid = c(0, 0.2, 0.6, 1)), format = "markdown"), "the second one below")
    evidence_written(ilike::write_algorithm(bridge_sampling(file, algorithm = "g", bridge = "path", grid = "tuned"), format = "markdown"), "The pilot", "equal distances along this line")
    evidence_written(ilike::write_algorithm(path_sampling(file, algorithm = "u", pairs = 10, powers = "tuned"), format = "markdown"), "piecewise linear", "with $h = U_{\\lambda_{p}}$")
    path = ilike::path_sampling(file, algorithm = "g", method = "mcmc", grid = grid, seed = 2)
    joint = ilike::path_sampling(file, algorithm = "g", method = "tempering", grid = grid, seed = 2)
    pairs = ilike::path_sampling(file, algorithm = "u", pairs = 30, powers = "tuned", seed = 2)
  })
  E = attr(path, "per_power")$Expectation
  expect_equal(path$Estimate, sum(diff(grid) * (E[-1] + E[-4]) / 2), tolerance = 1e-12)
  exact = lapply(grid, at)
  # (at power 0 the expected value is infinite in this model)
  expect_equal(E[-1], vapply(exact, function(x) x$E, 1)[-1], tolerance = 0.1)
  # the joint chain visits point j in proportion to Z_j exp(-c_j)
  z = vapply(exact, function(x) x$log_z, 1)
  p = exp(z - z[1] - attr(joint, "pseudo_prior")$c)
  visits = attr(joint, "visits")$Visits
  expect_lt(max(abs(visits / sum(visits) - p / sum(p))), 0.08)
  expect_equal(joint$Estimate, z[4] - z[1], tolerance = 0.1)
  # the pairs: the density of the powers is linear between the pilot's points
  pilot = attr(pairs, "pilot"); each = attr(pairs, "per_pair")
  q = approx(pilot$Power, pilot$RootMeanSquare, each$Power)$y / sum(diff(pilot$Power) * (pilot$RootMeanSquare[-1] + pilot$RootMeanSquare[-nrow(pilot)]) / 2)
  expect_equal(pairs$Estimate, mean(each$H / q), tolerance = 1e-10)
  expect_equal(pairs$StandardError, sd(each$H / q) / sqrt(30), tolerance = 1e-10)
})

test_that("unbiased_MCMC() at a power given in the initial values: its target is written", {
  skip_on_cran()
  start = list(mu = 0, tau = 1, power = 0.5)
  text = ilike::write_algorithm(unbiased_MCMC(evidence_files()$p, algorithm = "u", pairs = 1, initial_values = list(start, start)), format = "markdown")
  evidence_written(text, "f_{\\mathrm{y}}\\left(X\\right)^{\\lambda}", "$\\lambda$ is the power given in the initial values of the pair")
})
