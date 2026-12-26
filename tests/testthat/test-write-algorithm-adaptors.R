# write_algorithm() for metric = hierarchical, score_fit, spsa, acceptance_rate and adaptation by the user's function.
# The adaptation is replayed: from the stored chain and the formulas in the text, the stored trace of the adapted values
# has to come out. (The acceptance probability of a rejected proposal is not known from the chain, so a step that needs
# one is checked only where the proposals were accepted, or on a flat target.) The metric's moves are simulated in R.

in_new_folder = function(lines, body)
{
  file = tempfile(fileext = ".ilike")
  writeLines(lines, file)
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  suppressMessages(body(file))
}
all_written = function(text, ...)
{
  expect_length(attr(text, "not_described"), 0)
  for (part in c(...))
    expect_match(text, part, fixed = TRUE)
}
# one chain: its states (a row for each iteration, the start first) and the trace of what is adapted
adapted_chain = function(lines, start, text, seed = 1)
  in_new_folder(lines, function(file)
  {
    all_written(ilike::write_algorithm(MCMC(file, initial_values = list(start)), format = "markdown"), text)
    suppressWarnings(ilike::MCMC(file, initial_values = list(start), seed = seed, results_name = "r", progress = FALSE))
    o = ilike::load_mcmc_output("r")
    x = do.call(cbind, lapply(names(start), function(v) { p = o[o$ParameterName == v, ]; matrix(p$Value[order(p$Iteration, p$Dimension)], ncol = length(start[[v]]), byrow = TRUE) }))
    a = ilike::load_mcmc_adaptation("r")
    trace = lapply(split(a$trace, a$trace$Parameter), function(p) p$Value[order(p$Iteration)])
    list(x = rbind(unlist(start, use.names = FALSE), x, deparse.level = 0), trace = trace, final = setNames(a$final$Value, a$final$Parameter))
  })
algorithm = function(move, n) c("algorithm g {", paste0("  move m = ", move), paste0("  termination = iterations(", n, ")"), "}")

# --- spsa -----------------------------------------------------------------------------------

# checks each update of log tau; returns the signs used. accepted(n): alpha of use n, or NA
replay_spsa = function(chain, tau, repeats, two, alpha, cost = function(tau) 1, a = 0.05, A = 0, kappa = 0.602, c = 0.1, nu = 0.101)
{
  n_all = nrow(chain$x) - 1
  signs = as.matrix(expand.grid(rep(list(c(1, -1)), ncol(tau))))
  J = matrix(NA, n_all, nrow(signs))
  log_tau = log(tau)
  used = NULL
  per = repeats * (if (two) 2 else 1)
  logs = numeric(0)
  checked = 0
  z = numeric(0)
  for (k in seq_len(n_all %/% per) - 1)
  {
    block = k * per + seq_len(per)
    ck = c * (k + 1)^-nu
    sums = vapply(block, function(n)
    {
      V = apply(chain$x[1 + 1:n, , drop = FALSE], 2, var)
      if (n <= 10 || any(V == 0)) V = rep(1, ncol(chain$x))
      alpha(n) * sum((chain$x[n + 1, ] - chain$x[n, ])^2 / V)
    }, 1)
    before = log_tau[block[1], ]
    after = log_tau[block[per] + 1, ]
    # (tau changes only at the end of the block)
    expect_true(all(abs(sweep(log_tau[block, , drop = FALSE], 2, before)) < 1e-12))
    guesses = apply(signs, 1, function(d)
    {
      up = seq_len(repeats)
      plus = log(mean(sums[up] / cost(exp(before + ck * d))))
      slope = if (two) (plus - log(mean(sums[-up] / cost(exp(before - ck * d))))) / (2 * ck) else if (length(logs) > 0) (plus - mean(logs)) / ck else 0
      before + pmin(pmax(a * (k + 1 + A)^-kappa * slope * d, -0.5), 0.5)
    })
    guesses = matrix(guesses, nrow = ncol(tau))
    if (!two) logs = c(logs, log(mean(sums)))
    if (anyNA(sums)) { used = rbind(used, NA); next }
    distance = colSums(abs(guesses - after))
    expect_lt(min(distance), 1e-8)
    checked = checked + 1
    used = rbind(used, if (sum(distance < 1e-8) == 1) signs[which.min(distance), ] else NA)
  }
  list(signs = used, checked = checked)
}

test_that("spsa: the trace is the one that the formulas give, for a random walk", {
  skip_on_cran()
  flat = c("model {", "  for (j in 1:2) x[j] ~ unif(-1000, 1000)", "}")
  one = adapted_chain(c(flat, algorithm("metropolis(norm_rw(x, 0.8), adapt = spsa(repeats = 3, c = 0.4))", 1200)), list(x = c(0, 0)), c("$\\tau \\, h$ in place of $h$", "$3$ times with $\\log \\tau - c_{k} \\Delta$"))
  tau = cbind(c(1, one$trace[["x.scale"]]))
  signs = replay_spsa(one, tau, 3, TRUE, function(n) 1, c = 0.4)
  expect_equal(signs$checked, 200)
  # the steps have the size that the text says, with the signs found
  k = (seq_len(1200) - 1) %/% 6
  size = 0.8 * tau[1:1200, 1] * exp(rep(rep(c(1, -1), each = 3), 200) * 0.4 * (k + 1)^-0.101 * signs$signs[k + 1, 1])
  expect_gt(ks.test(as.vector(diff(one$x) / size), "pnorm")$p.value, 1e-3)
  up = rep(rep(c(1, -1), each = 3), 200) * signs$signs[k + 1, 1] > 0
  expect_gt(t.test(log(abs(diff(one$x)[up, ]) / tau[1:1200, 1][up]), log(abs(diff(one$x)[!up, ]) / tau[1:1200, 1][!up]))$statistic, 5)
  # one group for each update, and the same signs in another chain
  other = adapted_chain(c(flat, algorithm("metropolis(mvnorm_rw(x, [[0.5, 0], [0, 0.5]]), adapt = spsa(repeats = 2, measurements = 1, rate = 0.1, offset = 3))", 200)), list(x = c(0, 0)), c("$\\tau^{2} s$ in place of $s$", "the first time, $\\tau$ does not change"), seed = 5)
  again = replay_spsa(other, cbind(c(1, other$trace[["x.scale"]])), 2, FALSE, function(n) 1, a = 0.1, A = 3)
  expect_equal(again$checked, 100)
  expect_equal(again$signs[3:100], signs$signs[3:100, 1])
  # with acceptance probabilities below 1
  bound = c("model {", "  x ~ norm(0, 1)", "}")
  low = adapted_chain(c(bound, algorithm("metropolis(norm_rw(x, 1.5), adapt = spsa(repeats = 2, rate = 0.01, c = 0.3))", 3000)), list(x = 0.5), "$\\alpha_{n}$ is the acceptance probability at use $n$")
  alpha = function(n) if (low$x[n + 1, 1] == low$x[n, 1]) NA else min(1, exp((low$x[n, 1]^2 - low$x[n + 1, 1]^2) / 2))
  expect_gt(replay_spsa(low, cbind(c(1, low$trace[["x.scale"]])), 2, TRUE, alpha, a = 0.01, c = 0.3)$checked, 30)
})

test_that("spsa: the step and the number of steps of hmc and of hug", {
  skip_on_cran()
  flat = c("model {", "  for (j in 1:2) x[j] ~ unif(-1000, 1000)", "}")
  # (where the target is flat hug does not bounce, and moves by B steps of size delta)
  for (type in c("hmc", "hug"))
  {
    one = adapted_chain(c(flat, algorithm(paste0("metropolis_hastings(", type, "(x, step = 0.4, steps = 5), transform = none, adapt = spsa(settings = [step, steps], repeats = 2, c = 0.3))"), 400)), list(x = c(0, 0)),
                        if (type == "hug") c("$\\delta = \\tau_{1}$", "$B = \\max", "\\frac{1}{B}", "per bounce") else c("which starts at the number of steps given", "\\frac{1}{L}"))
    # (the trace has the number of steps rounded: tau_2 itself is followed from the formulas)
    step = c(0.4, one$trace[["x.step"]])
    steps = c(5, one$trace[["x.steps"]])
    signs = as.matrix(expand.grid(c(1, -1), c(1, -1)))
    log_tau = log(c(0.4, 5))
    for (k in 0:99)
    {
      ck = 0.3 * (k + 1)^-0.101
      n = 4 * k + 1:4
      J = vapply(n, function(i) { V = apply(one$x[1 + 1:i, , drop = FALSE], 2, var); if (i <= 10) V = c(1, 1); sum((one$x[i + 1, ] - one$x[i, ])^2 / V) }, 1)
      new = apply(signs, 1, function(d)
      {
        L = function(side) max(1, round(exp(log_tau[2] + side * ck * d[2])))
        slope = (log(mean(J[1:2]) / L(1)) - log(mean(J[3:4]) / L(-1))) / (2 * ck)
        log_tau + pmin(pmax(0.05 * (k + 1)^-0.602 * slope * d, -0.5), 0.5)
      })
      close = which(abs(exp(new[1, ]) - step[4 * k + 5]) < 1e-9 & round(exp(new[2, ])) == steps[4 * k + 5])
      expect_gt(length(close), 0)
      log_tau = new[, close[1]]
    }
  }
})

test_that("spsa: hop is tuned by a multiplier of lambda", {
  skip_on_cran()
  # (where the target is flat the step of hop is normal with variance lambda kappa)
  flat = c("model {", "  for (j in 1:2) x[j] ~ unif(-1000, 1000)", "}")
  one = adapted_chain(c(flat, algorithm("metropolis_hastings(hop(x, lambda = 2, kappa = 0.5), transform = none, adapt = spsa(repeats = 3, c = 0.4))", 1200)), list(x = c(0, 0)), "$\\tau \\, \\lambda$ in place of $\\lambda$")
  tau = cbind(c(1, one$trace[["x.scale"]]))
  signs = replay_spsa(one, tau, 3, TRUE, function(n) 1, c = 0.4)
  expect_equal(signs$checked, 200)
  k = (seq_len(1200) - 1) %/% 6
  used = tau[1:1200, 1] * exp(rep(rep(c(1, -1), each = 3), 200) * 0.4 * (k + 1)^-0.101 * signs$signs[k + 1, 1])
  expect_gt(ks.test(as.vector(diff(one$x) / sqrt(used * 2 * 0.5)), "pnorm")$p.value, 1e-3)
})

# --- the parameters of a user's proposal ---------------------------------------------------------

user = c("constants { real sd = 0.7 }", "cpp {",
         "Parameters walk(RandomNumberGenerator &rng, const Parameters &parameters, const Parameters &proposal_parameters) { Parameters o; o[\"x\"] = arma::mat(1, 1, arma::fill::value(rnorm(rng, parameters[\"x\"][0], proposal_parameters[\"sd\"][0]))); return o; }",
         "Parameters adapt(const Parameters &proposal_parameters, const Parameters &parameters, const Parameters &proposed_parameters, const Parameters &new_parameters, double a) { return Parameters(\"sd\", 0.1 * (a - 0.3) + 0.02 * std::fabs(proposed_parameters[\"x\"][0] - parameters[\"x\"][0]) - 0.05 * proposal_parameters[\"sd\"][0]); }", "}")

test_that("acceptance_rate and the user's function: the trace, and the size of the steps", {
  skip_on_cran()
  gaussian = c("model {", "  x ~ norm(0, 1)", "}")
  flat = c("model {", "  x ~ unif(-1000, 1000)", "}")
  first = adapted_chain(c(user, gaussian, algorithm("metropolis(cpp::walk, adapt = acceptance_rate(sd, 0.4))", 2000)), list(x = 0.2), c("the proposal parameter `sd`", "it starts at $0.7$"))
  sd = c(0.7, first$trace[[1]])
  x = first$x[, 1]
  # alpha is what the change of log sd says; where the proposal was accepted it is known
  alpha = 0.4 + diff(log(sd)) / (1 + 1:2000)^-0.6
  expect_true(all(alpha > -1e-8 & alpha < 1 + 1e-8))
  moved = diff(x) != 0
  expect_equal(alpha[moved], pmin(1, exp((x[-2001]^2 - x[-1]^2) / 2))[moved], tolerance = 1e-7)
  H = function(sd, jump) 0.1 * (1 - 0.3) + 0.02 * abs(jump) - 0.05 * sd
  for (case in list(list("cpp::adapt", FALSE, FALSE, "$H$ is the function `adapt`"), list("averaged(cpp::adapt)", FALSE, TRUE, "uses the running average of $\\vartheta$"), list("adam(cpp::adapt, rate = 0.1, decay = 0.7)", TRUE, FALSE, "G_{0} = U_{0} = 0"),
                   list("adam(cpp::adapt, rate = 0.1, decay = 0.7, averaged = true)", TRUE, TRUE, "uses the running average of $\\vartheta$"), list("adam(cpp::adapt, rate = 0.1, decay = 0.7, averaged = false)", TRUE, FALSE, "G_{0} = U_{0} = 0")))
  {
    run = adapted_chain(c(user, flat, algorithm(paste0("metropolis(cpp::walk, adapt = ", case[[1]], ")"), 1500)), list(x = 0), case[[4]])
    jump = diff(run$x[, 1])
    value = numeric(1501)
    value[1] = 0.7
    G = U = 0
    for (n in 1:1500)
    {
      h = H(value[n], jump[n])
      if (case[[2]])
      {
        G = 0.9 * G + 0.1 * h
        U = 0.999 * U + 0.001 * h^2
        value[n + 1] = value[n] + 0.1 * (n + 1)^-0.7 * (G / (1 - 0.9^n)) / (sqrt(U / (1 - 0.999^n)) + 1e-8)
      }
      else
        value[n + 1] = value[n] + (n + 1)^-0.6 * h
    }
    used = if (case[[3]]) cumsum(value) / 1:1501 else value
    expect_true(any(vapply(run$trace, function(t) isTRUE(all.equal(t, used[-1], tolerance = 1e-7)), logical(1))))
    expect_gt(ks.test(jump / used[-1501], "pnorm")$p.value, 1e-3)
  }
})

# --- metric = hierarchical and score_fit ---------------------------------------------------------------

y = c(1.2, -0.4)
funnel = c("data { y = [1.2, -0.4] }", "model {", "  v ~ norm(0, 1.5)", "  for (j in 1:2) x[j] ~ norm(0, exp(v / 2))", "  for (j in 1:2) y[j] ~ norm(x[j], 0.8)", "}")
log_pi = function(u) dnorm(u[1], 0, 1.5, log = TRUE) + sum(dnorm(u[2:3], 0, exp(u[1] / 2), log = TRUE)) + sum(dnorm(y, u[2:3], 0.8, log = TRUE))
score = function(u) c(-u[1] / 2.25 - 1 + sum(u[2:3]^2) * exp(-u[1]) / 2, -u[2:3] * exp(-u[1]) + (y - u[2:3]) / 0.64)
fixed = "metric = hierarchical(upper = [v], lower = [x], features = [1, v], phi = [0.3, -0.7])"
# M for the metric above, and the gradient of its logs in v
# (top: the log of the first mass; low: a row (intercept, slope) for each lower element)
metric = new.env()
set_metric = function(top, low) { metric$top = top; metric$low = low }
mass = function(u) exp(c(metric$top, metric$low[, 1] + metric$low[, 2] * u[1]))
kick = function(u) score(u) - c(sum(metric$low[, 2]) / 2, 0, 0)
one_step = function(s, e)
{
  u = s$u; r = s$r
  r = r + e / 2 * kick(u)
  for (part in 1:3)
  {
    M = mass(u)
    if (part == 2) u[1] = u[1] + e * r[1] / M[1]
    else
    {
      u[2:3] = u[2:3] + e / 2 * r[2:3] / M[2:3]
      r[1] = r[1] + e / 4 * sum(r[2:3]^2 / M[2:3] * metric$low[, 2])
    }
  }
  list(u = u, r = r + e / 2 * kick(u))
}
energy = function(s) { M = mass(s$u); -log_pi(s$u) + sum(s$r^2 / M) / 2 + sum(log(M)) / 2 }
hierarchical_hmc = function(u, e, L)
{
  start = s = list(u = u, r = sqrt(mass(u)) * rnorm(3))
  for (l in 1:L) s = one_step(s, e)
  if (log(runif(1)) < energy(start) - energy(s)) s$u else u
}
hierarchical_langevin = function(u, s)
{
  centre = function(u) u + s / 2 * score(u) / mass(u)
  q = function(to, from) sum(dnorm(to, centre(from), sqrt(s / mass(from)), log = TRUE))
  new = centre(u) + sqrt(s / mass(u)) * rnorm(3)
  if (log(runif(1)) < log_pi(new) - log_pi(u) + q(u, new) - q(new, u)) new else u
}
hierarchical_nuts = function(u, e, depth = 10)
{
  start = list(u = u, r = sqrt(mass(u)) * rnorm(3))
  H0 = energy(start)
  good = function(a, b, rho) sum(a$r / mass(a$u) * rho) > 0 && sum(b$r / mass(b$u) * rho) > 0
  joined = function(A, B) good(A$first, B$last, A$rho + B$rho) && good(A$first, B$first, A$rho + B$first$r) && good(A$last, B$last, B$rho + A$last$r)
  join = function(A, B) list(first = A$first, last = B$last, rho = A$rho + B$rho, W = A$W + B$W)
  grow = function(from, side, depth)
  {
    if (depth == 0)
    {
      s = one_step(from, side * e)
      built <<- c(built, if (is.finite(energy(s))) min(1, exp(H0 - energy(s))) else 0)
      if (!isTRUE(energy(s) - H0 <= 1000)) return(NULL)
      return(list(first = s, last = s, rho = s$r, W = exp(H0 - energy(s)), pick = s$u))
    }
    A = grow(from, side, depth - 1)
    if (is.null(A)) return(NULL)
    B = grow(if (side == 1) A$last else A$first, side, depth - 1)
    if (is.null(B)) return(NULL)
    pick = if (runif(1) < B$W / (A$W + B$W)) B$pick else A$pick
    if (side == -1) { C = A; A = B; B = C }
    if (!joined(A, B)) return(NULL)
    c(join(A, B), list(pick = pick))
  }
  tree = list(first = start, last = start, rho = start$r, W = 1)
  chosen = u
  for (j in seq_len(depth) - 1)
  {
    built = numeric(0)
    side = if (runif(1) < 0.5) 1 else -1
    new = grow(if (side == 1) tree$last else tree$first, side, j)
    if (is.null(new)) break
    if (runif(1) < new$W / tree$W) chosen = new$pick
    ok = if (side == 1) joined(tree, new) else joined(new, tree)
    tree = if (side == 1) join(tree, new) else join(new, tree)
    if (!ok) break
  }
  # (with the average acceptance over the last extension)
  attr(chosen, "last") = mean(built)
  chosen
}

test_that("metric = hierarchical: one use of hmc, langevin and nuts, from one point", {
  skip_on_cran()
  start = list(v = -0.8, x = c(1.1, -0.6))
  u = c(-0.8, 1.1, -0.6)
  set_metric(0, cbind(c(0.3, 0.3), c(-0.7, -0.7)))
  for (case in list(list(paste0("metropolis_hastings(hmc([v, x], step = 0.45, steps = 3, ", fixed, "))"), function() hierarchical_hmc(u, 0.45, 3), c("For $b = 2, 1, 2$ in this order", "\\exp\\left(0.3 - 0.7 \\, v\\right)")),
                    list(paste0("metropolis_hastings(langevin([v, x], 1, 0.5, ", fixed, "))"), function() hierarchical_langevin(u, 0.5), "s \\, M\\left(u\\right)^{-1}"),
                    list(paste0("nuts([v, x], step = 0.4, ", fixed, ")"), function() as.numeric(hierarchical_nuts(u, 0.4)), "where $v = M\\left(x\\right)^{-1} r$")))
    in_new_folder(c(funnel, algorithm(case[[1]], 1)), function(file)
    {
      all_written(ilike::write_algorithm(MCMC(file, initial_values = list(start)), format = "markdown"), case[[3]])
      ilike::MCMC(file, initial_values = rep(list(start), 6000), number_of_chains = 6000, seed = 1, results_name = "r", progress = FALSE)
      o = ilike::load_mcmc_output("r")
      seen = do.call(cbind, lapply(c("v", "x"), function(v) { p = o[o$ParameterName == v, ]; matrix(p$Value[order(p$Chain, p$Dimension)], nrow = 6000, byrow = TRUE) }))
      set.seed(2)
      simulated = t(replicate(6000, case[[2]]()))
      if (any(seen[, 1] == u[1]) || any(simulated[, 1] == u[1]))
        expect_gt(suppressWarnings(prop.test(c(sum(seen[, 1] == u[1]), sum(simulated[, 1] == u[1])), c(6000, 6000), correct = FALSE))$p.value, 1e-3)
      for (d in list(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(1, 1, 1), c(-1, 1, 0)))
        expect_gt(suppressWarnings(ks.test(seen %*% d, simulated %*% d))$p.value, 1e-4)
    })
})

# the fit replayed; terms: for the lower block, the features of each term as functions of v
replay_fit = function(chain, terms, phi, n0 = 5, rate = 0.75, centre = FALSE, clip = TRUE, q = 0.9, precondition = TRUE, upper = TRUE)
{
  T = length(terms)
  S = c(list(diag(1)), lapply(phi, function(p) diag(length(p))))
  P1 = 0
  P = lapply(phi, function(p) rbind(p, p, deparse.level = 0))
  mean_g = 0
  level = NULL
  out = NULL
  for (n in seq_len(nrow(chain$x) - 1))
  {
    u = chain$x[n + 1, ]
    eta = (n + n0)^-rate
    g = score(u)
    if (centre) { mean_g = (1 - eta) * mean_g + eta * g; g = g - mean_g }
    if (clip)
    {
      size = sqrt(sum(g^2))
      if (is.null(level)) level = size
      over = size > level
      if (over) g = g * level / size
      level = level * exp(eta * (over - (1 - q)))
    }
    f = lapply(terms, function(h) h(u[1]))
    S = c(list((1 - eta) * S[[1]] + eta), lapply(1:T, function(t) (1 - eta) * S[[t + 1]] + eta * outer(f[[t]], f[[t]])))
    parts = vapply(1:T, function(t) exp(as.vector(P[[t]] %*% f[[t]])), numeric(2))
    M = rowSums(parts)
    if (upper) P1 = P1 - eta * (1 - g[1]^2 / exp(P1)) / (if (precondition) S[[1]][1, 1] else 1)
    for (t in 1:T)
      for (i in 1:2)
        P[[t]][i, ] = P[[t]][i, ] - eta * (1 - g[i + 1]^2 / M[i]) * parts[i, t] / M[i] * as.vector(if (precondition) solve(S[[t + 1]], f[[t]]) else f[[t]])
    out = rbind(out, c(P1, unlist(lapply(P, colMeans))), deparse.level = 0)
  }
  list(trace = out, last = P)
}

test_that("score_fit: the masses are the ones that the formulas give", {
  skip_on_cran()
  start = list(v = -0.8, x = c(1.1, -0.6))
  one = "metric = hierarchical(upper = [v], lower = [x], features = [1, v], phi = [0.2, -0.5])"
  two = "metric = hierarchical(blocks = [block([v]), block([x], form = sum_exp, features = [[1, v], [v]], phi = [[0, -1], [0.1]])])"
  walk = function(move, adapt) algorithm(paste0("metropolis_hastings(", move, ", adapt = score_fit(", adapt, "))"), 300)
  cases = list(list(walk(paste0("hmc([v, x], step = 0.3, steps = 3, ", one, ")"), ""), list(function(v) c(1, v)), list(c(0.2, -0.5)), list(), "\\log \\ell \\leftarrow"),
               list(walk(paste0("langevin([v, x], 1, 0.4, ", one, ")"), "step = false, centre = true, quantile = 0.7, n0 = 2, rate = 0.6"), list(function(v) c(1, v)), list(c(0.2, -0.5)), list(centre = TRUE, q = 0.7, n0 = 2, rate = 0.6), c("$\\bar{g}$ starts at 0.", "The step size is not adapted.")),
               list(walk(paste0("langevin([v, x], 1, 0.4, ", two, ")"), "clip = false, precondition = false, upper = false"), list(function(v) c(1, v), function(v) v), list(c(0, -1), 0.1), list(clip = FALSE, precondition = FALSE, upper = FALSE), "for $b = 2$ (the other masses are constant"))
  for (case in cases)
  {
    run = adapted_chain(c(funnel, case[[1]]), start, case[[5]])
    replay = do.call(replay_fit, c(list(run, case[[2]], case[[3]]), case[[4]]))
    names = c("phi[1,1,1]", unlist(lapply(seq_along(case[[2]]), function(t) paste0("phi[2,", t, ",", seq_along(case[[3]][[t]]), "]"))))
    seen = vapply(names, function(v) run$trace[[grep(v, names(run$trace), fixed = TRUE)]], numeric(300))
    expect_equal(unname(seen), replay$trace, tolerance = 1e-6)
  }
})

test_that("score_fit: the step size, by each rule", {
  skip_on_cran()
  start = list(v = -0.8, x = c(1.1, -0.6))
  metric_text = "metric = hierarchical(upper = [v], lower = [x], features = [1, v], phi = [0.2, -0.5])"
  run = adapted_chain(c(funnel, algorithm(paste0("metropolis_hastings(langevin([v, x], 1, 0.4, ", metric_text, "), adapt = score_fit())"), 500)), start, "$s$ is not let below $0.01^{2}$ times its first value.")
  s = c(0.4, run$trace[[grep("scale", names(run$trace))]])
  alpha = 0.574 + diff(log(s)) / (1 + 1:500)^-0.6
  expect_true(all(alpha > -1e-7 & alpha < 1 + 1e-7))
  fit = function(n) replay_fit(list(x = run$x[1:n, , drop = FALSE]), list(function(v) c(1, v)), list(c(0.2, -0.5)))
  for (n in which(rowSums(diff(run$x) != 0) > 0 & 1:500 > 1)[1:40])
  {
    at = fit(n)
    M = function(u) exp(c(at$trace[n - 1, 1], at$last[[1]] %*% c(1, u[1])))
    q = function(to, from) sum(dnorm(to, from + s[n] / 2 * score(from) / M(from), sqrt(s[n] / M(from)), log = TRUE))
    u = run$x[n, ]; new = run$x[n + 1, ]
    expect_equal(alpha[n], min(1, exp(log_pi(new) - log_pi(u) + q(u, new) - q(new, u))), tolerance = 1e-5)
  }
  # kesten: the average acceptance that each change of the step (stored as its square) implies has to be a possible one
  run = adapted_chain(c(funnel, algorithm(paste0("nuts([v, x], step = 0.4, ", metric_text, ", adapt = score_fit(step_rule = kesten))"), 300)), start, "\\xi$ starts at $\\log \\varepsilon$")
  square = grep("scale", names(run$trace))
  expect_length(square, 1)
  expect_equal(run$final[[grep("scale", names(run$final))]], run$trace[[square]][300])
  step = c(0.4, sqrt(run$trace[[square]]))
  xi = log(0.4)
  K = sign_before = 0
  implied = numeric(300)
  for (n in 1:300)
  {
    e = (5 + n - 1)^-0.75
    new = (log(step[n + 1]) - (1 - e) * log(step[n])) / e
    implied[n] = 0.8 - (xi - new) / (5 + K)^-0.75
    if (sign(0.8 - implied[n]) * sign_before < 0) K = K + 1
    sign_before = sign(0.8 - implied[n])
    xi = new
  }
  expect_true(all(implied > -1e-6 & implied < 1 + 1e-6))
  expect_gt(length(unique(round(implied, 6))), 100)
  # and two uses are compared with a simulation, with a gain that makes the first change large
  begin = c(-0.8, 1.1, -0.6)
  twice = function(adapt = TRUE)
  {
    set_metric(0, cbind(c(0.2, 0.2), c(-0.5, -0.5)))
    u = hierarchical_nuts(begin, 0.2, 2)
    size = if (adapt) 0.2 * exp(-(0.1 - attr(u, "last"))) else 0.2
    fit = replay_fit(list(x = rbind(begin, as.numeric(u))), list(function(v) c(1, v)), list(c(0.2, -0.5)), n0 = 1)
    set_metric(fit$trace[1, 1], fit$last[[1]])
    as.numeric(hierarchical_nuts(as.numeric(u), size, 2))
  }
  in_new_folder(c(funnel, algorithm(paste0("nuts([v, x], step = 0.2, max_depth = 2, ", metric_text, ", adapt = score_fit(step_rule = kesten, target = 0.1, n0 = 1))"), 2)), function(file)
  {
    all_written(ilike::write_algorithm(MCMC(file, initial_values = list(start)), format = "markdown"), "the last extension of the trajectory")
    suppressWarnings(ilike::MCMC(file, initial_values = rep(list(start), 6000), number_of_chains = 6000, seed = 1, results_name = "r", progress = FALSE))
    o = ilike::load_mcmc_output("r")
    o = o[o$Iteration == 2, ]
    seen = do.call(cbind, lapply(c("v", "x"), function(v) { p = o[o$ParameterName == v, ]; matrix(p$Value[order(p$Chain, p$Dimension)], nrow = 6000, byrow = TRUE) }))
    set.seed(3)
    simulated = t(replicate(6000, twice()))
    still = t(replicate(6000, twice(FALSE)))
    p = function(other) min(vapply(list(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1)), function(d) suppressWarnings(ks.test(seen %*% d, other %*% d))$p.value, 1))
    expect_gt(p(simulated), 1e-4)
    expect_lt(p(still), 1e-4)
  })
})
