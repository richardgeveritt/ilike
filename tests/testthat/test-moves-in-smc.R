# (C3410) A move inside SMC must leave the sampler's current target invariant, not only the last one. A test
# of the posterior mean at the end cannot see a move that is invariant for the last target at every step: such
# a move goes to the right mean too early, and it is the evidence and the earlier targets that are wrong. So:
# many particles, one step of the moves at an intermediate target that is known exactly, and the moments after it.
# The moves here are those that build a sampler of their own from the model (bridges), beside plain ones.

mis_run = function(lines, particles, seed = 1, ...)
{
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  writeLines(lines, "m.ilike")
  z = suppressMessages(ilike::SMC("m.ilike", number_of_particles = particles, seed = seed, results_name = "r", smc_iterations_to_store = 50, ...))
  list(z = z, o = ilike::load_smc_output("r", wide = TRUE))
}

# eight chains of MCMC from one starting point: every stored value
mis_chains = function(lines, start, parallel)
{
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  writeLines(lines, "m.ilike")
  suppressMessages(ilike::MCMC("m.ilike", number_of_chains = 8, seed = 1, results_name = "r", parallel = parallel, initial_values = rep(list(start), 8)))
  ilike::load_mcmc_output("r")$Value
}

# theta ~ N(0, 2^2), z_t ~ N(theta, 0.8^2), y_t ~ N(z_t, 1), t = 1, 2, 3
mis_y = c(1.9, 0.4, -0.7)
mis_model = function(move, sequence, data = "  for (t in 1:3) y[t] ~ norm(z[t], 1)", extra = NULL)
  c("data { y = [1.9, 0.4, -0.7] }", "model {", "  theta ~ norm(0, 2)", "  for (t in 1:3) z[t] ~ norm(theta, 0.8)", data, "}",
    "algorithm s {", "  for (t in 1:3) move w = metropolis(norm_rw(z[t], 0.9))", paste0("  move m = ", move), paste0("  sequence = ", sequence), extra, "}")
# (theta, z) with the data's precision q for each y_t
mis_exact = function(q, mean = mis_y)
{
  P = diag(c(1/4 + 3/0.64, rep(1/0.64 + q, 3)))
  P[1, 2:4] = P[2:4, 1] = -1/0.64
  V = solve(P)
  list(mean = as.vector(V %*% c(0, q*mean)), var = diag(V))
}
# the generation after the moves at the first target: its moments, in standard errors
expect_invariant = function(run, exact, columns = c("theta_1", "z_1", "z_2", "z_3"))
{
  x = as.matrix(run$o[run$o$Target == 2, columns])
  n = nrow(x)
  # (resampled particles: fewer than n are independent, hence 6 and not 4)
  expect_lt(max(abs(colMeans(x) - exact$mean)/sqrt(exact$var/n)), 6)
  expect_lt(max(abs(apply(x, 2, var)/exact$var - 1)/sqrt(2/n)), 6)
}
mis_moves = c("metropolis(norm_rw(theta, 1.5))", "annealed(norm_rw(theta, 1.5), bridges = 3, kernel = w)", "annealed(norm_rw(theta, 1.5), bridges = 3, kernel = w, bridge = geometric)",
              "annealed(langevin(theta, 1, 0.9), bridges = 2, kernel = w, sweeps = 2)", "averaged(norm_rw(theta, 1.1), latent = z, points = 4)",
              "conditional_smc(z, particles = 3, bridges = 2, kernel = w)", "conditional_is(z, points = 4)")

test_that("moves inside SMC leave an intermediate target of an annealing invariant", {
  skip_on_cran()
  for (move in mis_moves)
    expect_invariant(mis_run(mis_model(move, "annealing(p, [0, 0.3, 1])"), if (grepl("conditional_smc", move)) 15000 else 40000), mis_exact(0.3))
  # in parallel too (the paths' samplers are copied)
  expect_invariant(mis_run(mis_model(mis_moves[2], "annealing(p, [0, 0.3, 1])"), 40000, parallel = TRUE), mis_exact(0.3))
})

# (C5320) the bridges run the cycle's own w, which the threads share: its reverse pass must not turn round
# another thread's scan. Closeness to the exact answer does not show this, so the runs are compared exactly
test_that("moves with bridges and a kernel in a loop: a parallel run is the sequential one", {
  loops = c("  for (t in 1:3) move w = metropolis(norm_rw(z[t], 0.9))", "  for (t in 1:3) move w = gibbs(z[t])")
  for (move in mis_moves[c(2, 6)])
    for (w in loops)
    {
      lines = mis_model(move, "annealing(p, [0, 0.3, 1])")
      lines[grep("move w", lines)] = w
      runs = lapply(c(FALSE, TRUE), function(parallel) mis_run(lines, 1000, parallel = parallel))
      expect_identical(as.numeric(runs[[2]]$z), as.numeric(runs[[1]]$z))
      columns = c("theta_1", "z_1", "z_2", "z_3", "LogWeight")
      expect_identical(runs[[2]]$o[, columns], runs[[1]]$o[, columns])
    }
  # and the chains of MCMC
  for (move in mis_moves[c(2, 6)])
  {
    lines = mis_model(move, "none")
    lines[grep("sequence =", lines)] = "  termination = iterations(200)"
    start = list(theta = 0, z = matrix(0, 3, 1))
    expect_identical(mis_chains(lines, start, TRUE), mis_chains(lines, start, FALSE))
  }
})

# (C5330) the move's inner sampler: each thread has a copy of its own (one shared by all crashed R)
test_that("the split-merge sampler: a parallel run is the sequential one", {
  for (anneal in c("", "anneal = true"))
  {
    lines = function(last)
      c("data { y = [-1.2, -0.9, 0.3, 1.1, 1.4] }", "model {", "  p ~ dirichlet([1, 1, 1, 1, 1])", "  for (i in 1:5) z[i] ~ categorical(p)", "  for (k in 1:5) mu[k] ~ norm(0, 2)",
        "  for (i in 1:5) y[i] ~ norm(mu[z[i]], 0.5)", "  integrate p with conjugate", "  integrate mu with conjugate", "}", "algorithm s {",
        paste0("  move s = conditional_smc(z, particles = 3, sequence = split_merge(", anneal, "))"), last, "}")
    runs = lapply(c(FALSE, TRUE), function(parallel) mis_run(lines("  sequence = annealing(q, [0, 0.3, 1])"), 1000, parallel = parallel))
    expect_identical(as.numeric(runs[[2]]$z), as.numeric(runs[[1]]$z))
    columns = c(paste0("z_", 1:5), "LogWeight")
    expect_identical(runs[[2]]$o[, columns], runs[[1]]$o[, columns])
    start = list(z = matrix(1, 5, 1))
    sequential = mis_chains(lines("  termination = iterations(200)"), start, FALSE)
    expect_identical(mis_chains(lines("  termination = iterations(200)"), start, TRUE), sequential)
    expect_gt(length(unique(sequential)), 1)
  }
})

test_that("moves inside SMC leave an intermediate target of other sequences invariant", {
  skip_on_cran()
  bridged = mis_moves[c(2, 6)]
  for (move in bridged)
  {
    n = if (grepl("conditional_smc", move)) 15000 else 40000
    # a parameter of the target
    expect_invariant(mis_run(mis_model(move, "parameter(s, [4, 2, 1])", "  for (t in 1:3) y[t] ~ norm(z[t], s)"), n), mis_exact(1/4))
    # some factors enter as others leave
    lines = mis_model(move, "annealing(p, [0, 0.3, 1], factors = [b], from = [a])", "  factor a = cpp::a\n  factor b = cpp::b")
    lines = append(lines, c("cpp {", "double a(const Parameters &p, const Data &d) { return -0.5*2.0*arma::accu(arma::square(p[\"z\"] - 1.0)); }",
                            "double b(const Parameters &p, const Data &d) { return -0.5*arma::accu(arma::square(arma::vectorise(d[\"y\"]) - arma::vectorise(p[\"z\"]))); }", "}"), 1)
    q = 2*0.7 + 0.3
    expect_invariant(mis_run(lines, n), mis_exact(q, (2*0.7*1 + 0.3*mis_y)/q))
  }
})

test_that("jumps with bridges inside SMC: the evidence and the models' probabilities at every target", {
  skip_on_cran()
  Y = matrix(c(0.1, 1.2, 0.9, 0.4, 1.3, 0.2, 0.7, -0.4, 0.6), 3)
  prior = c(0.5, 0.3, 0.2)
  # y_ij ~ N(mu_j, 1) to the power q, mu_j ~ N(0, 1)
  log_z = function(q) log(prior) + cumsum(apply(Y, 2, function(y) { n = length(y); -q*n/2*log(2*pi) - 0.5*log(1 + q*n) - 0.5*(q*sum(y^2) - q^2*sum(y)^2/(1 + q*n)) }))
  lines = function(jump, cpp = NULL)
    c(paste0("data { y = [", paste(apply(Y, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "] }"), "model {", "  k ~ categorical([0.5, 0.3, 0.2])",
      "  for (j in 1:k) mu[j] ~ norm(0, 1)", "  for (j in 1:k) for (i in 1:3) y[i, j] ~ norm(mu[j], 1)", "}", cpp, "algorithm s {", "  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7))",
      paste0("  move m = ", jump), "  termination = iterations(3)", "  sequence = annealing(p, [0, 0.15, 0.5, 1])", "}")
  cpp = c("cpp {", "Parameters draw_u(RandomNumberGenerator &rng, const Parameters &p, const Data &d) { Parameters u; int k = (int)p[\"k\"][0]; if (p[\"k_proposed\"][0] > k) u[\"u\"] = arma::mat(1, 1, arma::fill::value(rnorm(rng, 0.0, 1.0))); return u; }",
          "double log_u(const Parameters &p, const Data &d) { int k = (int)p[\"k\"][0]; if (p[\"k_proposed\"][0] > k) return dnorm(p[\"u\"][0], 0.0, 1.0); return 0.0; }",
          "Parameters jump(const Parameters &p, const Data &d) { Parameters out; arma::mat mu = p[\"mu\"]; int k = (int)p[\"k\"][0];",
          "  if (p[\"k_proposed\"][0] > k) mu(k) = p[\"u\"][0] + 0.5 * mu(k - 1); else out[\"u\"] = arma::mat(1, 1, arma::fill::value(mu(k - 1) - 0.5 * mu(k - 2)));", "  out[\"mu\"] = mu; return out; }", "}")
  for (jump in c("birth_death(k, [mu])", "birth_death(k, [mu], bridges = 3, kernel = w)", "rj(k, [mu], auxiliary = cpp::draw_u, log_auxiliary = cpp::log_u, map = cpp::jump, bridges = 3, kernel = w)"))
  {
    run = mis_run(lines(jump, if (grepl("^rj", jump)) cpp), 20000)
    for (t in 1:3)
    {
      g = run$o[run$o$Target == t, ]
      exact = log_z(c(0.15, 0.5, 1)[t])
      w = exp(g$LogWeight)
      expect_equal(g$NormalisingConstant[1], log(sum(exp(exact))), tolerance = 0.01)
      expect_lt(max(abs(vapply(1:3, function(k) sum(w[g$k_1 == k]), 1)/sum(w) - exp(exact)/sum(exp(exact)))), 0.02)
    }
  }
})

test_that("the evidence with annealed moves, for which the posterior mean alone was tested before", {
  skip_on_cran()
  log_z = function(y, v, v0) { V = diag(v, length(y)) + v0; -0.5*(length(y)*log(2*pi) + as.numeric(determinant(V)$modulus) + sum(y*solve(V, y))) }
  for (move in mis_moves[c(2, 3, 6)])
  {
    z = mis_run(mis_model(move, "annealing(p, [0, 0.05, 0.15, 0.35, 0.65, 1])", extra = "  termination = iterations(3)"), if (grepl("conditional_smc", move)) 5000 else 20000)$z
    expect_equal(as.numeric(z), log_z(mis_y, 1.64, 4), tolerance = 0.01)
  }
})

test_that("moves with bridges are refused where they cannot follow the sequence", {
  refused = function(lines, message) expect_error(mis_run(lines, 10), message)
  for (move in mis_moves[c(2, 6)])
  {
    refused(mis_model(move, "level_set(l)", extra = c("  target = cess(0.5)", "  termination = stable(1e-2, 1)")), "bridges = K\\) is not available with sequence = level_set")
    refused(mis_model(move, "nested_sampling(l)", extra = c("  target = cess(0.5)", "  termination = remaining(0.5)")), "is not available with sequence = nested_sampling")
    refused(mis_model(move, "data(f, [0, 0.5, 1])"), "is not available with sequence = data")
    refused(mis_model(move, "annealing(p, [0, 1, 2], objective = posterior)"), "objective = posterior")
    refused(mis_model(move, "annealing(p, [0, 0.5, 1])", extra = "  proposal = [norm(theta, 0, 2), norm(z[1], 0, 1), norm(z[2], 0, 1), norm(z[3], 0, 1)]"), "importance proposal|proposal")
  }
  # (without bridges, nothing to follow)
  expect_true(is.finite(as.numeric(mis_run(mis_model("averaged(norm_rw(theta, 1.1), latent = z, points = 3)", "annealing(p, [0, 1, 2], objective = posterior)"), 50)$z)))
})

test_that("the split-merge sampler inside SMC leaves an intermediate target of an annealing invariant", {
  skip_on_cran()
  y = c(-1.2, -0.9, 0.3, 1.1, 1.4)
  # five points, five labels: the exact distribution of z with the likelihood to the power 0.3
  Z = as.matrix(expand.grid(rep(list(1:5), 5)))
  log_p = apply(Z, 1, function(z)
  {
    l = 0
    for (k in unique(z)) { v = y[z == k]; V = 0.25*diag(length(v)) + 4; l = l - 0.5*length(v)*log(2*pi) - 0.5*determinant(V)$modulus[1] - 0.5*sum(v*solve(V, v)) }
    sum(lgamma(1 + tabulate(z, 5))) + 0.3*l
  })
  P = exp(log_p - max(log_p)); P = P/sum(P)
  clusters = function(z) apply(z, 1, function(v) length(unique(v)))
  for (anneal in c("", "anneal = true"))
  {
    n = 40000
    run = mis_run(c("data { y = [-1.2, -0.9, 0.3, 1.1, 1.4] }", "model {", "  p ~ dirichlet([1, 1, 1, 1, 1])", "  for (i in 1:5) z[i] ~ categorical(p)", "  for (k in 1:5) mu[k] ~ norm(0, 2)",
                    "  for (i in 1:5) y[i] ~ norm(mu[z[i]], 0.5)", "  integrate p with conjugate", "  integrate mu with conjugate", "}", "algorithm s {",
                    paste0("  move s = conditional_smc(z, particles = 3, sequence = split_merge(", anneal, "))"), "  sequence = annealing(q, [0, 0.3, 1])", "}"), n)
    x = as.matrix(run$o[run$o$Target == 2, paste0("z_", 1:5)])
    exact = vapply(1:5, function(k) sum(P[clusters(Z) == k]), 1)
    expect_lt(max(abs(tabulate(clusters(x), 5)/n - exact)/sqrt(exact*(1 - exact)/n)), 6)
    together = sum(P[Z[, 1] == Z[, 2]])
    expect_lt(abs(mean(x[, 1] == x[, 2]) - together)/sqrt(together*(1 - together)/n), 6)
  }
})

test_that("path sampling by MCMC at fixed powers with bridges; and annealing without its factors stops", {
  skip_on_cran()
  exact = { V = diag(1.64, 3) + 4; -0.5*(3*log(2*pi) + as.numeric(determinant(V)$modulus) + sum(mis_y*solve(V, mis_y))) }
  estimate = function(sequence, method = "mcmc", settings = "  termination = iterations(20000)", move = mis_moves[2], ...)
  {
    f = tempfile(fileext = ".ilike")
    on.exit(unlink(f))
    writeLines(mis_model(move, sequence, extra = settings), f)
    suppressMessages(ilike::path_sampling(f, method = method, seed = 1, ...))
  }
  e = estimate("annealing(p, [0, 1], factors = [y])", grid = seq(0, 1, length.out = 9)^2)
  expect_lt(abs(e$Estimate - exact), 0.15)
  e = estimate("annealing(p, [0, 1], factors = [y])", "unbiased", c("  move t = metropolis(norm_rw(theta, 1.5))", "  estimator = unbiased(burn_in = 20, length = 120, lag = 20)"), mis_moves[6], pairs = 300)
  expect_lt(abs(e$Estimate - exact)/e$StandardError, 4)
  expect_error(estimate("annealing(p, [0, 1])", grid = c(0, 0.5, 1)), "list the factors to anneal")
})

test_that("the split-merge sampler where the factor of the allocations is itself raised to a power", {
  skip_on_cran()
  # the first particles have uniform labels; the target is p(z)^0.3 times the likelihood, or its power 0.3
  y = c(-1.2, -0.9, 0.3, 1.1, 1.4)
  Z = as.matrix(expand.grid(rep(list(1:5), 5)))
  log_prior = apply(Z, 1, function(z) sum(lgamma(1 + tabulate(z, 5))))
  log_lik = apply(Z, 1, function(z) sum(vapply(unique(z), function(k) { v = y[z == k]; V = 0.25*diag(length(v)) + 4; -0.5*(length(v)*log(2*pi) + determinant(V)$modulus[1] + sum(v*solve(V, v))) }, 1)))
  clusters = function(z) apply(z, 1, function(v) length(unique(v)))
  for (case in list(list("[p]", 1, ""), list("[p, mu]", 0.3, "anneal = true")))
  {
    P = exp(0.3*log_prior + case[[2]]*log_lik)
    exact = vapply(1:5, function(k) sum(P[clusters(Z) == k]), 1)/sum(P)
    n = 40000
    run = mis_run(c("data { y = [-1.2, -0.9, 0.3, 1.1, 1.4] }", "model {", "  p ~ dirichlet([1, 1, 1, 1, 1])", "  for (i in 1:5) z[i] ~ categorical(p)", "  for (k in 1:5) mu[k] ~ norm(0, 2)",
                    "  for (i in 1:5) y[i] ~ norm(mu[z[i]], 0.5)", "  integrate p with conjugate", "  integrate mu with conjugate", "}", "algorithm s {",
                    paste0("  move s = conditional_smc(z, particles = 3, sequence = split_merge(", case[[3]], "))"), "  proposal = density(simulate = cpp::draw_z, log = cpp::log_z)", "  termination = iterations(3)",
                    paste0("  sequence = annealing(q, [0, 0.1, 0.3, 1], factors = ", case[[1]], ")"), "}", "cpp {",
                    "Parameters draw_z(RandomNumberGenerator &rng) { Parameters out; arma::mat z(5, 1); for (int i = 0; i < 5; ++i) z(i) = std::min(5.0, std::floor(5.0*runif(rng)) + 1.0); out[\"z\"] = z; return out; }",
                    "double log_z(const Parameters &p) { return -5.0*std::log(5.0); }", "}"), n)
    x = as.matrix(run$o[run$o$Target == 3, paste0("z_", 1:5)])
    expect_lt(max(abs(tabulate(clusters(x), 5)/n - exact)), 0.012)
  }
})
