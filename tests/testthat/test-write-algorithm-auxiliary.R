# write_algorithm() for the exchange moves (and distributions with an unknown constant) and for the split-merge sampler.
# Many chains are started from one point; the text's formulas, simulated here in R, have to give the same distribution
# after one or two uses of the move.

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
# the variable after n uses of the move, in many chains from one point: a row for each chain
many_chains = function(file, name, start, n, chains)
{
  suppressWarnings(ilike::MCMC(file, initial_values = rep(list(start), chains), number_of_chains = chains, seed = 1, results_name = "r", progress = FALSE))
  o = ilike::load_mcmc_output("r")
  o = o[o$ParameterName == name & o$Iteration == n, ]
  matrix(o$Value[order(o$Chain, o$Dimension)], nrow = chains, byrow = TRUE)
}

# a field on a complete graph of four sites: edges once each
edges = combn(4, 2)
sites = "nb = [[2, 3, 4], [1, 3, 4], [1, 2, 4], [1, 2, 3]]; nn = [3, 3, 3, 3]"
ising = list(values = 0:1, statistic = function(x) sum((2 * x[edges[1, ]] - 1) * (2 * x[edges[2, ]] - 1)))
potts = list(values = 1:3, statistic = function(x) sum(x[edges[1, ]] == x[edges[2, ]]))
for (k in c("ising", "potts"))
{
  field = get(k)
  field$all = as.matrix(expand.grid(rep(list(field$values), 4)))
  field$s = apply(field$all, 1, field$statistic)
  assign(k, field)
}
exact_draw = function(field, b) unname(field$all[sample(length(field$s), 1, prob = exp(b * (field$s - max(field$s)))), ])
one_sweep = function(field, x, b, order = 1:4)
{
  for (i in order)
  {
    p = vapply(field$values, function(v) exp(b * field$statistic(replace(x, i, v))), 1)
    x[i] = sample(field$values, 1, prob = p)
  }
  x
}
# e of the text, from b to b_new
estimate = function(field, b, b_new, draw, bridges = 0, times = 1)
{
  u = draw(b_new)
  path = b_new + (0:(bridges + 1)) / (bridges + 1) * (b - b_new)
  log_e = 0
  for (k in 0:bridges)
  {
    if (k > 0)
      for (j in seq_len(times))
        u = one_sweep(field, one_sweep(field, u, path[k + 1]), path[k + 1], 4:1)
    log_e = log_e + (path[k + 2] - path[k + 1]) * field$statistic(u)
  }
  exp(log_e)
}
averaged = function(N, noisy, b, b_new, e)
{
  if (N == 1) return(e(b, b_new))
  if (noisy || runif(1) < 0.5) return(mean(replicate(N, e(b, b_new))))
  1 / mean(c(1 / e(b, b_new), replicate(N - 1, e(b_new, b))))
}
# one use of the move with a random walk; s: the statistic of the field in the target; the prior is uniform on (0, 2)
exchange_walk = function(b, s, h, e, N = 1, noisy = FALSE)
{
  b_new = b + h * rnorm(1)
  if (b_new < 0 || b_new > 2) return(b)
  if (runif(1) < exp((b_new - b) * s) * averaged(N, noisy, b, b_new, e)) b_new else b
}
compare_exchange = function(statement, move, start, simulate, text, data = "x = [1, 1, 0, 1]", uses = 1, extra = NULL, cpp = NULL, chains = 6000)
  in_new_folder(c(cpp, paste0("data { ", sites, "; ", data, " }"), "model {", "  beta ~ unif(0, 2)", paste0("  ", c(statement, extra)), "}", "algorithm g {", paste0("  move m = ", move), paste0("  termination = iterations(", uses, ")"), "}"), function(file)
  {
    all_written(ilike::write_algorithm(MCMC(file, initial_values = list(start)), format = "markdown"), text)
    seen = many_chains(file, "beta", start, uses, chains)[, 1]
    set.seed(3)
    simulated = replicate(chains, simulate(start$beta))
    expect_gt(prop.test(c(sum(seen == start$beta), sum(simulated == start$beta)), c(chains, chains))$p.value, 1e-3)
    expect_gt(suppressWarnings(ks.test(seen, simulated))$p.value, 1e-3)
  })

test_that("exchange with a random walk: one use from one point", {
  skip_on_cran()
  x = c(1, 1, 0, 1)
  s = ising$statistic(x)
  drawn = function(b) exact_draw(ising, b)
  e = function(b, b_new) estimate(ising, b, b_new, drawn)
  statement = "x ~ ising(beta, nb, nn)"
  start = list(beta = 0.3)
  compare_exchange(statement, "exchange(norm_rw(beta, 0.5))", start, function(b) exchange_walk(b, s, 0.5, e), c("an exact draw (by coupling from the past)", "\\pi\\left(X\\right) / Z_{x}\\left(\\beta\\right)"))
  compare_exchange(statement, "exchange(norm_rw(beta, 0.5), points = 3)", start, function(b) exchange_walk(b, s, 0.5, e, 3), "The estimate is averaged")
  compare_exchange(statement, "exchange(norm_rw(beta, 0.5), points = 2, noisy = true)", start, function(b) exchange_walk(b, s, 0.5, e, 2, TRUE), "This is the noisy exchange algorithm")
  compare_exchange(statement, "exchange(norm_rw(beta, 0.5), bridges = 2, bridge_sweeps = 2)", start, function(b) exchange_walk(b, s, 0.5, function(b, b_new) estimate(ising, b, b_new, drawn, 2, 2)), "2 times a sweep and then a sweep in the reverse order")
  # approximate draws: from elements with equal probabilities, for data
  rough = function(b) one_sweep(ising, sample(0:1, 4, replace = TRUE), b)
  compare_exchange(statement, "exchange(norm_rw(beta, 0.5), simulate = sweeps(1))", start, function(b) exchange_walk(b, s, 0.5, function(b, b_new) estimate(ising, b, b_new, rough)),
                   c("from elements drawn independently, with equal probabilities for their values", "This draw is approximate."))
  # two replicates
  compare_exchange("x ~ ising(beta, nb, nn, replicates = 2)", "exchange(norm_rw(beta, 0.5))", start,
                   function(b) exchange_walk(b, s + ising$statistic(c(0, 0, 0, 0)), 0.5, function(b, b_new) e(b, b_new) * e(b, b_new)), "Do this $2$ times", data = "x = [[1, 1, 0, 1], [0, 0, 0, 0]]")
  # on a transformed scale
  scaled = function(b)
  {
    b_new = 2 * plogis(qlogis(b / 2) + rnorm(1))
    if (runif(1) < exp((b_new - b) * s) * b_new * (2 - b_new) / (b * (2 - b)) * e(b, b_new)) b_new else b
  }
  compare_exchange(statement, "exchange(norm_rw(beta, 1), transform = auto)", start, scaled, "\\frac{\\tilde{\\pi}\\left(z'\\right)}")
})

test_that("exchange for a potts field that is a parameter, and for a distribution written in C++", {
  skip_on_cran()
  x = c(1, 1, 3, 1)
  s = potts$statistic(x)
  start = list(beta = 0.8, x = x)
  latent = function(b) one_sweep(potts, x, b)
  compare_exchange("x ~ potts(beta, 3, nb, nn)", "exchange(norm_rw(beta, 0.6), simulate = sweeps(1))", start, function(b) exchange_walk(b, s, 0.6, function(b, b_new) estimate(potts, b, b_new, latent)),
                   "$1$ sweep from the current $x$", data = "y = [1, 1, 3, 1]", extra = "for (i in 1:4) y[i] ~ norm(x[i], 1)")
  compare_exchange("x ~ potts(beta, 3, nb, nn)", "exchange(norm_rw(beta, 0.6))", start, function(b) exchange_walk(b, s, 0.6, function(b, b_new) estimate(potts, b, b_new, function(b) exact_draw(potts, b))),
                   "an exact draw", data = "y = [1, 1, 3, 1]", extra = "for (i in 1:4) y[i] ~ norm(x[i], 1)")
  # x_i > 0 with density proportional to exp(-beta x_i)
  cpp = c("cpp {", "double potential(const arma::mat &field, const Parameters &p, const Data &d) { return -p[\"beta\"][0] * arma::accu(field); }",
          "Parameters draw(RandomNumberGenerator &rng, const Parameters &p, const Data &d) { Parameters out; arma::mat x(3, 1); for (int i = 0; i < 3; ++i) x(i) = rexp(rng, p[\"beta\"][0]); out[\"x\"] = x; return out; }", "}")
  compare_exchange("x ~ unnormalised(log = cpp::potential, given = [beta], simulate = exact(cpp::draw))", "exchange(norm_rw(beta, 0.6))", list(beta = 0.8), function(b) exchange_walk(b, -3.6, 0.6, function(b, b_new) exp(-(b - b_new) * sum(rexp(3, b_new)))),
                   "a draw made by the function `draw`", data = "x = [0.4, 2, 1.2]", cpp = cpp)
})

test_that("exchange, averaged, noisy and with bridges, where the estimate varies much", {
  skip_on_cran()
  # twelve x_i > 0 with density proportional to exp(-beta x_i); a sweep draws each one again
  cpp = c("cpp {", "double potential(const arma::mat &field, const Parameters &p, const Data &d) { return -p[\"beta\"][0] * arma::accu(field); }",
          "Parameters draw(RandomNumberGenerator &rng, const Parameters &p, const Data &d) { Parameters out; arma::mat x(12, 1); for (int i = 0; i < 12; ++i) x(i) = rexp(rng, p[\"beta\"][0]); out[\"x\"] = x; return out; }",
          "void sweep(RandomNumberGenerator &rng, Parameters &p, const Data &d) { arma::mat &x = p[\"x\"]; if (x.n_elem != 12) x = arma::mat(12, 1); for (int i = 0; i < 12; ++i) x(i) = rexp(rng, p[\"beta\"][0]); }",
          "void back(RandomNumberGenerator &rng, Parameters &p, const Data &d) { arma::mat &x = p[\"x\"]; for (int i = 11; i >= 0; --i) x(i) = rexp(rng, p[\"beta\"][0]); }", "}")
  x = c(1.4, 4, 2.2, 1.3, 2.9, 3.5, 1.2, 1.7, 5.4, 1.6, 2.1, 2.7)
  e = function(K) function(b, b_new)
  {
    path = b_new + (0:(K + 1)) / (K + 1) * (b - b_new)
    exp(-sum(diff(path) * vapply(path[1:(K + 1)], function(v) rgamma(1, 12, v), 1)))
  }
  statement = "x ~ unnormalised(log = cpp::potential, given = [beta], simulate = exact(cpp::draw), reverse = cpp::back)"
  both = "x ~ unnormalised(log = cpp::potential, given = [beta], simulate = sweeps(cpp::sweep, 1), reverse = cpp::back)"
  compare = function(statement, move, simulate, text)
    compare_exchange(statement, move, list(beta = 0.8), simulate, text, data = paste0("x = [", paste(x, collapse = ", "), "]"), cpp = cpp, chains = 40000)
  compare(statement, "exchange(norm_rw(beta, 0.7), points = 20)", function(b) exchange_walk(b, -sum(x), 0.7, e(0), 20), "$e_{2}, \\ldots, e_{20}$ independently")
  compare(statement, "exchange(norm_rw(beta, 0.7), points = 20, noisy = true)", function(b) exchange_walk(b, -sum(x), 0.7, e(0), 20, TRUE), "This is the noisy exchange algorithm")
  compare(both, "exchange(norm_rw(beta, 0.7), bridges = 3)", function(b) exchange_walk(b, -sum(x), 0.7, e(3)), c("A sweep is made by the function `sweep`", "The sweep in the reverse order is made by the function `back`"))
})

test_that("exchange with a Langevin proposal: two uses from one point, with the draws of each point kept", {
  skip_on_cran()
  s = ising$statistic(c(1, 1, 0, 1))
  slope = function(b) s - mean(replicate(2, ising$statistic(exact_draw(ising, b))))
  simulate = function(b)
  {
    g = slope(b)
    for (n in 1:2)
    {
      b_new = rnorm(1, b + 0.1 * g, sqrt(0.2))
      if (b_new < 0 || b_new > 2) next
      g_new = slope(b_new)
      r = exp((b_new - b) * s) * dnorm(b, b_new + 0.1 * g_new, sqrt(0.2)) / dnorm(b_new, b + 0.1 * g, sqrt(0.2)) * estimate(ising, b, b_new, function(b) exact_draw(ising, b))
      if (runif(1) < r) { b = b_new; g = g_new }
    }
    b
  }
  compare_exchange("x ~ ising(beta, nb, nn, gradient = estimate(points = 2))", "exchange(langevin(beta, 1, 0.2))", list(beta = 0.3), simulate, c("They are drawn once for each point, and kept with it", "equal to 1; it is there only to give moves an estimate"), uses = 2)
})

test_that("exchange beside an estimated constant, and the starting value", {
  described = function(statement, move)
    in_new_folder(c(paste0("data { ", sites, "; x = [1, 1, 0, 1] }"), "model {", "  beta ~ unif(0, 2)", paste0("  ", statement), "}", "algorithm g {", paste0("  move m = ", move), "  termination = iterations(3)", "}"),
                  function(file) ilike::write_algorithm(MCMC(file), format = "markdown"))
  text = described("x ~ ising(beta, nb, nn, normaliser = sav(at = 0.3))", "exchange(norm_rw(beta, 0.5))")
  expect_match(text, "in this move $e$ is in its place", fixed = TRUE)
  text = described("x ~ ising(beta, nb, nn)", "exchange(norm_rw(beta, 0.5))")
  expect_false(grepl("The starting value of $x$", text, fixed = TRUE))
})

# --- split-merge ------------------------------------------------------------------------------

test_that("split_merge: one use from one point, against the text", {
  skip_on_cran()
  y = c(-1.4, -0.9, 0.3, 1.1, 1.6, -0.2, 0.7, -1.9)
  # the two factors for the points that are present, with labels z (0: absent)
  known = new.env()
  log_gamma = function(z, K)
  {
    key = paste(c(K, z), collapse = "")
    if (is.null(known[[key]]))
      known[[key]] = find_log_gamma(z, K)
    known[[key]]
  }
  find_log_gamma = function(z, K)
  {
    counts = tabulate(z, K)
    n = sum(counts)
    out = lfactorial(K) - lfactorial(K - sum(counts > 0)) + lgamma(K) - lgamma(K + n) + sum(lgamma(1 + counts))
    for (k in which(counts > 0))
    {
      v = y[which(z == k)]
      V = 0.25 * diag(length(v)) + 4
      out = out - 0.5 * (length(v) * log(2 * pi) + as.numeric(determinant(V)$modulus) + sum(v * solve(V, v)))
    }
    out
  }
  use = function(z, K, P, A, anneal, scheme)
  {
    n = length(z)
    a = sample(n, A)
    S = which(z %in% z[a])
    free = setdiff(1:K, z[-S])
    B = min(A, length(free))
    if (B == 1) return(z)
    rest = setdiff(S, a)
    s = c(a, rest[sample.int(length(rest))])
    m = length(s)
    outside = replace(z, S, 0)
    # a particle: the blocks (1, 2, ...) of s_1, ..., s_t; its points as labels
    labels = function(blocks) replace(outside, s[seq_along(blocks)], free[blocks])
    g = function(blocks) log_gamma(labels(blocks), K)
    target = function(blocks)
    {
      t = length(blocks)
      if (!anneal || (m == A)) return(g(blocks))
      if (t <= A) 0 else g(blocks) + ((t - A) / (m - A) - 1) * g(blocks[1:A])
    }
    current = match(z[s], unique(z[s]))
    particles = rep(list(1), P)
    W = rep(1 / P, P)
    for (t in 2:m)
    {
      if (1 / sum(W^2) < P / 2)
      {
        particles = particles[conditional_ancestors(W, scheme)]
        W = rep(1 / P, P)
      }
      for (i in 1:P)
      {
        have = max(particles[[i]])
        choices = seq_len(if ((t <= A) && (have < B)) have + 1 else have)
        values = exp(vapply(choices, function(k) target(c(particles[[i]], k)), 1) - target(particles[[i]]))
        W[i] = W[i] * sum(values)
        particles[[i]] = c(particles[[i]], if (i == 1) current[t] else choices[sample.int(length(choices), 1, prob = values)])
      }
      W = W / sum(W)
    }
    blocks = particles[[sample.int(P, 1, prob = W)]]
    replace(z, s, free[sample.int(length(free), max(blocks))][blocks])
  }
  # (labels, the start, particles, anchors, anneal, the scheme: with eight points most uses resample)
  cases = list(list(3, c(1, 1, 2, 1, 2), 3, 2, FALSE, "systematic"), list(5, c(4, 4, 4, 4, 4), 2, 2, TRUE, "systematic"), list(5, c(1, 2, 2, 3, 3), 5, 3, FALSE, "systematic"),
               list(2, c(1, 1, 1, 2, 1, 1, 1, 1), 8, 2, FALSE, "stratified"), list(2, c(1, 1, 1, 2, 1, 1, 1, 1), 8, 2, FALSE, "multinomial"), list(3, c(1, 1, 1, 1, 1, 1, 1, 2), 10, 3, TRUE, "residual"))
  for (case in cases)
  {
    K = case[[1]]
    n = length(case[[2]])
    ones = paste(rep(1, K), collapse = ", ")
    in_new_folder(c(paste0("data { y = [", paste(y[1:n], collapse = ", "), "] }"), "model {", paste0("  p ~ dirichlet([", ones, "])"), paste0("  for (i in 1:", n, ") z[i] ~ categorical(p)"), paste0("  for (k in 1:", K, ") mu[k] ~ norm(0, 2)"),
                    paste0("  for (i in 1:", n, ") y[i] ~ norm(mu[z[i]], 0.5)"), "  integrate p with conjugate", "  integrate mu with conjugate", "}", "algorithm g {",
                    paste0("  move s = conditional_smc(z, particles = ", case[[3]], ", sequence = split_merge(anchors = ", case[[4]], ", anneal = ", if (case[[5]]) "true" else "false", ")", if (case[[6]] != "systematic") paste0(", resampling_scheme = ", case[[6]]), ")"), "  termination = iterations(1)", "}"), function(file)
    {
      start = list(z = case[[2]])
      all_written(ilike::write_algorithm(MCMC(file, initial_values = list(start)), format = "markdown"), paste0("< ", format(case[[3]] / 2), "$, resample as given below"), paste("conditional", case[[6]], "resampling"), paste0("\\frac{", K, "!}"), if (case[[5]]) "\\zeta_{t}")
      seen = many_chains(file, "z", start, 1, 6000)
      set.seed(3)
      simulated = t(replicate(8000, use(case[[2]], K, case[[3]], case[[4]], case[[5]], case[[6]])))
      key = function(m) apply(m, 1, paste, collapse = "")
      all = unique(c(key(seen), key(simulated)))
      counts = rbind(table(factor(key(seen), all)), table(factor(key(simulated), all)))
      rare = colSums(counts) < 20
      counts = cbind(counts[, !rare, drop = FALSE], if (sum(counts[, rare]) >= 20) rowSums(counts[, rare, drop = FALSE]))
      expect_gt(ncol(counts), 2)
      expect_gt(chisq.test(counts)$p.value, 1e-3)
    })
  }
})

test_that("split_merge inside SMC: the sampler in the text leaves a target of the annealing as it is, as the run's does", {
  skip_on_cran()
  y = c(-1.2, -0.9, 0.3, 1.1)
  K = 4
  likelihood = function(z) sum(vapply(unique(z[z > 0]), function(k) { v = y[which(z == k)]; V = 0.25 * diag(length(v)) + 4; -0.5 * (length(v) * log(2 * pi) + as.numeric(determinant(V)$modulus) + sum(v * solve(V, v))) }, 1))
  prior = function(z) { m = tabulate(z, K); lgamma(K) - lgamma(K + sum(m)) + sum(lgamma(1 + m)) }
  all = as.matrix(expand.grid(rep(list(1:K), 4)))
  # eta_h, with the likelihood to the power 0.4, for each vector of labels (0: absent)
  known = new.env()
  eta = function(z)
  {
    key = paste(z, collapse = "")
    if (is.null(known[[key]])) known[[key]] = lfactorial(K) - lfactorial(K - length(unique(z[z > 0]))) + prior(z) + 0.4 * likelihood(z)
    known[[key]]
  }
  use = function(z, P = 3)
  {
    a = sample(4, 2)
    S = which(z %in% z[a])
    free = setdiff(1:K, z[-S])
    B = min(2, length(free))
    if (B == 1) return(z)
    rest = setdiff(S, a)
    s = c(a, rest[sample.int(length(rest))])
    outside = replace(z, S, 0)
    value = function(blocks) eta(replace(outside, s[seq_along(blocks)], free[blocks]))
    kept = match(z[s], unique(z[s]))
    X = rep(list(1), P)
    W = rep(1 / P, P)
    for (h in 2:length(s))
    {
      if (1 / sum(W^2) < P / 2)
      {
        # (conditional multinomial resampling has the same invariant distribution)
        X = X[c(1, sample.int(P, P - 1, replace = TRUE, prob = W))]
        W = rep(1 / P, P)
      }
      for (i in seq_len(P))
      {
        n = max(X[[i]])
        choices = seq_len(n + ((h <= 2) && (n < B)))
        l = vapply(choices, function(c) value(c(X[[i]], c)), 1) - value(X[[i]])
        W[i] = W[i] * sum(exp(l))
        X[[i]] = c(X[[i]], if (i == 1) kept[h] else choices[sample.int(length(choices), 1, prob = exp(l - max(l)))])
      }
      W = W / sum(W)
    }
    blocks = X[[sample.int(P, 1, prob = W)]]
    replace(z, s, free[sample.int(length(free))][blocks])
  }
  p = exp(apply(all, 1, function(z) prior(z) + 0.4 * likelihood(z)))
  counts = function(z) factor(apply(z, 1, function(v) paste(match(v, unique(v)), collapse = "")), unique(apply(all, 1, function(v) paste(match(v, unique(v)), collapse = ""))))
  exact = tapply(p, counts(all), sum) / sum(p)
  set.seed(4)
  after = t(apply(all[sample(nrow(all), 6000, replace = TRUE, prob = p), ], 1, use))
  expect_gt(chisq.test(table(counts(after)), p = exact)$p.value, 1e-3)
  in_new_folder(c("data { y = [-1.2, -0.9, 0.3, 1.1] }", "model {", "  p ~ dirichlet([1, 1, 1, 1])", "  for (i in 1:4) z[i] ~ categorical(p)", "  for (k in 1:4) mu[k] ~ norm(0, 2)", "  for (i in 1:4) y[i] ~ norm(mu[z[i]], 0.5)",
                  "  integrate p with conjugate", "  integrate mu with conjugate", "}", "algorithm g {", "  move s = conditional_smc(z, particles = 3, sequence = split_merge())", "  sequence = annealing(q, [0, 0.4, 1])", "}"), function(file)
    all_written(ilike::write_algorithm(SMC(file, number_of_particles = 10), format = "markdown"), "For $h = 2, \\ldots, m$:", "\\eta_{h} &= \\frac{4!}{", "raised to the power that it has in $\\gamma_{t}$"))
})

test_that("exchange in SMC: the text stops where the run does", {
  lines = function(statement) c("data { x = [1, 1, 0, 1]; y = [0.4]; nb = [[2, 3, 4], [1, 3, 4], [1, 2, 4], [1, 2, 3]]; nn = [3, 3, 3, 3] }", "model {", "  beta ~ unif(0, 2)", paste0("  ", statement), "  y ~ norm(beta, 1)", "}",
                                "algorithm g {", "  move m = exchange(norm_rw(beta, 0.5))", "  sequence = annealing(p, [0, 0.3, 1], factors = [y])", "  termination = iterations(3)", "}")
  in_new_folder(lines("x ~ ising(beta, nb, nn)"), function(file)
  {
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 10)), "normalising constant is not known")
    expect_error(ilike::SMC(file, number_of_particles = 10, results_name = "r"), "the constant is not known")
  })
  in_new_folder(lines("x ~ ising(beta, nb, nn, normaliser = sav(at = 0.3))"), function(file)
    all_written(ilike::write_algorithm(SMC(file, number_of_particles = 10), format = "markdown"), "in this move $e$ is in its place"))
  # (the constant raised to a power: the exchange step is not for such a target)
  in_new_folder(sub(", factors = [y]", "", lines("x ~ ising(beta, nb, nn, normaliser = sav(at = 0.3))"), fixed = TRUE), function(file)
  {
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 10)), "is not for such a target", fixed = TRUE)
    expect_error(ilike::SMC(file, number_of_particles = 10, results_name = "r"), "not for a power of it", fixed = TRUE)
    # (MCMC() does not use the sequence)
    ilike::MCMC(file, initial_values = list(list(beta = 0.3)), results_name = "m")
  })
})
