# write_algorithm() for INLA(): the steps in the text are made here in R, for counts with a normal field of four
# elements, and have to give the values that INLA() returns.

inla_y = c(0, 3, 1, 6)
inla_folder = function(section, body)
{
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  writeLines(c("data { y = [0, 3, 1, 6] }", "model {", "  s ~ gamma(3, 4)", "  mu ~ norm(0, 1)", "  x[1] ~ norm(mu, s)", "  for (i in 2:4) x[i] ~ norm(x[i - 1], s)", "  for (i in 1:4) y[i] ~ pois(exp(x[i]))", "  integrate x with laplace()", "}", section), "m.ilike")
  suppressMessages(body("m.ilike"))
}
# the inner approximation at (s, mu): x's mode, covariance matrix and third derivatives (T_iii), and the integral's log
inla_D = rbind(c(1, 0, 0, 0), c(-1, 1, 0, 0), c(0, -1, 1, 0), c(0, 0, -1, 1))
inla_inner = function(s, mu)
{
  x = log(inla_y + 0.5)
  for (k in 1:60)
  {
    P = crossprod(inla_D) / s^2 + diag(exp(x))
    step = solve(P, as.vector(-t(inla_D) %*% (inla_D %*% x - c(mu, 0, 0, 0))) / s^2 + inla_y - exp(x))
    x = x + step * min(1, 2 / max(abs(step)))
  }
  P = crossprod(inla_D) / s^2 + diag(exp(x))
  value = sum(dnorm(as.vector(inla_D %*% x), c(mu, 0, 0, 0), s, log = TRUE)) + sum(dpois(inla_y, exp(x), log = TRUE))
  list(mode = x, S = solve(P), third = -exp(x), log_value = value + 2 * log(2 * pi) - 0.5 * as.numeric(determinant(P)$modulus))
}
# the same integral on a fine grid, element by element
inla_exact = function(s, mu)
{
  x = seq(-9, 6, by = 0.02)
  K = outer(x, x, function(a, b) dnorm(b, a, s)) * 0.02
  f = dnorm(x, mu, s) * dpois(inla_y[1], exp(x))
  for (i in 2:4) f = as.vector(f %*% K) * dpois(inla_y[i], exp(x))
  log(sum(f) * 0.02)
}
# the log density of z = (log s, mu)
inla_target = function(z) dgamma(exp(z[1]), 3, 4, log = TRUE) + z[1] + dnorm(z[2], log = TRUE) + inla_inner(exp(z[1]), z[2])$log_value
inla_by_hand = function(design, delta = 1, c = 4, f0 = 1.1)
{
  mode = optim(c(-0.5, 0.5), function(z) -inla_target(z), method = "BFGS", control = list(reltol = 1e-15, maxit = 500))$par
  Sigma = solve(-optimHess(mode, inla_target, control = list(ndeps = rep(1e-3, 2))))
  e = eigen(Sigma, symmetric = TRUE)
  root = e$vectors %*% diag(sqrt(e$values))
  l = function(u) inla_target(mode + as.vector(root %*% u))
  if (design == "grid")
  {
    limit = function(j, sign) { k = 1; while (l(replace(c(0, 0), j, sign * k * delta)) >= l(c(0, 0)) - c^2 / 2) k = k + 1; sign * (k - 1) }
    u = as.matrix(expand.grid(limit(1, -1):limit(1, 1), limit(2, -1):limit(2, 1))) * delta
    v = rep(1, nrow(u))
  }
  else
  {
    u = rbind(0, f0 * sqrt(2) * rbind(diag(2), -diag(2)), f0 * as.matrix(expand.grid(c(-1, 1), c(-1, 1))))
    v = c(1, rep(1 / (8 * exp(-f0^2) * (f0^2 - 1)), 8))
  }
  L = apply(u, 1, l)
  if (design == "grid") { keep = L >= max(L) - c^2 / 2; u = u[keep, ]; v = v[keep]; L = L[keep] }
  w = v * exp(L - max(L))
  half = 0.5 * log(det(Sigma))
  list(X = t(apply(u, 1, function(q) { z = mode + as.vector(root %*% q); c(exp(z[1]), z[2]) })), w = w / sum(w), L = L,
       log_Z = max(L) + log(sum(w)) + half + if (design == "grid") 2 * log(delta) else log(2 * pi) + log((f0^2 - 1) / f0^2))
}

test_that("INLA(): the points, weights, evidence and the distribution of the field are those of the text", {
  skip_on_cran()
  start = list(s = 0.6, mu = 0.5)
  for (design in c("grid", "ccd"))
    for (latent in c("gaussian", "simplified"))
      inla_folder(character(0), function(file)
      {
        text = ilike::write_algorithm(INLA(file, initial_values = start, theta_derivatives = "differences", design = design, latent = latent, step = 0.75), format = "markdown")
        expect_length(attr(text, "not_described"), 0)
        for (part in c("## The mode", if (design == "grid") c("Step of the grid: $\\delta = 0.75$", "m \\log \\delta") else c("central composite design", "f_{0} \\sqrt{m}"), if (latent == "simplified") "\\gamma_{3} S_{ii}^{3/2}"))
          expect_match(text, part, fixed = TRUE)
        I = ilike::INLA(file, initial_values = start, theta_derivatives = "differences", design = design, latent = latent, step = 0.75)
        hand = inla_by_hand(design, 0.75)
        expect_equal(nrow(I$theta), length(hand$w))
        expect_equal(I$log_evidence, hand$log_Z, tolerance = 1e-4)
        expect_equal(I$theta_summary$mean, colSums(hand$w * hand$X), tolerance = 1e-3)
        expect_equal(I$theta_summary$sd, sqrt(colSums(hand$w * hand$X^2) - colSums(hand$w * hand$X)^2), tolerance = 2e-3)
        parts = lapply(seq_len(nrow(hand$X)), function(k)
        {
          a = inla_inner(hand$X[k, 1], hand$X[k, 2])
          v = diag(a$S)
          if (latent == "gaussian") return(list(m = a$mode, v = v, skew = rep(0, 4)))
          b = sweep(a$S, 2, v, "/")
          gamma_3 = colSums(a$third * b^3)
          gamma_1 = 0.5 * (colSums(b * (v * a$third)) - v * gamma_3)
          list(m = a$mode + gamma_1 * v + 0.5 * gamma_3 * v^2, v = v, skew = gamma_3 * v^1.5)
        })
        mixed = function(f) Reduce(`+`, Map(function(w, p) w * f(p), hand$w, parts))
        mean = mixed(function(p) p$m)
        expect_equal(I$latent$mean, mean, tolerance = 1e-3)
        expect_equal(I$latent$sd, sqrt(mixed(function(p) p$v + p$m^2) - mean^2), tolerance = 1e-3)
        below = function(p, value)
        {
          q = (2 * abs(p$skew) / (4 - pi))^(1 / 3)
          d = sign(p$skew) * sqrt(pi / 2) * q / sqrt(1 + q^2)
          omega = sqrt(p$v / (1 - 2 * d^2 / pi))
          alpha = d / sqrt(1 - d^2)
          xi = p$m - omega * d * sqrt(2 / pi)
          vapply(1:4, function(i) integrate(function(t) 2 * dnorm(t) * pnorm(alpha[i] * t), -40, (value[i] - xi[i]) / omega[i], rel.tol = 1e-9)$value, 1)
        }
        expect_equal(mixed(function(p) below(p, I$latent$q025)), rep(0.025, 4), tolerance = 5e-3)
        expect_equal(mixed(function(p) below(p, I$latent$q975)), rep(0.975, 4), tolerance = 1e-3)
      })
})

test_that("INLA(): the checks and the joint draws", {
  skip_on_cran()
  start = list(s = 0.6, mu = 0.5)
  inla_folder(character(0), function(file)
  {
    text = ilike::write_algorithm(INLA(file, initial_values = start, theta_derivatives = "differences", check = 4000, check_joint = 3000, draws = 20000), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    for (part in c("## The check of the inner approximation", "## The joint check", "5 degrees of freedom", "## Joint draws", "without the simplified Laplace correction"))
      expect_match(text, part, fixed = TRUE)
    I = ilike::INLA(file, initial_values = start, theta_derivatives = "differences", check = 4000, check_joint = 3000, draws = 20000)
    hand = inla_by_hand("grid")
    # the integrals that the check estimates, by quadrature
    exact = apply(hand$X, 1, function(p) inla_exact(p[1], p[2]))
    laplace = apply(hand$X, 1, function(p) inla_inner(p[1], p[2])$log_value)
    o = function(m) order(round(m[, 1], 4), round(m[, 2], 4))
    seen = as.matrix(I$theta[, c("s", "mu")])
    expect_equal(I$check$importance[o(seen)], exact[o(hand$X)], tolerance = 0.01)
    expect_equal(I$check$laplace[o(seen)], laplace[o(hand$X)], tolerance = 1e-4)
    corrected = hand$w * exp(exact - laplace)
    expect_equal(I$check_log_evidence, hand$log_Z + log(sum(corrected)), tolerance = 0.005)
    expect_equal(I$check_theta_summary$mean, colSums(corrected * hand$X) / sum(corrected), tolerance = 0.02)
    # the joint check: the integrals over (s, mu), with the Laplace value and with the exact one
    s = seq(0.02, 4, by = 0.04); mu = seq(-3.5, 3.5, by = 0.1)
    G = as.matrix(expand.grid(s, mu))
    log_prior = dgamma(G[, 1], 3, 4, log = TRUE) + dnorm(G[, 2], log = TRUE)
    by_laplace = log_prior + apply(G, 1, function(p) inla_inner(p[1], p[2])$log_value)
    expect_equal(unname(I$joint$log_evidence["laplace"]), max(by_laplace) + log(sum(exp(by_laplace - max(by_laplace)))) + log(0.004), tolerance = 0.02)
    # the draws: x given a point is normal, without the correction
    point = sample(length(hand$w), 40000, replace = TRUE, prob = hand$w)
    a = apply(hand$X, 1, function(p) { a = inla_inner(p[1], p[2]); c(a$mode[1], a$S[1, 1]) })
    expect_gt(suppressWarnings(ks.test(I$draws[["x[1]"]], a[1, point] + sqrt(a[2, point]) * rnorm(40000)))$p.value, 1e-3)
  })
})

test_that("INLA(): the annealed check has the sampler of the text", {
  skip_on_cran()
  # wide prior, and one count of 0: the integral over x is far from that of a normal density
  model = c("data { y = [0, 1] }", "model {", "  s ~ gamma(200, 100)", "  for (i in 1:2) x[i] ~ norm(0, s)", "  for (i in 1:2) y[i] ~ pois(exp(x[i]))", "  integrate x with laplace()", "}")
  inner = function(s)
  {
    mode = vapply(0:1, function(y) optimize(function(x) dnorm(x, 0, s, log = TRUE) + dpois(y, exp(x), log = TRUE), c(-15, 5), maximum = TRUE, tol = 1e-9)$maximum, 1)
    V = 1 / (1 / s^2 + exp(mode))
    list(mode = mode, sd = sqrt(V), L = sum(dnorm(mode, 0, s, log = TRUE) + dpois(0:1, exp(mode), log = TRUE) + 0.5 * log(2 * pi * V)))
  }
  sampler = function(s, P, N, rho = NULL)
  {
    a = inner(s)
    log_r = function(x) rowSums(matrix(dnorm(x, 0, s, log = TRUE) + dpois(rep(0:1, each = P), exp(x), log = TRUE) - dnorm(x, rep(a$mode, each = P), rep(a$sd, each = P), log = TRUE), P))
    x = cbind(rnorm(P, a$mode[1], a$sd[1]), rnorm(P, a$mode[2], a$sd[2]))
    W = rep(1 / P, P); b = 0; log_I = 0; steps = 0; tau = Lambda = NULL
    repeat
    {
      l = log_r(x)
      size = function(new) { v = exp((new - b) * (l - max(l))); P * sum(W * v)^2 / sum(W * v^2) }
      new = 1
      if (size(1) < 0.9 * P) { low = b; high = 1; for (k in 1:50) { new = (low + high) / 2; if (size(new) >= 0.9 * P) low = new else high = new } }
      v = (new - b) * l
      top = max(v)
      log_I = log_I + top + log(sum(W * exp(v - top)))
      W = W * exp(v - top); W = W / sum(W)
      b = new
      steps = steps + 1
      if (b == 1) return(c(log_I - a$L, steps))
      centre = colSums(W * x)
      spread = colSums(W * (x - rep(centre, each = P))^2)
      spread[spread == 0] = 1
      if (1 / sum(W^2) < P / 2)
      {
        A = pmin(findInterval((1:P - 1 + runif(P)) / P, cumsum(W), left.open = TRUE) + 1, P)
        x = x[A, , drop = FALSE]; W = rep(1 / P, P)
        if (!is.null(tau)) { tau = tau[A]; Lambda = Lambda[A] }
      }
      if (is.null(rho))
      {
        if (is.null(tau)) tau = runif(P, 0.05, 1)
        else
        {
          p = if (sum(Lambda) > 0) Lambda / sum(Lambda) else rep(1 / P, P)
          tau = pmin(1, sample(tau[pmin(findInterval((1:P - 1 + runif(1)) / P, cumsum(p), left.open = TRUE) + 1, P)]) * exp(0.05 * rnorm(P)))
        }
        r = sqrt(1 - tau^2)
      }
      else r = rep(rho, P)
      Lambda = rep(0, P)
      for (n in seq_len(N))
      {
        m = rep(a$mode, each = P)
        y = m + r * (x - m) + sqrt(1 - r^2) * rep(a$sd, each = P) * matrix(rnorm(2 * P), P)
        alpha = exp(pmin(0, b * (log_r(y) - log_r(x))))
        Lambda = Lambda + alpha * rowSums((y - x)^2 / rep(spread, each = P)) / N
        take = runif(P) < alpha
        x[take, ] = y[take, ]
      }
    }
  }
  inla_folder(character(0), function(file)
  {
    text = ilike::write_algorithm(INLA(file, initial_values = list(s = 0.6, mu = 0.5), theta_derivatives = "differences", check = 10, check_method = "annealed", check_joint = 5), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    expect_match(text, "by importance sampling, not by the sampler of the check", fixed = TRUE)
  })
  for (rho in list(NULL, 0.95))
    inla_folder(character(0), function(file)
    {
      writeLines(model, file)
      text = ilike::write_algorithm(INLA(file, initial_values = list(s = 2), theta_derivatives = "differences", check = 10, check_method = "annealed", check_moves = 2, check_rho = rho), format = "markdown")
      expect_length(attr(text, "not_described"), 0)
      for (part in c("proportional to $\\mathcal{N}\\left(x; \\hat{x}, S\\right) \\, r\\left(x\\right)^{\\beta}$", "by $N = 2$ uses", if (is.null(rho)) "`esjd`" else "$\\rho$: $0.95$"))
        expect_match(text, part, fixed = TRUE)
      seen = do.call(rbind, lapply(1:150, function(seed) ilike::INLA(file, initial_values = list(s = 2), theta_derivatives = "differences", check = 10, check_method = "annealed", check_moves = 2, check_rho = rho, seed = seed)$check))
      set.seed(5)
      made = t(vapply(rep(seen$s, 2), sampler, c(1, 1), P = 10, N = 2, rho = rho))
      expect_gt(suppressWarnings(ks.test(seen$difference, made[, 1]))$p.value, 1e-3)
      expect_equal(sd(seen$difference), sd(made[, 1]), tolerance = 0.1)
      expect_equal(mean(seen$steps), mean(made[, 2]), tolerance = 0.05)
    })
})
