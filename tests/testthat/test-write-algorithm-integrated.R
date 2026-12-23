# write_algorithm() for variables integrated out of the model (laplace, is, forward, enumeration), and for slice,
# elliptical and precondition: the formulas in the text are recomputed here in R and compared with the engine.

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
random_walk = function(x) c("algorithm g {", paste0("  move m = metropolis(norm_rw(", x, ", 0.3))"), "  termination = iterations(10)", "}")
log_mean = function(v) max(v) + log(mean(exp(v - max(v))))

# log f of a Laplace approximation, from the text: h's log, the starting point, and the rows of A
laplace_value = function(log_h, d, A = NULL)
{
  free = if (is.null(A)) diag(d) else qr.Q(qr(t(A)), complete = TRUE)[, -seq_len(nrow(A)), drop = FALSE]
  fit = optim(rep(0, ncol(free)), function(u) -log_h(as.vector(free %*% u)), method = "BFGS", control = list(reltol = 1e-15, maxit = 1000))
  z = as.vector(free %*% fit$par)
  e = diag(d) * 1e-3
  H = outer(1:d, 1:d, Vectorize(function(i, j) (log_h(z + e[i, ] + e[j, ]) - log_h(z + e[i, ] - e[j, ]) - log_h(z - e[i, ] + e[j, ]) + log_h(z - e[i, ] - e[j, ])) / 4e-6))
  P = -H + if (is.null(A)) 0 else t(A) %*% A
  r = if (is.null(A)) 0 else nrow(A)
  log_h(z) + (d - r) / 2 * log(2 * pi) - determinant(P)$modulus[1] / 2 - if (is.null(A)) 0 else determinant(A %*% solve(P, t(A)))$modulus[1] / 2
}

test_that("integrate x with laplace(): the value of the factor, alone, for two variables and with constraints", {
  skip_on_cran()
  y = c(0, 2, 1, 4)
  in_new_folder(c("data { y = [0, 2, 1, 4] }", "model {", "  s ~ gamma(2, 1)", "  for (i in 1:4) x[i] ~ norm(0, s)", "  for (i in 1:4) y[i] ~ pois(exp(x[i]))", "  integrate x with laplace()", "}", random_walk("s")), function(file)
  {
    all_written(ilike::write_algorithm(MCMC(file), format = "markdown"), "The Laplace approximation that computes", "at most 200 elements", "\\frac{d}{2} \\log\\left(2 \\pi\\right) - \\frac{1}{2} \\log \\left|P\\right|")
    r = ilike::compile(file)
    for (s in c(0.4, 1.7))
      expect_equal(ilike::evaluate_log(r, parameters = list(s = s)), dgamma(s, 2, 1, log = TRUE) + laplace_value(function(x) sum(dnorm(x, 0, s, log = TRUE) + dpois(y, exp(x), log = TRUE)), 4), tolerance = 1e-5)
  })
  y = c(1.2, 1.5, 1.1, 1.9, 2.0)
  field = function(z, s) dnorm(z[1], 0, 2, log = TRUE) + sum(dnorm(diff(z[-1]), 0, s, log = TRUE)) + sum(dnorm(y, z[1] + z[-1], 0.3, log = TRUE))
  for (constraint in c("exact", "soft"))
    in_new_folder(c("data { y = [1.2, 1.5, 1.1, 1.9, 2.0] }", "model {", "  s ~ gamma(2, 4)", "  beta ~ norm(0, 2)", paste0("  x ~ rw1(s, 5, constraint = ", constraint, ")"), "  for (i in 1:5) y[i] ~ norm(beta + x[i], 0.3)",
                    "  integrate [beta, x] with laplace()", "}", random_walk("s")), function(file)
    {
      exact = constraint == "exact"
      all_written(ilike::write_algorithm(MCMC(file), format = "markdown"), "$z = \\left(\\beta, x\\right)$, the vector of all their elements,",
                  if (exact) c("the sum of the elements of $x$ is 0 ($A$ has one row)", "\\frac{d - r}{2}", "\\left|A P^{-1} A^{\\top}\\right|") else "with the soft constraint on its sum")
      r = ilike::compile(file)
      value = if (exact) laplace_value(function(z) field(z, 0.5), 6, matrix(c(0, rep(1, 5)), 1))
              # (the soft term is not normalised: exp(-S^2 / (2 n 10^-6)))
              else laplace_value(function(z) field(z, 0.5) - sum(z[-1])^2 / (2 * 5 * 1e-6), 6)
      expect_equal(ilike::evaluate_log(r, parameters = list(s = 0.5)), dgamma(0.5, 2, 4, log = TRUE) + value, tolerance = 1e-3)
    })
})

test_that("integrate u with is(): the distribution of the estimates, whole and by element", {
  skip_on_cran()
  y = c(0.4, 1.9)
  for (by in c(FALSE, TRUE))
    in_new_folder(c("data { y = [0.4, 1.9] }", "model {", "  mu ~ norm(0, 1)", "  for (i in 1:2) u[i] ~ norm(mu, 1)", "  for (i in 1:2) y[i] ~ norm(u[i], 0.5)", paste0("  integrate u with is(points = 3", if (by) ", by = element" else "", ")"), "}", "algorithm g { seed = 1 }"), function(file)
    {
      all_written(ilike::write_algorithm(IS(file, number_of_importance_points = 3000), format = "markdown"), "The importance sampling that estimates",
                  if (by) "g_{0}\\left(X\\right) \\prod_{j} \\frac{1}{3} \\sum_{n = 1}^{3}" else "\\frac{1}{3} \\sum_{n = 1}^{3} g\\left(u^{(n)}, X\\right)")
      ilike::IS(file, number_of_importance_points = 3000, seed = 1, results_name = "r", progress = FALSE)
      o = ilike::load_smc_output("r")
      o = o[o$ParameterName == "mu", ]
      seen = o$LogWeight + o$NormalisingConstant[1] + log(nrow(o))
      set.seed(7)
      simulated = replicate(4000, { g = matrix(dnorm(rep(y, 3), rnorm(6, rnorm(1), 1), 0.5, log = TRUE), 2); if (by) log_mean(g[1, ]) + log_mean(g[2, ]) else log_mean(colSums(g)) })
      expect_gt(suppressWarnings(ks.test(seen, simulated))$p.value, 1e-4)
    })
  # what is not written is listed
  in_new_folder(c("data { y = [0.4, 1.9] }", "model {", "  mu ~ norm(0, 1)", "  for (i in 1:2) u[i] ~ norm(mu, 1)", "  for (i in 1:2) y[i] ~ norm(u[i], 0.5)", "  integrate u with is(points = 4, random_numbers = rqmc)", "}", random_walk("mu")), function(file)
    expect_match(ilike::write_algorithm(MCMC(file), format = "markdown"), "random_numbers = rqmc", fixed = TRUE))
})

test_that("forward(inner), integrate x with forward and integrate z with enumeration: the sums", {
  y = c(-1.2, -0.7, 0.4, 2.1, 1.8, 2.4)
  g = function(y) dnorm(y, c(-1, 0.5, 2), 1)
  shipped = function(name) system.file("extdata", paste0(name, ".ilike"), package = "ilike")
  sums = function(P)
  {
    out = 0
    phi = c(0.5, 0.3, 0.2)
    for (t in 1:6)
    {
      a = g(y[t]) * (if (t == 1) phi else as.vector(phi %*% P))
      out = out + log(sum(a))
      phi = a / sum(a)
    }
    out
  }
  p = 0.35
  for (name in c("lang_finite_state", "lang_finite_state_statements"))
    in_new_folder("", function(file)
    {
      all_written(ilike::write_algorithm(MCMC(shipped(name)), format = "markdown"), "The forward algorithm that computes", "\\sum_{t} \\log c_{t}")
      expect_equal(ilike::evaluate_log(ilike::compile(shipped(name)), parameters = list(p = p)), sums(p / 2 + (1 - 1.5 * p) * diag(3)), tolerance = 1e-10)
    })
  in_new_folder("", function(file)
  {
    all_written(ilike::write_algorithm(MCMC(shipped("lang_mixture_enumeration")), format = "markdown"), "\\prod_{i = 1}^{6} \\sum_{k = 1}^{3} \\Pr\\left(z_{i} = k \\mid X\\right)")
    mu = c(-1.1, 0.3, 1.8)
    y = c(-1.4, 0.2, 2.3, -0.8, 1.9, 0.6)
    expect_equal(ilike::evaluate_log(ilike::compile(shipped("lang_mixture_enumeration")), parameters = list(mu = mu)),
                 sum(dnorm(mu, 0, 3, log = TRUE)) + sum(log(vapply(y, function(v) sum(c(0.2, 0.5, 0.3) * dnorm(v, mu, 1)), 1))), tolerance = 1e-10)
  })
})

# one update of x by the text of slice; f: the density
slice_update = function(x, f, h = NULL, a = -Inf, b = Inf, m = 50)
{
  for (k in seq_along(x))
  {
    at = function(v) if (v < a || v > b) 0 else f(replace(x, k, v))
    level = runif(1) * f(x)
    if (is.null(h)) { L = a; R = b }
    else
    {
      L = x[k] - h * runif(1)
      R = L + h
      J = floor(m * runif(1))
      K = m - 1 - J
      while (J > 0 && L > a && at(L) > level) { L = L - h; J = J - 1 }
      while (K > 0 && R < b && at(R) > level) { R = R + h; K = K - 1 }
      L = max(L, a)
      R = min(R, b)
    }
    repeat
    {
      v = runif(1, L, R)
      if (at(v) > level) break
      if (v < x[k]) L = v else R = v
    }
    x[k] = v
  }
  x
}
elliptical_update = function(x, f, mu, S)
{
  ratio = function(x) f(x) * exp(0.5 * sum((x - mu) * solve(S, x - mu)))
  nu = as.vector(t(chol(S)) %*% rnorm(length(x)))
  level = runif(1) * ratio(x)
  a = runif(1, 0, 2 * pi)
  low = a - 2 * pi
  high = a
  repeat
  {
    y = mu + (x - mu) * cos(a) + nu * sin(a)
    if (ratio(y) > level) return(y)
    if (a < 0) low = a else high = a
    a = runif(1, low, high)
  }
}

test_that("slice and elliptical: one use of the move, from one point", {
  skip_on_cran()
  model = c("data { y = 1.5; m = [0.2, -0.1]; S = [[1, 0.3], [0.3, 0.5]] }", "model {", "  v ~ mvnorm(m, S)", "  y ~ norm(v[1] * v[2], 0.6)", "}")
  mu = c(0.2, -0.1)
  S = matrix(c(1, 0.3, 0.3, 0.5), 2)
  f = function(x) exp(-0.5 * sum((x - mu) * solve(S, x - mu))) * dnorm(1.5, x[1] * x[2], 0.6)
  start = c(1.2, 0.4)
  cases = list(list("slice(v, width = 0.4, max_steps = 3)", function() slice_update(start, f, h = 0.4, m = 3), c("$m$, the most steps outwards: $3$", "and go back to step 4.")),
               list("slice(v, lower = -1, upper = 2)", function() slice_update(start, f, a = -1, b = 2), c("Set $L = a$ and $R = b$.", "and go back to step 2.")),
               list("slice(v, width = 1.5, lower = 0)", function() slice_update(start, f, h = 1.5, a = 0), c("$L > a$", "and go back to step 5.")),
               list("elliptical(v)", function() elliptical_update(start, f, mu, S), c("\\cos a + \\nu \\sin a", "$\\mu$: $\\left(0.2, -0.1\\right)$")))
  for (case in cases)
    in_new_folder(c(model, "algorithm g {", paste0("  move m = ", case[[1]]), "  termination = iterations(1)", "}"), function(file)
    {
      all_written(ilike::write_algorithm(MCMC(file, initial_values = list(list(v = start))), format = "markdown"), case[[3]], "There is no acceptance step.")
      suppressWarnings(ilike::MCMC(file, initial_values = rep(list(list(v = start)), 4000), number_of_chains = 4000, seed = 1, results_name = "r", progress = FALSE))
      o = ilike::load_mcmc_output("r")
      set.seed(3)
      simulated = t(replicate(6000, case[[2]]()))
      seen = cbind(o$Value[o$Dimension == 1], o$Value[o$Dimension == 2])
      expect_equal(nrow(seen), 4000)
      for (v in list(c(1, 0), c(0, 1), c(1, 1)))
        expect_gt(suppressWarnings(ks.test(seen %*% v, simulated %*% v))$p.value, 1e-4)
    })
})

test_that("slice and gibbs stop beside an estimate that they use, as the run does, and only then", {
  skip_on_cran()
  model = function(section) c("data { y = [0.4, 1.9]; z = 0.3 }", "model {", "  k ~ bern(0.4)", "  mu ~ norm(0, 1)", "  for (i in 1:2) u[i] ~ norm(mu + k, 1)", "  for (i in 1:2) y[i] ~ norm(u[i], 0.5)", "  z ~ norm(k, 1)",
                              "  integrate u with is(points = 4)", "}", "algorithm g {", paste0("  ", section), "}")
  steps = "termination = iterations(3)"
  for (case in list(c("move m = slice(mu, width = 1)", "slice sampling needs the exact target"), c("move m = gibbs(k)", "draws from the exact conditional distribution")))
    in_new_folder(model(c(case[1], steps)), function(file)
    {
      expect_error(ilike::write_algorithm(MCMC(file)), case[2])
      expect_error(ilike::MCMC(file, seed = 1, results_name = "r", progress = FALSE), "exact|estimate")
    })
  in_new_folder(model(c("move m = gibbs(k)", "sequence = annealing(power, [0, 0.5, 1])")), function(file)
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 5)), "draws from the exact conditional distribution"))
  # (its own factors only: the prior, which is exact)
  in_new_folder(model(c("move m = slice(mu, width = 1, factors = [model_prior])", steps)), function(file)
  {
    all_written(ilike::write_algorithm(MCMC(file), format = "markdown"), "Slice sampling (Neal, 2003)")
    expect_error(ilike::MCMC(file, seed = 1, results_name = "r", progress = FALSE), NA)
  })
})

test_that("precondition: the matrix that it sets", {
  skip_on_cran()
  model = c("data { S = [[1, 0.6], [0.6, 2]] }", "model { x ~ mvt(5, [0, 0], S) }")
  P = solve(matrix(c(1, 0.6, 0.6, 2), 2))
  gradient = function(x) -(5 + 2) * as.vector(P %*% x) / (5 + sum(x * (P %*% x)))
  for (source in c("gradients", "draws"))
    for (dense in c(FALSE, TRUE))
      in_new_folder(c(model, "algorithm g {", paste0("  move m = metropolis_hastings(langevin(x, [[1, 0], [0, 1]], 0.8), adapt = ", if (dense) "[" else "", "precondition(source = ", source, ", dense = ", if (dense) "true" else "false", ", until = iterations(41))", if (dense) ", scale()]" else "", ")"), "  termination = iterations(60)", "}"), function(file)
      {
        all_written(ilike::write_algorithm(MCMC(file, initial_values = list(list(x = c(1, -1)))), format = "markdown"), "after use 41 of the move", "uses 21 to 41", "(divisor 21)", if (dense) c("The move has 2 adaptations.", "Adaptation, by `scale`"), if (source == "gradients") "\\operatorname{Cov}")
        ilike::MCMC(file, initial_values = list(list(x = c(1, -1))), seed = 1, results_name = "r", progress = FALSE)
        o = ilike::load_mcmc_output("r")
        x = cbind(o$Value[o$Dimension == 1], o$Value[o$Dimension == 2])[21:41, ]
        g = t(apply(x, 1, gradient))
        cross = function(a, b) crossprod(sweep(a, 2, colMeans(a)), b) / 21
        v = diag(cross(x, x))
        k = diag(cross(x, g))
        C = if (source == "gradients") diag(ifelse(k < 0, v / -k, v)) else diag(v)
        if (dense)
        {
          M = if (source == "gradients") -solve(cross(x, g), cross(x, x)) else cross(x, x)
          M = (M + t(M)) / 2
          if (all(eigen(M)$values > 0)) C = M
        }
        a = ilike::load_mcmc_adaptation("r")$final
        expect_equal(a$Value[match(c("mass_x_1", "mass_x_2"), a$Parameter)], diag(C), tolerance = 1e-6)
        if (dense && (C[1, 2] != 0))
          expect_equal(a$Value[match("mass_x_1_2", a$Parameter)], C[1, 2], tolerance = 1e-6)
      })
})
