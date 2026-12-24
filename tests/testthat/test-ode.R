# Differential equations in model statements: z <- ode(drift = [...], ...)
# (dev/interface.md 3.4f; ilike_ode.h)

ode_model <- function(..., data = "ts = [0.5, 1, 2.5]\n  y = [1.2, 1.9, 3.4]", algorithm = "")
{
  file = tempfile(fileext = ".ilike")
  writeLines(c("data {", paste0("  ", data), "}", "model {", paste0("  ", c(...)), "}", algorithm), file)
  file
}
# a fine classical Runge-Kutta solution
ode_reference <- function(f, initial, start, times, steps = 2000)
{
  y = initial
  t = start
  out = matrix(0, length(times), length(initial))
  for (n in seq_along(times))
  {
    h = (times[n] - t)/steps
    if (h > 0) for (s in seq_len(steps))
    {
      k1 = f(t, y); k2 = f(t + h/2, y + h/2*k1); k3 = f(t + h/2, y + h/2*k2); k4 = f(t + h, y + h*k3)
      y = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
      t = t + h
    }
    t = times[n]
    out[n, ] = y
  }
  out
}
logistic = c("r ~ lnorm(0, 1)", "K ~ lnorm(1, 1)", "z <- ode(drift = [r * z * (1 - z / K)], initial = [0.7], times = ts)",
             "for (n in 1:3) y[n] ~ norm(z[n, 1], 0.5)")

test_that("a logistic equation has its closed form's density, for each solver, and no solution has density 0", {
  recipe = compile(ode_model(logistic, algorithm = "algorithm fine { solver = rk45(tolerance = 1e-10, absolute_tolerance = 1e-10) }
algorithm classical { solver = rk4(steps = 100) }
algorithm coarse { solver = rk4(steps = 1) }
algorithm short { solver = rk45(max_steps = 3) }
algorithm plain { }"))
  ts = c(0.5, 1, 2.5)
  y = c(1.2, 1.9, 3.4)
  exact = function(r, K) sum(dnorm(y, K/(1 + (K/0.7 - 1)*exp(-r*ts)), 0.5, log = TRUE)) + dlnorm(r, 0, 1, log = TRUE) + dlnorm(K, 1, 1, log = TRUE)
  value = function(algorithm, r = 1.3, K = 4) evaluate_log(recipe, parameters = list(r = r, K = K), algorithm = algorithm)
  expect_equal(value("fine"), exact(1.3, 4), tolerance = 1e-9)
  expect_equal(value("classical"), exact(1.3, 4), tolerance = 1e-8)
  expect_gt(abs(value("coarse") - exact(1.3, 4)), 1e-4)
  expect_equal(value("plain"), exact(1.3, 4), tolerance = 1e-5) # (after another algorithm's solver: the default again)
  expect_identical(value("short"), -Inf)
})

test_that("a state by names or as a whole, the time, data, nodes and sums in the drift: values, gradients and second derivatives", {
  data = "ts = [0, 0.5, 1, 2.5]\n  y = [1.2, 0.9, 0.7, 1.4]\n  w = [0.9, 1.2, 1.5, 0.6]\n  A = [[-0.5, 0.3], [0.2, -0.8]]\n  dose = 1.5"
  fixed = "algorithm fixed { solver = rk4(steps = 20) }" # (equal steps: smooth, for finite differences)
  prior = c("k ~ lnorm(0, 1)", "for (j in 1:2) a[j] ~ norm(0, 1)", "s ~ lnorm(0, 1)", "rate <- 0.5 * k")
  terms = c("for (n in 1:length(ts)) y[n] ~ norm(U, s)", "for (n in 1:length(ts)) w[n] ~ lnorm(0.1 * V, s)")
  named = compile(ode_model(prior, "[u, v] <- ode(drift = [-0.5 * u + 0.3 * v + dose * k * exp(-k * t), 0.2 * u - 0.8 * v + rate * sin(u)],",
                            "  initial = [a[1], a[2] * k], times = ts, initial_time = 0, time = t)",
                            gsub("V", "v[n]", gsub("U", "u[n]", terms)), data = data, algorithm = fixed))
  whole = compile(ode_model(prior, "z <- ode(drift = [sum(j in 1:2, A[1, j] * z[j]) + ifelse(t >= 0, dose * k * exp(-k * t), 0), sum(j in 1:2, A[2, j] * z[j]) + rate * sin(z[1])],",
                            "  initial = [a[1], a[2] * k], times = ts, time = t)",
                            gsub("V", "z[n, 2]", gsub("U", "z[n, 1]", terms)), data = data, algorithm = fixed))
  p = list(k = 0.8, a = c(0.4, -0.6), s = 0.7)
  ts = c(0, 0.5, 1, 2.5)
  z = ode_reference(function(t, x) c(-0.5*x[1] + 0.3*x[2] + 1.5*0.8*exp(-0.8*t), 0.2*x[1] - 0.8*x[2] + 0.4*sin(x[1])), c(0.4, -0.48), 0, ts)
  exact = sum(dnorm(c(1.2, 0.9, 0.7, 1.4), z[, 1], 0.7, log = TRUE)) + sum(dlnorm(c(0.9, 1.2, 1.5, 0.6), 0.1*z[, 2], 0.7, log = TRUE)) +
    dlnorm(0.8, 0, 1, log = TRUE) + sum(dnorm(p$a, 0, 1, log = TRUE)) + dlnorm(0.7, 0, 1, log = TRUE)
  for (recipe in list(named, whole))
  {
    expect_equal(evaluate_log(recipe, parameters = p), exact, tolerance = 1e-7)
    g = check_gradient(recipe, parameters = p, variables = c("k", "a", "s"))
    expect_lt(max(g$error), 1e-6)
    h = check_hessian(recipe, parameters = p, variables = c("k", "a", "s"))
    expect_lt(max(h$error), 1e-6)
  }
  expect_equal(evaluate_log(named, parameters = p), evaluate_log(whole, parameters = p), tolerance = 1e-12)
})

test_that("mistakes in ode(...) are refused with their reason", {
  bad = function(statement, message, ...) expect_error(compile(ode_model("r ~ lnorm(0, 1)", statement, "for (n in 1:3) y[n] ~ norm(z[n, 1], 0.5)", ...)), message)
  bad("z ~ ode(drift = [r], initial = [1], times = ts)", "written with <-")
  bad("z <- ode(drift = [r * z[2]], initial = [1], times = ts)", "the state has 1 elements")
  bad("z <- ode(drift = [r * z, 1], initial = [1, 1], times = ts)", "write the one meant")
  bad("z <- ode(drift = [r, 1], initial = [1], times = ts)", "one of each")
  bad("z <- ode(drift = [r], times = ts)", "needs initial")
  bad("z <- ode(drift = [r], initial = [1], times = r)", "times is data")
  bad("z <- 2 * ode(drift = [r], initial = [1], times = ts)", "whole node")
  bad("[z, w] <- r + 1", "a list of variables")
  expect_error(compile(ode_model("r ~ norm(0, 1)", "for (n in 1:3) y[n] ~ norm(r, 1)", algorithm = "algorithm a { solver = rk4(steps = 2) }")), "this model has none")
})

test_that("an equation may read a series and another equation, and be read by a series; a variable moved alone", {
  file = ode_model("r ~ lnorm(0, 1)", "q ~ norm(0, 1)", "s ~ lnorm(0, 1)",
                   "for (i in 1:3) g[i] <- ifelse(i == 1, r, 0.5 * g[i - 1] + q)",
                   "z <- ode(drift = [-g[3] * z + 1], initial = [q], times = ts)",
                   "[p, w] <- ode(drift = [w, -p], initial = [z[1, 1], z[3, 1]], times = [1, 2, 3])",
                   "for (i in 1:3) m[i] <- ifelse(i == 1, p[1], m[i - 1] * r + w[i])",
                   "for (n in 1:3) y[n] ~ norm(m[n], s)",
                   algorithm = c("algorithm fixed { solver = rk4(steps = 20) }",
                                 "algorithm chain { move a = metropolis(norm_rw(r, 0.3), transform = log(r))\n move b = metropolis(norm_rw(s, 0.3), transform = log(s))\n termination = iterations(200) }",
                                 "algorithm smc { particles = 100\n sequence = annealing(k, [0, 0.3, 1])\n move a = nuts([r, q, s], step = 0.1) }"))
  recipe = compile(file)
  p = list(r = 0.8, q = 0.3, s = 0.6)
  g = 0.8
  for (i in 2:3) g[i] = 0.5*g[i - 1] + 0.3
  z = ode_reference(function(t, x) -g[3]*x + 1, 0.3, 0, c(0.5, 1, 2.5))
  a = z[1]*cos(1:3) + z[3]*sin(1:3)
  b = -z[1]*sin(1:3) + z[3]*cos(1:3)
  m = a[1]
  for (i in 2:3) m[i] = m[i - 1]*0.8 + b[i]
  exact = sum(dnorm(c(1.2, 1.9, 3.4), m, 0.6, log = TRUE)) + dlnorm(0.8, 0, 1, log = TRUE) + dnorm(0.3, 0, 1, log = TRUE) + dlnorm(0.6, 0, 1, log = TRUE)
  expect_equal(evaluate_log(recipe, parameters = p, algorithm = "fixed"), exact, tolerance = 1e-6)
  expect_lt(max(check_gradient(recipe, parameters = p, algorithm = "fixed")$error), 1e-6)
  expect_lt(max(check_hessian(recipe, parameters = p, algorithm = "fixed")$error), 1e-5)
  skip_on_cran()
  # the terms that a move leaves out read none of what it changes
  directory = withr::local_tempdir()
  expect_silent(suppressMessages(MCMC(recipe, initial_values = list(p), algorithm = "chain", results_name = "a", results_path = directory, seed = 1, check_factor_index = TRUE)))
  one = suppressMessages(SMC_with_MCMC(recipe, algorithm = "smc", results_name = "b", results_path = directory, seed = 1))
  two = suppressMessages(SMC_with_MCMC(recipe, algorithm = "smc", results_name = "c", results_path = directory, seed = 1, parallel = TRUE))
  expect_identical(as.numeric(one), as.numeric(two))
})

test_that("write_model() and write_algorithm() write the equation and how it is solved", {
  file = system.file("extdata", "lang_ode.ilike", package = "ilike")
  model = paste(write_model(file), collapse = "\n")
  expect_match(model, "\\frac{\\mathrm{d} u}{\\mathrm{d} t} &= \\left(a - b \\, v\\right)", fixed = TRUE)
  expect_match(model, "u\\left(0\\right) = ", fixed = TRUE)
  expect_false(grepl("Not described", model, fixed = TRUE))
  whole = paste(write_model(ode_model(logistic)), collapse = "\n")
  expect_match(whole, "\\frac{\\mathrm{d} z_{1}}{\\mathrm{d} t} &= ", fixed = TRUE)
  expect_match(whole, "z_{m, 1} &= z_{1}\\left(", fixed = TRUE)
  start = list(list(a = 0.55, b = 0.03, c = 0.8, d = 0.025, u0 = 30, v0 = 6, s = 0.3))
  adaptive = paste(write_algorithm(MCMC(file, algorithm = "nuts", initial_values = start)), collapse = "\n")
  expect_match(adaptive, "Dormand and Prince", fixed = TRUE)
  fixed = paste(write_algorithm(MCMC(file, algorithm = "fixed_steps", initial_values = start)), collapse = "\n")
  expect_match(fixed, "with $20$ steps of equal length", fixed = TRUE)
  expect_false(grepl("ode_s", paste(adaptive, fixed), fixed = TRUE))
})

test_that("the steps are those the text of write_algorithm() says", {
  # the solution worked out in R from the text's rules, for the logistic equation
  recipe = compile(ode_model(logistic, algorithm = "algorithm loose { solver = rk45(tolerance = 0.01, absolute_tolerance = 0.02) }"))
  f = function(y) 1.3*y*(1 - y/4)
  a = list(1/5, c(3/40, 9/40), c(44/45, -56/15, 32/9), c(19372/6561, -25360/2187, 64448/6561, -212/729),
           c(9017/3168, -355/33, 46732/5247, 49/176, -5103/18656), c(35/384, 0, 500/1113, 125/192, -2187/6784, 11/84))
  fourth = c(5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40)
  y = 0.7; t = 0; times = c(0.5, 1, 2.5); s0 = 0.02 + 0.01*0.7
  h = min(times[1], 0.01*max(0.7/s0, 1)/(abs(f(y))/s0)); values = c()
  for (end in times)
  {
    while (t < end)
    {
      step = min(h, end - t)
      cut = 1.0001*h >= end - t
      if (cut) step = end - t
      k = f(y)
      for (i in 1:6) k[i + 1] = f(new <- y + step*sum(a[[i]]*k))
      r = abs(new - (y + step*sum(fourth*k)))/(0.02 + 0.01*max(abs(y), abs(new)))
      longer = step*min(5, max(0.2, 0.9*r^(-1/5)))
      if (r > 1) { h = longer; next }
      h = if (cut) max(h, longer) else longer
      y = new
      t = if (cut) end else t + step
    }
    values = c(values, y)
  }
  expected = sum(dnorm(c(1.2, 1.9, 3.4), values, 0.5, log = TRUE)) + dlnorm(1.3, 0, 1, log = TRUE) + dlnorm(4, 1, 1, log = TRUE)
  expect_equal(evaluate_log(recipe, parameters = list(r = 1.3, K = 4), algorithm = "loose"), expected, tolerance = 1e-12)
})

test_that("an sde with no noise is refused, naming ode", {
  text = readLines(system.file("extdata", "lang_ssm_sde.ilike", package = "ilike"))
  file = tempfile(fileext = ".ilike")
  writeLines(sub("diffusion = 0.7", "diffusion = 0", text, fixed = TRUE), file)
  expect_error(PF(compile(file), algorithm = "lie_trotter", number_of_particles = 5, results_name = "a", results_path = withr::local_tempdir(), seed = 1),
               "ordinary differential equation")
})

test_that("solver = implicit(...) solves stiff equations, with their derivatives", {
  # y' = -k (y - cos t) from 1, with k = 1e5: the exact solution, and rk45's many steps
  stiff = ode_model("k ~ lnorm(log(1e5), 1)", "z <- ode(drift = [-k * (z - cos(t))], initial = [1], times = ts, time = t)", "for (n in 1:3) y[n] ~ norm(z[n, 1], 0.5)",
                    algorithm = "algorithm stiff { solver = implicit(tolerance = 1e-8, absolute_tolerance = 1e-8) }\nalgorithm not_stiff { solver = rk45(max_steps = 2000) }")
  ts = c(0.5, 1, 2.5)
  exact = function(k) sum(dnorm(c(1.2, 1.9, 3.4), (k^2*cos(ts) + k*sin(ts))/(1 + k^2), 0.5, log = TRUE)) + dlnorm(k, log(1e5), 1, log = TRUE)
  recipe = compile(stiff)
  for (k in c(1e5, 3e6)) expect_equal(evaluate_log(recipe, parameters = list(k = k), algorithm = "stiff"), exact(k), tolerance = 1e-7)
  expect_identical(evaluate_log(recipe, parameters = list(k = 1e5), algorithm = "not_stiff"), -Inf)

  # two elements, one fast (rate 500) and one slow, read by data, with parameters everywhere
  system = c("a ~ lnorm(0, 1)", "b ~ norm(0, 1)", "s ~ lnorm(0, 1)", "[u, v] <- ode(drift = [-500 * a * (u - v^2), b * u - a * v], initial = [b, 1 + a], times = ts)",
             "for (n in 1:3) y[n] ~ norm(u[n] + 2 * v[n], s)")
  recipe = compile(ode_model(system, algorithm = "algorithm fine { solver = implicit(tolerance = 1e-10, absolute_tolerance = 1e-10) }\nalgorithm explicit { solver = rk45(tolerance = 1e-11, absolute_tolerance = 1e-11) }"))
  p = list(a = 0.8, b = 0.3, s = 0.5)
  expect_equal(evaluate_log(recipe, parameters = p, algorithm = "fine"), evaluate_log(recipe, parameters = p, algorithm = "explicit"), tolerance = 1e-8)
  expect_lt(max(check_gradient(recipe, parameters = p, algorithm = "fine")$error), 1e-5)
  expect_lt(max(check_hessian(recipe, parameters = p, algorithm = "fine")$error), 1e-5)
  g = function(algorithm) check_gradient(recipe, parameters = p, algorithm = algorithm)$gradient
  expect_equal(g("fine"), g("explicit"), tolerance = 1e-6)
})

test_that("the implicit steps are those the text of write_algorithm() says", {
  recipe = compile(ode_model(logistic, algorithm = "algorithm loose { solver = implicit(tolerance = 0.01, absolute_tolerance = 0.02) }"))
  f = function(y) 1.3*y*(1 - y/4)
  J = function(y) 1.3*(1 - y/2)
  a = list(c(), 1/2, c(17/50, -1/25), c(371/1360, -137/2720, 15/544), c(25/24, -49/48, 125/16, -85/12))
  third = c(59/48, -17/96, 225/32, -85/12, 0)
  y = 0.7; t = 0; times = c(0.5, 1, 2.5); s0 = 0.02 + 0.01*0.7
  h = min(times[1], 0.01*max(0.7/s0, 1)/(abs(f(y))/s0)); values = c()
  for (end in times)
  {
    while (t < end)
    {
      cut = 1.0001*h >= end - t
      step = if (cut) end - t else h
      k = c()
      for (i in 1:5)
      {
        known = y + step*sum(a[[i]]*k)
        w = uniroot(function(w) w - known - step/4*f(w), c(0, 6), tol = 1e-14)$root
        k = c(k, (w - known)/(step/4))
      }
      e = (w - (y + step*sum(third*k)))/(1 - step/4*J(y))
      r = abs(e)/(0.02 + 0.01*max(abs(y), abs(w)))
      longer = step*min(5, max(0.2, 0.9*r^(-1/4)))
      if (r > 1) { h = longer; next }
      h = if (cut) max(h, longer) else longer
      y = w
      t = if (cut) end else t + step
    }
    values = c(values, y)
  }
  expected = sum(dnorm(c(1.2, 1.9, 3.4), values, 0.5, log = TRUE)) + dlnorm(1.3, 0, 1, log = TRUE) + dlnorm(4, 1, 1, log = TRUE)
  # (Newton's method stops well below the tolerance, not at rounding)
  expect_equal(evaluate_log(recipe, parameters = list(r = 1.3, K = 4), algorithm = "loose"), expected, tolerance = 1e-6)
  text = paste(write_algorithm(MCMC(ode_model(logistic, algorithm = "algorithm a { solver = implicit()\n move m = nuts([r, K], step = 0.1)\n termination = iterations(10) }"),
                                    initial_values = list(list(r = 1, K = 3)))), collapse = "\n")
  expect_match(text, "SDIRK4", fixed = TRUE)
  expect_false(grepl("implicit}: ", text, fixed = TRUE))
})

test_that("rates that jump at one of the times are exact there, whichever way the condition is written", {
  exact = function(b) ifelse(c(0.5, 1, 2.5) <= 1, 0.7*exp(-0.4*c(0.5, 1, 2.5)), 0.7*exp(-0.4*c(0.5, 1, 2.5)) + b/0.4*(1 - exp(-0.4*(c(0.5, 1, 2.5) - 1))))
  for (condition in c("t > 1", "t >= 1"))
  {
    recipe = compile(ode_model("b ~ lnorm(0, 1)", paste0("z <- ode(drift = [ifelse(", condition, ", b, 0) - 0.4 * z], initial = [0.7], times = ts, time = t)"),
                               "for (n in 1:3) y[n] ~ norm(z[n, 1], 0.5)", algorithm = "algorithm a { }\nalgorithm b { solver = rk4(steps = 10) }\nalgorithm c { solver = implicit() }"))
    for (algorithm in c("a", "b", "c"))
      expect_equal(evaluate_log(recipe, parameters = list(b = 3), algorithm = algorithm), sum(dnorm(c(1.2, 1.9, 3.4), exact(3), 0.5, log = TRUE)) + dlnorm(3, 0, 1, log = TRUE), tolerance = 1e-6)
    expect_lt(max(check_gradient(recipe, parameters = list(b = 3), algorithm = "b")$error), 1e-6)
  }
})

subjects = c("mu ~ norm(0, 1)", "s ~ lnorm(0, 1)", "for (j in 1:3) {", "  k[j] ~ lnorm(mu, 0.5)", "  c0[j] ~ lnorm(0, 1)",
             "  [g[j], c[j]] <- ode(drift = [-k[j] * g + rate[j], k[j] * g - 0.3 * s * c], initial = [dose[j], c0[j]], times = TIMES, initial_time = 0, time = t)", "}",
             "for (j in 1:3) for (n in 1:4) y[j, n] ~ lnorm(log(c[j, n]), s)")
subject_data = c("ts = [0.5, 1, 2, 4]", "tj = [[0.5, 1, 2, 4], [0.2, 0.9, 1.5, 3], [1, 2, 3, 3]]", "dose = [3, 5, 2]", "rate = [0, 0.2, 0.1]",
                 "y = [[1.1, 1.6, 1.9, 1.5], [0.9, 2.2, 3.1, 2.8], [1.0, 1.2, 1.1, 1.1]]")
subject_density <- function(p, times)
{
  total = dnorm(p$mu, log = TRUE) + dlnorm(p$s, log = TRUE) + sum(dlnorm(p$k, p$mu, 0.5, log = TRUE)) + sum(dlnorm(p$c0, log = TRUE))
  y = rbind(c(1.1, 1.6, 1.9, 1.5), c(0.9, 2.2, 3.1, 2.8), c(1.0, 1.2, 1.1, 1.1)); dose = c(3, 5, 2); rate = c(0, 0.2, 0.1)
  for (j in 1:3)
  {
    z = ode_reference(function(t, x) c(-p$k[j]*x[1] + rate[j], p$k[j]*x[1] - 0.3*p$s*x[2]), c(dose[j], p$c0[j]), 0, times[j, ])
    total = total + sum(dlnorm(y[j, ], log(z[, 2]), p$s, log = TRUE))
  }
  total
}

test_that("an equation for each subject, at common times or at each one's own", {
  p = list(mu = 0.1, s = 0.4, k = c(0.8, 1.3, 0.5), c0 = c(0.3, 0.2, 0.6))
  fixed = "algorithm fixed { solver = rk4(steps = 30) }"
  common = compile(ode_model(gsub("TIMES", "ts", subjects), data = subject_data, algorithm = fixed))
  expect_equal(evaluate_log(common, parameters = p), subject_density(p, matrix(c(0.5, 1, 2, 4), 3, 4, byrow = TRUE)), tolerance = 1e-7)
  own = compile(ode_model(gsub("TIMES", "tj[j, ]", subjects), data = subject_data, algorithm = c(fixed,
    "algorithm elements { solver = rk45()\n for (j in 1:3) move a = metropolis(norm_rw(k[j], 0.3), transform = auto)\n move b = metropolis(norm_rw(s, 0.2), transform = log(s))\n termination = iterations(300) }")))
  expect_equal(evaluate_log(own, parameters = p, algorithm = "fixed"), subject_density(p, rbind(c(0.5, 1, 2, 4), c(0.2, 0.9, 1.5, 3), c(1, 2, 3, 3))), tolerance = 1e-7)
  expect_lt(max(check_gradient(own, parameters = p, algorithm = "fixed")$error), 1e-6)
  expect_lt(max(check_hessian(own, parameters = p, algorithm = "fixed")$error), 1e-5)
  text = paste(write_model(ode_model(gsub("TIMES", "tj[j, ]", subjects), data = subject_data)), collapse = "\n")
  expect_match(text, "\\frac{\\mathrm{d} c_{j}}{\\mathrm{d} t} &= ", fixed = TRUE)
  expect_match(text, "&= c_{j}\\left(\\mathrm{tj}_{j, ", fixed = TRUE)
  # what it cannot be
  bad = function(statement, message) expect_error(compile(ode_model("r ~ lnorm(0, 1)", statement, "for (n in 1:3) y[n] ~ norm(r, 1)")), message)
  bad("for (i in 1:2) z <- ode(drift = [r], initial = [1], times = ts)", "names each element of the state with that index")
  bad("for (i in 1:2) for (k in 1:2) [u[i], v[i]] <- ode(drift = [r, r], initial = [1, 1], times = ts)", "not inside two")
  skip_on_cran()
  # a move of one element: the terms left out are those of the other subjects
  expect_silent(suppressMessages(MCMC(own, initial_values = list(p), algorithm = "elements", results_name = "a", results_path = withr::local_tempdir(), seed = 1, check_factor_index = TRUE)))
})

test_that("points with no solution are counted and reported after a run", {
  file = ode_model("r ~ norm(0, 2)", "z <- ode(drift = [r * z^2], initial = [1], times = ts)", "for (n in 1:3) y[n] ~ norm(z[n, 1], 5)",
                   algorithm = "algorithm a { move m = metropolis(norm_rw(r, 1))\n termination = iterations(200) }")
  directory = withr::local_tempdir()
  # (the solution 1/(1 - r t) ends before t = 2.5 when r > 0.4)
  expect_message(MCMC(file, initial_values = list(list(r = -1)), results_name = "a", results_path = directory, seed = 1), "no solution in [0-9]+ of the [0-9]+ times")
  quiet = ode_model(logistic, algorithm = "algorithm a { move m = metropolis(norm_rw(r, 0.1), transform = log(r))\n termination = iterations(20) }")
  seen = capture_messages(MCMC(quiet, initial_values = list(list(r = 1, K = 3)), results_name = "b", results_path = directory, seed = 1))
  expect_false(any(grepl("no solution", seen)))
})
