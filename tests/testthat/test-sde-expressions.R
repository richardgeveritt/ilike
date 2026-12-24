# x ~ sde(...) with its drift as expressions, for which Strang's inverse flow and
# log-Jacobian are worked out, and scheme = linear_noise() (dev/done.md, OD5 and
# OD6; sde_kernel.cpp)

sde_model <- function(statements, algorithms, data = "y = [0.8, 0.3, -0.2, 0.1, 0.5, -0.4]", last = 5, step = 1, cpp = character(0))
{
  file = tempfile(fileext = ".ilike")
  writeLines(c("data {", data, "}", "model {", statements,
               sprintf("  time = ssm(index = i, first_index = 0, last_index = %d, time = t, initial_time = 0,", last),
               sprintf("             time_difference = dt, time_step = %.17g, predictions_per_update = 1)", step), "}", algorithms, cpp), file)
  file
}
sde_pf <- function(recipe, algorithm, seed = 1, ...) as.numeric(suppressMessages(ilike::PF(recipe, algorithm = algorithm, seed = seed, ...)))
schemes = c("algorithm euler { particles = 50\n bridges = 4\n scheme = euler_maruyama() }",
            "algorithm lie { particles = 50\n bridges = 4\n scheme = lie_trotter(flow_steps = 20) }",
            "algorithm strang { particles = 50\n bridges = 4\n scheme = strang(flow_steps = 20) }",
            "algorithm adaptive { particles = 50\n bridges = 4\n scheme = lie_trotter(flow_tolerance = 1e-10) }",
            "algorithm noise { particles = 50\n bridges = 4\n scheme = linear_noise() }",
            "algorithm twisted { particles = 50\n bridges = 4\n scheme = strang(flow_steps = 20)\n twisting = controlled(iterations = 1) }")

test_that("the drift as expressions gives what the C++ functions of the shipped example give", {
  lines = readLines(system.file("extdata", "lang_ssm_sde.ilike", package = "ilike"))
  shipped = ilike::compile(sde_model(c("  x ~ norm(0, 1)", "  x ~ sde(linear = -1, nonlinear = cpp::cubic, diffusion = 0.7, flow = cpp::cubic_flow,",
                                       "    inverse_flow = cpp::cubic_inverse_flow, log_jacobian = cpp::cubic_log_jacobian)", "  factor obs = linear_gaussian(y, x, 1, 0.5)"),
                                     schemes[c(1:3, 6)], cpp = lines[grep("^cpp", lines):length(lines)]))
  obs = c("  x ~ norm(0, 1)", "", "  factor obs = linear_gaussian(y, x, 1, 0.5)")
  split = ilike::compile(sde_model(replace(obs, 2, "  x ~ sde(linear = -1, nonlinear = [-x^3], diffusion = 0.7)"), schemes))
  whole = ilike::compile(sde_model(replace(obs, 2, "  x ~ sde(drift = [-x[1] - x[1]^3], linear = -1, diffusion = 0.7)"), schemes))
  for (algorithm in c("euler", "lie", "strang", "twisted"))
  {
    value = sde_pf(shipped, algorithm)
    expect_equal(sde_pf(split, algorithm), value, tolerance = 1e-7)
    expect_equal(sde_pf(whole, algorithm), value, tolerance = 1e-7)
  }
  expect_equal(sde_pf(split, "adaptive"), sde_pf(shipped, "lie"), tolerance = 1e-7)
  # C++ functions alone have no derivatives
  bare = ilike::compile(sde_model(replace(obs, 2, "  x ~ sde(linear = -1, nonlinear = cpp::cubic, diffusion = 0.7)"), schemes, cpp = lines[grep("^cpp", lines):length(lines)]))
  expect_error(sde_pf(bare, "strang"), "worked out")
  expect_error(sde_pf(bare, "noise"), "derivatives of the drift")
})

test_that("a state of several variables, observed exactly, with parameters in the drift, linear part and diffusion", {
  file = system.file("extdata", "lang_ssm_sde_fhn.ilike", package = "ilike")
  shipped = ilike::compile(file)
  data = sub("^ *", "", grep("^ *v = ", readLines(file), value = TRUE))
  algorithms = c("algorithm strang { particles = 100\n scheme = strang(flow_steps = 20) }",
                 "algorithm controlled { particles = 10\n scheme = strang(flow_steps = 20)\n twisting = controlled(iterations = 1) }",
                 "algorithm lie { particles = 10\n scheme = lie_trotter(flow_steps = 20)\n twisting = controlled(iterations = 1) }",
                 "algorithm noise { particles = 10\n scheme = linear_noise()\n twisting = controlled(iterations = 1) }")
  split = ilike::compile(sde_model(c("  u ~ norm(0, 1)", "  [v, u] ~ sde(linear = [[0, -1 / eps], [g, -1]], nonlinear = [(v - v^3) / eps, 0.8], diffusion = [[0, 0], [0, s]])"),
                                   c("constants {\n eps = 0.1\n g = 1.5\n s = 0.3\n}", algorithms), data = data, last = 10, step = 0.02))
  expect_equal(sde_pf(split, "controlled"), sde_pf(shipped, "controlled"), tolerance = 1e-6)
  expect_equal(sde_pf(split, "strang", number_of_particles = 500), sde_pf(shipped, "strang"), tolerance = 1e-6)
  expect_equal(sde_pf(split, "lie"), sde_pf(shipped, "lie_trotter"), tolerance = 1e-6)
  # at this short step the schemes are close
  expect_equal(sde_pf(split, "noise"), sde_pf(shipped, "controlled"), tolerance = 0.02)
  # Strang needs v's nonlinear part to be free of u
  joined = ilike::compile(sde_model(c("  u ~ norm(0, 1)", "  [v, u] ~ sde(drift = [(v - v^3 - u) / 0.1, 1.5 * v - u + 0.8], diffusion = [[0, 0], [0, 0.3]])"),
                                    algorithms, data = data, last = 10, step = 0.02))
  expect_error(sde_pf(joined, "strang"), "may not read")
  expect_equal(sde_pf(joined, "noise"), sde_pf(split, "noise"), tolerance = 1e-6)
})

test_that("the linear noise scheme is exact for a linear equation, and tends to the ordinary differential equation as the noise falls", {
  obs = "  factor obs = linear_gaussian(y, x, 1, 0.5)"
  a = exp(-0.5)
  exact = ilike::compile(sde_model(c("  x ~ norm(0, 1)", sprintf("  transition x = linear_gaussian(%.17g, %.17g)", a, 0.64*(1 - a^2)), obs), "algorithm kalman { }"))
  noise = "algorithm noise { particles = 20\n scheme = linear_noise(tolerance = 1e-9)\n twisting = controlled(iterations = 1) }"
  for (drift in c("linear = -0.5", "drift = [-0.5 * x]", "linear = -0.2, nonlinear = [-0.3 * x]"))
    expect_equal(sde_pf(ilike::compile(sde_model(c("  x ~ norm(0, 1)", paste0("  x ~ sde(", drift, ", diffusion = 0.8)"), obs), noise)), "noise"),
                 as.numeric(suppressMessages(ilike::KF(exact, algorithm = "kalman"))), tolerance = 1e-6)
  # logistic growth from a known start, with little noise
  growth = c("  x ~ norm(0.7, 1e-6)", "  x ~ sde(drift = [1.3 * x * (1 - x / 4)], diffusion = 1e-6)", "  factor obs = linear_gaussian(y, x, 1, 0.25)")
  z = 4/(1 + (4/0.7 - 1)*exp(-1.3*(0:5)))
  y = c(0.8, 1.3, 2.2, 3.1, 3.5, 4.2)
  recipe = ilike::compile(sde_model(growth, "algorithm noise { particles = 10\n scheme = linear_noise() }", data = paste0("y = [", paste(y, collapse = ", "), "]")))
  expect_equal(sde_pf(recipe, "noise"), sum(dnorm(y, z, 0.5, log = TRUE)), tolerance = 1e-5)
})

test_that("mistakes in the drift are refused with their reason", {
  bad = function(statement, message) expect_error(ilike::compile(sde_model(c("  x ~ norm(0, 1)", statement), "algorithm a { particles = 5 }")), message)
  bad("  x ~ sde(drift = [-x], nonlinear = [-x^3], diffusion = 1)", "whole drift")
  bad("  x ~ sde(drift = cpp::f, diffusion = 1)", "as expressions")
  bad("  [x, z] ~ sde(drift = [-x], diffusion = 1)", "one for each")
  bad("  x ~ sde(drift = [-x[2]], diffusion = 1)", "sde.*the state has 1 elements")
  bad("  x ~ sde(drift = [-x], linear = x, diffusion = 1)", "reads the state")
})

test_that("the density of a step is that of the formulas that write_algorithm() gives", {
  # the state observed exactly at every time: the filter's estimate is the sum of the steps' log densities
  y = c(0.6, 0.9, 0.5, 0.1, 0.4)
  text = c("  a ~ lnorm(0, 1)", "  y ~ sde(linear = -a, nonlinear = [0.5 * y - y^3], diffusion = 0.7)")
  algorithms = c("algorithm euler { particles = 1\n scheme = euler_maruyama() }", "algorithm lie { particles = 1\n scheme = lie_trotter(flow_steps = 3) }",
                 "algorithm adaptive { particles = 1\n scheme = lie_trotter(flow_tolerance = 1e-10) }", "algorithm strang { particles = 1\n scheme = strang(flow_steps = 3) }",
                 "algorithm noise { particles = 1\n scheme = linear_noise(tolerance = 1e-10) }")
  data = paste0("y = [", paste(y, collapse = ", "), "]")
  file = sde_model(c(text[2]), algorithms, data = data, last = 4, step = 0.4)
  writeLines(c("constants { real a = 1.2 }", readLines(file)), file)
  recipe = ilike::compile(file)
  h = 0.4; a = 1.2; from = y[1:4]; to = y[2:5]
  gamma = function(x) 0.5*x - x^3
  rk4 = function(f, x, h, m) { h = h/m; for (i in seq_len(m)) { k1 = f(x); k2 = f(x + h/2*k1); k3 = f(x + h/2*k2); k4 = f(x + h*k3); x = x + h/6*(k1 + 2*k2 + 2*k3 + k4) }; x }
  C = 0.49*(1 - exp(-2*a*h))/(2*a)
  value = function(name) sde_pf(recipe, name, number_of_particles = 1)
  expect_equal(value("euler"), sum(dnorm(to, from + h*(-a*from + gamma(from)), sqrt(h*0.49), log = TRUE)), tolerance = 1e-10)
  expect_equal(value("lie"), sum(dnorm(to, exp(-a*h)*rk4(gamma, from, h, 3), sqrt(C), log = TRUE)), tolerance = 1e-10)
  expect_equal(value("adaptive"), sum(dnorm(to, exp(-a*h)*rk4(gamma, from, h, 1000), sqrt(C), log = TRUE)), tolerance = 1e-8)
  half = function(x) rk4(gamma, x, h/2, 3)
  w = vapply(to, function(x) uniroot(function(z) half(z) - x, c(-3, 3), tol = 1e-13)$root, 0)
  J = (half(w + 1e-5) - half(w - 1e-5))/2e-5
  expect_equal(value("strang"), sum(dnorm(w, exp(-a*h)*half(from), sqrt(C), log = TRUE) - log(J)), tolerance = 1e-8)
  moments = vapply(from, function(x) { z = c(x, 0); n = 2000; f = function(z) c(-a*z[1] + gamma(z[1]), 2*(-a + 0.5 - 3*z[1]^2)*z[2] + 0.49); rk4(f, z, h, n) }, c(0, 0))
  expect_equal(value("noise"), sum(dnorm(to, moments[1, ], sqrt(moments[2, ]), log = TRUE)), tolerance = 1e-7)
  # a value that the flow of -x^3 does not reach in half a step has density 0
  far = sde_model("  y ~ sde(nonlinear = [-y^3], diffusion = 0.7)", algorithms[4], data = "y = [0.6, 9]", last = 1, step = 0.4)
  expect_identical(sde_pf(ilike::compile(far), "strang"), -Inf)

  latent = sde_model(c("  x ~ norm(0, 1)", "  x ~ sde(linear = -1.2, nonlinear = [0.5 * x - x^3], diffusion = 0.7)", "  factor obs = linear_gaussian(y, x, 1, 0.5)"),
                     algorithms, data = data, last = 4, step = 0.4)
  recipe = ilike::compile(latent)
  written = function(name) paste(suppressMessages(ilike::write_algorithm(PF(recipe, algorithm = name))), collapse = "\n")
  expect_match(written("noise"), "dS / du = J", fixed = TRUE)
  expect_match(written("strang"), "Newton's method", fixed = TRUE)
  expect_match(written("adaptive"), "Dormand and Prince", fixed = TRUE)
  for (name in c("euler", "lie", "strang", "noise")) expect_false(grepl("Not described", written(name), fixed = TRUE))
})

test_that("write_model() writes an sde", {
  file = system.file("extdata", "lang_ssm_sde.ilike", package = "ilike")
  expect_match(paste(ilike::write_model(file), collapse = "\n"), "\\mathrm{d} x &= \\left(-1 \\, x + ", fixed = TRUE)
  file = sde_model(c("  u ~ norm(0, 1)", "  [y, u] ~ sde(drift = [u - y, -u], diffusion = [[0.6, 0], [0, 0.8]])"), "algorithm a { particles = 5 }")
  text = paste(ilike::write_model(file), collapse = "\n")
  expect_match(text, "\\mathrm{d} \\begin{pmatrix} y \\\\ u \\end{pmatrix} &= \\begin{pmatrix} u - y \\\\ -u \\end{pmatrix}", fixed = TRUE)
  expect_match(text, "is a Brownian motion", fixed = TRUE)
})

test_that("parameters of the outer model are read in every part, and the shipped example runs", {
  directory = withr::local_tempdir()
  inner = c("model {", "  x ~ norm(0, 1)", "  x ~ sde(linear = -a, nonlinear = [b * x], diffusion = s)", "  factor obs = linear_gaussian(y, x, 1, 0.5)",
            "  time = ssm(index = i, first_index = 0, last_index = 3, time = t, initial_time = 0,", "             time_difference = dt, time_step = 1, predictions_per_update = 1)", "}",
            "data { y = [0.8, 0.3, -0.2, 0.1] }", "algorithm f { particles = 20\n scheme = SCHEME\n twisting = controlled(iterations = 1) }")
  exact = function(p)
  {
    A = p$b - p$a; e = exp(A); q = p$s^2*(e^2 - 1)/(2*A)
    m = 0; P = 1; total = 0
    for (y in c(0.8, 0.3, -0.2, 0.1))
    {
      total = total + dnorm(y, m, sqrt(P + 0.5), log = TRUE)
      g = P/(P + 0.5); m = m + g*(y - m); P = P*(1 - g)
      m = e*m; P = e^2*P + q
    }
    total
  }
  for (scheme in c("linear_noise(tolerance = 1e-9)", "strang(flow_steps = 20)", "lie_trotter(flow_steps = 20)"))
  {
    writeLines(sub("SCHEME", scheme, inner, fixed = TRUE), file.path(directory, "inner.ilike"))
    writeLines(c('import "inner.ilike" as inner', "data { y = [0.8, 0.3, -0.2, 0.1] }", "model {", "  a ~ lnorm(0, 1)", "  b ~ norm(0, 1)", "  s ~ lnorm(0, 1)", "  factor filt = pf(inner)", "}"),
               file.path(directory, "outer.ilike"))
    recipe = ilike::compile(file.path(directory, "outer.ilike"))
    for (p in list(list(a = 0.7, b = 0.2, s = 0.8), list(a = 1.1, b = -0.3, s = 0.5)))
    {
      prior = dlnorm(p$a, 0, 1, log = TRUE) + dnorm(p$b, 0, 1, log = TRUE) + dlnorm(p$s, 0, 1, log = TRUE)
      # (the splitting is exact here only as the step falls: it is of commuting parts, but the noise is not split)
      expect_equal(ilike::evaluate_log(recipe, parameters = p, seed = 1) - prior, exact(p), tolerance = if (startsWith(scheme, "linear")) 1e-6 else 0.2)
    }
  }
  example = ilike::compile(system.file("extdata", "lang_ssm_sde_drift.ilike", package = "ilike"))
  values = vapply(c("linear_noise", "strang", "twisted"), function(a) sde_pf(example, a, number_of_particles = 2000), 0)
  expect_lt(diff(range(values)), 0.5)
})

test_that("stiff = true solves the schemes' equations by the implicit method", {
  # a fast variable u (rate 2,000) drawn to v^2, and a slow v: the linear noise moments over h = 0.5 from
  # the exact ones of a linear equation, and against rk45 for the nonlinear one
  linear = c("  v ~ norm(0, 1)", "  [y, v] ~ sde(drift = [-2000 * (y - v), -0.5 * v], diffusion = [[2, 0], [0, 0.7]])")
  algorithms = c("algorithm stiff { particles = 1\n scheme = linear_noise(stiff = true)\n twisting = controlled(iterations = 1) }")
  data = "y = [0.6, 0.9, 0.5]"
  recipe = ilike::compile(sde_model(linear, sub("particles = 1", "particles = 20", algorithms), data = data, last = 2, step = 0.5))
  A = matrix(c(-2000, 0, 2000, -0.5), 2); Q = diag(c(4, 0.49)); h = 0.5
  # e^{Ah} and the covariance, from the eigenvectors
  e = eigen(A); V = e$vectors; W = solve(V)
  decay = V %*% diag(exp(e$values*h)) %*% W
  R = W %*% Q %*% t(W)
  S = V %*% (R*outer(e$values, e$values, function(a, b) (exp((a + b)*h) - 1)/(a + b))) %*% t(V)
  # the filter for v given y observed exactly
  m = 0; P = 1; total = 0; y = c(0.6, 0.9, 0.5)
  for (n in 2:3)
  {
    mean = decay %*% c(y[n - 1], m)
    cov = decay %*% diag(c(0, P)) %*% t(decay) + S
    total = total + dnorm(y[n], mean[1], sqrt(cov[1, 1]), log = TRUE)
    m = mean[2] + cov[2, 1]/cov[1, 1]*(y[n] - mean[1]); P = cov[2, 2] - cov[2, 1]^2/cov[1, 1]
  }
  expect_equal(sde_pf(recipe, "stiff"), total, tolerance = 1e-5)
  nonlinear = c("  v ~ norm(1, 0.1)", "  [u, v] ~ sde(drift = [-300 * (u - v^2), -0.5 * v + 0.1 * u], diffusion = [[2, 0], [0, 0.3]])", "  u ~ norm(1, 0.1)", "  factor obs = linear_gaussian(y, v, 1, 0.5)")
  schemes = c("algorithm a { particles = 30\n scheme = linear_noise(tolerance = 1e-8) }", "algorithm b { particles = 30\n scheme = linear_noise(tolerance = 1e-8, stiff = true) }",
              "algorithm c { particles = 30\n scheme = lie_trotter(flow_tolerance = 1e-9) }", "algorithm d { particles = 30\n scheme = lie_trotter(flow_tolerance = 1e-9, stiff = true) }")
  recipe = ilike::compile(sde_model(nonlinear, schemes, data = data, last = 2, step = 0.5))
  expect_equal(sde_pf(recipe, "b"), sde_pf(recipe, "a"), tolerance = 1e-5)
  expect_equal(sde_pf(recipe, "d"), sde_pf(recipe, "c"), tolerance = 1e-5)
  text = paste(suppressMessages(ilike::write_algorithm(PF(recipe, algorithm = "b"))), collapse = "\n")
  expect_match(text, "SDIRK4", fixed = TRUE)
  own = ilike::compile(sde_model(c("  x ~ norm(0, 1)", "  x ~ sde(nonlinear = cpp::g, diffusion = 1)"), "algorithm a { particles = 5\n scheme = lie_trotter(stiff = true) }",
                                 cpp = "cpp { arma::colvec g(const arma::colvec &x, const Parameters &parameters) { return -x; } }"))
  expect_error(sde_pf(own, "a"), "as expressions")
})
