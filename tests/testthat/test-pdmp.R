# Piecewise-deterministic moves, move m = zig_zag(x, …) and bps(x, …) (C521; dev/algorithms/pdmp.md W1):
# the process runs for a time on x, its velocity kept between iterations; events by thinning against a bound.

pd_lines = c("data { y = [0.8, -0.4, 1.5] }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)",
             "  for (j in 1:3) y[j] ~ norm(theta[j], 0.5)", "}")
pd_run = function(moves, name, iterations, lines = pd_lines, initial = list(theta = c(0, 0, 0)), diagnostics = FALSE)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(lines, "algorithm mcmc {", paste0("  move m", seq_along(moves), " = ", moves), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(initial))
  o = ilike::load_mcmc_output(name)
  if (identical(diagnostics, "both"))
    return(list(output = o, diagnostics = ilike::load_mcmc_diagnostics(name)))
  if (diagnostics)
    return(ilike::load_mcmc_diagnostics(name))
  o
}
pd_theta = function(o) sapply(1:3, function(k) o$Value[(o$Parameter == "theta") & (o$Dimension == k)])

test_that("zig_zag and bps are refused where they do not apply", {
  run = function(move) pd_run(move, "pd_refused", 5)
  expect_error(run("metropolis_hastings(zig_zag(theta))"), "zig_zag is a move of its own")
  expect_error(run("bps(theta, bound = loose)"), "bound is automatic or monotone")
  expect_error(run("zig_zag(theta, smc_adapt = scale())"), "not available")
  expect_error(run("zig_zag(theta, random_time = 2)"), "write time = exponential")
  expect_error(run("zig_zag(theta, time = exponential(1, 2))"), "time = exponential\\(eta\\)")
})

test_that("zig_zag and bps record their events and keep their velocity", {
  d = pd_run("zig_zag(theta, time = 0.5)", "pd_diagnostics", 200, diagnostics = TRUE)
  expect_equal(names(d), c("Chain", "Iteration", "events", "gradient_evaluations", "bound_violations", "t_max"))
  # a Gaussian target's zig-zag rate is convex along each segment: the bound is exact
  expect_equal(sum(d$bound_violations), 0)
  expect_gt(mean(d$events), 0.5)
  # the velocity persists: successive displacements point the same way more often than not
  o = pd_theta(pd_run("bps(theta, time = 0.1, refresh = 0.1)", "pd_persist", 300))
  s = diff(o[, 1])
  expect_gt(mean(sign(s[-1]) == sign(s[-length(s)])), 0.7)
})

test_that("zig_zag and bps have the exact posterior on a Gaussian, with both bounds and a random time", {
  skip_on_cran()
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  for (move in c("zig_zag(theta, time = 0.5)", "zig_zag(theta, time = exponential(2), bound = monotone)",
                 "bps(theta, time = 0.5)", "bps(theta, time = 0.5, bound = monotone, t_max = 0.3)"))
  {
    x = pd_theta(pd_run(move, "pd_exact", 20000))
    expect_lt(max(abs(colMeans(x) - m)/s), 0.1, label = move)
    expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1, label = move)
  }
})

test_that("zig_zag with automatic bounds has the posterior of a skewed target", {
  skip_on_cran()
  skew = c("data { y = [0.8, -0.4, 1.5] }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 1)",
           "  for (j in 1:3) y[j] ~ norm(exp(theta[j]), 0.5)", "}")
  z = pd_theta(pd_run("zig_zag(theta, time = 0.5, t_max = 0.25)", "pd_skew", 20000, skew))
  r = pd_theta(pd_run("metropolis(mvnorm_rw(theta, [[0.3, 0, 0], [0, 0.3, 0], [0, 0, 0.3]]))", "pd_skew_rw", 200000, skew))
  expect_lt(max(abs(colMeans(z) - colMeans(r))/apply(r, 2, sd)), 0.08)
  expect_lt(max(abs(apply(z, 2, sd)/apply(r, 2, sd) - 1)), 0.08)
})

test_that("a bound that fails is reported", {
  # y[1] ~ N(theta[j]^2, 0.5): each coordinate bimodal at about +-1.4; with
  # bound = monotone and a long horizon the rate's peaks inside a segment are missed
  bimodal = c("data { y = [2, -2] }", "model {", "  for (j in 1:3) theta[j] ~ norm(0, 3)",
              "  for (j in 1:3) y[1] ~ norm(theta[j]*theta[j], 0.5)", "}")
  expect_warning(pd_run("zig_zag(theta, time = 2, t_max = 4, bound = monotone)", "pd_violated", 100, bimodal),
                 "passed its bound")
})

test_that("zig_zag of the effects with a Metropolis move of their scale (Gibbs zig-zag) has the exact posterior", {
  skip_on_cran()
  # a random-effects model: theta[j] ~ N(0, exp(log_s)^2), y[j] ~ N(theta[j], 1)
  re = c("data { y = [1.2, -0.3, 2.1] }", "model {", "  log_s ~ norm(0, 1)", "  for (j in 1:3) theta[j] ~ norm(0, exp(log_s))",
         "  for (j in 1:3) y[j] ~ norm(theta[j], 1)", "}")
  init = list(theta = c(0, 0, 0), log_s = 0)
  g = pd_run(c("zig_zag(theta, time = exponential(1))", "metropolis(norm_rw(log_s, 0.8))"), "pd_gzz", 20000, re, init)
  r = pd_run(c("metropolis(mvnorm_rw(theta, [[0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5]]))", "metropolis(norm_rw(log_s, 0.8))"),
             "pd_gzz_rw", 200000, re, init)
  stat = function(o) c(pd_theta(o) |> colMeans(), mean(o$Value[o$Parameter == "log_s"]), sd(o$Value[o$Parameter == "log_s"]))
  sds = c(apply(pd_theta(r), 2, sd), sd(r$Value[r$Parameter == "log_s"]), sd(r$Value[r$Parameter == "log_s"]))
  expect_lt(max(abs(stat(g) - stat(r))/sds), 0.1)
})

test_that("bound = user(cpp::f) uses the user's bound, and a wrong one is reported", {
  # dU/dtheta_i = 5 theta_i - 4 y_i, so along x + v s coordinate i's rate is
  # (v_i (5 x_i - 4 y_i) + 5 s)^+, largest at s = t_max
  bound_cpp = function(scale) c("cpp {",
    "double zz_bound(const Parameters &p, const arma::colvec &v, double t_max, const Data &d) {",
    "  arma::colvec x = arma::vectorise(p[\"theta\"]), y = arma::vectorise(d[\"y\"]); double b = 0.0;",
    paste0("  for (arma::uword i = 0; i < x.n_elem; ++i) b += std::max(0.0, v(i)*(5.0*x(i) - 4.0*y(i)) + 5.0*t_max); return ", scale, "*b; }"),
    "}")
  run = function(scale, iterations) pd_run("zig_zag(theta, time = 0.5, t_max = 0.5, bound = user(cpp::zz_bound))", "pd_user",
                                           iterations, c(pd_lines, bound_cpp(scale)), diagnostics = TRUE)
  expect_no_warning(d <- run("1.0", 200))
  expect_equal(sum(d$bound_violations), 0)
  expect_warning(run("0.05", 200), "passed its bound")
  expect_error(pd_run("zig_zag(theta, bound = user(1))", "pd_user", 5), "bound = user\\(cpp::f\\)")
})

test_that("zig_zag with a user's bound has the exact posterior", {
  skip_on_cran()
  bound_cpp = c("cpp {",
    "double zz_bound(const Parameters &p, const arma::colvec &v, double t_max, const Data &d) {",
    "  arma::colvec x = arma::vectorise(p[\"theta\"]), y = arma::vectorise(d[\"y\"]); double b = 0.0;",
    "  for (arma::uword i = 0; i < x.n_elem; ++i) b += std::max(0.0, v(i)*(5.0*x(i) - 4.0*y(i)) + 5.0*t_max); return b; }",
    "}")
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  x = pd_theta(pd_run("zig_zag(theta, time = 0.5, t_max = 0.5, bound = user(cpp::zz_bound))", "pd_user_exact", 20000, c(pd_lines, bound_cpp)))
  expect_lt(max(abs(colMeans(x) - m)/s), 0.1)
  expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1)
})

# (C522) speeds: the velocity's covariance C (mass = C, or learnt by adapt = am())
pd_scaled = c("model {", "  theta[1] ~ norm(0, 0.1)", "  theta[2] ~ norm(0, 1)", "  theta[3] ~ norm(0, 10)", "}")

test_that("speeds: mass = C sets them, am() learns them, other adaptors are refused", {
  x = pd_theta(pd_run("zig_zag(theta, time = 2, mass = [[0.01, 0, 0], [0, 1, 0], [0, 0, 100]])", "pd_speeds", 300, pd_scaled))
  # each coordinate moves on its own scale: the step sizes are in proportion to the sds
  steps = apply(abs(diff(x)), 2, median)
  expect_gt(steps[3]/steps[1], 30)
  expect_error(pd_run("zig_zag(theta, adapt = scale())", "pd_adapt_refused", 5, pd_scaled), "applies to")
  expect_error(pd_run("bps(theta, mass = [[1, 0], [0, 1]])", "pd_mass_size", 5, pd_scaled), "mass")
})

test_that("zig_zag and bps with speeds have the exact posterior, and am() speeds mix faster", {
  skip_on_cran()
  sds = c(0.1, 1, 10)
  check = function(x) {
    expect_lt(max(abs(colMeans(x))/sds), 0.1)
    expect_lt(max(abs(apply(x, 2, sd)/sds - 1)), 0.1)
  }
  check(pd_theta(pd_run("zig_zag(theta, time = 2, mass = [[0.01, 0, 0], [0, 1, 0], [0, 0, 100]])", "pd_speeds_exact", 20000, pd_scaled)))
  # correlated: BPS with a full covariance
  corr = c("constants { vector mu = [0, 0, 0]; matrix S = [[1, 0.9, 0], [0.9, 1, 0], [0, 0, 4]] }", "model {", "  theta ~ mvnorm(mu, S)", "}")
  y = pd_theta(pd_run("bps(theta, time = 2, mass = [[1, 0.9, 0], [0.9, 1, 0], [0, 0, 4]])", "pd_bps_mass", 20000, corr))
  expect_lt(max(abs(colMeans(y))/c(1, 1, 2)), 0.1)
  expect_lt(abs(cor(y[, 1], y[, 2]) - 0.9), 0.03)
  # learnt speeds: after warm-up, against unit speeds with the same run time
  learnt = pd_theta(pd_run("zig_zag(theta, time = 2, adapt = am(until = iterations(2000)))", "pd_am", 22000, pd_scaled))[-(1:2000), ]
  unit = pd_theta(pd_run("zig_zag(theta, time = 2)", "pd_unit", 20000, pd_scaled))
  check(learnt)
  lag1 = function(z) cor(z[-1], z[-length(z)])
  expect_lt(lag1(learnt[, 3]), lag1(unit[, 3]) - 0.2)
})

# (C523) t_max = tune(until = iterations(n), start = t0): the cheapest of t0 2^k, k = -3, …, 3
test_that("t_max = tune(…) picks one horizon from the grid, and is refused when mis-written", {
  d = pd_run("zig_zag(theta, time = 0.5, t_max = tune(until = iterations(70)))", "pd_tune", 140, diagnostics = TRUE)
  expect_equal(sort(unique(d$t_max[1:70])), 2^(-3:3))
  expect_equal(length(unique(d$t_max[71:140])), 1)
  expect_true(d$t_max[140] %in% 2^(-3:3))
  run = function(move) pd_run(move, "pd_tune_refused", 5)
  expect_error(run("zig_zag(theta, t_max = tune())"), "until = iterations\\(n\\) is needed")
  expect_error(run("zig_zag(theta, t_max = tune(until = iterations(5)))"), "tune_iterations")
  expect_error(run("zig_zag(theta, tune_iterations = 20)"), "write t_max = tune")
})

test_that("a tuned t_max costs no more than poor manual ones, and the chain stays exact", {
  skip_on_cran()
  cost = function(move) {
    d = pd_run(move, "pd_tune_cost", 3000, pd_scaled, diagnostics = TRUE)
    mean(d$gradient_evaluations[-(1:1000)])
  }
  tuned = cost("zig_zag(theta, time = 2, mass = [[0.01, 0, 0], [0, 1, 0], [0, 0, 100]], t_max = tune(until = iterations(1000)))")
  expect_lte(tuned, 1.05*cost("zig_zag(theta, time = 2, mass = [[0.01, 0, 0], [0, 1, 0], [0, 0, 100]], t_max = 8)"))
  expect_lte(tuned, 1.05*cost("zig_zag(theta, time = 2, mass = [[0.01, 0, 0], [0, 1, 0], [0, 0, 100]], t_max = 0.125)"))
  x = pd_theta(pd_run("zig_zag(theta, time = 2, adapt = am(until = iterations(2000)), t_max = tune(until = iterations(2000)))",
                      "pd_tune_exact", 22000, pd_scaled))[-(1:2000), ]
  sds = c(0.1, 1, 10)
  expect_lt(max(abs(colMeans(x))/sds), 0.1)
  expect_lt(max(abs(apply(x, 2, sd)/sds - 1)), 0.1)
})

# (C524) bound = user(cpp::f) with f returning a matrix: affine (a, b) and/or per-coordinate rows.
# On pd_lines, along x + v s coordinate i's zig-zag rate is (v_i (5 x_i - 4 y_i) + 5 s)^+, and
# BPS's total rate is (v'(5 x - 4 y) + 5 |v|^2 s)^+: these affine bounds are exact.
pd_bounds_cpp = c("cpp {",
  "arma::mat zz_rows(const Parameters &p, const arma::colvec &v, double t_max, const Data &d) {",
  "  arma::colvec x = arma::vectorise(p[\"theta\"]), y = arma::vectorise(d[\"y\"]);",
  "  arma::mat m(x.n_elem, 2); m.col(0) = v % (5.0*x - 4.0*y); m.col(1).fill(5.0); return m; }",
  "arma::mat zz_constant_rows(const Parameters &p, const arma::colvec &v, double t_max, const Data &d) {",
  "  arma::colvec x = arma::vectorise(p[\"theta\"]), y = arma::vectorise(d[\"y\"]);",
  "  return arma::mat(arma::clamp(v % (5.0*x - 4.0*y) + 5.0*t_max, 0.0, arma::datum::inf)); }",
  "arma::mat zz_flat_rows(const Parameters &p, const arma::colvec &v, double t_max, const Data &d) {",
  "  arma::colvec x = arma::vectorise(p[\"theta\"]), y = arma::vectorise(d[\"y\"]);",
  "  arma::mat m(x.n_elem, 2); m.col(0) = v % (5.0*x - 4.0*y); m.col(1).fill(0.0); return m; }",
  "arma::mat bps_affine(const Parameters &p, const arma::colvec &v, double t_max, const Data &d) {",
  "  arma::colvec x = arma::vectorise(p[\"theta\"]), y = arma::vectorise(d[\"y\"]);",
  "  arma::mat m(1, 2); m(0, 0) = arma::dot(v, 5.0*x - 4.0*y); m(0, 1) = 5.0*arma::dot(v, v); return m; }",
  "arma::mat three_columns(const Parameters &p, const arma::colvec &v, double t_max, const Data &d) { return arma::mat(1, 3, arma::fill::ones); }",
  "}")

test_that("affine and per-coordinate user bounds: exact ones give no violations; wrong ones are reported or refused", {
  run = function(move, iterations = 200) pd_run(move, "pd_bounds", iterations, c(pd_lines, pd_bounds_cpp), diagnostics = TRUE)
  d = run("zig_zag(theta, time = 0.5, t_max = 0.5, bound = user(cpp::zz_rows))")
  expect_equal(sum(d$bound_violations), 0)
  d2 = run("bps(theta, time = 0.5, t_max = 0.5, refresh = 0, bound = user(cpp::bps_affine))")
  expect_equal(sum(d2$bound_violations), 0)
  expect_warning(run("zig_zag(theta, time = 0.5, t_max = 0.5, bound = user(cpp::zz_flat_rows))"), "passed its bound")
  expect_error(run("bps(theta, bound = user(cpp::zz_rows))", 5), "one row \\(the total rate\\) and one column")
  expect_error(run("zig_zag(theta, bound = user(cpp::three_columns))", 5), "it returned 1 x 3")
})

test_that("affine and per-coordinate user bounds have the exact posterior", {
  skip_on_cran()
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  for (move in c("zig_zag(theta, time = 0.5, t_max = 0.5, bound = user(cpp::zz_rows))",
                 "zig_zag(theta, time = 0.5, t_max = 0.5, bound = user(cpp::zz_constant_rows))",
                 "bps(theta, time = 0.5, t_max = 0.5, bound = user(cpp::bps_affine))"))
  {
    x = pd_theta(pd_run(move, "pd_bounds_exact", 20000, c(pd_lines, pd_bounds_cpp)))
    expect_lt(max(abs(colMeans(x) - m)/s), 0.1, label = move)
    expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1, label = move)
  }
})

# (C525) rotated zig-zag: v = M theta, M C's Cholesky factor or its symmetric root (Bertazzi & Bierkens 2022)
pd_corr = c("constants { vector mu = [0, 0, 0]; matrix S = [[1, 0.9, 0], [0.9, 1, 0], [0, 0, 4]] }", "model {", "  theta ~ mvnorm(mu, S)", "}")

test_that("rotation: on a diagonal C, cholesky is the diagonal speeds' chain; unknown rotations are refused", {
  diag_mass = "mass = [[0.01, 0, 0], [0, 1, 0], [0, 0, 100]]"
  a = pd_theta(pd_run(paste0("zig_zag(theta, time = 2, ", diag_mass, ")"), "pd_rot_none", 200, pd_scaled))
  b = pd_theta(pd_run(paste0("zig_zag(theta, time = 2, ", diag_mass, ", rotation = cholesky)"), "pd_rot_chol", 200, pd_scaled))
  expect_equal(a, b, tolerance = 1e-12)
  expect_error(pd_run("zig_zag(theta, rotation = eigen)", "pd_rot_refused", 5), "rotation is none, cholesky or symmetric")
  expect_error(pd_run("bps(theta, rotation = cholesky)", "pd_rot_refused", 5), "rotation")
})

test_that("rotated zig-zag has the exact posterior of a correlated Gaussian and mixes faster along its long axis", {
  skip_on_cran()
  lag1 = function(z) cor(z[-1], z[-length(z)])
  runs = list()
  for (rotation in c("none", "cholesky", "symmetric"))
  {
    x = pd_theta(pd_run(paste0("zig_zag(theta, time = 1, mass = [[1, 0.9, 0], [0.9, 1, 0], [0, 0, 4]], rotation = ", rotation, ")"),
                        "pd_rot_exact", 20000, pd_corr))
    expect_lt(max(abs(colMeans(x))/c(1, 1, 2)), 0.1, label = rotation)
    expect_lt(max(abs(apply(x, 2, sd)/c(1, 1, 2) - 1)), 0.1, label = rotation)
    expect_lt(abs(cor(x[, 1], x[, 2]) - 0.9), 0.03, label = rotation)
    runs[[rotation]] = lag1(x[, 1] + x[, 2])
  }
  # along the long axis, theta[1] + theta[2] (lag-1 autocorrelations about 0.84 with diagonal speeds, 0.64 rotated;
  # along the short axis rotation is slower, -0.40 against 0.63: it evens the directions out)
  expect_lt(runs$cholesky, runs$none - 0.05)
  expect_lt(runs$symmetric, runs$none - 0.05)
})

# (C528) skeleton = true: the corners of the path, load_mcmc_skeleton()
pd_skeleton_run = function(moves, name, iterations, lines = pd_lines, initial = list(theta = c(0, 0, 0)))
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(lines, "algorithm mcmc {", paste0("  move m", seq_along(moves), " = ", moves), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(initial))
  list(chain = ilike::load_mcmc_output(name), skeleton = ilike::load_mcmc_skeleton(name, "theta"))
}

test_that("the skeleton is a straight-line path that ends at the chain's points", {
  r = pd_skeleton_run("zig_zag(theta, time = 0.5, skeleton = true)", "pd_skeleton", 50)
  k = r$skeleton
  expect_equal(names(k), c("Chain", "Iteration", "Time", "Kind", "x1", "x2", "x3", "v1", "v2", "v3"))
  expect_equal(as.vector(table(k$Kind[k$Kind != "event"])), c(50, 50))
  ends = k[k$Kind == "end", ]
  expect_equal(ends$Time, 0.5*(1:50))
  expect_equal(as.matrix(ends[, c("x1", "x2", "x3")]), unname(pd_theta(r$chain)), ignore_attr = TRUE, tolerance = 1e-12)
  # straight between corners: each corner is the last one moved at its velocity
  dt = diff(k$Time)
  x = as.matrix(k[, c("x1", "x2", "x3")]); v = as.matrix(k[, c("v1", "v2", "v3")])
  same_run = k$Kind[-1] != "start"
  expect_lt(max(abs(x[-1, ][same_run, ] - (x[-nrow(x), ] + dt*v[-nrow(v), ])[same_run, ])), 1e-10)
  # each run starts where the last ended; zig-zag's unit speeds
  expect_equal(as.matrix(k[k$Kind == "start", c("x1", "x2", "x3")])[-1, ], as.matrix(ends[-50, c("x1", "x2", "x3")]), ignore_attr = TRUE)
  expect_true(all(abs(v) == 1))
  expect_error(pd_skeleton_run("zig_zag(theta, time = 0.5)", "pd_no_skeleton", 5), "holds no skeleton")
})

test_that("time averages along the skeleton give the posterior moments (bps, and zig-zag within Gibbs)", {
  skip_on_cran()
  # the integral of x and x^2 along straight pieces, divided by the total time
  averages = function(k) {
    keep = k$Kind[-1] != "start"
    x = as.matrix(k[, grep("^x", names(k))]); v = as.matrix(k[, grep("^v", names(k))]); dt = diff(k$Time)
    a = x[-nrow(x), , drop = FALSE][keep, , drop = FALSE]; b = v[-nrow(v), , drop = FALSE][keep, , drop = FALSE]; h = dt[keep]
    total = sum(h)
    first = colSums(a*h + b*h^2/2)/total
    second = colSums(a^2*h + a*b*h^2 + b^2*h^3/3)/total
    list(mean = first, sd = sqrt(second - first^2))
  }
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  a = averages(pd_skeleton_run("bps(theta, time = 1, skeleton = true)", "pd_skeleton_bps", 10000)$skeleton)
  expect_lt(max(abs(a$mean - m)/s), 0.1)
  expect_lt(max(abs(a$sd/s - 1)), 0.1)
  # within a scan: the random-effects model's effects (Gibbs zig-zag), against the chain's own points
  re = c("data { y = [1.2, -0.3, 2.1] }", "model {", "  log_s ~ norm(0, 1)", "  for (j in 1:3) theta[j] ~ norm(0, exp(log_s))",
         "  for (j in 1:3) y[j] ~ norm(theta[j], 1)", "}")
  g = pd_skeleton_run(c("zig_zag(theta, time = exponential(1), skeleton = true)", "metropolis(norm_rw(log_s, 0.8))"), "pd_skeleton_gzz",
                      20000, re, list(theta = c(0, 0, 0), log_s = 0))
  b = averages(g$skeleton)
  points = pd_theta(g$chain)
  expect_lt(max(abs(b$mean - colMeans(points))/apply(points, 2, sd)), 0.1)
})

# (C529) load_smc_skeleton: the skeleton of the moves of SMC with MCMC moves
test_that("in SMC, load_smc_skeleton reads each generation's corners, which end at the particles' points", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "pd_smc_skeleton", "pd_smc_no_skeleton"), recursive = TRUE), add = TRUE)
  run = function(move, name) {
    writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 0.5)", "}",
                 "algorithm smc {", paste0("  move m = ", move), "  termination = iterations(3)",
                 "  sequence = annealing(power, [0, 0.1, 0.5, 1])", "}"), f)
    unlink(name, recursive = TRUE)
    ilike::SMC_with_MCMC(ilike::compile(f), results_name = name, number_of_particles = 20, seed = 2)
  }
  run("bps(theta, time = 0.5, skeleton = true)", "pd_smc_skeleton")
  k = ilike::load_smc_skeleton("pd_smc_skeleton")
  expect_equal(names(k), c("Target", "Particle", "Iteration", "Time", "Kind", "x1", "v1"))
  d = ilike::load_smc_diagnostics("pd_smc_skeleton")
  expect_equal(sort(unique(k$Target)), sort(unique(d$Target)))
  expect_true(all(k$Particle %in% 1:20))
  # one start and one end for each of a particle's move iterations (3 per generation here)
  expect_equal(sum(k$Kind == "end"), nrow(d))
  expect_equal(sum(k$Kind == "start"), nrow(d))
  # the ends are the generations' stored points
  o = ilike::load_smc_output("pd_smc_skeleton")
  for (t in unique(k$Target))
    expect_equal(sort(k$x1[(k$Target == t) & (k$Kind == "end")]), sort(o$Value[o$Target == t]), tolerance = 1e-12)
  # straight between corners
  same_run = k$Kind[-1] != "start"
  expect_lt(max(abs((k$x1[-1] - (k$x1[-nrow(k)] + diff(k$Time)*k$v1[-nrow(k)]))[same_run])), 1e-10)
  one = ilike::load_smc_skeleton("pd_smc_skeleton", target = max(k$Target))
  expect_identical(one, k[k$Target == max(k$Target), , drop = FALSE], ignore_attr = TRUE)
  expect_error(ilike::load_smc_skeleton("pd_smc_skeleton", target = 99), "there is no iteration 99")
  expect_error(ilike::load_smc_skeleton("pd_smc_skeleton", variable = "phi"), "no skeleton of phi")
  run("bps(theta, time = 0.5)", "pd_smc_no_skeleton")
  expect_error(ilike::load_smc_skeleton("pd_smc_no_skeleton"), "holds no skeleton")
})

# (C530) skeleton_average: time averages along the path
test_that("skeleton_average integrates exactly along straight pieces, and f by quadrature", {
  # run 1: 0 -> 1 at v = 1 (time 1), then 1 -> -1 at v = -1 (time 2); run 2 starts elsewhere: 5 -> 6 (time 1)
  k = data.frame(Chain = 1L, Iteration = c(1L, 1L, 1L, 2L, 2L), Time = c(0, 1, 3, 3, 4),
                 Kind = c("start", "event", "end", "start", "end"), x1 = c(0, 1, -1, 5, 6), v1 = c(1, -1, -1, 1, 1))
  a = ilike::skeleton_average(k[1:3, ])
  expect_equal(a$Mean, 1/6)
  expect_equal(a$SD, sqrt(1/3 - 1/36))
  expect_equal(a$Time, 3)
  # two runs: the jump from -1 to 5 between them is not a piece
  b = ilike::skeleton_average(k)
  expect_equal(b$Mean, 6/4)
  expect_equal(b$SD, sqrt((1/3 + 2/3 + 25 + 5 + 1/3)/4 - 1.5^2))
  expect_equal(nrow(ilike::skeleton_average(k, by = "Iteration")), 2)
  # quadrature: exact for polynomials of degree up to 2 nodes - 1 (x^3 with 2 nodes: (1/4 + 0)/3)
  expect_equal(ilike::skeleton_average(k[1:3, ], function(x) x^3, nodes = 2)$Average, 1/12)
  q = ilike::skeleton_average(k, function(x) c(x, x^2))
  expect_equal(q$Average, c(b$Mean, b$SD^2 + b$Mean^2))
  expect_error(ilike::skeleton_average(data.frame(a = 1)), "output of load_mcmc_skeleton")
  expect_error(ilike::skeleton_average(k, by = "Particle"), "by names columns")
  expect_error(ilike::skeleton_average(k, function(x) x, nodes = 0), "nodes is a whole number")
})

test_that("skeleton_average gives a run's posterior moments, per chain in MCMC and per target in SMC", {
  r = pd_skeleton_run("bps(theta, time = 1, skeleton = true)", "pd_average", 300)
  a = ilike::skeleton_average(r$skeleton)
  expect_equal(names(a), c("Chain", "Dimension", "Mean", "SD", "Time"))
  expect_equal(a$Time, rep(300, 3))
  expect_equal(ilike::skeleton_average(r$skeleton, function(x) x)$Average, a$Mean)
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "pd_average_smc"), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 0.5)", "}",
               "algorithm smc {", "  move m = bps(theta, time = 0.5, skeleton = true)", "  termination = iterations(3)",
               "  sequence = annealing(power, [0, 0.1, 0.5, 1])", "}"), f)
  ilike::SMC_with_MCMC(ilike::compile(f), results_name = "pd_average_smc", number_of_particles = 20, seed = 2)
  s = ilike::skeleton_average(ilike::load_smc_skeleton("pd_average_smc"))
  expect_equal(names(s), c("Target", "Dimension", "Mean", "SD", "Time"))
  expect_equal(nrow(s), length(unique(ilike::load_smc_skeleton("pd_average_smc")$Target)))
})

test_that("skeleton_average of a long run matches the posterior", {
  skip_on_cran()
  m = c(0.8, -0.4, 1.5)*4/5
  s = sqrt(1/5)
  a = ilike::skeleton_average(pd_skeleton_run("zig_zag(theta, time = 1, skeleton = true)", "pd_average_long", 10000)$skeleton)
  expect_lt(max(abs(a$Mean - m)/s), 0.1)
  expect_lt(max(abs(a$SD/s - 1)), 0.1)
  # P(theta[1] > 0.64) by quadrature of a step: about 0.5 (0.64 is its mean)
  p = ilike::skeleton_average(pd_skeleton_run("zig_zag(theta, time = 1, skeleton = true)", "pd_average_long", 10000)$skeleton,
                       function(x) as.numeric(x[1] > 0.64), nodes = 8)
  expect_lt(abs(p$Average - 0.5), 0.05)
})

# (C535, pdmp.md W1-9) subsample = m: each rate from a fresh minibatch estimate (Bierkens, Fearnhead & Roberts 2019).
# A logistic regression; since |y - p| <= 1, coordinate i's minibatch estimate is at most n max_j |x_ji| plus the
# prior's |b_i + v_i t|/25, an affine bound for every minibatch (exact).
pd_logistic = function(n, seed = 3)
{
  set.seed(seed)
  x = rnorm(n)
  y = rbinom(n, 1, 1/(1 + exp(-(0.5 - x))))
  list(x = x, y = y, lines = c(paste0("data { x = [", paste(format(x, digits = 15), collapse = ", "), "]; y = [", paste(y, collapse = ", "), "] }"),
                                "model {", "  for (k in 1:2) b[k] ~ norm(0, 5)", paste0("  for (j in 1:", n, ") y[j] ~ bern(inv_logit(b[1] + b[2]*x[j]))"), "}"),
       vcov = unname(vcov(glm(y ~ x, family = binomial))), coef = unname(coef(glm(y ~ x, family = binomial))))
}
pd_logistic_bound = c("cpp {",
  "arma::mat lr_bound(const Parameters &p, const arma::colvec &v, double t_max, const Data &d) {",
  "  arma::colvec b = arma::vectorise(p[\"b\"]), x = arma::vectorise(d[\"x\"]); double n = x.n_elem;",
  "  arma::mat m(2, 2); m(0, 0) = std::fabs(b(0))/25.0 + n*1.0; m(1, 0) = std::fabs(b(1))/25.0 + n*arma::max(arma::abs(x));",
  "  m(0, 1) = std::fabs(v(0))/25.0; m(1, 1) = std::fabs(v(1))/25.0; return m; }", "}")
pd_b = function(o) sapply(1:2, function(k) o$Value[(o$Parameter == "b") & (o$Dimension == k)])
# (C536, pdmp.md W1-10) the bound of ZZ-CV (Bierkens, Fearnhead & Roberts 2019, §4), given the centre bh and the
# full gradient g of log pi there: term j's gradient (y_j - p_j) z_j, z_j = (1, x_j), is Lipschitz with constant
# |z_ji| ||z_j|| / 4, so coordinate i's centred estimate of dU/db_i is within C_i ||b - bh|| + |b_i - bh_i| / 25
# of -g_i, with C_i = n max_j |z_ji| ||z_j|| / 4; before the centre is set (it is empty), lr_bound's
pd_logistic_centred = c("cpp {",
  "arma::mat lr_bound(const Parameters &p, const arma::colvec &v, double t_max, const Data &d);",
  "arma::mat lr_centred(const Parameters &p, const arma::colvec &v, double t_max, const Data &d, const Parameters &centre) {",
  "  if (centre.is_empty()) return lr_bound(p, v, t_max, d);",
  "  arma::colvec b = arma::vectorise(p[\"b\"]), bh = arma::vectorise(centre[\"b\"]), g = arma::vectorise(centre[\"ilike_gradient:b\"]);",
  "  arma::colvec x = arma::vectorise(d[\"x\"]); double n = x.n_elem; arma::colvec norms = arma::sqrt(1.0 + x % x);",
  "  arma::colvec C(2); C(0) = n*arma::max(norms)/4.0; C(1) = n*arma::max(arma::abs(x) % norms)/4.0;",
  "  double distance = arma::norm(b - bh), speed = arma::norm(v);",
  "  arma::mat m(2, 2);",
  "  for (int i = 0; i < 2; ++i) { m(i, 0) = std::max(0.0, -v(i)*g(i)) + C(i)*distance + std::fabs(v(i))*std::fabs(b(i) - bh(i))/25.0;",
  "                               m(i, 1) = C(i)*speed + v(i)*v(i)/25.0; }",
  "  return m; }",
  # a check of the centre: empty until control_variate sets it, then the full gradient there; it stops,
  # deliberately, once it has seen both
  "arma::mat lr_check(const Parameters &p, const arma::colvec &v, double t_max, const Data &d, const Parameters &centre) {",
  "  static bool empty_seen = false;",
  "  if (centre.is_empty()) { empty_seen = true; return lr_bound(p, v, t_max, d); }",
  "  arma::colvec bh = arma::vectorise(centre[\"b\"]), x = arma::vectorise(d[\"x\"]), y = arma::vectorise(d[\"y\"]);",
  "  arma::colvec r = y - 1.0/(1.0 + arma::exp(-(bh(0) + bh(1)*x)));",
  "  arma::colvec full(2); full(0) = arma::accu(r) - bh(0)/25.0; full(1) = arma::accu(r % x) - bh(1)/25.0;",
  "  double error = arma::norm(full - arma::vectorise(centre[\"ilike_gradient:b\"]));",
  "  Rcpp::stop(std::string(empty_seen ? \"empty, then set\" : \"set at once\") + (error < 1e-8*arma::norm(full) ? \": the full gradient\" : \": wrong\")); }",
  "}")

test_that("subsample: refused where it does not hold; m >= n is the exact gradient's chain; a user's bound for every minibatch", {
  lr = pd_logistic(100)
  run = function(move, iterations = 5, name = "pd_ss") pd_run(move, name, iterations, c(lr$lines, pd_logistic_bound), list(b = lr$coef))
  expect_error(run("zig_zag(b, subsample = 5, bound = monotone)"), "minibatch estimates")
  expect_error(run("zig_zag(b, adapt = control_variate(until = iterations(4)))"), "goes with subsample")
  exact = pd_b(run("zig_zag(b, time = 0.5)", 100, "pd_ss_exact"))
  all_terms = pd_b(run("zig_zag(b, time = 0.5, subsample = 100)", 100, "pd_ss_all"))
  expect_equal(all_terms, exact, tolerance = 1e-10)
  d = pd_run("zig_zag(b, time = 0.5, t_max = 0.2, subsample = 1, bound = user(cpp::lr_bound))", "pd_ss_user", 100,
             c(lr$lines, pd_logistic_bound), list(b = lr$coef), diagnostics = TRUE)
  expect_equal(sum(d$bound_violations), 0)
  # (C536) a bound taking the centre needs control_variate; it gets an empty centre, then the centre and the
  # full gradient there
  lines = c(lr$lines, pd_logistic_bound, pd_logistic_centred)
  expect_error(pd_run("zig_zag(b, subsample = 1, bound = user(cpp::lr_centred))", "pd_cb", 5, lines, list(b = lr$coef)), "fifth argument")
  expect_error(pd_run("zig_zag(b, t_max = 0.2, subsample = 1, bound = user(cpp::lr_check), adapt = control_variate(until = iterations(10)))",
                      "pd_cb", 20, lines, list(b = lr$coef)), "empty, then set: the full gradient")
})

test_that("subsampled zig-zag has the posterior; with control variates its cost per unit time does not grow with n", {
  skip_on_cran()
  lr = pd_logistic(200)
  reference = pd_b(pd_run("metropolis(mvnorm_rw(b, [[0.03, 0], [0, 0.03]]))", "pd_ss_ref", 100000, lr$lines, list(b = lr$coef)))[-(1:1000), ]
  m = colMeans(reference); s = apply(reference, 2, sd)
  z = pd_b(pd_run("zig_zag(b, time = 0.5, t_max = 0.2, subsample = 1, bound = user(cpp::lr_bound))", "pd_ss_long", 20000,
                  c(lr$lines, pd_logistic_bound), list(b = lr$coef)))
  expect_lt(max(abs(colMeans(z) - m)/s), 0.1)
  expect_lt(max(abs(apply(z, 2, sd)/s - 1)), 0.1)
  # (C536) ZZ-CV with its exact bound, given the centre: the posterior, and no violations
  r = pd_run("zig_zag(b, time = 0.5, t_max = 0.2, subsample = 1, bound = user(cpp::lr_centred), adapt = control_variate(until = iterations(500)))",
             "pd_cb_long", 20000, c(lr$lines, pd_logistic_bound, pd_logistic_centred), list(b = lr$coef), diagnostics = "both")
  expect_equal(sum(r$diagnostics$bound_violations), 0)
  z = pd_b(r$output)[-(1:500), ]
  expect_lt(max(abs(colMeans(z) - m)/s), 0.1)
  expect_lt(max(abs(apply(z, 2, sd)/s - 1)), 0.1)
  # speeds at the posterior's scale (mass = its covariance): events per unit time are then O(1) with the full
  # data; minibatch estimates add O(sqrt(n)) without control variates, O(1) with them
  cost = function(n, cv) {
    l = pd_logistic(n, seed = 4)
    mass = paste0("[[", l$vcov[1, 1], ", ", l$vcov[1, 2], "], [", l$vcov[2, 1], ", ", l$vcov[2, 2], "]]")
    move = paste0("zig_zag(b, time = 1, mass = ", mass, ", subsample = 1, safety = 2", if (cv) ", adapt = control_variate(until = iterations(300))" else "", ")")
    d = suppressWarnings(pd_run(move, "pd_ss_cost", 1300, l$lines, list(b = l$coef), diagnostics = TRUE))
    mean(d$gradient_evaluations[-(1:300)])
  }
  expect_lt(cost(2000, TRUE)/cost(500, TRUE), 1.4)
  expect_gt(cost(2000, FALSE)/cost(500, FALSE), 1.5)
})

# (C541, pdmp.md W1-11 (a)) bounded supports: zig_zag and bps on a variable whose prior's support is bounded are
# reflected at its faces (Bierkens et al. 2018, restricted domains)
pd_quadrature = function(log_density, lower, upper)
{
  t = seq(lower, upper, length.out = 400001)
  l = sapply(t, log_density)
  w = exp(l - max(l[is.finite(l)])); w[!is.finite(w)] = 0; w = w/sum(w)
  m = sum(w*t)
  c(mean = m, sd = sqrt(sum(w*(t - m)^2)))
}
pd_one = function(prior, likelihood) c("data { y = [-0.5, 0.2, 0.1] }", "model {", paste0("  theta ~ ", prior), likelihood, "}")

test_that("bounded supports: a rotation is refused; a short run stays inside the support", {
  lines = pd_one("exp(1)", "  for (i in 1:3) y[i] ~ norm(theta, 1)")
  # (in one dimension a rotation is the identity; in two, with a full mass, its faces are not the rotated planes)
  two = c("model {", "  for (k in 1:2) theta[k] ~ exp(1)", "}")
  expect_error(pd_run("zig_zag(theta, rotation = cholesky, mass = [[1, 0.5], [0.5, 1]])", "pd_box", 5, two, list(theta = c(0.5, 0.5))), "rotation")
  o = pd_run("bps(theta, time = 0.5)", "pd_box", 300, lines, list(theta = 0.5))
  expect_true(all(o$Value[o$Parameter == "theta"] >= 0))
})

test_that("bounded supports: zig-zag and BPS have the posterior where the density is positive at the face and where it vanishes", {
  skip_on_cran()
  # exp(1) prior, three N(theta, 1) points with a negative mean: much mass near the face theta = 0, which the path hits
  lines = pd_one("exp(1)", "  for (i in 1:3) y[i] ~ norm(theta, 1)")
  q = pd_quadrature(function(t) dexp(t, 1, log = TRUE) + sum(dnorm(c(-0.5, 0.2, 0.1), t, 1, log = TRUE)), 0, 8)
  for (move in c("zig_zag(theta, time = 0.5)", "bps(theta, time = 0.5)"))
  {
    z = pd_run(move, "pd_box_exp", 30000, lines, list(theta = 0.5))
    z = z$Value[z$Parameter == "theta"][-(1:1000)]
    expect_lt(abs(mean(z) - q["mean"])/q["sd"], 0.05, label = move)
    expect_lt(abs(sd(z)/q["sd"] - 1), 0.05, label = move)
  }
  # gamma(3, 2) prior, Poisson counts: the posterior gamma(12, 5) vanishes at 0, so the process turns back before the face
  lines = c("data { y = [2, 4, 3] }", "model {", "  lambda ~ gamma(3, 2)", "  for (i in 1:3) y[i] ~ pois(lambda)", "}")
  z = pd_run("zig_zag(lambda, time = 0.5)", "pd_box_gamma", 30000, lines, list(lambda = 1))
  z = z$Value[z$Parameter == "lambda"][-(1:1000)]
  expect_lt(abs(mean(z) - 12/5)/sqrt(12/25), 0.05)
  expect_lt(abs(sd(z)/sqrt(12/25) - 1), 0.05)
})

# (C541, W1-11 (b)) the Boomerang sampler: (x, v) rotates about a reference N(x*, C); events only where the target
# departs from it
test_that("the Boomerang has no events when the target is its reference, and the exact moments", {
  lines = c("model {", "  for (k in 1:2) theta[k] ~ norm(1, 2)", "}")
  d = pd_run("boomerang(theta, time = 1, mean = [1, 1], mass = [[4, 0], [0, 4]], refresh = 0)", "pd_boom0", 200, lines,
             list(theta = c(0, 0)), diagnostics = TRUE)
  expect_equal(sum(d$events), 0)
  expect_error(pd_run("boomerang(theta, skeleton = true)", "pd_boom0", 5, lines, list(theta = c(0, 0))), "not available")
})

test_that("the Boomerang has a logistic regression's posterior, with a given reference and with am()", {
  skip_on_cran()
  lr = pd_logistic(200)
  reference = pd_b(pd_run("metropolis(mvnorm_rw(b, [[0.03, 0], [0, 0.03]]))", "pd_boom_ref", 100000, lr$lines, list(b = lr$coef)))[-(1:1000), ]
  m = colMeans(reference); s = apply(reference, 2, sd)
  mass = paste0("[[", lr$vcov[1, 1], ", ", lr$vcov[1, 2], "], [", lr$vcov[2, 1], ", ", lr$vcov[2, 2], "]]")
  given = pd_run(paste0("boomerang(b, time = 1, mean = [", lr$coef[1], ", ", lr$coef[2], "], mass = ", mass, ")"), "pd_boom", 20000,
                 lr$lines, list(b = lr$coef), diagnostics = "both")
  z = pd_b(given$output)[-(1:1000), ]
  expect_lt(max(abs(colMeans(z) - m)/s), 0.1)
  expect_lt(max(abs(apply(z, 2, sd)/s - 1)), 0.1)
  z = pd_b(pd_run("boomerang(b, time = 1, adapt = am(until = iterations(2000)))", "pd_boom_am", 22000, lr$lines, list(b = lr$coef)))[-(1:2000), ]
  expect_lt(max(abs(colMeans(z) - m)/s), 0.1)
  expect_lt(max(abs(apply(z, 2, sd)/s - 1)), 0.1)
})

# (C541, W1-11 (c)) local BPS: each term a factor with its own clock; a Gaussian chain (an AR(1) prior over 20
# elements, one N(x_k, 1) point each) whose posterior is Gaussian
pd_chain = function(K = 20, seed = 2)
{
  set.seed(seed)
  y = round(rnorm(K), 3)
  # the posterior precision: the points' identity, x[1]'s prior 1, each AR term's (x_k - 0.9 x_{k-1})^2/0.25
  Q = diag(K); Q[1, 1] = Q[1, 1] + 1
  for (k in 2:K) { Q[k, k] = Q[k, k] + 1/0.25; Q[k - 1, k - 1] = Q[k - 1, k - 1] + 0.81/0.25; Q[k, k - 1] = Q[k - 1, k] = -0.9/0.25 }
  S = solve(Q)
  list(lines = c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  x[1] ~ norm(0, 1)",
                 paste0("  for (k in 2:", K, ") x[k] ~ norm(0.9 * x[k - 1], 0.5)"), paste0("  for (k in 1:", K, ") y[k] ~ norm(x[k], 1)"), "}"),
       mean = drop(S %*% y), sd = sqrt(diag(S)), K = K)
}

test_that("local BPS runs and keeps its velocity; its options are checked", {
  ch = pd_chain()
  # (C544: bound is automatic or monotone, refreshment global or local)
  expect_error(pd_run("local_bps(x, bound = other)", "pd_lbps", 5, ch$lines, list(x = rep(0, ch$K))), "automatic or monotone")
  expect_error(pd_run("local_bps(x, refreshment = other)", "pd_lbps", 5, ch$lines, list(x = rep(0, ch$K))), "global or local")
  d = pd_run("local_bps(x, time = 0.5)", "pd_lbps", 50, ch$lines, list(x = rep(0, ch$K)), diagnostics = TRUE)
  expect_true(all(d$events > 0))
})

test_that("local BPS has a Gaussian chain's posterior", {
  skip_on_cran()
  ch = pd_chain()
  r = pd_run("local_bps(x, time = 1)", "pd_lbps_long", 20000, ch$lines, list(x = rep(0, ch$K)), diagnostics = "both")
  z = sapply(1:ch$K, function(k) r$output$Value[(r$output$Parameter == "x") & (r$output$Dimension == k)])[-(1:1000), ]
  expect_lt(max(abs(colMeans(z) - ch$mean)/ch$sd), 0.1)
  expect_lt(max(abs(apply(z, 2, sd)/ch$sd - 1)), 0.1)
  # fewer term gradients per unit time than global BPS's full gradients of all 2K terms (about 2,500 against 6,800)
  global = pd_run("bps(x, time = 1)", "pd_lbps_global", 2000, ch$lines, list(x = rep(0, ch$K)), diagnostics = TRUE)
  expect_lt(mean(r$diagnostics$gradient_evaluations), 0.6*2*ch$K*mean(global$gradient_evaluations))
  # (C544, W1-12) monotone bounds (every factor here log-concave: exact) and local refreshment: the posterior, no
  # violations, and far fewer evaluations
  fast = pd_run("local_bps(x, time = 1, bound = monotone, refreshment = local)", "pd_lbps_fast", 20000, ch$lines, list(x = rep(0, ch$K)),
                diagnostics = "both")
  z = sapply(1:ch$K, function(k) fast$output$Value[(fast$output$Parameter == "x") & (fast$output$Dimension == k)])[-(1:1000), ]
  expect_lt(max(abs(colMeans(z) - ch$mean)/ch$sd), 0.1)
  expect_lt(max(abs(apply(z, 2, sd)/ch$sd - 1)), 0.1)
  expect_equal(sum(fast$diagnostics$bound_violations), 0)
  expect_lt(mean(fast$diagnostics$gradient_evaluations), 0.4*mean(r$diagnostics$gradient_evaluations))
})

# (C545, mcmc-kernels.md F4) local BPS with a diagonal mass (speeds sqrt(diag C), reflections in C's metric); a full
# mass is refused; am() learns it (its diagonal used)
test_that("local BPS with a diagonal mass, given or learnt by am(), has the chain's posterior", {
  ch = pd_chain()
  full = paste0("[", paste0("[", apply(diag(ch$K) + 0.1, 1, paste, collapse = ", "), "]", collapse = ", "), "]")
  expect_error(pd_run(paste0("local_bps(x, mass = ", full, ")"), "pd_lbps_mass", 5, ch$lines, list(x = rep(0, ch$K))), "mass is diagonal")
  skip_on_cran()
  mass = paste0("[", paste0("[", apply(diag(ch$sd^2), 1, paste, collapse = ", "), "]", collapse = ", "), "]")
  for (move in c(paste0("local_bps(x, time = 1, bound = monotone, mass = ", mass, ")"),
                 "local_bps(x, time = 1, bound = monotone, adapt = am(until = iterations(2000)))"))
  {
    r = pd_run(move, "pd_lbps_mass", 20000, ch$lines, list(x = rep(0, ch$K)))
    z = sapply(1:ch$K, function(k) r$Value[(r$Parameter == "x") & (r$Dimension == k)])[-(1:2000), ]
    expect_lt(max(abs(colMeans(z) - ch$mean)/ch$sd), 0.1, label = move)
    expect_lt(max(abs(apply(z, 2, sd)/ch$sd - 1)), 0.1, label = move)
  }
})

# (C545, mcmc-kernels.md F5) zig_zag, bps and boomerang with a transform: the process runs on the transformed scale,
# where the target includes the Jacobian; the support's faces are then not used
test_that("PDMP moves with transform = auto have a gamma posterior", {
  skip_on_cran()
  lines = c("data { y = [2, 4, 3] }", "model {", "  lambda ~ gamma(3, 2)", "  for (i in 1:3) y[i] ~ pois(lambda)", "}")
  for (move in c("zig_zag(lambda, time = 0.5, transform = auto)", "bps(lambda, time = 0.5, transform = auto)",
                 "boomerang(lambda, time = 1, mean = [0.85], mass = [[0.09]], transform = auto)"))
  {
    z = pd_run(move, "pd_transform", 30000, lines, list(lambda = 1))
    z = z$Value[z$Parameter == "lambda"][-(1:1000)]
    expect_lt(abs(mean(z) - 12/5)/sqrt(12/25), 0.05, label = move)
    expect_lt(abs(sd(z)/sqrt(12/25) - 1), 0.05, label = move)
  }
})

# (C545, mcmc-kernels.md F6) the Boomerang with a bounded support: its first hit of a face along the ellipse in
# closed form, the velocity reflected there
test_that("the Boomerang with a bounded support has the posterior", {
  skip_on_cran()
  lines = pd_one("exp(1)", "  for (i in 1:3) y[i] ~ norm(theta, 1)")
  q = pd_quadrature(function(t) dexp(t, 1, log = TRUE) + sum(dnorm(c(-0.5, 0.2, 0.1), t, 1, log = TRUE)), 0, 8)
  z = pd_run("boomerang(theta, time = 1, mean = [0.3], mass = [[0.1]])", "pd_boom_box", 30000, lines, list(theta = 0.5))
  z = z$Value[z$Parameter == "theta"][-(1:1000)]
  expect_true(all(z >= 0))
  expect_lt(abs(mean(z) - q["mean"])/q["sd"], 0.05)
  expect_lt(abs(sd(z)/q["sd"] - 1), 0.05)
})

# (C546, pdmp.md W1-13) S1: subsampled zig-zag with a transform; S2: local BPS with an elementwise transform (each
# factor's gradient chain-ruled, the log-Jacobian one factor per element); S4: local BPS with a bounded support
# (each element's face clock)
test_that("subsampling with a transform, and local BPS with a transform or a bounded support, have the posterior", {
  skip_on_cran()
  # a Poisson rate, 40 counts, gamma(2, 1) prior: the posterior gamma(2 + sum y, 1 + 40)
  set.seed(4); y = rpois(40, 3)
  lines = c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  lambda ~ gamma(2, 1)", "  for (i in 1:40) y[i] ~ pois(lambda)", "}")
  a = 2 + sum(y); b = 41
  z = pd_run("zig_zag(lambda, time = 0.5, subsample = 5, transform = auto)", "pd_ss_transform", 30000, lines, list(lambda = 3))
  z = z$Value[z$Parameter == "lambda"][-(1:1000)]
  expect_lt(abs(mean(z) - a/b)/sqrt(a/b^2), 0.1)
  expect_lt(abs(sd(z)/sqrt(a/b^2) - 1), 0.1)
  # 10 positive elements, each gamma(3, 2) with one Poisson count: the posterior gamma(3 + w_k, 3) for each, with
  # local BPS on the log scale (S2) and with each element reflected at 0 (S4)
  set.seed(5); w = rpois(10, 2)
  lines = c(paste0("data { w = [", paste(w, collapse = ", "), "] }"), "model {", "  for (k in 1:10) u[k] ~ gamma(3, 2)",
            "  for (k in 1:10) w[k] ~ pois(u[k])", "}")
  m = (3 + w)/3; s = sqrt(3 + w)/3
  for (move in c("local_bps(u, time = 1, transform = auto)", "local_bps(u, time = 1)"))
  {
    r = pd_run(move, "pd_lbps_positive", 20000, lines, list(u = rep(1, 10)))
    x = sapply(1:10, function(k) r$Value[(r$Parameter == "u") & (r$Dimension == k)])[-(1:1000), ]
    expect_true(all(x > 0))
    expect_lt(max(abs(colMeans(x) - m)/s), 0.1, label = move)
    expect_lt(max(abs(apply(x, 2, sd)/s - 1)), 0.1, label = move)
  }
})

# (C3560) subsample on several variables moved together: one minibatch for all of them (it stopped, asking for
# the joined variable's gradient)
pd_joint = function(n)
{
  lr = pd_logistic(n)
  lr$lines = gsub("b[2]", "b2", gsub("b[1]", "b1", sub("  for (k in 1:2) b[k] ~ norm(0, 5)", "  b1 ~ norm(0, 5)\n  b2 ~ norm(0, 5)", lr$lines, fixed = TRUE), fixed = TRUE), fixed = TRUE)
  lr
}
pd_joint_values = function(o) sapply(c("b1", "b2"), function(k) o$Value[o$ParameterName == k])
test_that("subsample on several variables together: m >= n is the exact gradient's chain; the centre and its gradient by variable", {
  lr = pd_joint(100); start = list(b1 = lr$coef[1], b2 = lr$coef[2])
  for (process in c("zig_zag", "bps"))
    expect_equal(pd_joint_values(pd_run(paste0(process, "([b1, b2], time = 0.5, subsample = 100)"), "pd_joint_all", 60, lr$lines, start)),
                 pd_joint_values(pd_run(paste0(process, "([b1, b2], time = 0.5)"), "pd_joint_exact", 60, lr$lines, start)), tolerance = 1e-10)
  # (the bound stops, deliberately, once it has checked what the centre holds)
  check = c("cpp {", "double joint_check(const Parameters &p, const arma::colvec &v, double t_max, const Data &d, const Parameters &centre) {",
            "  if (centre.is_empty()) return 2000.0;",
            "  arma::colvec x = arma::vectorise(d[\"x\"]), y = arma::vectorise(d[\"y\"]); double b1 = centre[\"b1\"](0), b2 = centre[\"b2\"](0);",
            "  arma::colvec r = y - 1.0/(1.0 + arma::exp(-(b1 + b2*x)));",
            "  double e = std::fabs(arma::accu(r) - b1/25.0 - centre[\"ilike_gradient:b1\"](0)) + std::fabs(arma::accu(r % x) - b2/25.0 - centre[\"ilike_gradient:b2\"](0));",
            "  Rcpp::stop(e < 1e-8 ? \"both gradients\" : \"wrong\"); }", "}")
  expect_error(pd_run("bps([b1, b2], subsample = 1, bound = user(cpp::joint_check), adapt = control_variate(centre = start))", "pd_joint_centre", 10,
                      c(lr$lines, check), start), "both gradients")
})

test_that("subsampled zig-zag and BPS on several variables together have the posterior", {
  skip_on_cran()
  lr = pd_joint(200); start = list(b1 = lr$coef[1], b2 = lr$coef[2])
  reference = pd_joint_values(pd_run("nuts([b1, b2], step = 0.3)", "pd_joint_ref", 20000, lr$lines, start))
  m = colMeans(reference); s = apply(reference, 2, sd)
  for (move in c("zig_zag([b1, b2], time = 0.5, subsample = 5", "bps([b1, b2], time = 0.5, subsample = 5"))
    for (adapt in c(", safety = 2)", ", safety = 2, adapt = control_variate(until = iterations(500)))"))
    {
      z = suppressWarnings(pd_joint_values(pd_run(paste0(move, adapt), "pd_joint_long", 15000, lr$lines, start)))[-(1:500), ]
      expect_lt(max(abs(colMeans(z) - m)/s), 0.1, label = paste0(move, adapt))
      expect_lt(max(abs(apply(z, 2, sd)/s - 1)), 0.1, label = paste0(move, adapt))
    }
})

# With a transform the path is straight on the transformed scale; its averages
# were of that scale (for theta ~ gamma(3, 2) the mean of log theta, 0.23).
test_that("skeleton_average is on the model's scale when the move has a transform", {
  skip_on_cran()
  run = function(prior, name)
  {
    f = tempfile(fileext = ".ilike")
    folder = tempfile()
    dir.create(folder)
    on.exit(unlink(c(f, folder), recursive = TRUE))
    writeLines(c("model {", prior, "}", "algorithm a {", "  move m = zig_zag(theta, time = 1, skeleton = true, transform = auto)",
                 "  termination = iterations(20000)", "}"), f)
    suppressMessages(ilike::MCMC(f, results_name = name, results_path = folder, seed = 1, number_of_chains = 1, initial_values = list(list(theta = 1))))
    ilike::load_mcmc_skeleton(file.path(folder, name))
  }
  k = run("  theta ~ gamma(3, 2)", "g")
  expect_equal(unique(k$lower1), 0)
  a = ilike::skeleton_average(k)
  expect_equal(a$Mean, 1.5, tolerance = 0.04)
  expect_equal(a$SD, sqrt(3)/2, tolerance = 0.06)
  expect_equal(ilike::skeleton_average(subset(k, Iteration > 1000), f = function(x) c(x, log(x)))$Average, c(1.5, digamma(3) - log(2)), tolerance = 0.05)
  b = ilike::skeleton_average(run("  theta ~ unif(0.5, 3)", "u"))
  expect_equal(c(b$Mean, b$SD), c(1.75, 2.5/sqrt(12)), tolerance = 0.04)
})

# an SMC run that never resamples: each particle's path counts with the weight
# the particle had while it moved. Exact: at power 1 the target is N(1, 1/2)
test_that("skeleton_average of an SMC run weights the particles' paths", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  folder = tempfile()
  dir.create(folder)
  on.exit(unlink(c(f, folder), recursive = TRUE))
  writeLines(c("data { y = 2 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 1)", "}", "algorithm a {",
               "  move m = zig_zag(theta, time = 0.05, skeleton = true)", "  termination = iterations(1)", "  resampling = ess(0)",
               "  sequence = annealing(power, [0, 0.5, 1])", "}"), f)
  suppressMessages(ilike::SMC(f, results_name = "s", results_path = folder, number_of_particles = 5000, seed = 1, smc_iterations_to_store = 10))
  k = ilike::load_smc_skeleton(file.path(folder, "s"))
  a = ilike::skeleton_average(k)
  # (the moves before target 2 are at power 1/2, whose target is N(2/3, 2/3))
  first = a[a$Target == min(a$Target), ]
  expect_lt(abs(first$Mean - 2/3), 0.06)
  expect_lt(abs(first$SD - sqrt(2/3)), 0.06)
})

# with centre = start the first iteration is made before there is a centre: its
# bound violations are in the diagnostics, and not in the warning's count
test_that("zig_zag with control_variate(centre = start): the warning counts the violations after the first iteration", {
  set.seed(1)
  x = round(rnorm(100), 3); y = rbinom(100, 1, plogis(0.5 + x))
  f = tempfile(fileext = ".ilike"); directory = tempfile("pd_centre")
  on.exit(unlink(c(f, directory), recursive = TRUE), add = TRUE)
  writeLines(c(paste0("data { x = [", paste(x, collapse = ", "), "]; y = [", paste(y, collapse = ", "), "] }"), "model {", "  for (j in 1:2) b[j] ~ norm(0, 2)",
               "  for (i in 1:100) y[i] ~ bern(inv_logit(b[1] + b[2] * x[i]))", "}", "algorithm a {",
               "  move m = zig_zag(b, time = 0.5, subsample = 1, bound = automatic, adapt = control_variate(centre = start))", "  termination = iterations(100)", "}"), f)
  expect_warning(suppressMessages(ilike::MCMC(ilike::compile(f), results_name = basename(directory), results_path = dirname(directory), seed = 2,
                                              initial_values = list(list(b = c(0.5, 1))))), "passed its bound at") -> warned
  violations = ilike::load_mcmc_diagnostics(directory)$bound_violations
  expect_gt(violations[1], 0)
  expect_match(conditionMessage(warned), paste("at", sum(violations[-1]), "proposed event time"), fixed = TRUE)
})
