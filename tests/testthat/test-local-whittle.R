# (WH stage 2, dev/algorithms/state-space.md Q13) factor obs = local_whittle(data = y, spectrum = …,
# estimate = recursive(…) | short_time(…), frequencies = M, hop = h, weight = w): the measurement of a
# state-space model whose state gives the spectrum at each time (Everitt, Andrieu & Davy), the local
# spectral estimate: recursive(…) carried by the filter from time to time (WH6, the online form: each
# time reads only its new samples), short_time(…) made from the whole signal, which the filter passes whole.

lw_vector = function(x) paste0("[", paste(format(x, digits = 17), collapse = ", "), "]")
lw_matrix = function(m) paste0("[", paste(apply(m, 1, lw_vector), collapse = ", "), "]")

# the paper's recursive estimate, a row every hop samples (after samples hop, 2 hop, …)
lw_recursive = function(y, M, rho, nu, hop)
{
  w = pi*(1:M)/M
  I = matrix(0, length(y) %/% hop, M)
  A = complex(M); B = complex(M); mu = y[1]; Sigma = 0
  for (t in seq_along(y))
  {
    if (t > 1)
    {
      mu = (1 - rho)*y[t] + rho*mu
      yb = y[t] - mu
      Sigma = (1 - rho)*yb^2 + rho*Sigma
      A = (1 - rho)*yb*B + rho*A
      B = nu*exp(-1i*w)*(yb + B)
    }
    if (t %% hop == 0)
      I[t/hop, ] = pmax(0, (Sigma + 2*Re(A))/(2*pi))
  }
  I
}

# the Hann-tapered periodogram of windows of L samples, the first ending at sample L, then every hop
lw_short_time = function(y, M, L, hop)
{
  w = pi*(1:M)/M
  h = 0.5*(1 - cos(2*pi*((0:(L - 1)) + 0.5)/L))
  rows = (length(y) - L) %/% hop + 1
  t(sapply(1:rows, function(r) {
    x = y[(r - 1)*hop + 1:L]
    x = x - mean(x)
    sapply(w, function(o) Mod(sum(h*x*exp(-1i*o*(0:(L - 1)))))^2)/(2*pi*sum(h^2))
  }))
}

lw_file = function(lines)
{
  f = tempfile(fileext = ".ilike")
  writeLines(lines, f)
  f
}

lw_time = function(last) paste0("  time = ssm(index = i, first_index = 0, last_index = ", last,
                                ", time = t, initial_time = 0, time_difference = dt, time_step = 1, predictions_per_update = 1)")

set.seed(3)
lw_y = as.numeric(stats::arima.sim(list(ar = 0.6), n = 40))

# the same filter with the term written by hand in C++, on an estimate computed in R and read by row
lw_reference = function(I, seed)
{
  f = lw_file(c(paste("data { I =", lw_matrix(I), "}"),
                "model {", "  phi ~ norm(0, 0.5)", "  transition phi = linear_gaussian(1, 0.01)", "  factor obs = cpp::obs",
                lw_time(nrow(I) - 1), "}",
                "cpp {",
                "double obs(const Parameters &parameters, const Data &data)",
                "{",
                "  const arma::rowvec I = data[\"I\"].row(0);",
                "  const double phi = parameters[\"phi\"][0];",
                "  double value = 0.0;",
                "  for (arma::uword k = 0; k < I.n_elem; ++k)",
                "  {",
                "    const double w = M_PI*double(k + 1)/double(I.n_elem);",
                "    const double f = 1.0/(2.0*M_PI*(1.0 + phi*phi - 2.0*phi*std::cos(w)));",
                "    value -= std::log(2.0*M_PI*f) + I(k)/f;",
                "  }",
                "  return 0.5*value;",
                "}", "}"))
  on.exit(unlink(f), add = TRUE)
  suppressMessages(ilike::PF(ilike::compile(f), number_of_particles = 100, seed = seed))
}

test_that("local_whittle: the recursive and short-time estimates and the term, against the same filter written by hand", {
  # recursive (the paper's defaults 0.97, 0.97), hop = 2: 20 times
  f = lw_file(c(paste("data { y =", lw_vector(lw_y), "}"),
                "model {", "  phi ~ norm(0, 0.5)", "  transition phi = linear_gaussian(1, 0.01)",
                "  factor obs = local_whittle(data = y, spectrum = ar_spectrum(phi, 1), frequencies = 8, hop = 2)",
                lw_time(19), "}"))
  on.exit(unlink(f), add = TRUE)
  z = suppressMessages(ilike::PF(ilike::compile(f), number_of_particles = 100, seed = 5))
  expect_equal(z, lw_reference(lw_recursive(lw_y, 8, 0.97, 0.97, 2), seed = 5), tolerance = 1e-10)
  # recursive with other factors (rho != nu), hop = 1
  g = lw_file(c(paste("data { y =", lw_vector(lw_y), "}"),
                "model {", "  phi ~ norm(0, 0.5)", "  transition phi = linear_gaussian(1, 0.01)",
                "  factor obs = local_whittle(y, ar_spectrum(phi, 1), estimate = recursive(0.9, 0.8), frequencies = 8)",
                lw_time(39), "}"))
  on.exit(unlink(g), add = TRUE)
  z = suppressMessages(ilike::PF(ilike::compile(g), number_of_particles = 100, seed = 6))
  expect_equal(z, lw_reference(lw_recursive(lw_y, 8, 0.9, 0.8, 1), seed = 6), tolerance = 1e-10)
  # short-time, window 16, hop 4: (40 - 16)/4 + 1 = 7 times
  h = lw_file(c(paste("data { y =", lw_vector(lw_y), "}"),
                "model {", "  phi ~ norm(0, 0.5)", "  transition phi = linear_gaussian(1, 0.01)",
                "  factor obs = local_whittle(data = y, spectrum = ar_spectrum(phi, 1), estimate = short_time(window = 16),",
                "                             frequencies = 8, hop = 4)",
                lw_time(6), "}"))
  on.exit(unlink(h), add = TRUE)
  z = suppressMessages(ilike::PF(ilike::compile(h), number_of_particles = 100, seed = 7))
  expect_equal(z, lw_reference(lw_short_time(lw_y, 8, 16, 4), seed = 7), tolerance = 1e-10)
  # the filter run past the estimate's last time
  k = lw_file(sub("last_index = 6,", "last_index = 7,", readLines(h), fixed = TRUE))
  on.exit(unlink(k), add = TRUE)
  expect_error(suppressMessages(ilike::PF(ilike::compile(k), number_of_particles = 10, seed = 1)), "at most 6")
})

# (WH6) the recursive estimate carried by the filter: started again when the filter starts again (a pf
# factor runs the same filter for each importance point), advanced on a copy by a look-ahead (which then
# leaves the filter's own estimate where it was), and refused past the signal's end
lw_inner = function(obs, cpp = character(0))
  c(paste("data { y =", lw_vector(lw_y), "; I =", lw_matrix(lw_recursive(lw_y, 8, 0.97, 0.97, 2)), "}"), "model {", "  phi ~ norm(0, 0.5)", "  transition phi = linear_gaussian(1, 0.01)", obs, lw_time(19), "}", cpp,
    "algorithm filter { particles = 50 }")
lw_obs_cpp = function(s2) c("cpp {",
               "double obs(const Parameters &parameters, const Data &data)",
               "{",
               "  const arma::rowvec I = data[\"I\"].row(0);",
               paste0("  const double phi = parameters[\"phi\"][0], s2 = ", s2, ";"),
               "  double value = 0.0;",
               "  for (arma::uword k = 0; k < I.n_elem; ++k)",
               "  {",
               "    const double w = M_PI*double(k + 1)/double(I.n_elem);",
               "    const double f = s2/(2.0*M_PI*(1.0 + phi*phi - 2.0*phi*std::cos(w)));",
               "    value -= std::log(2.0*M_PI*f) + I(k)/f;",
               "  }",
               "  return 0.5*value;",
               "}", "}")

test_that("local_whittle: the recursive estimate restarts with the filter and is copied by a look-ahead", {
  d = tempfile("lw_online")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  writeLines(lw_inner("  factor obs = local_whittle(data = y, spectrum = ar_spectrum(phi, s2), frequencies = 8, hop = 2)"),
             file.path(d, "inner_lw.ilike"))
  writeLines(lw_inner("  factor obs = cpp::obs", lw_obs_cpp("parameters[\"s2\"][0]")), file.path(d, "inner_ref.ilike"))
  # the inner filter reads the outer file's data; the inner file declares them too, for its own compiling
  outer = function(inner) c(paste0("import \"", inner, "\" as inner"),
                            paste("data { y =", lw_vector(lw_y), "; I =", lw_matrix(lw_recursive(lw_y, 8, 0.97, 0.97, 2)), "}"),
                            "model {", "  s2 ~ gamma(4, 4)", "  factor filt = pf(inner)", "}")
  writeLines(outer("inner_lw.ilike"), file.path(d, "outer_lw.ilike"))
  writeLines(outer("inner_ref.ilike"), file.path(d, "outer_ref.ilike"))
  run = function(file, name) {
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    suppressMessages(ilike::IS(ilike::compile(file.path(d, file)), number_of_importance_points = 20, seed = 2, results_name = name))
  }
  expect_equal(run("outer_lw.ilike", "lw_online_lw"), run("outer_ref.ilike", "lw_online_ref"), tolerance = 1e-10)
  # a look-ahead (the measurement at the transition's mean) reads the next time's estimate
  look = function(obs, cpp = character(0)) {
    f = lw_file(c(paste("data { y =", lw_vector(lw_y), "; I =", lw_matrix(lw_recursive(lw_y, 8, 0.97, 0.97, 2)), "}"),
                  "model {", "  phi ~ norm(0, 0.5)", "  transition phi = linear_gaussian(1, 0.01)", obs, lw_time(19), "}",
                  cpp, "algorithm apf { particles = 100", "  lookahead = predictive_mean() }"))
    on.exit(unlink(f), add = TRUE)
    suppressMessages(ilike::PF(ilike::compile(f), seed = 3))
  }
  expect_equal(look("  factor obs = local_whittle(data = y, spectrum = ar_spectrum(phi, 1), frequencies = 8, hop = 2)"),
               look("  factor obs = cpp::obs", lw_obs_cpp("1.0")), tolerance = 1e-10)
  # 40 samples, hop 2: times 0 to 19
  k = lw_file(c(paste("data { y =", lw_vector(lw_y), "}"),
                "model {", "  phi ~ norm(0, 0.5)", "  transition phi = linear_gaussian(1, 0.01)",
                "  factor obs = local_whittle(data = y, spectrum = ar_spectrum(phi, 1), frequencies = 8, hop = 2)",
                lw_time(20), "}"))
  on.exit(unlink(k), add = TRUE)
  expect_error(suppressMessages(ilike::PF(ilike::compile(k), number_of_particles = 10, seed = 1)), "at most 19")
})

test_that("local_whittle: a spectrum in C++ and Lorentzian peaks; refusals", {
  cpp = c("cpp {",
          "arma::colvec ar1(const arma::colvec &omega, const Parameters &parameters)",
          "{",
          "  const double phi = parameters[\"phi\"][0];",
          "  return 1.0/(2.0*M_PI*(1.0 + phi*phi - 2.0*phi*arma::cos(omega)));",
          "}", "}")
  f = lw_file(c(paste("data { y =", lw_vector(lw_y), "}"),
                "model {", "  phi ~ norm(0, 0.5)", "  transition phi = linear_gaussian(1, 0.01)",
                "  factor obs = local_whittle(data = y, spectrum = cpp::ar1, frequencies = 8, hop = 2)",
                lw_time(19), "}", cpp))
  on.exit(unlink(f), add = TRUE)
  z = suppressMessages(ilike::PF(ilike::compile(f), number_of_particles = 100, seed = 5))
  expect_equal(z, lw_reference(lw_recursive(lw_y, 8, 0.97, 0.97, 2), seed = 5), tolerance = 1e-10)
  # one Lorentzian peak at mu, of height a, width v, on a floor c: runs, and differs from the AR(1) filter
  g = lw_file(c(paste("data { y =", lw_vector(lw_y), "}"),
                "model {", "  mu ~ unif(0, 3)", "  transition mu = linear_gaussian(1, 0.01)",
                "  factor obs = local_whittle(data = y, spectrum = lorentzian(1, mu, 0.5, 0.1), frequencies = 8, hop = 2)",
                lw_time(19), "}"))
  on.exit(unlink(g), add = TRUE)
  expect_true(is.finite(suppressMessages(ilike::PF(ilike::compile(g), number_of_particles = 50, seed = 1))))
  refused = function(factor, message, time = TRUE)
  {
    r = lw_file(c(paste("data { y =", lw_vector(lw_y), "}"), "model {", "  phi ~ norm(0, 0.5)",
                  "  transition phi = linear_gaussian(1, 0.01)", paste0("  factor obs = ", factor),
                  if (time) lw_time(19), "}"))
    on.exit(unlink(r), add = TRUE)
    expect_error(ilike::compile(r), message)
  }
  refused("local_whittle(data = y)", "spectrum of the state are needed")
  refused("local_whittle(data = z, spectrum = ar_spectrum(phi, 1))", "data = y names the signal")
  refused("local_whittle(data = y, spectrum = ar_spectrum(phi, 1), estimate = welch(4))", "estimate = recursive")
  refused("local_whittle(data = y, spectrum = ar_spectrum(phi, 1), estimate = recursive(1.5, 0.9))", "between 0 and 1")
  refused("local_whittle(data = y, spectrum = gauss(phi))", "spectrum = ar_spectrum")
  refused("local_whittle(data = y, spectrum = ar_spectrum(phi, 1))", "needs time = ssm", time = FALSE)
})

# One long run: a time-varying AR(1), phi_t falling linearly from 0.8 to -0.8 over 4000 samples; the filter
# (a random walk on phi, a time every 20 samples) follows it. The recursive estimate looks back over about
# 1/(1 - 0.97) samples in time and again in its lag window, so the filter trails the falling coefficient a
# little (here by about 0.06 on average).
test_that("local_whittle: the filter tracks the coefficient of a time-varying AR(1)", {
  skip_on_cran()
  set.seed(21)
  n = 4000
  phi = seq(0.8, -0.8, length = n)
  y = numeric(n)
  for (t in 2:n) y[t] = phi[t]*y[t - 1] + rnorm(1)
  f = lw_file(c(paste("data { y =", lw_vector(y), "}"),
                "model {", "  a ~ norm(0, 0.5)", "  transition a = linear_gaussian(1, 0.004)",
                "  factor obs = local_whittle(data = y, spectrum = ar_spectrum(a, 1), frequencies = 32, hop = 20)",
                lw_time(n/20 - 1), "}"))
  on.exit(unlink(c(f, "lw_tvar"), recursive = TRUE), add = TRUE)
  suppressMessages(ilike::PF(ilike::compile(f), results_name = "lw_tvar", number_of_particles = 500, seed = 2,
                             smc_iterations_to_store = n/20))
  o = ilike::load_smc_output("lw_tvar")
  times = sort(unique(o$Target))
  mean_at = function(k) { s = o[o$Target == k, ]; w = exp(s$LogWeight - max(s$LogWeight)); sum(w*s$Value)/sum(w) }
  estimate = sapply(times, mean_at)
  truth = phi[20*seq_along(times)]
  # after the first 20 times (the estimate's memory and the prior), within 0.1 on average
  later = seq_along(times) > 20
  expect_lt(mean(abs(estimate[later] - truth[later])), 0.1)
  slope = unname(stats::coef(stats::lm(estimate[later] ~ truth[later]))[2])
  expect_gt(slope, 0.9)
  expect_lt(slope, 1.1)
})

# time_frequency(): the filtering mean of each particle's spectrum at each time, on a grid of frequencies
test_that("time_frequency: the weighted mean of the particles' spectra at each time; lorentzian in R", {
  f = lw_file(c(paste("data { y =", lw_vector(lw_y), "}"),
                "model {", "  phi ~ norm(0, 0.5)", "  transition phi = linear_gaussian(1, 0.01)",
                "  factor obs = local_whittle(data = y, spectrum = ar_spectrum(phi, 1), frequencies = 8, hop = 2)",
                lw_time(19), "}"))
  on.exit(unlink(c(f, "lw_tf"), recursive = TRUE), add = TRUE)
  suppressMessages(ilike::PF(ilike::compile(f), results_name = "lw_tf", number_of_particles = 30, seed = 5, smc_iterations_to_store = 20))
  w = pi*(1:8)/8
  tf = ilike::time_frequency("lw_tf", function(p) ilike::ar_spectrum(p$phi, 1), frequencies = w)
  expect_equal(nrow(tf), 20*8)
  expect_equal(sort(unique(tf$Index)), 0:19)
  o = ilike::load_smc_output("lw_tf")
  for (t in c(1, 7, 20))
  {
    s = o[o$Target == t, ]
    lw = s$LogWeight; W = exp(lw - max(lw)); W = W/sum(W)
    direct = colSums(W*t(sapply(s$Value, function(a) 1/(2*pi*(1 + a^2 - 2*a*cos(w))))))
    expect_equal(tf$Mean[tf$Target == t], direct, tolerance = 1e-10)
  }
  # the data frame from load_smc_output() works too
  expect_equal(ilike::time_frequency(o, function(p) ilike::ar_spectrum(p$phi, 1), frequencies = w), tf)
  # a results folder that is not in the working directory: results_path says where it is
  elsewhere = tempfile("lw_elsewhere")
  dir.create(elsewhere)
  on.exit(unlink(elsewhere, recursive = TRUE), add = TRUE)
  file.copy("lw_tf", elsewhere, recursive = TRUE)
  file.rename(file.path(elsewhere, "lw_tf"), file.path(elsewhere, "lw_tf_moved"))
  expect_equal(ilike::time_frequency("lw_tf_moved", function(p) ilike::ar_spectrum(p$phi, 1), frequencies = w, results_path = elsewhere), tf)
  expect_error(ilike::time_frequency("lw_tf", 0.5), "function of a particle")
  # a spectrum given directly, not as a function of the particle
  expect_error(ilike::time_frequency("lw_tf", function(p) 1), "returns a function of the frequency")
  # lorentzian(a, mu, v, c) in R
  expect_equal(ilike::lorentzian(c(1, 2), c(0.5, 2), c(0.1, 0.3), 0.2)(c(0.4, 1, 2.5)),
               0.2 + 1/(1 + (c(0.4, 1, 2.5) - 0.5)^2/0.1) + 2/(1 + (c(0.4, 1, 2.5) - 2)^2/0.3), tolerance = 1e-12)
  expect_error(ilike::lorentzian(1, c(1, 2), 1), "same length")
})

# (WH-D) transition a = norm_rw(a, sd, lower = …, upper = …): the random walk truncated to [lower, upper],
# the same filter as the transition written by hand with density(…); the particles stay inside the bounds
test_that("norm_rw(x, sd, lower, upper): a truncated random-walk transition", {
  model = function(transition, cpp = character(0))
    lw_file(c(paste("data { y =", lw_vector(lw_y), "}"),
              "model {", "  a ~ unif(0.1, 1)", transition,
              "  factor obs = local_whittle(data = y, spectrum = ar_spectrum(0.5, a), frequencies = 8, hop = 2)",
              lw_time(19), "}", cpp))
  run = function(file, name) {
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    z = suppressMessages(ilike::PF(ilike::compile(file), number_of_particles = 100, seed = 8, results_name = name,
                                   smc_iterations_to_store = 20))
    list(z = z, a = ilike::load_smc_output(name)$Value)
  }
  built = model("  transition a = norm_rw(a, 0.2, lower = 0, upper = 2)")
  hand = model("  transition a = density(simulate = cpp::step, log = cpp::step_density)",
               c("cpp {",
                 "Parameters step(RandomNumberGenerator &rng, const Parameters &parameters) {",
                 "  return Parameters(\"a\", rtnorm(rng, parameters[\"a\"][0], 0.2, 0.0, 2.0)); }",
                 "double step_density(const Parameters &proposed_parameters, const Parameters &parameters) {",
                 "  return dtnorm(proposed_parameters[\"a\"][0], parameters[\"a\"][0], 0.2, 0.0, 2.0); }", "}"))
  on.exit(unlink(c(built, hand)), add = TRUE)
  b = run(built, "lw_trw_built")
  expect_equal(b$z, run(hand, "lw_trw_hand")$z, tolerance = 1e-12)
  expect_true(all(b$a >= 0 & b$a <= 2))
  # its density: the truncated normal, normalised for the previous state
  expect_error(ilike::compile(model("  transition a = norm_rw(a, lower = 0)")), "the step's standard deviation")
})

# (WH-E) several series: Y n x p (one row per sample), the recursive estimate of the p x p cross-spectral
# matrices, -w sum_k [log det 2 pi f_k + tr(f_k^-1 I_k)]
lw_cross = function(Y, M, rho, nu, hop)
{
  p = ncol(Y); w = pi*(1:M)/M; n = nrow(Y)
  A = array(0+0i, c(p, p, M)); B = matrix(0+0i, p, M); mu = Y[1, ]; S = matrix(0, p, p)
  out = matrix(0, n %/% hop, 2*p*p*M)
  for (s in 1:n)
  {
    if (s > 1)
    {
      mu = (1 - rho)*Y[s, ] + rho*mu
      yb = Y[s, ] - mu
      S = (1 - rho)*(yb %o% yb) + rho*S
      for (k in 1:M)
      {
        A[, , k] = (1 - rho)*(yb %o% B[, k]) + rho*A[, , k]
        B[, k] = nu*exp(-1i*w[k])*(yb + B[, k])
      }
    }
    if (s %% hop == 0)
    {
      P = matrix(0, p, 2*p*M)
      for (k in 1:M)
      {
        I = (S + A[, , k] + Conj(t(A[, , k])))/(2*pi)
        P[, 2*p*(k - 1) + 1:p] = Re(I)
        P[, 2*p*(k - 1) + p + 1:p] = Im(I)
      }
      out[s/hop, ] = as.vector(P)
    }
  }
  out
}

# the Hann-tapered cross-periodogram of windows of L rows, packed as lw_cross's
lw_cross_short_time = function(Y, M, L, hop)
{
  p = ncol(Y); w = pi*(1:M)/M
  h = 0.5*(1 - cos(2*pi*((0:(L - 1)) + 0.5)/L))
  rows = (nrow(Y) - L) %/% hop + 1
  t(sapply(1:rows, function(r) {
    X = Y[(r - 1)*hop + 1:L, , drop = FALSE]
    X = sweep(X, 2, colMeans(X))
    P = matrix(0, p, 2*p*M)
    for (k in 1:M)
    {
      d = colSums(h*exp(-1i*w[k]*(0:(L - 1)))*X)
      I = (d %o% Conj(d))/(2*pi*sum(h^2))
      P[, 2*p*(k - 1) + 1:p] = Re(I)
      P[, 2*p*(k - 1) + p + 1:p] = Im(I)
    }
    as.vector(P)
  }))
}

# a cross-spectrum of two series: AR(1) auto-spectra, a real cross term
lw_cross_spec = c("arma::cx_cube spec(const arma::colvec &omega, const Parameters &parameters)",
                  "{",
                  "  const double phi = parameters[\"phi\"][0];",
                  "  arma::cx_cube f(2, 2, omega.n_elem, arma::fill::zeros);",
                  "  for (arma::uword k = 0; k < omega.n_elem; ++k)",
                  "  {",
                  "    const double a = 1.0/(2.0*M_PI*(1.0 + phi*phi - 2.0*phi*std::cos(omega(k))));",
                  "    f(0, 0, k) = a; f(1, 1, k) = 0.5*a + 0.1; f(0, 1, k) = 0.2*a; f(1, 0, k) = 0.2*a;",
                  "  }",
                  "  return f;",
                  "}")

test_that("local_whittle on several series: the cross-spectral estimate and term, against the filter written by hand; refusals", {
  set.seed(4)
  Y = cbind(lw_y, 0.5*lw_y + rnorm(40))
  Yd = paste("Y =", lw_matrix(Y))
  run = function(lines) {
    f = lw_file(lines)
    on.exit(unlink(f), add = TRUE)
    suppressMessages(ilike::PF(ilike::compile(f), number_of_particles = 100, seed = 9))
  }
  z = run(c(paste("data {", Yd, "}"), "model {", "  phi ~ norm(0, 0.5)", "  transition phi = linear_gaussian(1, 0.01)",
            "  factor obs = local_whittle(data = Y, spectrum = cpp::spec, frequencies = 4, hop = 2)", lw_time(19), "}",
            "cpp {", lw_cross_spec, "}"))
  reference = function(I, last) run(c(paste("data {", Yd, "; I =", lw_matrix(I), "}"),
                    "model {", "  phi ~ norm(0, 0.5)", "  transition phi = linear_gaussian(1, 0.01)", "  factor obs = cpp::obs", lw_time(last), "}",
                    "cpp {", lw_cross_spec,
                    "double obs(const Parameters &parameters, const Data &data)",
                    "{",
                    "  const arma::mat P = arma::reshape(data[\"I\"].row(0), 2, 16);",
                    "  arma::colvec omega(4);",
                    "  for (arma::uword k = 0; k < 4; ++k) omega(k) = M_PI*double(k + 1)/4.0;",
                    "  const arma::cx_cube f = spec(omega, parameters);",
                    "  double value = 0.0;",
                    "  for (arma::uword k = 0; k < 4; ++k)",
                    "  {",
                    "    const arma::cx_mat I(P.cols(4*k, 4*k + 1), P.cols(4*k + 2, 4*k + 3));",
                    "    const arma::cx_mat F = f.slice(k);",
                    "    value -= 2.0*std::log(2.0*M_PI) + std::real(arma::log_det(F)) + std::real(arma::trace(arma::inv(F)*I));",
                    "  }",
                    "  return 0.5*value;",
                    "}", "}"))
  expect_equal(z, reference(lw_cross(Y, 4, 0.97, 0.97, 2), 19), tolerance = 1e-10)
  # sde_spectrum with an observe of two rows runs, and agrees with the same cross-spectrum given in C++
  sde = function(spectrum, cpp = character(0))
    run(c(paste("data {", Yd, "}"), "model {", "  b ~ norm(0, 0.3)", "  transition b = linear_gaussian(1, 0.001)",
          paste0("  factor obs = local_whittle(data = Y, spectrum = ", spectrum, ", frequencies = 4, hop = 2)"), lw_time(19), "}", cpp))
  ou = c("cpp {",
         "arma::cx_cube ou(const arma::colvec &omega, const Parameters &parameters)",
         "{",
         "  arma::mat A = -std::exp(parameters[\"b\"][0])*arma::eye(2, 2), S = arma::eye(2, 2), H = {{1.0, 0.0}, {0.5, 1.0}};",
         "  return ilike::sampled_sde_spectrum_matrix(omega, A, S, H, arma::mat(1, 1, arma::fill::value(0.1)), 0.5);",
         "}", "}")
  expect_equal(sde("sde_spectrum(-exp(b) * [[1, 0], [0, 1]], [[1, 0], [0, 1]], [[1, 0], [0.5, 1]], 0.1, 0.5)"), sde("cpp::ou", ou),
               tolerance = 1e-10)
  # refused: a spectrum of one series
  expect_error(run(c(paste("data {", Yd, "}"), "model {", "  phi ~ norm(0, 0.5)", "  transition phi = linear_gaussian(1, 0.01)",
                     "  factor obs = local_whittle(data = Y, spectrum = ar_spectrum(phi, 1), frequencies = 4, hop = 2)", lw_time(19), "}")),
               "spectra of one series")
  # short_time on several series: the cross-periodogram of the tapered window (16 samples, hop 4: 7 times)
  z = run(c(paste("data {", Yd, "}"), "model {", "  phi ~ norm(0, 0.5)", "  transition phi = linear_gaussian(1, 0.01)",
            "  factor obs = local_whittle(data = Y, spectrum = cpp::spec, estimate = short_time(window = 16), frequencies = 4, hop = 4)",
            lw_time(6), "}", "cpp {", lw_cross_spec, "}"))
  expect_equal(z, reference(lw_cross_short_time(Y, 4, 16, 4), 6), tolerance = 1e-10)
})

# One long run: two series sharing a drifting AR(1) coefficient, with correlated innovations, tracked by the
# multivariate local Whittle filter
test_that("local_whittle on two series: the filter tracks their shared time-varying coefficient", {
  skip_on_cran()
  set.seed(22)
  n = 4000
  phi = seq(0.8, -0.8, length = n)
  e = matrix(rnorm(2*n), n, 2) %*% chol(matrix(c(1, 0.6, 0.6, 1), 2, 2))
  Y = matrix(0, n, 2)
  for (s in 2:n) Y[s, ] = phi[s]*Y[s - 1, ] + e[s, ]
  spec = c("arma::cx_cube spec(const arma::colvec &omega, const Parameters &parameters)",
           "{",
           "  const double a = parameters[\"a\"][0];",
           "  arma::cx_cube f(2, 2, omega.n_elem);",
           "  for (arma::uword k = 0; k < omega.n_elem; ++k)",
           "  {",
           "    const double g = 1.0/(2.0*M_PI*(1.0 + a*a - 2.0*a*std::cos(omega(k))));",
           "    f(0, 0, k) = g; f(1, 1, k) = g; f(0, 1, k) = 0.6*g; f(1, 0, k) = 0.6*g;",
           "  }",
           "  return f;",
           "}")
  f = lw_file(c(paste("data { Y =", lw_matrix(Y), "}"),
                "model {", "  a ~ norm(0, 0.5)", "  transition a = linear_gaussian(1, 0.004)",
                "  factor obs = local_whittle(data = Y, spectrum = cpp::spec, frequencies = 32, hop = 20)",
                lw_time(n/20 - 1), "}", "cpp {", spec, "}"))
  on.exit(unlink(c(f, "lw_tvar2"), recursive = TRUE), add = TRUE)
  suppressMessages(ilike::PF(ilike::compile(f), results_name = "lw_tvar2", number_of_particles = 500, seed = 2,
                             smc_iterations_to_store = n/20))
  o = ilike::load_smc_output("lw_tvar2")
  times = sort(unique(o$Target))
  mean_at = function(k) { s = o[o$Target == k, ]; w = exp(s$LogWeight - max(s$LogWeight)); sum(w*s$Value)/sum(w) }
  estimate = sapply(times, mean_at)
  truth = phi[20*seq_along(times)]
  later = seq_along(times) > 20
  expect_lt(mean(abs(estimate[later] - truth[later])), 0.1)
  slope = unname(stats::coef(stats::lm(estimate[later] ~ truth[later]))[2])
  expect_gt(slope, 0.9)
  expect_lt(slope, 1.1)
})

# (WH-G) time_frequency for several series: the weighted mean of each particle's cross-spectral matrices,
# one row per time, frequency and element (Row, Column), its real part in Mean and its imaginary part in Imaginary
test_that("time_frequency on several series: the weighted mean cross-spectral matrices", {
  set.seed(4)
  Y = cbind(lw_y, 0.5*lw_y + rnorm(40))
  f = lw_file(c(paste("data { Y =", lw_matrix(Y), "}"),
                "model {", "  b ~ norm(0, 0.3)", "  transition b = linear_gaussian(1, 0.01)",
                "  factor obs = local_whittle(data = Y, spectrum = sde_spectrum([[-exp(b), 1], [-1, -exp(b)]], [[1, 0], [0, 1]], [[1, 0], [0.5, 1]], 0.1, 0.5), frequencies = 4, hop = 2)",
                lw_time(19), "}"))
  on.exit(unlink(c(f, "lw_tf2"), recursive = TRUE), add = TRUE)
  suppressMessages(ilike::PF(ilike::compile(f), results_name = "lw_tf2", number_of_particles = 30, seed = 5, smc_iterations_to_store = 20))
  w = pi*(1:4)/4
  H = matrix(c(1, 0.5, 0, 1), 2, 2)
  spectrum = function(b) ilike::sde_spectrum(matrix(c(-exp(b), -1, 1, -exp(b)), 2, 2), diag(2), H, 0.1, 0.5)
  tf = ilike::time_frequency("lw_tf2", function(p) spectrum(p$b), frequencies = w)
  expect_equal(nrow(tf), 20*4*4)
  expect_equal(names(tf), c("Target", "Index", "Frequency", "Row", "Column", "Mean", "Imaginary"))
  o = ilike::load_smc_output("lw_tf2")
  for (t in c(1, 12))
  {
    s = o[o$Target == t, ]
    W = exp(s$LogWeight - max(s$LogWeight)); W = W/sum(W)
    direct = Reduce(`+`, lapply(seq_along(W), function(j) W[j]*spectrum(s$Value[j])(w)))
    for (r in 1:2) for (c in 1:2)
    {
      at = tf[(tf$Target == t) & (tf$Row == r) & (tf$Column == c), ]
      expect_equal(at$Mean, Re(direct[r, c, ]), tolerance = 1e-10)
      expect_equal(at$Imaginary, Im(direct[r, c, ]), tolerance = 1e-10)
    }
  }
  # the cross-spectrum is not real here (the drift rotates), and the auto-spectra are
  expect_gt(max(abs(tf$Imaginary[tf$Row != tf$Column])), 1e-4)
  expect_equal(max(abs(tf$Imaginary[tf$Row == tf$Column])), 0, tolerance = 1e-12)
})
