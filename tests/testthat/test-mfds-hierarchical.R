# MFDS for hierarchical models, in two stages (dev/algorithms/kalman.md MH).

# mu ~ N(0, 2^2), log tau ~ N(0, 1), theta_k ~ N(mu, tau^2), y_k ~ N(g(theta_k), 1): the posterior
# means and sds of mu and log tau, and the mean of theta_1, by quadrature
mh_exact = function(y, g)
{
  m = seq(-5, 7, length.out = 81)
  l = seq(-5, 3.5, length.out = 86)
  u = seq(-16, 18, length.out = 4001)
  du = u[2] - u[1]
  L = sapply(y, function(v) dnorm(v, g(u), 1))
  lp = outer(dnorm(m, 0, 2, log = TRUE), dnorm(l, 0, 1, log = TRUE), "+")
  first = lp
  for (j in seq_along(l)) for (i in seq_along(m))
  {
    p = dnorm(u, m[i], max(exp(l[j]), 0.02))*du
    each = colSums(p*L)
    lp[i, j] = lp[i, j] + sum(log(each))
    first[i, j] = sum(p*L[, 1]*u)/each[1]
  }
  w = exp(lp - max(lp))
  w = w/sum(w)
  mm = matrix(m, length(m), length(l))
  ll = matrix(l, length(m), length(l), byrow = TRUE)
  c(mu = sum(w*mm), ltau = sum(w*ll), sd_mu = sqrt(sum(w*mm^2) - sum(w*mm)^2), sd_ltau = sqrt(sum(w*ll^2) - sum(w*ll)^2), theta = sum(w*first))
}

mh_y = c(2.1, 0.3, 1.9, 3.8, -0.4, 1.2, 2.7, 0.9)

mh_file = function(mean, y = mh_y, data = NULL, extra = NULL, moves = NULL, section = NULL)
{
  f = tempfile(fileext = ".ilike")
  K = length(y)
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  mu ~ norm(0, 2)", "  tau ~ lnorm(0, 1)",
               paste0("  for (k in 1:", K, ") theta[k] ~ norm(mu, tau)"), if (is.null(data)) paste0("  for (k in 1:", K, ") y[k] ~ norm(", mean, ", 1)") else data, extra, "}",
               "algorithm mfds {",
               if (is.null(moves)) c("  move a = metropolis(norm_rw(mu, 1), transform = none)", "  move b = metropolis(norm_rw(tau, 0.8), transform = auto)") else moves,
               "  termination = iterations(4000)", section, "}"), f)
  f
}

mh_run = function(file, name, ...)
{
  on.exit(unlink(file))
  suppressMessages(ilike::MFDS(ilike::compile(file), results_name = name, seed = 1, ...))
}

mh_summary = function(name)
{
  o = ilike::load_mcmc_output(name)
  o = o[o$Iteration > 300, ]
  value = function(p, k = 1) o$Value[o$ParameterName == p & o$Dimension == k]
  c(mu = mean(value("mu")), ltau = mean(log(value("tau"))), sd_mu = sd(value("mu")), sd_ltau = sd(log(value("tau"))), theta = mean(value("theta")))
}

mh_close = function(found, exact, bound)
{
  expect_lt(abs(found[["mu"]] - exact[["mu"]])/exact[["sd_mu"]], bound)
  expect_lt(abs(found[["ltau"]] - exact[["ltau"]])/exact[["sd_ltau"]], bound)
  expect_equal(found[["sd_mu"]], exact[["sd_mu"]], tolerance = 0.12)
  expect_equal(found[["sd_ltau"]], exact[["sd_ltau"]], tolerance = 0.12)
  expect_lt(abs(found[["theta"]] - exact[["theta"]]), 0.2)
}

test_that("MFDS samples hierarchical models: linear, curved, and with several modes in a group", {
  skip_on_cran()
  name = basename(tempfile("mfds_hier_"))
  on.exit(unlink(name, recursive = TRUE))
  maps = list(list("theta[k]", function(t) t), list("theta[k] + 0.1 * theta[k]^3", function(t) t + 0.1*t^3),
              list("theta[k] + sin(2 * theta[k])", function(t) t + sin(2*t)))
  for (m in maps)
  {
    fit = mh_run(mh_file(m[[1]]), name, number_of_ensemble_members = 10, draws = 2000)
    mh_close(mh_summary(name), mh_exact(mh_y, m[[2]]), 0.2)
    expect_equal(length(attr(fit, "effective_points")), 8)
    # one evaluation serves every group: the points, the members at each iteration, and a few to find the groups
    stored = readRDS(file.path(name, "groups.rds"))
    expect_lte(attr(fit, "evaluations"), 2000 + 10*stored$iterations + 8)
    unlink(name, recursive = TRUE)
  }
})

test_that("MFDS finds groups however the data are laid out, and more groups than members", {
  skip_on_cran()
  name = basename(tempfile("mfds_hier_groups_"))
  on.exit(unlink(name, recursive = TRUE))
  # 30 groups, two observations each, in the order 1, ..., 30, 1, ..., 30: the same as one of their mean with variance 1/2, so
  # the exact answer is that of y sqrt(2) with mean sqrt(2) theta
  set.seed(4)
  K = 30
  y = round(rnorm(2*K, rep(rnorm(K, 1, 1), 2), 1), 2)
  data = c("  for (i in 1:60) y[i] ~ norm(theta[g[i]], 1)")
  f = tempfile(fileext = ".ilike")
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "]; g = [", paste(rep(1:K, 2), collapse = ", "), "] }"), "model {", "  mu ~ norm(0, 2)", "  tau ~ lnorm(0, 1)",
               "  for (k in 1:30) theta[k] ~ norm(mu, tau)", data, "}", "algorithm mfds {", "  move a = metropolis(norm_rw(mu, 0.5))",
               "  move b = metropolis(norm_rw(tau, 0.5), transform = auto)", "  termination = iterations(3000)", "}"), f)
  fit = mh_run(f, name, number_of_ensemble_members = 10, draws = 1000)
  expect_equal(length(attr(fit, "effective_points")), 30)
  both = (y[1:K] + y[K + 1:K])/sqrt(2)
  mh_close(mh_summary(name), mh_exact(both, function(t) sqrt(2)*t), 0.25)
})

test_that("MFDS on groups with several parameters, given by a function, agrees with long MCMC runs", {
  skip_on_cran()
  name = basename(tempfile("mfds_hier_rows_"))
  on.exit(unlink(c(name, f), recursive = TRUE))
  # theta[k, ] = (level, log rate), y[k, ] = level (1 - exp(-rate t)) at t = 1, 2, 4
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [[1.1, 1.7, 2.1], [0.6, 1.0, 1.4], [1.9, 2.4, 2.6], [0.9, 1.6, 2.4], [1.4, 2.1, 2.2]] }", "model {",
               "  for (j in 1:2) m[j] ~ norm(0, 1)", "  s ~ lnorm(-1, 0.5)", "  for (k in 1:5) for (j in 1:2) theta[k, j] ~ norm(m[j], s)",
               "  factor curves = nonlinear_gaussian(data = y, function = cpp::h, covariance = cpp::noise)", "}", "cpp {",
               "Data h(const Parameters &parameters)", "{", "  const arma::mat &x = parameters[\"theta\"]; arma::mat out(5, 3); double t[3] = {1.0, 2.0, 4.0};",
               "  for (int k = 0; k < 5; ++k) for (int j = 0; j < 3; ++j) out(k, j) = x(k, 0)*(1.0 - std::exp(-std::exp(x(k, 1))*t[j]));",
               "  return Data(\"y\", out);", "}", "arma::mat noise() { return 0.04*arma::eye(15, 15); }", "}",
               "algorithm mfds {", "  move a = metropolis(mvnorm_rw(m, [[0.1, 0], [0, 0.1]]))", "  move b = metropolis(norm_rw(s, 0.4), transform = auto)", "  termination = iterations(4000)", "}"), f)
  r = ilike::compile(f)
  fit = suppressMessages(ilike::MFDS(r, algorithm = "mfds", results_name = name, number_of_ensemble_members = 20, draws = 4000, seed = 1))
  expect_equal(length(attr(fit, "effective_points")), 5)
  o = ilike::load_mcmc_output(name)
  # two chains of 150,000 iterations of MCMC on every parameter (they agree to 0.03 sd): mean and sd of m, s, theta
  reference = cbind(c(2.220, -0.314, 0.444, 2.265, 1.789, 2.631, 2.532, 2.348, -0.361, -0.765, 0.167, -0.613, -0.068),
                    c(0.250, 0.254, 0.125, 0.251, 0.343, 0.175, 0.304, 0.200, 0.273, 0.377, 0.237, 0.248, 0.249))
  o = o[o$Iteration > 300 & o$ParameterName %in% c("m", "s", "theta"), ]
  found = aggregate(Value ~ ParameterName + Dimension, o, function(v) c(mean(v), sd(v)))
  found = found[order(found$ParameterName, found$Dimension), ]$Value
  expect_lt(max(abs(found[, 1] - reference[, 1])/reference[, 2]), 0.2)
  expect_lt(max(abs(log(found[, 2]/reference[, 2]))), 0.2)
})

test_that("MFDS on hierarchical models: the working prior, and what is refused", {
  skip_on_cran()
  name = basename(tempfile("mfds_hier_refused_"))
  on.exit(unlink(name, recursive = TRUE))
  run = function(file, ...) { unlink(name, recursive = TRUE); mh_run(file, name, number_of_ensemble_members = 10, ...) }
  run(mh_file("theta[k]"), draws = 2000, working_prior = list(theta = c(0, 6)))
  mh_close(mh_summary(name), mh_exact(mh_y, function(t) t), 0.2)
  # an improper prior: a flat one for mu is close to N(0, 2^2) only in form, so against its own exact answer
  flat = function() { f = mh_file("theta[k]"); writeLines(sub("mu ~ norm(0, 2)", "mu ~ flat()", readLines(f), fixed = TRUE), f); f }
  start = rep(list(list(mu = 1, tau = 1, theta = rep(0, 8))), 2)
  expect_error(run(flat()), "initial_values has to give a value of every parameter")
  expect_error(run(flat(), initial_values = start), "working prior of theta has to be given")
  run(flat(), initial_values = start, working_prior = list(theta = c(0, 6)), draws = 2000)
  # given tau, mu | y ~ N(mean(y), (tau^2 + 1)/8): the mean of mu is that of y
  expect_lt(abs(mh_summary(name)[["mu"]] - mean(mh_y)), 0.15)
  expect_error(run(mh_file("theta[k]", moves = "")), "give the algorithm section a move for them")
  expect_error(run(mh_file("mu + tau * theta[k]")), "every parameter is read by the data's mean")
  expect_error(run(mh_file("theta[k]", data = "  for (k in 1:8) y[k] ~ norm(theta[k], exp(0.1 * theta[k]))")), "depends on theta, which the data's mean reads too")
  expect_error(run(mh_file("theta[k]"), noise = "estimated"), "not available for a hierarchical model")
  expect_error(run(mh_file("theta[k]"), correct = TRUE), "not needed for a hierarchical model")
  expect_error(run(mh_file("theta[k]"), working_prior = list(phi = c(0, 1))), "not a parameter that the data's mean reads")
  expect_error(run(mh_file("theta[k]"), working_prior = list(theta = c(0, 0))), "sd above 0")
})

# an unknown noise: log s ~ N(0, 1), y_kj ~ N(g(theta_k), s^2), j = 1, ..., 4. The posterior means and sds of mu, log tau, log s
mh_exact_noise = function(y, g)
{
  m = seq(-4, 6, length.out = 45)
  l = seq(-4, 2.5, length.out = 45)
  v = seq(-2.2, 1.2, length.out = 61)
  u = seq(-12, 14, length.out = 2601)
  grid = expand.grid(m = m, l = l)
  D = t(mapply(function(a, b) { p = dnorm(u, a, max(exp(b), 0.02)); p/sum(p) }, grid$m, grid$l))
  lp = sapply(v, function(s) {
    L = sapply(seq_len(nrow(y)), function(k) rowSums(sapply(y[k, ], function(x) dnorm(x, g(u), exp(s), log = TRUE))))
    top = apply(L, 2, max)
    rowSums(log(D %*% exp(sweep(L, 2, top)))) + sum(top) + dnorm(s, 0, 1, log = TRUE)
  }) + dnorm(grid$m, 0, 2, log = TRUE) + dnorm(grid$l, 0, 1, log = TRUE)
  w = exp(lp - max(lp))
  w = w/sum(w)
  moments = function(x) { a = sum(w*x); c(a, sqrt(sum(w*x^2) - a^2)) }
  rbind(mu = moments(matrix(grid$m, nrow(w), ncol(w))), ltau = moments(matrix(grid$l, nrow(w), ncol(w))), ls = moments(matrix(v, nrow(w), ncol(w), byrow = TRUE)))
}

test_that("MFDS on hierarchical models with an unknown noise", {
  skip_on_cran()
  name = basename(tempfile("mfds_hier_noise_"))
  on.exit(unlink(name, recursive = TRUE))
  y = rbind(c(2.3, 1.6, 2.5, 1.9), c(0.1, 0.9, 0.4, -0.3), c(1.2, 2.0, 1.4, 1.1), c(3.9, 3.1, 3.6, 3.4), c(-0.9, 0.2, -0.5, 0.1), c(1.0, 0.5, 1.6, 1.3))
  text = paste(apply(y, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", ")
  # as statements, and as a data model with a covariance given by a function
  as_statements = "  for (k in 1:6) for (j in 1:4) y[k, j] ~ norm(MEAN, s)"
  as_function = "  factor obs = nonlinear_gaussian(data = y, function = cpp::h, covariance = cpp::noise)"
  code = c("cpp {", "Data h(const Parameters &parameters)", "{", "  const arma::mat &t = parameters[\"theta\"]; arma::mat out(6, 4);",
           "  for (int k = 0; k < 6; ++k) for (int j = 0; j < 4; ++j) out(k, j) = t[k] + 0.1*std::pow(t[k], 3);", "  return Data(\"y\", out);", "}",
           "arma::mat noise(const Parameters &parameters) { return std::pow(parameters[\"s\"][0], 2)*arma::eye(24, 24); }", "}")
  cases = list(list(sub("MEAN", "theta[k]", as_statements), NULL, function(t) t), list(sub("MEAN", "theta[k] + sin(2 * theta[k])", as_statements), NULL, function(t) t + sin(2*t)),
               list(as_function, code, function(t) t + 0.1*t^3))
  for (case in cases)
  {
    f = tempfile(fileext = ".ilike")
    writeLines(c(paste0("data { y = [", text, "] }"), "model {", "  mu ~ norm(0, 2)", "  tau ~ lnorm(0, 1)", "  s ~ lnorm(0, 1)", "  for (k in 1:6) theta[k] ~ norm(mu, tau)", case[[1]], "}", case[[2]],
                 "algorithm mfds {", "  move a = metropolis(norm_rw(mu, 1))", "  move b = metropolis(norm_rw(tau, 0.8), transform = auto)", "  move c = metropolis(norm_rw(s, 0.3), transform = auto)",
                 "  termination = iterations(4000)", "}"), f)
    fit = mh_run(f, name, number_of_ensemble_members = 10, draws = 2000)
    stored = readRDS(file.path(name, "groups.rds"))
    # no evaluation of the mean for a value of the noise
    expect_lte(attr(fit, "evaluations"), 2000 + 10*stored$iterations + 15)
    o = ilike::load_mcmc_output(name)
    o = o[o$Iteration > 300, ]
    found = t(sapply(list(o$Value[o$ParameterName == "mu"], log(o$Value[o$ParameterName == "tau"]), log(o$Value[o$ParameterName == "s"])), function(x) c(mean(x), sd(x))))
    exact = mh_exact_noise(y, case[[3]])
    expect_lt(max(abs(found[, 1] - exact[, 1])/exact[, 2]), 0.2)
    expect_lt(max(abs(log(found[, 2]/exact[, 2]))), 0.15)
    unlink(name, recursive = TRUE)
  }
})


test_that("MFDS on hierarchical models: the gradient of the hyperparameters' density, and moves that use it", {
  skip_on_cran()
  name = basename(tempfile("mfds_hier_gradient_"))
  on.exit(unlink(name, recursive = TRUE))
  y = rbind(c(2.3, 1.6, 2.5), c(0.6, 0.9, 0.4), c(1.2, 2.0, 1.4), c(3.9, 3.1, 3.6))
  text = paste(apply(y, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", ")
  statements = "  for (k in 1:4) for (j in 1:3) y[k, j] ~ norm(theta[k], s)"
  code = c("cpp {", "Data h(const Parameters &parameters)", "{", "  const arma::mat &t = parameters[\"theta\"]; arma::mat out(4, 3);",
           "  for (int k = 0; k < 4; ++k) for (int j = 0; j < 3; ++j) out(k, j) = t[k];", "  return Data(\"y\", out);", "}",
           # (elements of a group correlated, those of different groups not)
           "arma::mat noise(const Parameters &parameters)", "{", "  arma::mat R(12, 12, arma::fill::zeros); const double s = parameters[\"s\"][0];",
           "  for (int a = 0; a < 12; ++a) for (int b = 0; b < 12; ++b) if (a % 4 == b % 4) R(a, b) = s*s*((a == b) ? 1.0 : 0.4);", "  return R;", "}", "}")
  # quadratic priors (from a few nodes) and one that is not (from every point), with a known, a diagonal and a full noise
  cases = list(list("theta[k] ~ norm(mu, tau)", statements, NULL), list("theta[k] ~ lnorm(mu, tau)", statements, NULL),
               list("{ a[k] ~ norm(mu, tau); theta[k] ~ norm(sin(a[k]) + mu, tau) }", sub("norm(theta[k]", "norm(theta[k] + 0.5 * a[k]", statements, fixed = TRUE), NULL), list("theta[k] ~ norm(mu, tau)", sub(", s)", ", 0.5)", statements, fixed = TRUE), NULL),
               list("theta[k] ~ norm(mu, tau)", "  factor obs = nonlinear_gaussian(data = y, function = cpp::h, covariance = cpp::noise)", code))
  for (case in cases)
  {
    unknown = !grepl("0.5)", case[[2]], fixed = TRUE)
    f = tempfile(fileext = ".ilike")
    writeLines(c(paste0("data { y = [", text, "] }"), "model {", "  mu ~ norm(0, 1)", "  tau ~ lnorm(0, 0.5)", if (unknown) "  s ~ lnorm(0, 1)", paste("  for (k in 1:4)", case[[1]]), case[[2]], "}", case[[3]],
                 "algorithm mfds {", paste0("  move a = nuts([mu, tau", if (unknown) ", s", "], step = 0.2, transform = auto)"), "  termination = iterations(20)", "}"), f)
    suppressWarnings(mh_run(f, name, number_of_ensemble_members = 10, draws = 200)) # (20 iterations, few points)
    expect_equal(all(readRDS(file.path(name, "groups.rds"))$quadratic == 1), !grepl("sin", case[[1]]))
    names = c("mu", "tau", if (unknown) "s")
    for (x in list(c(0.8, 1.1, 0.6), c(0.2, 0.7, 0.9)))
    {
      x = x[seq_along(names)]
      h = 1e-4
      points = do.call(rbind, lapply(seq_along(x), function(j) rbind(replace(x, j, x[j] + h), replace(x, j, x[j] - h))))
      values = as.vector(ilike:::do_mfds_groups_log_target(names, points))
      differences = (values[c(TRUE, FALSE)] - values[c(FALSE, TRUE)])/(2*h)
      expect_equal(as.vector(ilike:::do_mfds_groups_gradient_at(stats::setNames(as.list(x), names))), differences, tolerance = 1e-5)
    }
    unlink(name, recursive = TRUE)
  }

  # hyperparameters in a vector, read by some groups only
  writeLines(c(paste0("data { y = [", text, "] }"), "model {", "  for (j in 1:2) beta[j] ~ norm(0, 2)", "  tau ~ lnorm(0, 0.5)", "  for (k in 1:2) theta[k] ~ norm(beta[1], tau)",
               "  for (k in 3:4) theta[k] ~ norm(beta[1] + k * beta[2], tau)", sub(", s)", ", 0.5)", statements, fixed = TRUE), "}", "algorithm mfds {", "  move a = nuts([beta, tau], step = 0.2, transform = auto)",
               "  termination = iterations(20)", "}"), f)
  suppressWarnings(mh_run(f, name, number_of_ensemble_members = 10, draws = 200))
  value = function(x) as.vector(ilike:::do_mfds_groups_log_target(c("beta", "tau"), matrix(x, 1)))
  x = c(1.2, 0.3, 0.8)
  differences = sapply(1:3, function(j) (value(replace(x, j, x[j] + 1e-4)) - value(replace(x, j, x[j] - 1e-4)))/2e-4)
  expect_equal(as.vector(ilike:::do_mfds_groups_gradient_at(list(beta = x[1:2], tau = x[3]))), differences, tolerance = 1e-5)
  unlink(name, recursive = TRUE)

  exact = mh_exact(mh_y, function(t) t + sin(2*t))
  for (move in c("nuts([mu, tau], step = 0.3, adapt = dual_averaging(until = iterations(300)), transform = auto)", "metropolis_hastings(hmc([mu, tau], step = 0.3, steps = 5), transform = auto)",
                 "metropolis_hastings(langevin([mu, tau], cov = diag(2), scale = 0.7), transform = auto)"))
  {
    # (a few divergent transitions are expected: the density is a sum over points)
    withCallingHandlers(mh_run(mh_file("theta[k] + sin(2 * theta[k])", moves = paste("  move a =", move)), name, number_of_ensemble_members = 10, draws = 2000),
                        warning = function(w) if (grepl("were divergent", conditionMessage(w))) invokeRestart("muffleWarning"))
    mh_close(mh_summary(name), exact, 0.2)
    unlink(name, recursive = TRUE)
  }
})

test_that("the split R-hat tells chains that agree from those that do not", {
  set.seed(1)
  chain = rep(1:4, each = 1000)
  x = rnorm(4000)
  expect_lt(ilike:::split_rhat(x, chain), 1.01)
  # (monotone transformations change nothing in the values' part, heavy tails do no harm)
  expect_lt(ilike:::split_rhat(exp(3*x), chain), 1.02)
  expect_gt(ilike:::split_rhat(x + (chain == 2), chain), 1.05)
  expect_gt(ilike:::split_rhat(x*ifelse(chain == 3, 4, 1), chain), 1.05)
  # one chain that drifts; a warm-up in the first half is not counted
  expect_gt(ilike:::split_rhat(x[1:1000] + (1:1000)/200, rep(1, 1000)), 1.05)
  expect_lt(ilike:::split_rhat(x + 20*(rep(1:1000, 4) < 200), chain), 1.01)
  expect_equal(ilike:::split_rhat(as.numeric(chain), chain), Inf)
  expect_true(is.na(ilike:::split_rhat(x[1:80], rep(1:4, each = 20))))
})

test_that("MFDS warns when the hyperparameters' chains disagree", {
  skip_on_cran()
  name = basename(tempfile("mfds_hier_rhat_"))
  on.exit(unlink(name, recursive = TRUE))
  stuck = c("  move a = metropolis(norm_rw(mu, 0.001))", "  move b = metropolis(norm_rw(tau, 0.8), transform = auto)")
  expect_warning(fit <- mh_run(mh_file("theta[k]", moves = stuck), name, number_of_ensemble_members = 10, draws = 500), "chains disagree .R-hat is .* for mu;.*or use nuts")
  expect_named(attr(fit, "rhat"), c("mu", "tau"))
  unlink(name, recursive = TRUE)
  expect_no_warning(fit <- mh_run(mh_file("theta[k]"), name, number_of_ensemble_members = 10, draws = 500))
  expect_lt(max(attr(fit, "rhat")), 1.05)
})

test_that("MFDS with an unknown noise uses the data that no group's parameters affect", {
  skip_on_cran()
  name = basename(tempfile("mfds_hier_other_"))
  on.exit(unlink(name, recursive = TRUE))
  # (the second model has four more data, with mean 0)
  z = c(0.4, -1.1, 0.2, 0.9)
  s = c(0.4, 0.8, 1.5)
  values = lapply(c(FALSE, TRUE), function(more) {
    f = tempfile(fileext = ".ilike")
    writeLines(c(paste0("data { y = [", paste(mh_y, collapse = ", "), "]", if (more) paste0("; z = [", paste(z, collapse = ", "), "]"), " }"), "model {", "  mu ~ norm(0, 2)", "  tau ~ lnorm(0, 1)", "  s ~ lnorm(0, 1)",
                 "  for (k in 1:8) theta[k] ~ norm(mu, tau)", "  for (k in 1:8) y[k] ~ norm(theta[k], s)", if (more) "  for (i in 1:4) z[i] ~ norm(0, s)", "}",
                 "algorithm mfds {", "  move a = metropolis(norm_rw(mu, 1))", "  move b = metropolis(norm_rw(tau, 0.8), transform = auto)", "  move c = metropolis(norm_rw(s, 0.3), transform = auto)", "  termination = iterations(20)", "}"), f)
    suppressWarnings(mh_run(f, name, number_of_ensemble_members = 10, draws = 300))
    unlink(name, recursive = TRUE)
    target = function(v) as.vector(ilike:::do_mfds_groups_log_target(c("mu", "tau", "s"), cbind(1.2, 0.9, v)))
    # (the gradient too)
    expect_equal(ilike:::do_mfds_groups_gradient_at(list(mu = 1.2, tau = 0.9, s = 0.8))[3], (target(0.8001) - target(0.7999))/0.0002, tolerance = 1e-5)
    target(s)
  })
  expect_equal(diff(values[[2]] - values[[1]]), diff(sapply(s, function(v) sum(dnorm(z, 0, v, log = TRUE)))), tolerance = 1e-6)
})
