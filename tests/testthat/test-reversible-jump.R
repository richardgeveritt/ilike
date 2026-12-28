# (C313, dev/plan.md 3.22 U6) reversible jump: move bd = birth_death(k, [mu],
# points = N), on a model indicator k ~ categorical(…) whose variables' loops
# run to k (padded to k's largest value); points = N is RmJ-MCMC (Andrieu,
# Yildirim, Doucet & Chopin, arXiv 2101.01253, Algorithm 3)

rj_model = function(move, prior = NULL, mu_statement = "  for (j in 1:k) mu[j] ~ norm(0, 1)", iterations = 20000)
{
  n = 4; set.seed(3); Y = round(cbind(rnorm(n, 0.8), rnorm(n, 0.6), rnorm(n, 0.2)), 3)
  logm = function(y) { n = length(y); -n/2*log(2*pi) - 0.5*log(1 + n) - 0.5*(sum(y^2) - sum(y)^2/(1 + n)) }
  lp = cumsum(apply(Y, 2, logm))
  # the prior on k chosen so that the posterior is (0.5, 0.3, 0.2)
  if (is.null(prior)) { prior = c(0.5, 0.3, 0.2)*exp(-(lp - max(lp))); prior = prior/sum(prior) }
  posterior = prior*exp(lp - max(lp)); posterior = posterior/sum(posterior)
  mat = function(M) paste0("[", paste(apply(M, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
  list(lines = c(paste0("data { y = ", mat(Y), " }"), "model {",
                 paste0("  k ~ categorical([", paste(signif(prior, 12), collapse = ", "), "])"), mu_statement,
                 paste0("  for (j in 1:k) for (i in 1:", n, ") y[i, j] ~ norm(mu[j], 1)"), "}",
                 "algorithm mcmc {", "  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7))", paste0("  move bd = ", move),
                 paste0("  termination = iterations(", iterations, ")"), "}"),
       posterior = posterior)
}

test_that("birth_death: the refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(rj_model("birth_death(k, [mu], points = 0)")$lines, f)
  expect_error(ilike::compile(f), "a whole number of at least 1", fixed = TRUE)
  writeLines(rj_model("birth_death(mu, [k])")$lines, f)
  expect_error(ilike::compile(f), "is a model indicator", fixed = TRUE)
  writeLines(rj_model("birth_death(k, [mu])", mu_statement = "  for (j in 1:k) mu[j] ~ norm(j, 1)")$lines, f)
  expect_error(ilike::compile(f), "reads the entry's position", fixed = TRUE)
})

# (C314) the padded entries after k's value are missing in the loaded results
test_that("birth_death: the entries after the indicator's value are NA in load_mcmc_output", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "rj_output"), recursive = TRUE), add = TRUE)
  writeLines(rj_model("birth_death(k, [mu], points = 2)", iterations = 300)$lines, f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "rj_output", seed = 1, initial_values = list(list(k = 1, mu = c(0, 0, 0))))
  o = ilike::load_mcmc_output("rj_output")
  mu = o[o$ParameterName == "mu", ]; k = o[o$ParameterName == "k", ]
  kk = k$Value[match(paste(mu$Chain, mu$Iteration), paste(k$Chain, k$Iteration))]
  expect_true(any(kk < 3))
  expect_true(all(is.na(mu$Value[mu$Dimension > kk])))
  expect_true(all(!is.na(mu$Value[mu$Dimension <= kk])))
  w = ilike::load_mcmc_output("rj_output", wide = TRUE)
  expect_true(all(is.na(w$mu_3[w$k_1 < 3])) && all(!is.na(w$mu_1)))
})

test_that("birth_death: the posterior model probabilities, with and without averaging (RmJ)", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "rj_output"), recursive = TRUE), add = TRUE)
  for (N in c(1, 5)) {
    model = rj_model(paste0("birth_death(k, [mu], points = ", N, ")"), iterations = 40000)
    writeLines(model$lines, f)
    unlink("rj_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "rj_output", seed = 1, initial_values = list(list(k = 1, mu = c(0, 0, 0))))
    o = ilike::load_mcmc_output("rj_output")
    k = o$Value[(o$ParameterName == "k") & (o$Iteration > 2000)]
    expect_lt(max(abs(tabulate(k, 3)/length(k) - model$posterior)), 0.02)
  }
})

# (C315) rj(k, [mu], auxiliary, log_auxiliary, map): reversible jump with the
# user's dimension-matching map, here birth and death of the last entry
rj_cpp = function(shift = "")
  c("cpp {",
    "Parameters draw_u(RandomNumberGenerator &rng, const Parameters &p, const Data &d) { Parameters u; if (p[\"k_proposed\"][0] > p[\"k\"][0]) u[\"u\"] = arma::mat(1, 1, arma::fill::value(rnorm(rng, 0.0, 1.0))); return u; }",
    "double log_u(const Parameters &p, const Data &d) { if (p[\"k_proposed\"][0] > p[\"k\"][0]) return dnorm(p[\"u\"][0], 0.0, 1.0); return 0.0; }",
    "Parameters jump(const Parameters &p, const Data &d) { Parameters out; arma::mat mu = p[\"mu\"]; int k = (int)p[\"k\"][0];",
    paste0("  if (p[\"k_proposed\"][0] > k) mu(k) = p[\"u\"][0]", shift, "; else out[\"u\"] = arma::mat(1, 1, arma::fill::value(mu(k - 1)));"),
    "  out[\"mu\"] = mu; return out; }", "}")
rj_map_model = function(move, shift = "", iterations = 20000)
{
  model = rj_model(move, iterations = iterations)
  model$lines = append(model$lines, rj_cpp(shift), after = which(model$lines == "}")[1])
  model
}

test_that("rj with the user's map: the refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "rj_output"), recursive = TRUE), add = TRUE)
  writeLines(rj_map_model("rj(k, [mu], auxiliary = cpp::draw_u, log_auxiliary = cpp::log_u)")$lines, f)
  expect_error(ilike::compile(f), "map = cpp::… is needed", fixed = TRUE)
  # a map that the jump back does not undo
  writeLines(rj_map_model("rj(k, [mu], auxiliary = cpp::draw_u, log_auxiliary = cpp::log_u, map = cpp::jump)", shift = " + 1.0", iterations = 50)$lines, f)
  expect_error(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "rj_output", seed = 1, initial_values = list(list(k = 1, mu = c(0, 0, 0)))),
               "does not undo the map", fixed = TRUE)
})

test_that("rj with the user's map: the posterior model probabilities, with and without averaging (RmJ)", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "rj_output"), recursive = TRUE), add = TRUE)
  for (N in c(1, 5)) {
    model = rj_map_model(paste0("rj(k, [mu], auxiliary = cpp::draw_u, log_auxiliary = cpp::log_u, map = cpp::jump, points = ", N, ")"), iterations = 40000)
    writeLines(model$lines, f)
    unlink("rj_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "rj_output", seed = 1, initial_values = list(list(k = 1, mu = c(0, 0, 0))))
    o = ilike::load_mcmc_output("rj_output")
    k = o$Value[(o$ParameterName == "k") & (o$Iteration > 2000)]
    expect_lt(max(abs(tabulate(k, 3)/length(k) - model$posterior)), 0.02)
  }
})

# (stage B) annealed reversible jump (Karagiannis & Andrieu 2013): bridges = K
# between the two models' extended targets, with the named moves as the kernel
test_that("annealed reversible jump: no bridges is the plain move, and the refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "rj_output"), recursive = TRUE), add = TRUE)
  chain = function(move) {
    writeLines(rj_model(move, iterations = 300)$lines, f)
    unlink("rj_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "rj_output", seed = 1, initial_values = list(list(k = 1, mu = c(0, 0, 0))))
    ilike::load_mcmc_output("rj_output")$Value
  }
  expect_identical(chain("birth_death(k, [mu], bridges = 0, kernel = w)"), chain("birth_death(k, [mu])"))
  writeLines(rj_model("birth_death(k, [mu], bridges = 2)")$lines, f)
  expect_error(ilike::compile(f), "the moves run at each bridge, by name", fixed = TRUE)
  model = rj_model("birth_death(k, [mu], bridges = 2, kernel = [w, j])")
  model$lines = append(model$lines, "  move j = metropolis_hastings(dimension_jump(k, 1, 3))", after = grep("move w = ", model$lines))
  writeLines(model$lines, f)
  expect_error(ilike::compile(f), "move j changes k, the model indicator the jump changes", fixed = TRUE)
})

# (stage C) the gradients of the bridges' factors, for gradient-based moves in
# the kernel: at a particle of a path on the larger side (k' = 3, the entry
# that dies at position 1, t = 0.4), f0's gradient (the model at k through the
# map, re-indexed, and the new entry's density, which reads m0) and that of
# the whole target, against central differences; rj(…) with a map in C++
# refuses them (its Jacobian is not given)
test_that("annealed reversible jump: the bridges' gradients, against finite differences", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "rj_output"), recursive = TRUE), add = TRUE)
  langevin = "  move w = metropolis_hastings(langevin(mu, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.3))"
  model = rj_model("birth_death(k, [mu], bridges = 5, kernel = w)", mu_statement = "  for (j in 1:k) mu[j] ~ norm(m0, 2)", iterations = 10)
  model$lines = sub("model {", "model {\n  m0 ~ norm(0.5, 1)", model$lines, fixed = TRUE)
  model$lines = sub("  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7))", langevin, model$lines, fixed = TRUE)
  writeLines(model$lines, f)
  r = suppressMessages(ilike::compile(f))
  p = list(k = 3, mu = c(0.3, -0.4, 1.1), m0 = 0.2, ilike_jump_k_proposed = 2, ilike_jump_ilike_death_position = 1, ilike_jump_t_0 = 0.4)
  start = length(r$factor) + 1
  for (index in list(start, integer(0)))
    for (v in c("mu", "m0")) {
      at = if (length(index)) matrix(index) else matrix(0, 0, 0)
      differences = sapply(seq_along(p[[v]]), function(i) {
        a = p; b = p; a[[v]][i] = a[[v]][i] + 1e-5; b[[v]][i] = b[[v]][i] - 1e-5
        (ilike::evaluate_log(r, parameters = a, index = at) - ilike::evaluate_log(r, parameters = b, index = at))/2e-5 })
      expect_equal(as.vector(ilike:::evaluate_gradient_log(r, p, v, index)), differences, tolerance = 1e-6)
    }
  model = rj_map_model("rj(k, [mu], auxiliary = cpp::draw_u, log_auxiliary = cpp::log_u, map = cpp::jump, bridges = 2, kernel = w)", iterations = 50)
  model$lines = sub("  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7))", langevin, model$lines, fixed = TRUE)
  writeLines(model$lines, f)
  expect_error(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "rj_output", seed = 1, initial_values = list(list(k = 1, mu = c(0, 0, 0)))),
               "need its Jacobian", fixed = TRUE)
})

# (C322) rj(…, gradient = …): a map whose Jacobian is not the identity
# (a birth sets mu[k + 1] = u + mu[k]/2, a death reads u = mu[k] - mu[k - 1]/2)
# and an auxiliary density that reads mu (u ~ N(0.3 mu[k], 1)), so the
# gradient reaches mu through u too; the same functions as templates
rj_gradient_cpp = c("cpp {",
  "Parameters draw_u(RandomNumberGenerator &rng, const Parameters &p, const Data &d) { Parameters u; int k = (int)p[\"k\"][0]; if (p[\"k_proposed\"][0] > k) u[\"u\"] = arma::mat(1, 1, arma::fill::value(rnorm(rng, 0.3 * p[\"mu\"][k - 1], 1.0))); return u; }",
  "double log_u(const Parameters &p, const Data &d) { int k = (int)p[\"k\"][0]; if (p[\"k_proposed\"][0] > k) return dnorm(p[\"u\"][0], 0.3 * p[\"mu\"][k - 1], 1.0); return 0.0; }",
  "Parameters jump(const Parameters &p, const Data &d) { Parameters out; arma::mat mu = p[\"mu\"]; int k = (int)p[\"k\"][0];",
  "  if (p[\"k_proposed\"][0] > k) mu(k) = p[\"u\"][0] + 0.5 * mu(k - 1); else out[\"u\"] = arma::mat(1, 1, arma::fill::value(mu(k - 1) - 0.5 * mu(k - 2)));",
  "  out[\"mu\"] = mu; return out; }",
  "arma::mat J(const std::string &o, const std::string &i, const Parameters &p, const Data &d) { int k = (int)p[\"k\"][0]; size_t n = p[\"mu\"].n_elem; bool birth = p[\"k_proposed\"][0] > k;",
  "  if ((o == \"mu\") && (i == \"mu\")) { arma::mat M = arma::eye(n, n); if (birth) { M.row(k).zeros(); M(k, k - 1) = 0.5; } return M; }",
  "  if (birth && (o == \"mu\") && (i == \"u\")) { arma::mat M(n, 1, arma::fill::zeros); M(k) = 1.0; return M; }",
  "  if (!birth && (o == \"u\") && (i == \"mu\")) { arma::mat M(1, n, arma::fill::zeros); M(k - 1) = 1.0; M(k - 2) = -0.5; return M; }",
  "  return arma::mat(); }",
  "arma::mat g(const std::string &v, const Parameters &p, const Data &d) { int k = (int)p[\"k\"][0]; arma::mat out(arma::size(p[v]), arma::fill::zeros); if (!(p[\"k_proposed\"][0] > k)) return out;",
  "  double r = p[\"u\"][0] - 0.3 * p[\"mu\"][k - 1]; if (v == \"u\") out(0) = -r; if (v == \"mu\") out(k - 1) = 0.3 * r; return out; }",
  "template <class T> T log_t(const ParametersT<T> &p, const Data &d) { int k = (int)value_of(p[\"k\"][0]); if (value_of(p[\"k_proposed\"][0]) > k) return dnorm(p[\"u\"][0], 0.3 * p[\"mu\"][k - 1], 1.0); return T(0.0); }",
  "template <class T> ValuesT<T> jump_t(const ParametersT<T> &p, const Data &d) { ValuesT<T> out; int k = (int)value_of(p[\"k\"][0]); std::vector<T> mu(p[\"mu\"].n_elem);",
  "  for (size_t i = 0; i < mu.size(); ++i) mu[i] = p[\"mu\"][i];",
  "  if (value_of(p[\"k_proposed\"][0]) > k) mu[k] = p[\"u\"][0] + 0.5 * p[\"mu\"][k - 1]; else out[\"u\"] = std::vector<T>(1, p[\"mu\"][k - 1] - 0.5 * p[\"mu\"][k - 2]);",
  "  out[\"mu\"] = mu; return out; }",
  "}")
rj_gradient_model = function(moves, iterations = 10)
{
  model = rj_model(moves[1], iterations = iterations)
  model$lines = sub("  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7))",
                    "  move w = metropolis_hastings(langevin(mu, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.3))", model$lines, fixed = TRUE)
  if (length(moves) > 1)
    model$lines = append(model$lines, paste0("  move bd", seq_along(moves)[-1], " = ", moves[-1]), after = grep("move bd = ", model$lines))
  model$lines = append(model$lines, rj_gradient_cpp, after = which(model$lines == "}")[1])
  model
}
rj_gradient_move = function(functions, gradient, bridges = 2)
  paste0("rj(k, [mu], auxiliary = cpp::draw_u, ", functions, ", gradient = ", gradient, ", bridges = ", bridges, ", kernel = w)")

# the four ways, as four moves of one chain (their paths' variables are
# ilike_jump_t_0 to _3), each against central differences of the target at a
# particle of its path
test_that("rj(…, gradient = …): the user's Jacobian, finite differences and automatic differentiation, against finite differences", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  plain = "log_auxiliary = cpp::log_u, map = cpp::jump"
  templated = "log_auxiliary = cpp::log_t, map = cpp::jump_t"
  writeLines(rj_gradient_model(c(rj_gradient_move(plain, "derivatives(map = cpp::J, log_auxiliary = cpp::g)"),
                                 rj_gradient_move(plain, "autodiff(finite_difference)"),
                                 rj_gradient_move(templated, "autodiff"),
                                 rj_gradient_move(templated, "autodiff(reverse)")))$lines, f)
  r = suppressMessages(ilike::compile(f))
  for (j in 0:3) {
    p = list(k = 3, mu = c(0.3, -0.4, 1.1), ilike_jump_k_proposed = 2)
    p[[paste0("ilike_jump_t_", j)]] = 0.4
    differences = sapply(1:3, function(i) {
      a = p; b = p; a$mu[i] = a$mu[i] + 1e-5; b$mu[i] = b$mu[i] - 1e-5
      (ilike::evaluate_log(r, parameters = a) - ilike::evaluate_log(r, parameters = b))/2e-5 })
    expect_equal(as.vector(ilike:::evaluate_gradient_log(r, p, "mu")), differences, tolerance = 1e-6)
  }
  writeLines(rj_gradient_model(rj_gradient_move(plain, "autodiff(forward)"))$lines, f)
  expect_error(ilike::compile(f), "needs the map written in C++ as a template", fixed = TRUE)
  writeLines(rj_gradient_model(rj_gradient_move(plain, "derivatives(map = cpp::J)"))$lines, f)
  expect_error(ilike::compile(f), "log_auxiliary = cpp::… (or autodiff) is needed", fixed = TRUE)
  writeLines(rj_gradient_model(rj_gradient_move(plain, "cpp::J"))$lines, f)
  expect_error(ilike::compile(f), "rj(…, gradient = …) is autodiff", fixed = TRUE)
})

test_that("annealed reversible jump: the posterior model probabilities, and acceptance rising with the bridges", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "rj_output"), recursive = TRUE), add = TRUE)
  probabilities = function(model, iterations) {
    writeLines(model$lines, f)
    unlink("rj_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "rj_output", seed = 1, initial_values = list(list(k = 1, mu = c(0, 0, 0))))
    o = ilike::load_mcmc_output("rj_output")
    k = o$Value[(o$ParameterName == "k") & (o$Iteration > iterations/10)]
    list(p = tabulate(k, 3)/length(k), changes = mean(diff(k) != 0))
  }
  for (move in c("birth_death(k, [mu], bridges = 5, kernel = w)", "birth_death(k, [mu], points = 3, bridges = 5, kernel = w)")) {
    model = rj_model(move, iterations = 40000)
    expect_lt(max(abs(probabilities(model, 40000)$p - model$posterior)), 0.02)
  }
  # (stage C) kernels that use the bridges' gradients (MALA on the padded mu):
  # birth_death's, and through rj's map by automatic differentiation (C322)
  model = rj_model("birth_death(k, [mu], bridges = 5, kernel = w)", iterations = 40000)
  model$lines = sub("  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7))",
                    "  move w = metropolis_hastings(langevin(mu, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.3))", model$lines, fixed = TRUE)
  expect_lt(max(abs(probabilities(model, 40000)$p - model$posterior)), 0.02)
  model = rj_gradient_model(rj_gradient_move("log_auxiliary = cpp::log_t, map = cpp::jump_t", "autodiff", bridges = 5), iterations = 40000)
  expect_lt(max(abs(probabilities(model, 40000)$p - model$posterior)), 0.02)
  model = rj_map_model("rj(k, [mu], auxiliary = cpp::draw_u, log_auxiliary = cpp::log_u, map = cpp::jump, bridges = 5, kernel = w)", iterations = 40000)
  expect_lt(max(abs(probabilities(model, 40000)$p - model$posterior)), 0.02)
  # births from a wide prior (sd 5), poorly matched to the likelihood: the
  # bridges carry the new entry towards it (k changes in 0.17 of iterations
  # with no bridges, 0.34 with 20)
  n = 4; set.seed(3); Y = round(cbind(rnorm(n, 0.8), rnorm(n, 0.6), rnorm(n, 0.2)), 3)
  logm5 = function(y) { n = length(y); -n/2*log(2*pi) - 0.5*log(1 + 25*n) - 0.5*(sum(y^2) - 25*sum(y)^2/(1 + 25*n)) }
  lp = cumsum(apply(Y, 2, logm5)); prior = c(0.5, 0.3, 0.2)*exp(-(lp - max(lp))); prior = prior/sum(prior)
  changes = sapply(c(0, 20), function(K) probabilities(rj_model(paste0("birth_death(k, [mu], bridges = ", K, ", kernel = w)"), prior = prior,
                                                                mu_statement = "  for (j in 1:k) mu[j] ~ norm(0, 5)", iterations = 20000), 20000)$changes)
  expect_gt(changes[2], changes[1] + 0.1)
})

# (C373, dev/algorithms/conditional-smc.md C4) annealed reversible jump with an
# estimated factor: y[i, j] ~ N(mu[j], 1) written as an integrated latent
# v[i, j] ~ N(mu[j], 1/2), y[i, j] ~ N(v[i, j], 1/2) (the same marginal, so the
# same model probabilities). The new model's estimates use a fresh stream; the
# old model's are held by the mapped-back factor and drawn again from their
# seeds along the path. Without that (the mapped-back factor's estimates drawn
# once and kept), p(k) came out (0.83, 0.17, 0.0002) and (0.45, 0.54, 0.01).
rj_estimate_model = function(move, iterations)
{
  model = rj_model(move, iterations = iterations)
  lik = grep("y[i, j] ~ norm(mu[j], 1)", model$lines, fixed = TRUE)
  model$lines = c(model$lines[1:(lik - 1)], "  integrate v with is(points = 3)",
                  "  for (j in 1:k) for (i in 1:4) v[i, j] ~ norm(mu[j], 0.7071067811865476)",
                  "  for (j in 1:k) for (i in 1:4) y[i, j] ~ norm(v[i, j], 0.7071067811865476)", model$lines[(lik + 1):length(model$lines)])
  model
}

# (C4930) with points = N the draws back to the current model reused the forward
# state's estimates: (0.000, 0.010, 0.990) for (0.5, 0.3, 0.2)
test_that("birth_death(..., points = 3) beside an estimated factor: the posterior model probabilities", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "rj_output"), recursive = TRUE), add = TRUE)
  model = rj_estimate_model("birth_death(k, [mu], points = 3)", 60000)
  writeLines(model$lines, f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "rj_output", seed = 1, initial_values = list(list(k = 1, mu = c(0, 0, 0))))
  o = ilike::load_mcmc_output("rj_output")
  k = o$Value[(o$ParameterName == "k") & (o$Iteration > 3000)]
  expect_lt(max(abs(tabulate(k, 3)/length(k) - model$posterior)), 0.04)
})

# (C3040) a kernel that also moves a shared parameter m: its value at the end
# of the path is part of the new state (it was lost, with the right model
# probabilities but the wrong joint distribution of m and mu)
test_that("annealed reversible jump: a kernel that also moves a parameter outside the jump", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "rj_output"), recursive = TRUE), add = TRUE)
  Y = rbind(c(2.5, 3.2, 1.9), c(3.3, 2.4, 3.1))
  prior = c(0.0031, 0.0532, 0.9437)
  # exact: m, mu[1], ..., mu[K] and y are jointly normal
  exact = sapply(1:3, function(K) {
    g = rep(1:K, each = 2); v = as.vector(Y[, 1:K])
    V = diag(2*K) + outer(g, g, "==") + 9
    A = rbind(rep(9, 2*K), 9 + (g == 1))
    P = matrix(c(9, 9, 9, 10), 2) - A %*% solve(V, t(A)); mean = A %*% solve(V, v)
    c(prior[K]*exp(-0.5*sum(v*solve(V, v)) - 0.5*as.numeric(determinant(V)$modulus) - K*log(2*pi)), mean, P[1, 1], P[2, 2], P[1, 2]) })
  p = exact[1, ]/sum(exact[1, ])
  covariance = function(a, b, ab) sum(p*(ab + a*b)) - sum(p*a)*sum(p*b)
  correlation = covariance(exact[2, ], exact[3, ], exact[6, ])/sqrt(covariance(exact[2, ], exact[2, ], exact[4, ])*covariance(exact[3, ], exact[3, ], exact[5, ]))
  writeLines(c("data { y = [[2.5, 3.2, 1.9], [3.3, 2.4, 3.1]] }", "model {", "  k ~ categorical([0.0031, 0.0532, 0.9437])", "  m ~ norm(0, 3)",
               "  for (j in 1:k) mu[j] ~ norm(m, 1)", "  for (j in 1:k) for (i in 1:2) y[i, j] ~ norm(mu[j], 1)", "}", "algorithm mcmc {",
               "  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 1))", "  move h = metropolis(norm_rw(m, 1.5))",
               "  move b = birth_death(k, [mu], bridges = 4, kernel = [w, h])", "  termination = iterations(40000)", "}"), f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "rj_output", seed = 1, initial_values = list(list(k = 1, m = 1, mu = c(1, 1, 1))))
  o = ilike::load_mcmc_output("rj_output"); o = o[o$Iteration > 2000, ]
  k = o$Value[o$ParameterName == "k"]
  expect_lt(max(abs(tabulate(k, 3)/length(k) - p)), 0.03)
  expect_lt(abs(cor(o$Value[o$ParameterName == "m"], o$Value[(o$ParameterName == "mu") & (o$Dimension == 1)]) - correlation), 0.05)
})

test_that("annealed reversible jump with an estimated factor: no bridges is the plain move, and bridges run", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "rj_output"), recursive = TRUE), add = TRUE)
  chain = function(move) {
    writeLines(rj_estimate_model(move, 300)$lines, f)
    unlink("rj_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "rj_output", seed = 1, initial_values = list(list(k = 1, mu = c(0, 0, 0))))
    o = ilike::load_mcmc_output("rj_output")
    o$Value[o$ParameterName == "k"]
  }
  expect_identical(chain("birth_death(k, [mu], bridges = 0, kernel = w)"), chain("birth_death(k, [mu])"))
  k = chain("birth_death(k, [mu], bridges = 2, kernel = w)")
  expect_true(all(k %in% 1:3))
  expect_gt(mean(diff(k) != 0), 0.1)
})

test_that("annealed reversible jump with an estimated factor: the posterior model probabilities", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "rj_output"), recursive = TRUE), add = TRUE)
  model = rj_estimate_model("birth_death(k, [mu], bridges = 5, kernel = w)", 60000)
  writeLines(model$lines, f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "rj_output", seed = 1, initial_values = list(list(k = 1, mu = c(0, 0, 0))))
  o = ilike::load_mcmc_output("rj_output")
  k = o$Value[(o$ParameterName == "k") & (o$Iteration > 6000)]
  # (the probabilities' standard errors are about 0.01 here)
  expect_lt(max(abs(tabulate(k, 3)/length(k) - model$posterior)), 0.03)
})

# (C387, dev/algorithms/conditional-smc.md C4) streams = shared: the
# estimated factor keeps the chain's random numbers across a plain jump (the
# new model's estimate drawn again from the chain's seed), so the two models'
# estimates are correlated; another move (here the random walks on mu, whose
# factors hold it) must refresh them. Refused with bridges, and without such
# a move.
test_that("birth_death(…, streams = shared): a short run, and the refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "rj_output"), recursive = TRUE), add = TRUE)
  writeLines(rj_estimate_model("birth_death(k, [mu], bridges = 2, kernel = w, streams = shared)", 50)$lines, f)
  expect_error(suppressMessages(ilike::compile(f)), "streams = shared) is for jumps without bridges", fixed = TRUE)
  model = rj_estimate_model("birth_death(k, [mu], streams = shared)", 300)
  writeLines(model$lines[!grepl("move w", model$lines)], f)
  expect_error(suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "rj_output", seed = 1,
                                            initial_values = list(list(k = 1, mu = c(0, 0, 0))))),
               "has streams = shared, but no other move's factors hold factor", fixed = TRUE)
  writeLines(model$lines, f)
  unlink("rj_output", recursive = TRUE)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "rj_output", seed = 1, initial_values = list(list(k = 1, mu = c(0, 0, 0))))
  o = ilike::load_mcmc_output("rj_output")
  expect_gt(mean(diff(o$Value[o$ParameterName == "k"]) != 0), 0.1)
})

test_that("birth_death(…, streams = shared): the posterior model probabilities", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "rj_output"), recursive = TRUE), add = TRUE)
  model = rj_estimate_model("birth_death(k, [mu], streams = shared)", 100000)
  writeLines(model$lines, f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "rj_output", seed = 3, initial_values = list(list(k = 1, mu = c(0, 0, 0))))
  o = ilike::load_mcmc_output("rj_output")
  k = o$Value[(o$ParameterName == "k") & (o$Iteration > 10000)]
  expect_lt(max(abs(tabulate(k, 3)/length(k) - model$posterior)), 0.03)
})
