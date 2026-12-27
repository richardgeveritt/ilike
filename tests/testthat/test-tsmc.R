# (C461, dev/algorithms/smc.md U7) SMC with transformations (TSMC, Everitt,
# Culliford, Medina-Aguayo & Wilson, arXiv 1612.06468): sequence =
# models(k, [1, 2, 3], transform = birth_death(k, [mu]), bridges = B) on the
# nested Gaussian models of test-reversible-jump.R (k columns of data, mu_j ~
# N(0, 1), y_ij ~ N(mu_j, 1)), whose evidences p(y | k) are known exactly

tsmc_model = function(sequence, moves = "  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7))", cpp = NULL)
{
  n = 4; set.seed(3); Y = round(cbind(rnorm(n, 0.8), rnorm(n, 0.6), rnorm(n, 0.2)), 3)
  logm = function(y) { n = length(y); -n/2*log(2*pi) - 0.5*log(1 + n) - 0.5*(sum(y^2) - sum(y)^2/(1 + n)) }
  prior = c(0.5, 0.3, 0.2)
  mat = function(M) paste0("[", paste(apply(M, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
  list(lines = c(paste0("data { y = ", mat(Y), " }"), "model {",
                 paste0("  k ~ categorical([", paste(prior, collapse = ", "), "])"),
                 "  for (j in 1:k) mu[j] ~ norm(0, 1)",
                 paste0("  for (j in 1:k) for (i in 1:", n, ") y[i, j] ~ norm(mu[j], 1)"), "}", cpp,
                 "algorithm smc {", moves, paste0("  sequence = ", sequence), "}"),
       # the estimate at model m is p(y | m) p(m) / p(m1) (the bridges' factors
       # include k's prior; the first model's is cancelled with the proposal)
       log_z = cumsum(apply(Y, 2, logm)) + log(prior) - log(prior[1]),
       log_evidence = cumsum(apply(Y, 2, logm)),
       probability = prior*exp(cumsum(apply(Y, 2, logm)))/sum(prior*exp(cumsum(apply(Y, 2, logm)))),
       mean = colSums(Y)/(n + 1), var = 1/(n + 1))
}

# (C463) the user's map of C322 (test-reversible-jump.R): a birth sets
# mu[k + 1] = u + mu[k]/2 with u ~ N(0.3 mu[k], 1), a death gives u = mu[k] -
# mu[k - 1]/2 (shift: a map that the jump back does not undo)
tsmc_cpp = function(shift = "")
  c("cpp {",
    "Parameters draw_u(RandomNumberGenerator &rng, const Parameters &p, const Data &d) { Parameters u; int k = (int)p[\"k\"][0]; if (p[\"k_proposed\"][0] > k) u[\"u\"] = arma::mat(1, 1, arma::fill::value(rnorm(rng, 0.3 * p[\"mu\"][k - 1], 1.0))); return u; }",
    "double log_u(const Parameters &p, const Data &d) { int k = (int)p[\"k\"][0]; if (p[\"k_proposed\"][0] > k) return dnorm(p[\"u\"][0], 0.3 * p[\"mu\"][k - 1], 1.0); return 0.0; }",
    "Parameters jump(const Parameters &p, const Data &d) { Parameters out; arma::mat mu = p[\"mu\"]; int k = (int)p[\"k\"][0];",
    paste0("  if (p[\"k_proposed\"][0] > k) mu(k) = p[\"u\"][0] + 0.5 * mu(k - 1)", shift, "; else out[\"u\"] = arma::mat(1, 1, arma::fill::value(mu(k - 1) - 0.5 * mu(k - 2)));"),
    "  out[\"mu\"] = mu; return out; }", "}")
tsmc_rj = "rj(k, [mu], auxiliary = cpp::draw_u, log_auxiliary = cpp::log_u, map = cpp::jump)"

# k at each target: the target's value of s and the particles' k
tsmc_k_by_target = function(results)
{
  o = ilike::load_smc_output(results)
  k = o[o$ParameterName == "k", ]
  s = as.numeric(sub(".*ilike_tsmc_s=([0-9.e-]+);.*", "\\1", k$TargetParameters))
  aggregate(k$Value, list(s = s), function(v) paste(sort(unique(v)), collapse = "/"))
}

# each model's estimate and mu[m]'s weighted moments at model m (s = m)
tsmc_results = function(results)
{
  o = ilike::load_smc_output(results)
  s = as.numeric(sub(".*ilike_tsmc_s=([0-9.e-]+);.*", "\\1", o$TargetParameters))
  t(sapply(1:3, function(m) {
    q = o[(s == m) & (o$ParameterName == "mu") & (o$Dimension == m), ]
    q = q[q$Iteration == max(q$Iteration), ]
    w = exp(q$LogWeight - max(q$LogWeight)); w = w/sum(w)
    mean = sum(w*q$Value)
    c(log_z = unique(o$NormalisingConstant[s == m]), k = unique(o$Value[(s == m) & (o$ParameterName == "k")]),
      mean = mean, var = sum(w*(q$Value - mean)^2))
  }))
}

test_that("models(…): the refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  refused = function(sequence, message, moves = "  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7))") {
    writeLines(tsmc_model(sequence, moves, cpp = tsmc_cpp())$lines, f)
    expect_error(ilike::compile(f), message, fixed = TRUE)
  }
  refused("models(mu, [1, 2, 3], transform = birth_death(mu, [k]))", "is a model indicator")
  refused("models(k, [1, 3], transform = birth_death(k, [mu]))", "successive values of k differ by 1")
  refused("models(k, [1, 2, 4], transform = birth_death(k, [mu]))", "a whole number from 1 to 3")
  refused("models(k, [1, 2], transform = rj(k, [mu], auxiliary = cpp::draw_u, log_auxiliary = cpp::log_u))", "map = cpp::… is needed")
  refused(paste0("models(k, [1, 2], transform = ", sub(")$", ", points = 2)", tsmc_rj), ")"), "no argument called points")
  refused("models(k, [1, 1, 2], transform = birth_death(k, [mu]))", "successive values of k differ (each transition changes the model)")
  refused("models(k, [1, 2], transform = birth_death(k, [mu], points = 2))", "no argument called points")
  # (C464) marginal routes need the transform's routes
  refused(paste0("models(k, [1, 2], transform = ", tsmc_rj, ", routes = marginal)"), "routes = marginal needs the transform's routes")
  refused("models(k, [1, 2], transform = birth_death(k, [mu]), routes = rb)", "routes is conditional or marginal")
  refused("models(k, [1, 2], transform = birth_death(k, [mu]))", "move j changes k, which the sequence sets",
          moves = c("  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7))", "  move j = metropolis_hastings(dimension_jump(k, 1, 3))"))
})

test_that("models(…): each target's model, and the same run from the same seed", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "tsmc_output"), recursive = TRUE), add = TRUE)
  writeLines(tsmc_model("models(k, [1, 2, 3], transform = birth_death(k, [mu]), bridges = 1)")$lines, f)
  recipe = suppressMessages(ilike::compile(f))
  run = function() {
    unlink("tsmc_output", recursive = TRUE)
    z = suppressMessages(ilike::SMC_with_MCMC(recipe, results_name = "tsmc_output", number_of_particles = 100,
                                              smc_iterations_to_store = 100, seed = 2))
    o = ilike::load_smc_output("tsmc_output")
    list(z = z, o = o)
  }
  a = run()
  b = run()
  expect_identical(a$z, b$z)
  expect_identical(a$o$Value, b$o$Value)
  # k at each target: the transition from m_i to m_{i+1} (s in (i, i + 1]) is
  # at model m_{i+1} (its first targets hold the jumped particles)
  k = a$o[a$o$ParameterName == "k", ]
  s = as.numeric(sub(".*ilike_tsmc_s=([0-9.e-]+);.*", "\\1", k$TargetParameters))
  expect_equal(sort(unique(s)), c(0.5, 1, 1.5, 2, 2.5, 3))
  expect_true(all(k$Value == pmax(1, ceiling(s))))
  # (stage 2) mu's entries beyond k are missing; the models attribute
  mu = a$o[a$o$ParameterName == "mu", ]
  kk = k$Value[match(paste(mu$Target, mu$Particle), paste(k$Target, k$Particle))]
  expect_true(all(is.na(mu$Value[mu$Dimension > kk])) && all(!is.na(mu$Value[mu$Dimension <= kk])))
  models = attr(a$z, "models")
  expect_equal(models$k, c(1, 2, 3))
  expect_equal(sum(models$probability), 1)
})

# (C463) a list going down: the bridges of a transition to a smaller model run
# on the old (larger) model's side, so its targets' particles are at the old
# model until its end, where the map takes them to the new one; and the
# user's map checked to be undone by the jump back
test_that("models(…): transitions to smaller models, and the check of the user's map", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "tsmc_output"), recursive = TRUE), add = TRUE)
  # (C464) and with marginal routes, which choose the entry to remove at the
  # end of each transition
  for (transform in c("birth_death(k, [mu])", tsmc_rj, "birth_death(k, [mu]), routes = marginal")) {
    writeLines(tsmc_model(paste0("models(k, [3, 2, 1], transform = ", transform, ", bridges = 1)"), cpp = tsmc_cpp())$lines, f)
    unlink("tsmc_output", recursive = TRUE)
    z = suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), results_name = "tsmc_output",
                                              number_of_particles = 100, smc_iterations_to_store = 100, seed = 2))
    expect_equal(tsmc_k_by_target("tsmc_output")$x, c("3", "3", "3", "2", "2", "1"))
    expect_equal(attr(z, "models")$k, c(3, 2, 1))
  }
  writeLines(tsmc_model(paste0("models(k, [1, 2], transform = ", tsmc_rj, ")"), cpp = tsmc_cpp(" + 1.0"))$lines, f)
  expect_error(suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), number_of_particles = 20, seed = 1)),
               "does not undo the map for the jump", fixed = TRUE)
})

# (stage 2) the bridges placed adaptively, by the conditional ESS
test_that("models(…): the evidence and posterior of each model, with adaptive bridges", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "tsmc_output"), recursive = TRUE), add = TRUE)
  model = tsmc_model("models(k, [1, 2, 3], transform = birth_death(k, [mu]))",
                     moves = c("  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7))", "  target = cess(0.9)"))
  writeLines(model$lines, f)
  unlink("tsmc_output", recursive = TRUE)
  z = suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), results_name = "tsmc_output",
                                            number_of_particles = 4000, smc_iterations_to_store = 100, seed = 1))
  r = tsmc_results("tsmc_output")
  expect_equal(unname(r[, "k"]), c(1, 2, 3))
  # (the returned estimate is the last model's)
  expect_equal(as.numeric(z), unname(r[3, "log_z"]), tolerance = 1e-8)
  expect_lt(max(abs(r[, "log_z"] - model$log_z)), 0.15)
  expect_lt(max(abs(r[, "mean"] - model$mean)), 0.05)
  expect_lt(max(abs(r[, "var"]/model$var - 1)), 0.15)
  # bridges were placed in each transition
  expect_gt(length(unique(ilike::load_smc_output("tsmc_output")$Target)), 6)
  models = attr(z, "models")
  expect_lt(max(abs(models$log_evidence - model$log_evidence)), 0.15)
  expect_lt(max(abs(models$probability - model$probability)), 0.02)
})

# (C463) the user's map (C322's: not the identity, and q reads mu), up with
# adaptive bridges and down with fixed ones (adaptive bridges going down are
# valid but place too few: the conditional ESS does not see that the removed
# entries must spread from their posterior to their wider prior)
test_that("models(…, transform = rj(…)): the evidence of each model, up and down", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  for (case in list(list(sequence = paste0("models(k, [1, 2, 3], transform = ", tsmc_rj, ")"), target = "  target = cess(0.9)"),
                    list(sequence = paste0("models(k, [3, 2, 1], transform = ", tsmc_rj, ", bridges = 20)"), target = NULL))) {
    model = tsmc_model(case$sequence, moves = c("  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7))", case$target), cpp = tsmc_cpp())
    writeLines(model$lines, f)
    z = suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), number_of_particles = 2000, seed = 1))
    models = attr(z, "models")
    expect_lt(max(abs(models$log_evidence - model$log_evidence[models$k])), 0.15)
  }
})

# (C464) marginal routes (the paper's eq. tsmc_weight_route_rb) on a mixture
# of k normal components with equal weights and unknown means, whose
# posteriors are symmetric in the components' labels: the bridges start from
# the jumped particles' density summed over the birth's positions. The exact
# log p(y | k) are from a grid (k = 1 also in closed form). The conditional
# routes' estimates on this model are much more variable (errors of -1.1 to
# +0.5 at k = 3 with 1000 particles, against -0.34 to +0.18)
tsmc_mixture = function(sequence, cpp = NULL)
{
  y = c(-3.341, -1.116, -3.755, -2.43, 2.211, -0.103, 0.028, -0.135, 2.714, 3.138, 4.228, 2.198)
  c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {",
    "  k ~ categorical([1, 1, 1])", "  for (j in 1:k) mu[j] ~ norm(0, 2)", "  factor lik = cpp::mixture", "}",
    "cpp {",
    "double mixture(const Parameters &p, const Data &d) { const arma::mat &y = d[\"y\"]; int k = (int)p[\"k\"][0]; double l = 0.0;",
    "  for (arma::uword i = 0; i < y.n_elem; ++i) { arma::colvec t(k); for (int j = 0; j < k; ++j) t(j) = dnorm(y(i), p[\"mu\"][j], 1.0) - std::log(double(k));",
    "    double m = t.max(); l += m + std::log(arma::accu(arma::exp(t - m))); } return l; }", cpp, "}",
    "algorithm smc {", "  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.5))", "  target = cess(0.9)",
    paste0("  sequence = ", sequence), "}")
}
tsmc_mixture_exact = c(-51.05868, -31.88341, -29.87358)

# (C467) the same birth as the user's map, with its route (the death's
# position, uniform on 0, …, k - 1) declared; the positions' probabilities in
# log_auxiliary on both sides
tsmc_birth_cpp = c(
  "Parameters b_draw(RandomNumberGenerator &rng, const Parameters &p, const Data &d) { Parameters u; int k = (int)p[\"k\"][0];",
  "  if (p[\"k_proposed\"][0] > k) { u[\"v\"] = arma::mat(1, 1, arma::fill::value(rnorm(rng, 0.0, 2.0))); u[\"bp\"] = arma::mat(1, 1, arma::fill::value(std::floor(runif(rng) * (k + 1)))); }",
  "  else u[\"dp\"] = arma::mat(1, 1, arma::fill::value(std::floor(runif(rng) * k))); return u; }",
  "double b_log(const Parameters &p, const Data &d) { int k = (int)p[\"k\"][0];",
  "  if (p[\"k_proposed\"][0] > k) return dnorm(p[\"v\"][0], 0.0, 2.0) - std::log(double(k + 1)); return -std::log(double(k)); }",
  "Parameters b_map(const Parameters &p, const Data &d) { Parameters out; arma::mat mu = p[\"mu\"]; int k = (int)p[\"k\"][0];",
  "  if (p[\"k_proposed\"][0] > k) { int j = (int)p[\"bp\"][0]; for (int i = k; i > j; --i) mu(i) = mu(i - 1); mu(j) = p[\"v\"][0]; out[\"dp\"] = arma::mat(1, 1, arma::fill::value(double(j))); }",
  "  else { int j = (int)p[\"dp\"][0]; out[\"v\"] = arma::mat(1, 1, arma::fill::value(mu(j))); out[\"bp\"] = arma::mat(1, 1, arma::fill::value(double(j))); for (int i = j; i + 1 < k; ++i) mu(i) = mu(i + 1); }",
  "  out[\"mu\"] = mu; return out; }",
  "double b_routes(const Parameters &p, const Data &d) { return p[\"k\"][0]; }")
tsmc_birth_rj = "rj(k, [mu], auxiliary = cpp::b_draw, log_auxiliary = cpp::b_log, map = cpp::b_map, route = dp, routes = cpp::b_routes)"

test_that("rj(…, route = r, routes = cpp::f): the refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  refused = function(lines, message) { writeLines(lines, f); expect_error(ilike::compile(f), message, fixed = TRUE) }
  refused(tsmc_mixture(paste0("models(k, [1, 2], transform = ", sub(", routes = cpp::b_routes", "", tsmc_birth_rj), ", routes = marginal)"), tsmc_birth_cpp),
          "both are needed")
  lines = tsmc_mixture("models(k, [1, 2], transform = birth_death(k, [mu]))", tsmc_birth_cpp)
  refused(sub("  for (j in 1:3) move w", paste0("  move j = ", sub("route = dp", "route = dp, bridges = 0", tsmc_birth_rj), "\n  for (j in 1:3) move w"), lines, fixed = TRUE),
          "the routes of a map are for the transform of sequence = models")
})

test_that("models(…, routes = marginal): the evidences of a mixture", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  for (transform in c("birth_death(k, [mu])", tsmc_birth_rj)) {
    writeLines(tsmc_mixture(paste0("models(k, [1, 2, 3], transform = ", transform, ", routes = marginal)"), tsmc_birth_cpp), f)
    z = suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), number_of_particles = 2000, seed = 1))
    # (C468: over seeds 1-5 the largest errors were 0.16 for birth_death and
    # 0.31 for the user's map, at seed 1. C473, generations kept flat between
    # the models' points, draws other random numbers: seed 1 gives 0.67 for
    # the map; over seeds 1-10 the largest were 0.87 and 0.67; at k = 3 over
    # seeds 11-30 (birth_death) mean error -0.044, sd 0.164, against -0.038,
    # 0.18 with whole generations)
    expect_lt(max(abs(attr(z, "models")$log_evidence - tsmc_mixture_exact)), 1)
  }
})

# (C466) moves that use gradients: the bridges' gradients at a particle of a
# transition (up, with conditional and marginal routes; down, on the larger
# side; the user's map by finite differences) against central differences of
# the whole target, and the refusal of a map without its derivatives
tsmc_langevin = "  move w = metropolis_hastings(langevin(mu, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.3))"
tsmc_rj_gradient = sub(")$", ", gradient = autodiff(finite_difference))", tsmc_rj)

test_that("models(…): the bridges' gradients, against finite differences", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  check = function(sequence, p) {
    writeLines(tsmc_model(sequence, moves = tsmc_langevin, cpp = tsmc_cpp())$lines, f)
    r = suppressMessages(ilike::compile(f))
    differences = sapply(1:3, function(i) {
      a = p; b = p; a$mu[i] = a$mu[i] + 1e-5; b$mu[i] = b$mu[i] - 1e-5
      (ilike::evaluate_log(r, parameters = a) - ilike::evaluate_log(r, parameters = b))/2e-5 })
    expect_equal(as.vector(ilike:::evaluate_gradient_log(r, p, "mu")), differences, tolerance = 1e-6)
  }
  up = list(k = 3, mu = c(0.3, -0.4, 1.1), ilike_tsmc_s = 2.4, ilike_tsmc_from = 2, ilike_jump_k_proposed = 2, ilike_jump_ilike_death_position = 1)
  check("models(k, [1, 2, 3], transform = birth_death(k, [mu]))", up)
  check("models(k, [1, 2, 3], transform = birth_death(k, [mu]), routes = marginal)", up)
  check("models(k, [3, 2, 1], transform = birth_death(k, [mu]), routes = marginal)",
        list(k = 3, mu = c(0.3, -0.4, 1.1), ilike_tsmc_s = 1.4, ilike_tsmc_from = 1, ilike_tsmc_reversed = 1,
             ilike_jump_k_proposed = 2, ilike_jump_ilike_death_position = 1))
  check(paste0("models(k, [1, 2, 3], transform = ", tsmc_rj_gradient, ")"), up[c("k", "mu", "ilike_tsmc_s", "ilike_tsmc_from", "ilike_jump_k_proposed")])
  writeLines(tsmc_model(paste0("models(k, [1, 2], transform = ", tsmc_rj, ", bridges = 2)"), moves = tsmc_langevin, cpp = tsmc_cpp())$lines, f)
  expect_error(suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), number_of_particles = 20, seed = 1)),
               "need its Jacobian", fixed = TRUE)
})

test_that("models(…): the evidences with moves that use gradients", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  for (sequence in c("models(k, [1, 2, 3], transform = birth_death(k, [mu]), routes = marginal)",
                     paste0("models(k, [1, 2, 3], transform = ", tsmc_rj_gradient, ")"))) {
    model = tsmc_model(sequence, moves = c(tsmc_langevin, "  target = cess(0.9)"), cpp = tsmc_cpp())
    writeLines(model$lines, f)
    z = suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), number_of_particles = 2000, seed = 1))
    models = attr(z, "models")
    expect_lt(max(abs(models$log_evidence - model$log_evidence)), 0.2)
  }
})

# (C468) a move on an element of a variable in loops to the model indicator
# skips the elements beyond the indicator's value (they are not in the
# target): k fixed at 1, the chain's mu[2] and mu[3] keep their initial
# values while mu[1] moves (read without the output's masking of them)
test_that("moves on elements skip the entries beyond the model indicator", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "tsmc_skip"), recursive = TRUE), add = TRUE)
  lines = tsmc_model("models(k, [1, 2], transform = birth_death(k, [mu]))")$lines
  a = which(lines == "algorithm smc {")
  writeLines(c(lines[1:(a - 1)], "algorithm mcmc {", "  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7), adapt = scale())",
               "  termination = iterations(200)", "}"), f)
  unlink("tsmc_skip", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "tsmc_skip", seed = 1,
                               initial_values = list(list(k = 1, mu = c(0.1, 5, 7)))))
  o = ilike::load_smc_output("tsmc_skip", ggmcmc = FALSE, ggsmc = FALSE, ilike.output = TRUE, as.mcmc = TRUE)
  mu = o[o$ParameterName == "mu", ]
  expect_true(all(mu$Value[mu$Dimension == 2] == 5) && all(mu$Value[mu$Dimension == 3] == 7))
  expect_gt(length(unique(mu$Value[mu$Dimension == 1])), 20)
})

# (C1765) a random walk on the whole padded vector mu leaves the entries
# beyond the model indicator unchanged (they are in no factor; before, they
# drifted): k fixed at 1, mu[2] and mu[3] keep their initial values while
# mu[1] moves, for norm_rw and mvnorm_rw, in metropolis and metropolis_hastings
test_that("a random walk on a whole padded vector leaves the entries beyond the model indicator unchanged", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "tsmc_whole"), recursive = TRUE), add = TRUE)
  lines = tsmc_model("models(k, [1, 2], transform = birth_death(k, [mu]))")$lines
  a = which(lines == "algorithm smc {")
  for (move in c("metropolis(norm_rw(mu, 0.7))", "metropolis(mvnorm_rw(mu, [[0.5, 0.1, 0.1], [0.1, 0.5, 0.1], [0.1, 0.1, 0.5]]))",
                 "metropolis_hastings(norm_rw(mu, 0.7))",
                 # (C1766) Langevin with a dense mass: the active block of the mass
                 "metropolis_hastings(langevin(mu, [[1, 0.5, 0.2], [0.5, 1, 0.3], [0.2, 0.3, 1]], 0.3))",
                 # (C1767) HMC and NUTS: the trajectory on the active entries alone
                 "metropolis_hastings(hmc(mu, step = 0.2, steps = 5, mass = [[1, 0.5, 0.2], [0.5, 1, 0.3], [0.2, 0.3, 1]]))",
                 "nuts(mu, step = 0.3)",
                 # (C1768) pCN, pCN-MALA, hop, the thermostat and sgd
                 "metropolis_hastings(pcn(mu, mean = [0, 0, 0], cov = [[1, 0.5, 0.2], [0.5, 1, 0.3], [0.2, 0.3, 1]], rho = 0.5))",
                 "metropolis_hastings(pcn_mala(mu, mean = [0, 0, 0], cov = [[1, 0.5, 0.2], [0.5, 1, 0.3], [0.2, 0.3, 1]], delta = 0.5))",
                 "metropolis_hastings(hop(mu, lambda = 1, kappa = 0.5, cov = [[1, 0.5, 0.2], [0.5, 1, 0.3], [0.2, 0.3, 1]]))",
                 "unadjusted(adaptive_langevin(mu, step = 0.05, mass = [[1, 0.5, 0.2], [0.5, 1, 0.3], [0.2, 0.3, 1]]))",
                 "sgd(mu, rate = 0.05)",
                 # (C1769) hug, the PDMPs and discrete bouncy
                 "metropolis_hastings(hug(mu, step = 0.2, steps = 5, mass = [[1, 0.5, 0.2], [0.5, 1, 0.3], [0.2, 0.3, 1]]))",
                 "zig_zag(mu, time = 1)", "bps(mu, time = 1, refresh = 1, mass = [[1, 0.5, 0.2], [0.5, 1, 0.3], [0.2, 0.3, 1]])",
                 "boomerang(mu, time = 1, refresh = 1)", "local_bps(mu, time = 1)", "bouncy(mu, step = 0.3)",
                 # (C1771) the position-dependent metrics
                 "metropolis_hastings(hmc(mu, step = 0.2, steps = 5, metric = hierarchical(blocks = [block([mu], features = [1], phi = [0.5])])))",
                 "nuts(mu, step = 0.3, metric = hierarchical(blocks = [block([mu], features = [1], phi = [0.5])]))",
                 "metropolis_hastings(langevin(mu, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.3, metric = hierarchical(blocks = [block([mu], features = [1], phi = [0.5])])))",
                 "metropolis_hastings(hop(mu, lambda = 1, kappa = 0.5, metric = hessian))",
                 "metropolis_hastings(hug(mu, step = 0.2, steps = 5, metric = hessian))"))
  {
    writeLines(c(lines[1:(a - 1)], "algorithm mcmc {", paste0("  move w = ", move), "  termination = iterations(200)", "}"), f)
    unlink("tsmc_whole", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "tsmc_whole", seed = 1,
                                 initial_values = list(list(k = 1, mu = c(0.1, 5, 7)))))
    o = ilike::load_smc_output("tsmc_whole", ggmcmc = FALSE, ggsmc = FALSE, ilike.output = TRUE, as.mcmc = TRUE)
    mu = o[o$ParameterName == "mu", ]
    expect_true(all(mu$Value[mu$Dimension == 2] == 5) && all(mu$Value[mu$Dimension == 3] == 7), label = move)
    expect_gt(length(unique(mu$Value[mu$Dimension == 1])), 20)
  }
})

# (C1767) NUTS on the whole padded vector: the inactive entries' constant
# momentum made them move in straight lines, so the U-turn criterion never
# stopped the tree (k = 1: mean depth 8.5, mostly the maximum of 10, against
# 2.2 with mu of one entry); now the trajectory is on the active entries alone
test_that("NUTS on a whole padded vector builds trees as for the active entries alone", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "tsmc_nuts_depth"), recursive = TRUE), add = TRUE)
  lines = tsmc_model("models(k, [1, 2], transform = birth_death(k, [mu]))")$lines
  a = which(lines == "algorithm smc {")
  writeLines(c(lines[1:(a - 1)], "algorithm mcmc {", "  move w = nuts(mu, step = 0.3)", "  termination = iterations(300)", "}"), f)
  unlink("tsmc_nuts_depth", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "tsmc_nuts_depth", seed = 1,
                               initial_values = list(list(k = 1, mu = c(0.1, 5, 7)))))
  expect_lt(mean(ilike::load_mcmc_diagnostics("tsmc_nuts_depth")$tree_depth), 4)
})

# (C1766) Langevin on the whole padded vector, with a dense mass, moves the
# active entries with the active block of the mass, and its MH ratio uses the
# density of that step: at k = 1 the chain's mu[1] has the exact conditional
# posterior N(mean[1], var) (a wrong density would bias it)
test_that("moves on a whole padded vector, with flat and position-dependent metrics, target the active entries' posterior", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "tsmc_langevin_k1"), recursive = TRUE), add = TRUE)
  model = tsmc_model("models(k, [1, 2], transform = birth_death(k, [mu]))")
  lines = model$lines
  a = which(lines == "algorithm smc {")
  writeLines(c(lines[1:(a - 1)], "algorithm mcmc {",
               "  move w = metropolis_hastings(langevin(mu, [[1, 0.9, 0.5], [0.9, 1, 0.6], [0.5, 0.6, 1]], 0.4))",
               "  termination = iterations(10000)", "}"), f)
  unlink("tsmc_langevin_k1", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "tsmc_langevin_k1", seed = 1,
                               initial_values = list(list(k = 1, mu = c(0.1, 5, 7)))))
  o = ilike::load_smc_output("tsmc_langevin_k1", ggmcmc = FALSE, ggsmc = FALSE, ilike.output = TRUE, as.mcmc = TRUE)
  mu1 = o$Value[(o$ParameterName == "mu") & (o$Dimension == 1)][-(1:1000)]
  # (an absolute tolerance on the mean, which is near 0.2: 0.06 is about 4
  # Monte Carlo standard errors of these chains; the posterior sd is 0.45)
  expect_lt(abs(mean(mu1) - model$mean[1]), 0.06)
  expect_equal(var(mu1), model$var, tolerance = 0.1)
  # (C1767) NUTS, with a dense mass: the trajectory on the active block
  writeLines(c(lines[1:(a - 1)], "algorithm mcmc {",
               "  move w = nuts(mu, step = 0.3, mass = [[1, 0.9, 0.5], [0.9, 1, 0.6], [0.5, 0.6, 1]])",
               "  termination = iterations(5000)", "}"), f)
  unlink("tsmc_langevin_k1", recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "tsmc_langevin_k1", seed = 1,
                               initial_values = list(list(k = 1, mu = c(0.1, 5, 7)))))
  o = ilike::load_smc_output("tsmc_langevin_k1", ggmcmc = FALSE, ggsmc = FALSE, ilike.output = TRUE, as.mcmc = TRUE)
  mu = o[o$ParameterName == "mu", ]
  expect_true(all(mu$Value[mu$Dimension == 2] == 5) && all(mu$Value[mu$Dimension == 3] == 7))
  mu1 = mu$Value[mu$Dimension == 1][-(1:500)]
  # (seed 1 gives 0.24 against 0.21; over 20,000 iterations, seeds 1-3 gave
  # 0.220, 0.205, 0.209, and unpadded NUTS 0.218, 0.214, 0.211)
  expect_lt(abs(mean(mu1) - model$mean[1]), 0.06)
  expect_equal(var(mu1), model$var, tolerance = 0.1)  # (C1768) pCN, pCN-MALA and hop, each with a dense covariance: their
  # densities over the active block
  dense = "[[1, 0.9, 0.5], [0.9, 1, 0.6], [0.5, 0.6, 1]]"
  for (move in c(paste0("metropolis_hastings(pcn(mu, mean = [0, 0, 0], cov = ", dense, ", rho = 0.6))"),
                 paste0("metropolis_hastings(pcn_mala(mu, mean = [0, 0, 0], cov = ", dense, ", delta = 0.5))"),
                 paste0("metropolis_hastings(hop(mu, lambda = 1, kappa = 0.5, cov = ", dense, "))"),
                 # (C1769) hug, zig-zag and BPS: on the active block (hug with
                 # hop, as in the paper: hug moves along a contour of the
                 # target, so on one active entry it alone stays where it is)
                 paste0("metropolis_hastings(hug(mu, step = 0.3, steps = 5, mass = ", dense, "))\n",
                        "  move h = metropolis_hastings(hop(mu, lambda = 1, kappa = 0.5, cov = ", dense, "))"),
                 paste0("zig_zag(mu, time = 1, mass = ", dense, ", rotation = cholesky)"),
                 paste0("bps(mu, time = 1, refresh = 1, mass = ", dense, ")"),
                 # (C1771) the position-dependent metrics
                 "nuts(mu, step = 0.3, metric = hierarchical(blocks = [block([mu], features = [1], phi = [0.5])]))",
                 "metropolis_hastings(langevin(mu, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.5, metric = hierarchical(blocks = [block([mu], features = [1], phi = [0.5])])))",
                 paste0("metropolis_hastings(hug(mu, step = 0.3, steps = 5, metric = hessian))\n",
                        "  move h = metropolis_hastings(hop(mu, lambda = 1, kappa = 0.5, metric = hessian))")))
  {
    # (on one active entry hop's chain mixes slowly: 10,000 iterations give the
    # variance a standard error of about 5.5%, so the 10% tolerance failed for
    # about one random stream in 14, as on the CI's Ubuntu; with 100,000 it is
    # about 5 standard errors)
    iterations = if (grepl("hop(", move, fixed = TRUE)) "100000" else "10000"
    writeLines(c(lines[1:(a - 1)], "algorithm mcmc {", paste0("  move w = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
    unlink("tsmc_langevin_k1", recursive = TRUE)
    suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "tsmc_langevin_k1", seed = 1,
                                 initial_values = list(list(k = 1, mu = c(0.1, 5, 7)))))
    o = ilike::load_smc_output("tsmc_langevin_k1", ggmcmc = FALSE, ggsmc = FALSE, ilike.output = TRUE, as.mcmc = TRUE)
    mu = o[o$ParameterName == "mu", ]
    expect_true(all(mu$Value[mu$Dimension == 2] == 5) && all(mu$Value[mu$Dimension == 3] == 7), label = move)
    mu1 = mu$Value[mu$Dimension == 1][-(1:1000)]
    expect_lt(abs(mean(mu1) - model$mean[1]), 0.06, label = move)
    expect_equal(var(mu1), model$var, tolerance = 0.1, label = move)
  }
})

# (C1768, C1771) the masks of proximal Langevin (prox = prior: a Laplace
# prior has a prox map) and of Langevin with metric = expanded_mean (a
# positive variable: gamma priors, exponential data), on padded variables:
# k fixed at 1, the inactive entries keep their values, and the active one
# has its exact posterior (the gamma's conjugate moments; the Laplace prior's
# by quadrature)
padded_model = function(prior, likelihood, Y)
{
  mat = function(M) paste0("[", paste(apply(M, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
  c(paste0("data { y = ", mat(Y), " }"), "model {", "  k ~ categorical([0.5, 0.3, 0.2])",
    paste0("  for (j in 1:k) ", prior), paste0("  for (j in 1:k) for (i in 1:", nrow(Y), ") ", likelihood), "}")
}
padded_y = matrix(c(0.4, 1.1, 0.7, 2.0, 0.3, 0.9, 1.6, 0.5, 1.2, 0.8, 0.2, 1.4), 4, 3)
padded_run = function(lines, move, iterations, start, name)
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(lines, "algorithm mcmc {", paste0("  move w = ", move), paste0("  termination = iterations(", iterations, ")"), "}"), f)
  unlink(name, recursive = TRUE)
  suppressMessages(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = name, seed = 1, initial_values = list(start)))
  o = ilike::load_smc_output(name, ggmcmc = FALSE, ggsmc = FALSE, ilike.output = TRUE, as.mcmc = TRUE)
  o[o$ParameterName == names(start)[2], ]
}
padded_gamma = padded_model("th[j] ~ gamma(2, 1)", "y[i, j] ~ exp(th[j])", padded_y)
padded_laplace = padded_model("b[j] ~ laplace(0, 0.5)", "y[i, j] ~ norm(b[j], 1)", padded_y)
padded_expanded = "metropolis_hastings(langevin(th, 1, 0.2, metric = expanded_mean))"
padded_prox = "metropolis_hastings(langevin(b, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0.6, prox = prior))"

test_that("expanded_mean and proximal Langevin on a padded variable leave the inactive entries unchanged", {
  th = padded_run(padded_gamma, padded_expanded, 200, list(k = 1, th = c(1, 5, 7)), "padded_expanded")
  expect_true(all(th$Value[th$Dimension == 2] == 5) && all(th$Value[th$Dimension == 3] == 7))
  expect_gt(length(unique(th$Value[th$Dimension == 1])), 20)
  b = padded_run(padded_laplace, padded_prox, 200, list(k = 1, b = c(0.1, 5, 7)), "padded_prox")
  expect_true(all(b$Value[b$Dimension == 2] == 5) && all(b$Value[b$Dimension == 3] == 7))
  expect_gt(length(unique(b$Value[b$Dimension == 1])), 20)
})

test_that("expanded_mean and proximal Langevin on a padded variable target the active entry's posterior", {
  skip_on_cran()
  # th[1] | k = 1 ~ gamma(2 + 4, 1 + sum(y[, 1]))
  shape = 2 + 4; rate = 1 + sum(padded_y[, 1])
  th = padded_run(padded_gamma, padded_expanded, 20000, list(k = 1, th = c(1, 5, 7)), "padded_expanded")
  th1 = th$Value[th$Dimension == 1][-(1:1000)]
  expect_lt(abs(mean(th1) - shape/rate), 0.1*sqrt(shape)/rate)
  expect_equal(var(th1), shape/rate^2, tolerance = 0.1)
  # b[1] | k = 1: prior laplace(0, 0.5), y[, 1] ~ norm(b[1], 1); moments by quadrature
  t = seq(-6, 6, length.out = 200001)
  w = exp(-abs(t)/0.5 + sapply(t, function(s) sum(dnorm(padded_y[, 1], s, 1, log = TRUE))))
  w = w/sum(w)
  m = sum(w*t); sd = sqrt(sum(w*(t - m)^2))
  b = padded_run(padded_laplace, padded_prox, 20000, list(k = 1, b = c(0.1, 5, 7)), "padded_prox")
  b1 = b$Value[b$Dimension == 1][-(1:1000)]
  expect_lt(abs(mean(b1) - m)/sd, 0.1)
  expect_lt(abs(sd(b1)/sd - 1), 0.1)
})

# (C469, U7 item 7) the paper's mixtures: the galaxy data with the split of
# Richardson & Green as the user's map, its routes (the merge's pair)
# declared (inst/extdata/tsmc_galaxy.ilike, also the book's example). The
# references are annealed SMC at each fixed k (2000 particles, three seeds;
# reversible-jump MCMC with the same split agrees); with 500 particles and
# marginal routes, five seeds were within 0.93 of them up to k = 6, the
# conditional routes' up to 3.2 below
tsmc_galaxy = function(models, extra = NULL)
{
  lines = readLines(system.file("extdata", "tsmc_galaxy.ilike", package = "ilike"))
  lines = sub("models(k, [1, 2, 3, 4, 5, 6]", paste0("models(k, ", models), lines, fixed = TRUE)
  if (!is.null(extra)) lines = sub("  target = cess(0.99)", extra, lines, fixed = TRUE)
  lines
}
tsmc_galaxy_reference = c(-246.80, -233.54, -228.03, -228.50, -229.32, -230.28)

test_that("models(…, transform = rj(…, route = r, routes = cpp::f)): the split, each model reached", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(tsmc_galaxy("[1, 2, 3]", "  target = cess(0.5)"), f)
  z = suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), number_of_particles = 50, seed = 1))
  models = attr(z, "models")
  expect_equal(models$k, c(1, 2, 3))
  expect_true(all(is.finite(models$log_evidence)))
})

test_that("models(…, routes = marginal): the galaxy mixtures' evidences with the split", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(tsmc_galaxy("[1, 2, 3]"), f)
  z = suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), seed = 1))
  expect_lt(max(abs(attr(z, "models")$log_evidence - tsmc_galaxy_reference[1:3])), 1)
})

# (U7 item 8) an index without a prior (online inference): k has no
# statement, sequence = models(k, 1:n, …) sets it, and birth_death(k, [x],
# at = end) appends x[k + 1] drawn given x[k]. On a linear-Gaussian
# state-space model each model's estimate is the evidence log p(y[1:k]),
# known exactly from the Kalman filter, as are x[k]'s filtering mean and
# x[1]'s smoothing mean
tsmc_online = function(n, algorithm = NULL)
{
  set.seed(7); x = numeric(n); x[1] = rnorm(1); for (t in 2:n) x[t] = 0.9*x[t - 1] + rnorm(1); y = round(x + rnorm(n, 0, 0.5), 3)
  if (is.null(algorithm))
    algorithm = c("algorithm smc {", paste0("  for (t in 1:", n, ") move m = metropolis(norm_rw(x[t], 0.5))"),
                  paste0("  sequence = models(k, 1:", n, ", transform = birth_death(k, [x], at = end))"), "  target = cess(0.9)", "}")
  # the exact filter (evidences and filtering means) and x[1]'s smoothing mean (Rauch-Tung-Striebel)
  m = 0; P = 1; total = 0; ll = mf = Pf = mp = Pp = numeric(n)
  for (t in 1:n)
  {
    if (t > 1) { m = 0.9*m; P = 0.81*P + 1 }
    mp[t] = m; Pp[t] = P
    S = P + 0.25; total = total + dnorm(y[t], m, sqrt(S), log = TRUE); ll[t] = total
    K = P/S; m = m + K*(y[t] - m); P = (1 - K)*P; mf[t] = m; Pf[t] = P
  }
  ms = mf
  for (t in (n - 1):1) ms[t] = mf[t] + Pf[t]*0.9/Pp[t + 1]*(ms[t + 1] - mp[t + 1])
  list(lines = c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  x[1] ~ norm(0, 1)",
                 "  for (t in 2:k) x[t] ~ norm(0.9 * x[t - 1], 1)", "  for (t in 1:k) y[t] ~ norm(x[t], 0.5)", "}", algorithm),
       # the same model as a state-space model, for ilike's Kalman filter
       ssm = c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  x ~ norm(0, 1)",
               "  transition x = linear_gaussian(0.9, 1)", "  factor obs = linear_gaussian(y, x, 1, 0.25)",
               paste0("  time = ssm(index = i, first_index = 0, last_index = ", n - 1, ", time = t, initial_time = 0, ",
                      "time_difference = dt, time_step = 1, predictions_per_update = 1)"), "}"),
       log_evidence = ll, filter_mean = mf, smooth_mean_1 = ms[1])
}

test_that("models(k, …) with k an index without a prior: the refusals, and the same run from the same seed", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  refused = function(algorithm, message) { writeLines(tsmc_online(5, algorithm)$lines, f); expect_error(ilike::compile(f), message, fixed = TRUE) }
  smc = function(transform, extra = NULL)
    c("algorithm smc {", "  for (t in 1:5) move m = metropolis(norm_rw(x[t], 0.5))", paste0("  sequence = models(k, 1:5, transform = ", transform, extra, ")"), "}")
  refused(smc("birth_death(k, [x], at = middle)"), "birth_death(…, at = end | random)")
  refused(smc("birth_death(k, [x], at = end)", ", routes = marginal"), "has one route (the last position)")
  refused(smc("birth_death(k, [x])"), "x has more than one statement")
  refused(c("algorithm smc {", "  for (t in 1:5) move m = metropolis(norm_rw(x[t], 0.5))",
            "  sequence = models(k, 1:5, transform = birth_death(k, [x], at = end))", "}",
            "algorithm mcmc_run {", "  move m = metropolis(norm_rw(x, 0.5))", "}"), "k has no distribution in the model statements; it is an index set by")
  writeLines(tsmc_online(5)$lines, f)
  recipe = suppressMessages(ilike::compile(f))
  run = function() suppressMessages(ilike::SMC_with_MCMC(recipe, number_of_particles = 50, seed = 1))
  z = run()
  expect_identical(z, run())
  expect_equal(attr(z, "models")$k, 1:5)
  expect_true(all(is.finite(attr(z, "models")$log_evidence)) && all(is.na(attr(z, "models")$probability)))
})

test_that("models(k, …) with k an index without a prior: the evidences and moments of a linear-Gaussian state-space model", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "tsmc_online", "tsmc_online_kf"), recursive = TRUE), add = TRUE)
  case = tsmc_online(20)
  writeLines(case$ssm, f)
  expect_equal(as.numeric(suppressMessages(ilike::KF(ilike::compile(f), results_name = "tsmc_online_kf"))), case$log_evidence[20], tolerance = 1e-6)
  writeLines(case$lines, f)
  z = suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), number_of_particles = 2000, seed = 1,
                                            results_name = "tsmc_online"))
  expect_lt(max(abs(attr(z, "models")$log_evidence - case$log_evidence)), 0.4)
  o = ilike::load_smc_output("tsmc_online")
  s = as.numeric(sub(".*ilike_tsmc_s=([0-9.e-]+);.*", "\\1", o$TargetParameters))
  mean_at = function(m, d)
  {
    q = o[(s == m) & (o$ParameterName == "x") & (o$Dimension == d), ]
    q = q[q$Iteration == max(q$Iteration), ]
    w = exp(q$LogWeight - max(q$LogWeight))
    sum(w*q$Value)/sum(w)
  }
  expect_lt(max(abs(sapply(1:20, function(m) mean_at(m, m)) - case$filter_mean)), 0.06)
  expect_lt(abs(mean_at(20, 1) - case$smooth_mean_1), 0.05)
})

# (U7 item 9) estimated factors in the bridges: the nested Gaussian model
# with y[i, j] ~ N(mu[j], 1) written as an integrated latent v[i, j] ~
# N(mu[j], 1/2), y[i, j] ~ N(v[i, j], 1/2) (the same marginal, so the same
# exact evidences), estimated by importance sampling with 3 points. Each
# transition holds the smaller model's random numbers fixed through its
# bridges (records in the particles). Before, the bridges kept the smaller
# model's estimate drawn once: log p(y | k) came out -5.16, -11.56, -24.51
# against -5.13, -10.37, -16.93. other = TRUE: the likelihood exact, and an
# estimated factor the jump does not change (a ~ N(0, 1), integrate w,
# z = 1.5 ~ N(w, 1/2), w ~ N(a, 1/2): log p(z) = log N(1.5; 0, 2)), which
# the jump must carry, not draw again
tsmc_estimated = function(m, other = FALSE)
{
  lik = grep("y[i, j] ~ norm(mu[j], 1)", m$lines, fixed = TRUE)
  inner = if (other) m$lines[lik] else c("  integrate v with is(points = 3)",
                                        "  for (j in 1:k) for (i in 1:4) v[i, j] ~ norm(mu[j], 0.7071067811865476)",
                                        "  for (j in 1:k) for (i in 1:4) y[i, j] ~ norm(v[i, j], 0.7071067811865476)")
  extra = if (other) c("  a ~ norm(0, 1)", "  integrate w with is(points = 3)", "  w ~ norm(a, 0.7071067811865476)",
                       "  z ~ norm(w, 0.7071067811865476)") else NULL
  m$lines = c(m$lines[1:(lik - 1)], inner, extra, m$lines[(lik + 1):length(m$lines)])
  if (other)
  {
    m$lines = sub("^data \\{ y = ", "data { z = 1.5\n  y = ", m$lines)
    m$lines = sub("  sequence =", "  move ma = metropolis(norm_rw(a, 0.8))\n  sequence =", m$lines, fixed = TRUE)
    m$log_evidence = m$log_evidence + dnorm(1.5, 0, sqrt(2), log = TRUE)
  }
  m
}

test_that("models(…) with an estimated factor: the same run from the same seed", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(tsmc_estimated(tsmc_model("models(k, [1, 2, 3], transform = birth_death(k, [mu]))\n  target = cess(0.5)"))$lines, f)
  recipe = suppressMessages(ilike::compile(f))
  run = function() suppressMessages(ilike::SMC_with_MCMC(recipe, number_of_particles = 50, seed = 1))
  z = run()
  expect_identical(z, run())
  expect_true(all(is.finite(attr(z, "models")$log_evidence)))
})

# five seeds each with 2000 particles (up, down, rj, marginal routes, the
# carried factor): errors in log p(y | k) from -0.38 to +0.84, mean errors
# within 0.13
test_that("models(…) with an estimated factor: the evidences up, down, with the user's map, and with a factor the jump carries", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  cases = list(tsmc_estimated(tsmc_model("models(k, [1, 2, 3], transform = birth_death(k, [mu]))\n  target = cess(0.9)")),
               tsmc_estimated(tsmc_model("models(k, [3, 2, 1], transform = birth_death(k, [mu]), bridges = 10)\n  target = cess(0.9)")),
               tsmc_estimated(tsmc_model(paste0("models(k, [1, 2, 3], transform = ", tsmc_rj, ")\n  target = cess(0.9)"), cpp = tsmc_cpp())),
               tsmc_estimated(tsmc_model("models(k, [1, 2, 3], transform = birth_death(k, [mu]))\n  target = cess(0.9)"), other = TRUE))
  for (case in cases)
  {
    writeLines(case$lines, f)
    z = suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), number_of_particles = 2000, seed = 1))
    models = attr(z, "models")
    expect_lt(max(abs(models$log_evidence[order(models$k)] - case$log_evidence)), 0.6)
  }
})

# (U7 item 10) waste-free chains (Dau & Chopin 2022): TSMC keeps its
# generations whole, so it runs the waste-free move that keeps every chain
# state whole (dev/efficiency.md W2), and the transform at each model acts on
# the N chain states as on any generation. Five seeds each with 2000
# particles in 200 chains: mean errors in log p(y | k) within 0.05 up, down
# and with the user's map, and within 0.16 with an estimated likelihood
test_that("models(…) with waste-free chains: the same run from the same seed", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(tsmc_model("models(k, [1, 2, 3], transform = birth_death(k, [mu]))\n  target = cess(0.5)")$lines, f)
  recipe = suppressMessages(ilike::compile(f))
  run = function() suppressMessages(ilike::SMC_with_MCMC(recipe, number_of_particles = 60, waste_free_chains = 6, seed = 1))
  z = run()
  expect_identical(z, run())
  expect_true(all(is.finite(attr(z, "models")$log_evidence)))
})

test_that("models(…) with waste-free chains: the evidences up, down, with the user's map, and with an estimated factor", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  cases = list(tsmc_model("models(k, [1, 2, 3], transform = birth_death(k, [mu]))\n  target = cess(0.9)"),
               tsmc_model("models(k, [3, 2, 1], transform = birth_death(k, [mu]), bridges = 10)\n  target = cess(0.9)"),
               tsmc_model(paste0("models(k, [1, 2, 3], transform = ", tsmc_rj, ")\n  target = cess(0.9)"), cpp = tsmc_cpp()),
               tsmc_estimated(tsmc_model("models(k, [1, 2, 3], transform = birth_death(k, [mu]))\n  target = cess(0.9)")))
  for (case in cases)
  {
    writeLines(case$lines, f)
    z = suppressMessages(ilike::SMC_with_MCMC(suppressMessages(ilike::compile(f)), number_of_particles = 2000, waste_free_chains = 200, seed = 1))
    models = attr(z, "models")
    expect_lt(max(abs(models$log_evidence[order(models$k)] - case$log_evidence)), 0.6)
  }
})

# with births at the end the intermediate targets hold the new entries' density,
# whose gradient is not written: it stopped at the first birth
test_that("birth_death(..., at = end) with intermediate targets refuses moves with gradients when compiling", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  compiled = function(algorithm) {
    writeLines(c("data { y = [0.9, 1.2, 1.1] }", "model {", "  k ~ categorical([0.3, 0.3, 0.4])", "  x[1] ~ norm(0, 1)", "  for (j in 2:k) x[j] ~ norm(x[j - 1], 1)",
                 "  for (j in 1:k) y[j] ~ norm(x[j], 1)", "}", "algorithm a {", algorithm, "}"), f)
    suppressMessages(ilike::compile(f))
  }
  langevin = "  move g = metropolis_hastings(langevin(x, diag(3), 0.5))"
  walk = "  move g = metropolis(mvnorm_rw(x, diag(3)))"
  jump = "  move b = birth_death(k, [x], at = end, bridges = 3, kernel = g)"
  models = function(...) paste0("  sequence = models(k, [1, 2, 3], transform = birth_death(k, [x], at = end)", ..., ")")
  message_of = "move g uses gradients (langevin), which are not available yet at the intermediate targets"
  expect_error(compiled(c(langevin, jump)), message_of, fixed = TRUE)
  expect_error(compiled(c(langevin, models(", bridges = 2"))), message_of, fixed = TRUE)
  expect_error(compiled(c(langevin, models(), "  target = cess(0.9)")), message_of, fixed = TRUE)
  # without gradients, and without intermediate targets
  expect_error(compiled(c(walk, jump)), NA)
  expect_error(compiled(c(walk, models(", bridges = 2"))), NA)
  expect_error(compiled(c(langevin, models())), NA)
  expect_error(compiled(c(langevin, "  move b = birth_death(k, [x], at = end)")), NA)
})
