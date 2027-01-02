# write_algorithm(): nested sampling and sequences of models. The stored runs are
# recomputed from the formulas in the text.

in_sequence_folder = function(lines, body)
{
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  writeLines(lines, "m.ilike")
  suppressMessages(body("m.ilike"))
}

# --- nested sampling ---

nested_y = c(0.8, 1.6, 0.3, 1.1, 2.0)
nested_model = function(..., sequence = "nested_sampling(l)", adapt = "", resampling = NULL)
  c("data { y = [0.8, 1.6, 0.3, 1.1, 2.0] }", "model {", "  theta ~ norm(0, 1)", "  for (i in 1:5) y[i] ~ norm(theta, 1)", "}", "algorithm s {",
    paste0("  move = metropolis(norm_rw(theta, 0.5)", adapt, ")"), paste0("  sequence = ", sequence), if (!is.null(resampling)) paste0("  resampling = ", resampling), ..., "}")

test_that("nested sampling: the levels, what is kept, the end and the evidence", {
  l = function(theta) vapply(theta, function(x) sum(dnorm(nested_y, x, 1, log = TRUE)), numeric(1))
  recompute = function(o, z, b, P, below, epsilon = NULL, alpha = NULL, start = -1e6)
  {
    W = rep(1/P, P)
    log_Z = 0
    kept = list()
    E = 0
    last = max(o$Target)
    expect_length(b, last)
    for (t in seq_len(last))
    {
      g = o[o$Target == t, ]
      value = l(g$theta_1)
      out = value < b[t]
      if (!is.null(alpha))
      {
        # enough are left, and would not be without the lowest of them (up to the particle at the level)
        cess = function(keep) P*sum(W[keep])
        left = value >= b[t] - 1e-6
        expect_gte(cess(left), alpha*P - 1e-9)
        expect_lt(cess(left & (value > min(value[left & (W > 0)]) + 1e-6)), alpha*P)
        out = exp(g$LogWeight) == 0
        expect_true(all(value[out] < b[t] + 1e-6) && all(value[!out] > b[t] - 1e-6))
      }
      V = exp(log_Z)*W*exp(value)
      kept[[t]] = data.frame(theta = g$theta_1, l = value, V = V, step = rep(t, P))[out & (W > 0), ]
      E = E + sum(V[out])
      R = sum(V[!out])
      log_Z = log_Z + log(sum(W[!out]))
      W = ifelse(out, 0, W)/sum(W[!out])
      expect_equal(exp(g$LogWeight), W, tolerance = 1e-6)
      if (!is.null(epsilon))
        expect_identical(R/(R + E) <= epsilon, t == last)
      if ((t < last) && (1/sum(W^2) < below*P))
        W = rep(1/P, P)
    }
    kept[[last + 1]] = data.frame(theta = g$theta_1, l = value, V = exp(log_Z)*W*exp(value), step = rep(last + 1, P))[W > 0, ]
    kept = do.call(rbind, kept)
    expect_equal(as.numeric(z), log(sum(kept$V)), tolerance = 1e-8)
    expect_equal(attr(z, "log_prior_mass"), log_Z, tolerance = 1e-8)
    s = attr(z, "nested_sample")
    expect_equal(as.vector(s$points$theta), kept$theta, tolerance = 1e-8)
    expect_equal(s$log_weight, log(kept$V), tolerance = 1e-6)
    expect_equal(s$step, kept$step)
    power = ilike::nested_sampling_weights(z, beta = 0.5)
    expect_equal(unname(attr(power, "log_evidence")), log(sum(kept$V*exp(-0.5*kept$l))), tolerance = 1e-6)
  }
  in_sequence_folder(nested_model("  target = cess(0.4)", "  termination = remaining(1e-2)", "  termination = iterations(3)", resampling = "ess(0.5)"), function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = 100), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    expect_match(text, "with the weight $V = \\hat{Z} \\, W_{i} \\, e^{\\ell\\left(X_{i}\\right)}$, and add these weights to $\\hat{E}$", fixed = TRUE)
    expect_match(text, "The run also ends when $R / \\left(R + \\hat{E}\\right) \\le 0.01$", fixed = TRUE)
    expect_match(text, "The result is $\\log \\hat{E}$", fixed = TRUE)
    z = ilike::SMC(file, number_of_particles = 100, seed = 2, results_name = "r", smc_iterations_to_store = 100)
    recompute(ilike::load_smc_output("r", wide = TRUE), z, attr(z, "levels"), 100, 0.5, 1e-2, 0.4)
    # the second run, on the first's levels
    text = ilike::write_algorithm(SMC(file, number_of_particles = 100, unbiased = TRUE), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    expect_match(text, "## The second run", fixed = TRUE)
    expect_match(text, "$\\hat{E}$ is an unbiased estimate of the evidence", fixed = TRUE)
    u = ilike::SMC(file, number_of_particles = 100, seed = 2, unbiased = TRUE)
    expect_equal(attr(u, "log_evidence_adaptive"), as.numeric(z))
    expect_equal(attr(u, "levels"), attr(z, "levels"))
  })
  # levels that are given
  in_sequence_folder(nested_model(sequence = "nested_sampling(l, [-100, -10, -7, -6.5])"), function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = 100), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    expect_false(grepl("The run also ends", text, fixed = TRUE))
    z = ilike::SMC(file, number_of_particles = 100, seed = 2, results_name = "r", smc_iterations_to_store = 100)
    recompute(ilike::load_smc_output("r", wide = TRUE), z, c(-10, -7, -6.5), 100, 1)
  })
  # adapted moves; what stops
  in_sequence_folder(nested_model("  target = cess(0.4)", "  termination = remaining(1e-2)", adapt = ", smc_adapt = gaussian(2.38)"), function(file)
    expect_match(ilike::write_algorithm(SMC(file, number_of_particles = 100, unbiased = TRUE), format = "markdown"), "so it is not exactly so", fixed = TRUE))
  in_sequence_folder(nested_model("  target = cess(0.4)"), function(file)
  {
    expect_error(ilike::SMC(file, number_of_particles = 100), "needs a termination")
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 100)), "needs a termination")
  })
  in_sequence_folder(nested_model("  target = cess(0.4)", "  termination = remaining(1e-2)", sequence = "annealing(p, [0, 1])"), function(file)
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 100)), "is the stopping rule of sequence = nested_sampling"))
})

# --- a sequence of models ---

jump_Y = matrix(c(0.1, 1.2, 0.9, 0.4, 1.3, 0.2, 0.7, -0.4, 0.6), 3)
jump_prior = c(0.5, 0.3, 0.2)
jump_model = function(sequence, ..., cpp = NULL)
  c(paste0("data { y = [", paste(apply(jump_Y, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "] }"), "model {",
    "  k ~ categorical([0.5, 0.3, 0.2])", "  for (j in 1:k) mu[j] ~ norm(0, 1)", "  for (j in 1:k) for (i in 1:3) y[i, j] ~ norm(mu[j], 1)", "}", cpp,
    "algorithm s {", "  for (j in 1:3) move w = metropolis(norm_rw(mu[j], 0.7))", "  resampling = ess(0.8)", paste0("  sequence = ", sequence), ..., "}")
# u = the new entry less half the one before it, u ~ N(0.3 mu[k], 1), and the map's determinant
jump_cpp = c("cpp {",
  "Parameters draw_u(RandomNumberGenerator &rng, const Parameters &p, const Data &d) { Parameters u; int k = (int)p[\"k\"][0]; if (p[\"k_proposed\"][0] > k) u[\"u\"] = arma::mat(1, 1, arma::fill::value(rnorm(rng, 0.3 * p[\"mu\"][k - 1], 1.0))); return u; }",
  "double log_u(const Parameters &p, const Data &d) { int k = (int)p[\"k\"][0]; if (p[\"k_proposed\"][0] > k) return dnorm(p[\"u\"][0], 0.3 * p[\"mu\"][k - 1], 1.0); return 0.0; }",
  "Parameters jump(const Parameters &p, const Data &d) { Parameters out; arma::mat mu = p[\"mu\"]; int k = (int)p[\"k\"][0];",
  "  if (p[\"k_proposed\"][0] > k) mu(k) = 2.0 * p[\"u\"][0] + 0.5 * mu(k - 1); else out[\"u\"] = arma::mat(1, 1, arma::fill::value(0.5 * (mu(k - 1) - 0.5 * mu(k - 2))));",
  "  out[\"mu\"] = mu; return out; }",
  "double log_j(const Parameters &p, const Data &d) { return (p[\"k_proposed\"][0] > p[\"k\"][0]) ? std::log(2.0) : -std::log(2.0); }", "}")
jump_log_pi = function(m) log(jump_prior[length(m)]) + sum(dnorm(m, 0, 1, log = TRUE)) + sum(dnorm(jump_Y[, seq_along(m)], rep(m, each = 3), 1, log = TRUE))

# the values of mu at a stored target, with the entries after the first k as they are in the file
raw_mu = function(name, t)
{
  skip_if_not_installed("hdf5r")
  h = hdf5r::H5File$new(file.path(name, "ilike_smc", "output.h5"), "r")
  on.exit(h$close_all())
  names = h$attr_open("variable_names")$read()
  size = as.numeric(h$attr_open("variable_sizes")$read())
  columns = rep(names, size)
  t(h[[paste0("iteration/", t)]][["vector_points"]]$read())[, columns == "mu", drop = FALSE]
}

# smaller(z): the logs of the terms of the smaller model at a point z of the larger one, one per way
# of making the jump; "conditional" with several: each particle's weights are those of one of them
check_models = function(sequence, models, smaller, marginal = FALSE, kind = "last", cpp = NULL, particles = 60, target = NULL)
{
  in_sequence_folder(jump_model(sequence, target, cpp = cpp), function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = particles), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    z = ilike::SMC(file, number_of_particles = particles, seed = 4, results_name = "r", smc_iterations_to_store = 200)
    o = ilike::load_smc_output("r", wide = TRUE)
    s_of = function(t) as.numeric(sub(".*ilike_tsmc_s=([0-9.e-]+);.*", "\\1", o$TargetParameters[o$Target == t][1]))
    W = rep(1/particles, particles)
    log_Z = before = 0
    at_models = numeric(length(models))
    checked = 0
    for (t in seq_len(max(o$Target)))
    {
      g = o[o$Target == t, ]
      s = s_of(t)
      i = ceiling(s - 1e-6) - 1
      mu = raw_mu("r", t)
      z_t = g$NormalisingConstant[1]
      up = (i == 0) || (models[i + 1] > models[i])
      ends = abs(s - i - 1) < 1e-6
      n = if (i == 0) models[1] else max(models[i + 0:1])
      expect_true(all(g$k_1 == (if ((i == 0) || up || ends) models[i + 1] else n)))
      step = s - (if (abs(before - round(before)) < 1e-6) round(before) else before)
      log_w = if (i == 0) step*apply(mu, 1, function(m) sum(dnorm(jump_Y[, 1:n], rep(m[1:n], each = 3), 1, log = TRUE)))
      else
      {
        ratio = lapply(seq_len(particles), function(p) { m = mu[p, 1:n]; terms = smaller(m); (if (up) 1 else -1)*step*(jump_log_pi(m) - (if (marginal) log(mean(exp(terms))) else terms)) })
        # (once an entry other than the last is removed, the point before that is not in the file)
        if (!up && ends && (kind == "any")) NULL else if (marginal || (length(ratio[[1]]) == 1)) unlist(ratio) else
        {
          found = log(exp(g$LogWeight)/W) + z_t - log_Z
          unlist(lapply(seq_len(particles), function(p) ratio[[p]][which.min(abs(ratio[[p]] - found[p]))]))
        }
      }
      if (!is.null(log_w))
      {
        checked = checked + 1
        v = W*exp(log_w)
        expect_equal(z_t, log_Z + log(sum(v)), tolerance = 1e-4)
        expect_equal(exp(g$LogWeight), v/sum(v), tolerance = 1e-4) # (s has 6 digits in the file)
      }
      W = exp(g$LogWeight)
      log_Z = z_t
      before = s
      if (ends)
        at_models[i + 1] = log_Z
      if (1/sum(W^2) < 0.8*particles)
        W = rep(1/particles, particles)
    }
    table = attr(z, "models")
    p = jump_prior[models]
    expect_equal(as.numeric(z), log_Z, tolerance = 1e-6)
    expect_equal(table$log_evidence, at_models + log(p[1]) - log(p), tolerance = 1e-5)
    expect_equal(table$probability, exp(at_models)/sum(exp(at_models)), tolerance = 1e-5)
    list(text = as.character(text), checked = checked)
  })
}
last_entry = function(z) { n = length(z); jump_log_pi(z[-n]) + dnorm(z[n], 0, 1, log = TRUE) }
any_entry = function(z) vapply(seq_along(z), function(j) jump_log_pi(z[-j]) + dnorm(z[j], 0, 1, log = TRUE), numeric(1))
by_map = function(z) { n = length(z); u = 0.5*(z[n] - 0.5*z[n - 1]); jump_log_pi(z[-n]) + dnorm(u, 0.3*z[n - 1], 1, log = TRUE) - log(2) }
rj_text = "rj(k, [mu], auxiliary = cpp::draw_u, log_auxiliary = cpp::log_u, map = cpp::jump, log_jacobian = cpp::log_j)"

test_that("a sequence of models: births", {
  skip_on_cran()
  r = check_models("models(k, [1, 2, 3], transform = birth_death(k, [mu]), bridges = 2, routes = marginal)", 1:3, any_entry, marginal = TRUE)
  expect_equal(r$checked, 9)
  expect_match(r$text, "\\left[\\frac{1}{n} \\sum_{j = 1}^{n} \\pi\\left(n - 1, z_{-j}\\right) \\, p\\left(z_{j}\\right)\\right]^{1 - \\sigma}", fixed = TRUE)
  expect_match(r$text, "$m_{1}, \\ldots, m_{3}$ are $1, 2, 3$", fixed = TRUE)
  expect_false(grepl("A death", r$text, fixed = TRUE))
  r = check_models("models(k, [1, 2, 3], transform = birth_death(k, [mu]), bridges = 2)", 1:3, any_entry)
  expect_match(r$text, "$j$ is part of the particle", fixed = TRUE)
  check_models("models(k, [1, 2, 3], transform = birth_death(k, [mu]), routes = marginal)", 1:3, any_entry, marginal = TRUE, target = "  target = cess(0.9)")
})

test_that("a sequence of models: deaths, both ways, and a map of the file", {
  skip_on_cran()
  # (at the end of a transition down the entry removed is not in the file: 3 + 2*2 targets)
  r = check_models("models(k, [3, 2, 1], transform = birth_death(k, [mu]), bridges = 2, routes = marginal)", 3:1, any_entry, marginal = TRUE, kind = "any")
  expect_equal(r$checked, 7)
  expect_match(r$text, "draw $j$ with probability proportional to its term in the average", fixed = TRUE)
  check_models("models(k, [3, 2, 1], transform = birth_death(k, [mu]), bridges = 2)", 3:1, any_entry, kind = "any")
  r = check_models(paste0("models(k, [2, 3, 2, 1], transform = ", rj_text, ", bridges = 2)"), c(2, 3, 2, 1), by_map, cpp = jump_cpp)
  expect_equal(r$checked, 12)
  expect_match(r$text, "If $m_{i + 1} < m_{i}$, draw $u$ for each particle", fixed = TRUE)
  expect_match(r$text, "If $s_{t} = i + 1$ is the end of a transition with $m_{i + 1} < m_{i}$, make the jump", fixed = TRUE)
})

test_that("sequences of models: what is not written out, and what stops", {
  in_sequence_folder(jump_model("models(k, [1, 2], transform = birth_death(k, [mu]))"), function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = 10, estimator = "path"), format = "markdown")
    expect_match(text, "they are not written out with an estimate of the evidence by path sampling, over a sequence of models", fixed = TRUE)
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 10, unbiased = TRUE)), "unbiased = TRUE needs sequence = nested_sampling")
    expect_error(ilike::write_algorithm(SMC(file, number_of_particles = 10, weighting = "marginal")), "sequence = models")
  })
})

test_that("the LaTeX of these sequences compiles", {
  skip_on_cran()
  skip_if(Sys.which("pdflatex") == "")
  compiles = function(lines, ...)
    in_sequence_folder(lines, function(file)
    {
      ilike::write_algorithm(SMC(file, number_of_particles = 10, ...), file = "a.tex", standalone = TRUE)
      expect_equal(system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", "a.tex"), stdout = FALSE, stderr = FALSE), 0)
    })
  compiles(nested_model("  target = cess(0.4)", "  termination = remaining(1e-2)"), unbiased = TRUE)
  compiles(jump_model("models(k, [3, 2, 1], transform = birth_death(k, [mu]), routes = marginal)"))
  compiles(jump_model(paste0("models(k, [2, 3, 2], transform = ", rj_text, ")"), cpp = jump_cpp))
  compiles(readLines(system.file("extdata", "tsmc_galaxy.ilike", package = "ilike")))
})
