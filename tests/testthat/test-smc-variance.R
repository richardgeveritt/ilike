# (LW, dev/algorithms/smc.md) Lee & Whiteley's single-run estimate of
# var(Zhat)/Z^2, returned as attributes of IS(), SMC_with_MCMC and PF:
# relative_variance (NA after resampling by a scheme other than multinomial,
# LW-Q5), distinct_ancestors, and variance_note.

lw_smc_file = function(dir, extra = "", name = "smc")
{
  f = file.path(dir, paste0(name, ".ilike"))
  writeLines(c("data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 0.3)", "}",
               "algorithm smc {", "  move m = metropolis(norm_rw(theta, 0.5))", "  termination = iterations(2)",
               "  sequence = annealing(power, [0, 0.05, 0.2, 0.5, 1])", extra, "}"), f)
  f
}

lw_pf_file = function(dir, extra = "")
{
  inner = readLines(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"))
  inner = sub("algorithm filter { particles = 500 }", paste0("algorithm filter {\n", extra, "\n}"), inner, fixed = TRUE)
  f = file.path(dir, "pf.ilike")
  writeLines(c("data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }", inner), f)
  f
}

# the final generation's normalised weights, from the written output
lw_final_weights = function(dir, name)
{
  o = load_smc_output(file.path(dir, name))
  last = o[o$Target == max(o$Target), ]
  last = last[last$Iteration == max(last$Iteration), ]
  last = last[!duplicated(last$Particle), ]
  w = exp(last$LogWeight - max(last$LogWeight))
  w/sum(w)
}

test_that("the variance estimate: importance sampling's formula without resampling, notes, and which samplers carry it", {
  dir = tempfile("lw"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  r = suppressMessages(compile(lw_smc_file(dir)))
  N = 200

  # importance sampling: every point its own ancestor, (N sum W^2 - 1)/(N - 1)
  x = suppressMessages(IS(r, number_of_importance_points = N, seed = 1, results_name = "o1", results_path = dir))
  W = lw_final_weights(dir, "o1")
  expect_equal(attr(x, "relative_variance"), (N*sum(W^2) - 1)/(N - 1), tolerance = 1e-8)
  expect_identical(attr(x, "distinct_ancestors"), as.double(N))
  expect_null(attr(x, "variance_note"))

  # an SMC run that never resamples is the same formula on its final weights
  r0 = suppressMessages(compile(lw_smc_file(dir, "  resampling = ess(0)", "smc0")))
  x = suppressMessages(SMC_with_MCMC(r0, number_of_particles = N, seed = 1, results_name = "o2", results_path = dir))
  W = lw_final_weights(dir, "o2")
  expect_equal(attr(x, "relative_variance"), (N*sum(W^2) - 1)/(N - 1), tolerance = 1e-8)
  expect_identical(attr(x, "distinct_ancestors"), as.double(N))
  expect_null(attr(x, "variance_note"))

  # multinomial resampling at every step: inside the theory, no note
  rm = suppressMessages(compile(lw_smc_file(dir, "  resampling = ess(1)\n  resampling_scheme = multinomial", "smcm")))
  x = suppressMessages(SMC_with_MCMC(rm, number_of_particles = N, seed = 1))
  expect_true(is.finite(attr(x, "relative_variance")))
  expect_true(attr(x, "distinct_ancestors") >= 1 && attr(x, "distinct_ancestors") <= N)
  expect_null(attr(x, "variance_note"))
  # so are waste-free chains, when they draw their chains' starts multinomially
  x = suppressMessages(SMC_with_MCMC(rm, number_of_particles = N, waste_free_chains = 20, seed = 1))
  expect_true(is.finite(attr(x, "relative_variance")))
  expect_null(attr(x, "variance_note"))

  # resampling only when the ESS is low: the value, with a note
  re = suppressMessages(compile(lw_smc_file(dir, "  resampling = ess(0.5)\n  resampling_scheme = multinomial", "smce")))
  x = suppressMessages(SMC_with_MCMC(re, number_of_particles = N, seed = 1))
  expect_true(is.finite(attr(x, "relative_variance")))
  expect_match(attr(x, "variance_note"), "resampled at some steps only", fixed = TRUE)

  # the default scheme (stratified): far too small, so NA with a note; the
  # number of ancestors is still given
  x = suppressMessages(SMC_with_MCMC(r, number_of_particles = N, seed = 1))
  expect_true(is.na(attr(x, "relative_variance")))
  expect_match(attr(x, "variance_note"), "resampling_scheme = multinomial", fixed = TRUE)
  expect_true(attr(x, "distinct_ancestors") >= 1)
  # and for waste-free chains, whose starts are drawn by the same scheme
  x = suppressMessages(SMC_with_MCMC(r, number_of_particles = N, waste_free_chains = 20, seed = 1))
  expect_true(is.na(attr(x, "relative_variance")))
  expect_match(attr(x, "variance_note"), "resampling_scheme = multinomial", fixed = TRUE)

  # the particle filter returns it too; marginal SMC does not (its weights
  # depend on the whole previous generation, outside any theory)
  p = suppressMessages(compile(lw_pf_file(dir, "  particles = 50\n  resampling_scheme = multinomial")))
  x = PF(p, number_of_particles = 50, constants = list(a = 0.7), seed = 1)
  expect_true(is.finite(attr(x, "relative_variance")))
  y = suppressMessages(compile(system.file("extdata", "lang_marginal_smc.ilike", package = "ilike")))
  z = suppressMessages(SMC_marginal(y, algorithm = "fixed", number_of_particles = 20, seed = 1))
  expect_null(attr(z, "relative_variance"))
})

# Lee & Whiteley's Theorem 1(1): with multinomial resampling at every step,
# E[Zhat^2 V] = var(Zhat) exactly, for any number of particles. Checked over
# replicates for SMC with MCMC moves, for waste-free chains (each chain one
# unit, dev/algorithms/smc.md LW item 4) and for a particle filter.
test_that("the variance estimate is unbiased for var(Zhat) with multinomial resampling at every step", {
  skip_on_cran()
  dir = tempfile("lw"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  R = 2000
  check = function(run) {
    z = numeric(R); v = numeric(R)
    for (k in 1:R) { x = run(k); z[k] = exp(as.numeric(x)); v[k] = attr(x, "relative_variance") }
    e = z^2*v
    # the difference against its Monte Carlo error (the two are correlated:
    # their difference, replicate by replicate, has this standard error)
    d = e - (z - mean(z))^2*R/(R - 1)
    c(ratio = mean(e)/var(z), z = abs(mean(d))/(sd(d)/sqrt(R)))
  }
  rm = suppressMessages(compile(lw_smc_file(dir, "  resampling = ess(1)\n  resampling_scheme = multinomial", "smcm")))
  smc = check(function(k) suppressMessages(SMC_with_MCMC(rm, number_of_particles = 20, seed = k)))
  wf = check(function(k) suppressMessages(SMC_with_MCMC(rm, number_of_particles = 20, waste_free_chains = 5, seed = k)))
  # (with 10 particles the replicates' estimate of var(Zhat) is itself too
  # heavy-tailed for a 15% check in 2000 runs)
  p = suppressMessages(compile(lw_pf_file(dir, "  particles = 50\n  resampling = ess(1)\n  resampling_scheme = multinomial")))
  pf = check(function(k) PF(p, number_of_particles = 50, constants = list(a = 0.7), seed = k))
  for (one in list(smc, wf, pf)) {
    expect_lt(one[["z"]], 3.5)
    expect_equal(one[["ratio"]], 1, tolerance = 0.15)
  }
})
