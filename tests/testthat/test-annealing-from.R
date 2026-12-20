# (dev/algorithms/kalman.md QM-7) sequence = annealing(power, schedule,
# factors = [f], from = [e]): the factors in from are raised to 1 - power, so
# the path goes from prior x e to prior x f. The use: from an ensemble Kalman
# likelihood's (eMCMC) posterior to the particle filter's (pseudo-marginal),
# correcting the ensemble filter's bias, with the evidence.

annealing_from_files = function(d, n = 20)
{
  inner = readLines(rqmc_ar1_file(d, n = n))
  y = inner[1]
  inner = sub("matrix = 0.7", "matrix = cpp::transition_matrix", inner[-1], fixed = TRUE)
  writeLines(c(inner, "cpp {", "arma::mat transition_matrix(const Parameters &parameters) { arma::mat A(1, 1); A(0, 0) = parameters[\"a\"][0]; return A; }", "}"),
             file.path(d, "inner.ilike"))
  function(factors, algorithm = character(0)) {
    f = file.path(d, "outer.ilike")
    writeLines(c("import \"inner.ilike\" as inner", y, "model {", "  a ~ unif(-1, 1)", factors, "}", algorithm), f)
    f
  }
}

smc_section = function(sequence, particles = 500)
  c("algorithm smc {", paste0("  particles = ", particles), "  move m = metropolis(norm_rw(a, 0.1))", paste0("  sequence = ", sequence), "}")

test_that("annealing(…, from = [...]): the refusals", {
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  outer = annealing_from_files(d)
  two = c("  factor e = enkf(inner, ensemble_members = 5, shifter = sqrt)", "  factor f = pf(inner, particles = 10)")
  expect_error(ilike::SMC_with_MCMC(ilike::compile(outer(two, smc_section("annealing(power, [0, 1], from = [e])", 20))), seed = 1),
               "from needs the factors annealed in", fixed = TRUE)
  expect_error(ilike::SMC_with_MCMC(ilike::compile(outer(two, smc_section("annealing(power, [0, 1], factors = [f, e], from = [e])", 20))), seed = 1),
               "is in both lists", fixed = TRUE)
  expect_error(ilike::compile(outer(two, smc_section("parameter(epsilon, [1, 0.5], from = [e])", 20))),
               "from = [...] is an option of sequence = annealing", fixed = TRUE)
  expect_error(ilike::compile(outer(two, smc_section("annealing(power, [0, 1], factors = [f], from = [g])", 20))),
               "no factor called g", fixed = TRUE)
})

test_that("annealing from an ensemble Kalman likelihood to a particle filter's: the exact posterior and evidence", {
  skip_on_cran() # a quadrature and an SMC with a filter at each particle
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  outer = annealing_from_files(d)
  # the exact posterior mean and evidence by quadrature with the Kalman filter
  k = ilike::compile(outer("  factor f = kf(inner)"))
  grid = seq(-0.999, 0.999, length = 801)
  l = sapply(grid, function(a) ilike::evaluate_log(k, parameters = list(a = a)))
  w = exp(l - max(l))
  exact_mean = sum(grid * w) / sum(w)
  exact_log_z = log(sum(w) * diff(grid[1:2])) + max(l)
  r = ilike::compile(outer(c("  factor e = enkf(inner, ensemble_members = 5, shifter = sqrt)", "  factor f = pf(inner, particles = 100)"),
                           smc_section("annealing(power, [0, 0.25, 0.5, 0.75, 1], factors = [f], from = [e])")))
  old = setwd(d); on.exit(setwd(old), add = TRUE)
  log_z = ilike::SMC_with_MCMC(r, results_name = "bridge", seed = 1)
  o = ilike::load_smc_output("bridge")
  o = o[(o$ParameterName == "a") & (o$Target == max(o$Target)), ]
  v = exp(o$LogWeight - max(o$LogWeight))
  # (measured: 0.804 to 0.819 over three seeds, exact 0.809; the 5-member
  # filter alone 0.78; log Z -33.64 to -33.75, exact -33.80, plain SMC on the
  # exact Kalman likelihood -33.72 to -33.77)
  expect_equal(sum(o$Value * v) / sum(v), exact_mean, tolerance = 0.02)
  expect_lt(abs(as.numeric(log_z) - exact_log_z), 0.25)
})
