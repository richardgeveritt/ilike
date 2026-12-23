test_that("IS with synthetic likelihood and ABC likelihoods gives the evidence and posterior", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally

  kinds = c("sl", "gaussian_abc", "euclidean_uniform_abc", "lp_uniform_abc")
  on.exit(for (k in kinds) unlink(paste("sbi_is_", k, sep=""), recursive=TRUE), add=TRUE)

  for (k in kinds)
  {
    truth = sbi_truth(k)
    name = paste("sbi_is_", k, sep = "")
    z = run_is_fixture(paste("test_sbi_", k, ".ilike", sep = ""), name)
    expect_equal(z, unname(truth["log_evidence"]), tolerance = 0.05)
    o = ilike::load_smc_output(name)
    w = exp(o$LogWeight - max(o$LogWeight)); w = w/sum(w)
    m = sum(w*o$Value)
    expect_equal(m, unname(truth["mean"]), tolerance = 0.1)
    expect_equal(sum(w*(o$Value - m)^2), unname(truth["var"]), tolerance = 0.1)
  }
})

test_that("pseudo-marginal MCMC with simulation-based likelihoods targets the posterior", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally

  kinds = c("sl", "gaussian_abc")
  on.exit(for (k in kinds) unlink(paste("sbi_mcmc_", k, sep=""), recursive=TRUE), add=TRUE)

  for (k in kinds)
  {
    truth = sbi_truth(k)
    o = run_mcmc_fixture(paste("test_sbi_", k, ".ilike", sep = ""), "test_m_proposal_norm_rw.ilike",
                         paste("sbi_mcmc_", k, sep = ""), list(theta = 1))
    expect_equal(mean(o$Value), unname(truth["mean"]), tolerance = 0.1)
    expect_equal(var(o$Value), unname(truth["var"]), tolerance = 0.15)
  }
})

# (C2960) several estimators that keep their summarised data: the list of these grew by moving its elements, so that all
# but the last few estimators read freed memory (a crash, or "variable 'y' not found")
test_that("several synthetic likelihoods and scoring rules with summaries in one model", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  name = "sbi_several"
  on.exit(unlink(c(f, name), recursive = TRUE))
  sl = "sl(20), simulate = cpp::simulate_y, data = y, summaries = cpp::summaries"
  score = "energy_score(20), simulate = cpp::simulate_y, data = y, summaries = cpp::summaries"
  methods = c(sl, sl, score, sl, score, sl)
  writeLines(c("data { y = [[1.3, 0.2, 0.9, 1.7, 0.4]] }", "model {", "  theta ~ norm(0, 3)", paste0("  factor f", 1:6, " = sbi(", methods, ")"), "}", "cpp {",
    "Data simulate_y(RandomNumberGenerator &rng, const Parameters &parameters)", "{", "  arma::mat y(1, 5);", "  for (arma::uword i = 0; i < 5; ++i) y[i] = rnorm(rng, parameters[\"theta\"][0], 1.0);", "  return Data(\"y\", y);", "}",
    "Data summaries(const Data &data)", "{", "  return Data(\"y\", arma::mat(1, 1, arma::fill::value(arma::mean(arma::vectorise(data[\"y\"])))));", "}", "}"), f)
  r = suppressMessages(ilike::compile(f))
  # (each factor's average over 100 estimates: the same for the same method)
  values = vapply(1:6, function(k) mean(vapply(1:100, function(seed) ilike::evaluate_log(r, parameters = list(theta = 0.6), index = k + 1, seed = seed), 1)), 1)
  expect_lt(max(abs(values[c(1, 2, 4, 6)] - dnorm(0.9, 0.6, sqrt(1 / 5), log = TRUE))), 0.15)
  expect_lt(abs(values[5] - values[3]), 0.1)
  z = suppressMessages(ilike::IS(r, number_of_importance_points = 200, seed = 1, results_name = name, progress = FALSE))
  expect_true(is.finite(as.numeric(z)))
})
