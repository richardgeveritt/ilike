# (dev/algorithms/abc.md QM-A recommendation 2) sbi(…, generator = cpp::h,
# noise = normal(d), random_numbers = rqmc): a simulation-based likelihood
# (a synthetic likelihood or a scoring rule) whose simulations' standard
# normals come from a scrambled Sobol' point set. The simulator here is an
# AR(1) series of length 10 driven by u, summarised by its mean, lag-1
# autocorrelation and log variance (the experiment E1/E3's simulator).

sbi_rqmc_model = function(rule, extra = "", noise = "normal(10)")
{
  # (a scoring rule's observations are the data's rows: one row of three summaries)
  y = if (grepl("^sl", rule)) "[0.1, 0.45, -1.1]" else "[[0.1, 0.45, -1.1]]"
  c(paste0("data { y = ", y, " }"), "model {", "  phi ~ unif(-0.9, 0.9)",
    paste0("  factor s = sbi(", rule, ", generator = cpp::h, noise = ", noise, extra, ", data = y)"), "}",
    "cpp {",
    "template <class T>",
    "std::vector<T> h(const ParametersT<T> &parameters, const arma::colvec &u)",
    "{",
    "  const size_t n = u.n_elem;",
    "  std::vector<T> x(n);",
    "  x[0] = T(u(0));",
    "  for (size_t t = 1; t < n; ++t) x[t] = parameters[\"phi\"][0] * x[t - 1] + u(t);",
    "  T mean = 0.0; for (size_t t = 0; t < n; ++t) mean += x[t]; mean = mean / double(n);",
    "  T v = 0.0, c = 0.0; for (size_t t = 0; t < n; ++t) v += (x[t] - mean) * (x[t] - mean);",
    "  for (size_t t = 1; t < n; ++t) c += (x[t] - mean) * (x[t - 1] - mean);",
    "  return std::vector<T>{mean, c / v, log(v / double(n - 1))};",
    "}",
    "arma::colvec draw_u(RandomNumberGenerator &rng) { return arma::colvec(rnorm(rng, 10)); }",
    "}")
}

test_that("sbi with quasi-random noise: repeatable, the default unchanged, and the refusals", {
  f = tempfile(fileext = ".ilike"); on.exit(unlink(f), add = TRUE)
  at = list(phi = 0.5)
  for (rule in c("sl(64)", "energy_score(64)")) {
    writeLines(sbi_rqmc_model(rule, ", random_numbers = rqmc"), f)
    r = ilike::compile(f)
    a = ilike::evaluate_log(r, parameters = at, seed = 1)
    expect_true(is.finite(a))
    expect_identical(ilike::evaluate_log(r, parameters = at, seed = 1), a)
    expect_false(identical(ilike::evaluate_log(r, parameters = at, seed = 2), a))
    writeLines(sbi_rqmc_model(rule), f)
    d = ilike::evaluate_log(ilike::compile(f), parameters = at, seed = 1)
    writeLines(sbi_rqmc_model(rule, ", random_numbers = independent"), f)
    expect_identical(ilike::evaluate_log(ilike::compile(f), parameters = at, seed = 1), d)
  }
  writeLines(sbi_rqmc_model("sl(64)", ", random_numbers = rqmc", noise = "cpp::draw_u"), f)
  expect_error(ilike::compile(f), "the noise must be ilike's own", fixed = TRUE)
  writeLines(sbi_rqmc_model("sl(64)", noise = "normal(0)"), f)
  expect_error(ilike::compile(f), "a whole number of at least 1", fixed = TRUE)
  writeLines(sbi_rqmc_model("sl(64, parallel = true)", ", random_numbers = rqmc"), f)
  expect_error(ilike::compile(f), "not available with parallel = true", fixed = TRUE)
})

test_that("sbi with quasi-random noise: less variable estimates", {
  skip_on_cran() # 800 estimates
  f = tempfile(fileext = ".ilike"); on.exit(unlink(f), add = TRUE)
  spread = function(rule, extra) {
    writeLines(sbi_rqmc_model(rule, extra), f)
    var(sapply(1:200, function(s) ilike::evaluate_log(ilike::compile(f), parameters = list(phi = 0.5), seed = s)))
  }
  # (measured in E1/E3 on this simulator with M = 64: about 2 for SL, about 6 for the energy score)
  expect_lt(spread("sl(64)", ", random_numbers = rqmc"), spread("sl(64)", "") / 1.3)
  expect_lt(spread("energy_score(64)", ", random_numbers = rqmc"), spread("energy_score(64)", "") / 2)
})
