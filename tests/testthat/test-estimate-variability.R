# estimate_variability (dev/algorithms/kalman.md QM-10 stage 6, checklist
# item 2; Sherlock 2024, arXiv 2411.10785): the relative variance of an
# estimate at one point, and the factor by which to scale the estimated
# factor's size to bring it, or the sd of the log estimate, to a target.

test_that("estimate_variability: a synthetic likelihood's spread, repeatable, and its refusals", {
  m = ilike::compile(system.file("extdata", "lang_sbi_sl.ilike", package = "ilike"))
  a = ilike::estimate_variability(m, parameters = list(theta = 1), replicates = 20, seed = 3)
  expect_length(a$log_estimates, 20)
  expect_equal(a$sd, sd(a$log_estimates))
  w = exp(a$log_estimates - max(a$log_estimates))
  expect_equal(a$relative_variance, var(w) / mean(w)^2)
  expect_equal(a$scale, max(log(1 + a$relative_variance), a$sd^2) / log(1.5 + 1))
  expect_identical(ilike::estimate_variability(m, parameters = list(theta = 1), replicates = 20, seed = 3), a)
  expect_equal(ilike::estimate_variability(m, parameters = list(theta = 1), replicates = 20, seed = 3, target = 3)$scale,
               max(log(1 + a$relative_variance), a$sd^2) / log(1 + 3))
  # the older rule: the standard deviation of the log estimate, target 1.2
  l = ilike::estimate_variability(m, parameters = list(theta = 1), replicates = 20, seed = 3, criterion = "log_sd")
  expect_equal(l$scale, (a$sd / 1.2)^2)
  expect_identical(c(l$criterion, a$criterion), c("log_sd", "relative_variance"))
  expect_identical(c(l$target, a$target), c(1.2, 1.5))
  expect_equal(ilike::estimate_variability(m, parameters = list(theta = 1), replicates = 20, seed = 3, criterion = "log_sd", target = 1)$scale,
               a$sd^2)
  # the prior alone is not estimated: no spread, no scale
  p = ilike::estimate_variability(m, parameters = list(theta = 1), replicates = 5, index = 1, seed = 3)
  expect_equal(p$relative_variance, 0)
  expect_true(is.na(p$scale))
  expect_error(ilike::estimate_variability(m, parameters = list(theta = 1), replicates = 1), "at least 2", fixed = TRUE)
  expect_error(ilike::estimate_variability(m, parameters = list(theta = 1), target = 0), "positive", fixed = TRUE)
  expect_error(ilike::estimate_variability(m, parameters = list(theta = 1), criterion = "ess"), "should be one of")
})

test_that("estimate_variability's scale brings a particle filter's relative variance to the target", {
  skip_on_cran()
  d = tempfile(); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  inner = readLines(rqmc_ar1_file(d))
  y = inner[1]
  inner = sub("matrix = 0.7", "matrix = cpp::transition_matrix", inner[-1], fixed = TRUE)
  writeLines(c(inner, "cpp {", "arma::mat transition_matrix(const Parameters &parameters) { arma::mat A(1, 1); A(0, 0) = parameters[\"a\"][0]; return A; }", "}"),
             file.path(d, "inner.ilike"))
  outer = function(particles) {
    f = file.path(d, paste0("outer", particles, ".ilike"))
    writeLines(c("import \"inner.ilike\" as inner", y, "model {", "  a ~ unif(-1, 1)",
                 paste0("  factor filter = pf(inner, particles = ", particles, ")"), "}"), f)
    ilike::compile(f)
  }
  small = ilike::estimate_variability(outer(8), parameters = list(a = 0.7), replicates = 200, seed = 1)
  expect_gt(small$scale, 1)
  bigger = ilike::estimate_variability(outer(ceiling(8 * small$scale)), parameters = list(a = 0.7), replicates = 200, seed = 1)
  expect_gt(bigger$relative_variance, 0.5)
  expect_lt(bigger$relative_variance, 3)
  # the older rule brings the standard deviation of the log near its target
  by_sd = ilike::estimate_variability(outer(8), parameters = list(a = 0.7), replicates = 200, seed = 1, criterion = "log_sd")
  sd_run = ilike::estimate_variability(outer(ceiling(8 * by_sd$scale)), parameters = list(a = 0.7), replicates = 200, seed = 1)
  expect_gt(sd_run$sd, 0.9)
  expect_lt(sd_run$sd, 1.5)
})
