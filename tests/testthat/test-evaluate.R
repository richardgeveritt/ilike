test_that("evaluate_log works for various priors", {

  x = 1
  x2 = matrix(x,2,1)
  truth = 0
  truth = truth + dunif(x,log=TRUE)
  truth = truth + dunif(x,-2,2,log=TRUE)
  truth = truth + sum(dunif(x2,matrix(-2,2,1),matrix(2,2,1),log=TRUE))
  truth = truth + dexp(x,2,log=TRUE)
  truth = truth + dexp(x-0.2,2,log=TRUE)
  truth = truth + dpois(x,2,log=TRUE)
  truth = truth + dnorm(x,log=TRUE)
  truth = truth + dnorm(x,3,2,log=TRUE)
  truth = truth + sum(dnorm(x2,3,2,log=TRUE))
  truth = truth + sum(dnorm(x2,matrix(3,2,1),2,log=TRUE))
  truth = truth + sum(dnorm(x2,3,matrix(2,2,1),log=TRUE))
  truth = truth + sum(dnorm(x2,matrix(3,2,1),matrix(2,2,1),log=TRUE))
  truth = truth - 0.1664315 # The result of dtnorm(1,0,1,0.5,2,log=TRUE) from the msm package
  truth = truth - 0.5169834 # The result of dtnorm(1,3,2,0.5,2,log=TRUE) from the msm package
  truth = truth - 1.033967 # The result of sum(dtnorm(x2,3,2,0.5,2,log=TRUE)) from the msm package
  mu = matrix(3,2,1)
  Sigma = 2*diag(2)
  truth = truth - 4.531024 # The result of dmvnorm(as.vector(x2),as.vector(mu),Sigma,log=TRUE) from the mvtnorm package
  truth = truth + dgamma(x+0.3,3,2,log=TRUE) # at 1.3, so that log(x) is not 0
  truth = truth + dlnorm(x,3,2,log=TRUE)
  truth = truth + plnorm(x,3,2)

  expect_equal(signif(evaluate(), digits = 7), signif(truth, digits = 7))
})

test_that("evaluate_log index selects factors by their 1-based position in the file", {

  phi = 0.3
  theta = 0.5
  # Factors in file order: p(phi), p(z | phi), p(theta), p(y | theta, phi), with z = 2, y = 3.
  factors = c(dnorm(phi,0,1,log=TRUE),
              dnorm(2,phi,1,log=TRUE),
              dnorm(theta,0,1,log=TRUE),
              dnorm(3,theta+phi,1,log=TRUE))

  for (i in 1:4)
    expect_equal(evaluate_cut_model_factors(i), factors[i], tolerance = 1e-10)
  expect_equal(evaluate_cut_model_factors(c(2,4)), factors[2]+factors[4], tolerance = 1e-10)
  expect_equal(evaluate_cut_model_factors(matrix(0,0,0)), sum(factors), tolerance = 1e-10)
  expect_error(evaluate_cut_model_factors(5), "between 1 and 4")
  expect_error(evaluate_cut_model_factors(0), "between 1 and 4")
})

# (C1661) evaluate_log on a file whose algorithm section is an SMC's (or any other algorithm's): it takes the
# settings it has (seed, ...) and leaves the rest (particles, ...) to that algorithm, which still refuses a setting
# it does not have. Short: one compile, no runs.
test_that("evaluate_log leaves an algorithm section's own settings to its algorithm", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 2)", "}",
               "algorithm smc {", "  move = metropolis(norm_rw(theta, 1))", "  termination = iterations(2)",
               "  sequence = annealing(power, [0, 1])", "  particles = 100", "}",
               "algorithm typo {", "  move = metropolis(norm_rw(theta, 1))", "  termination = iterations(2)",
               "  sequence = annealing(power, [0, 1])", "  particls = 100", "}"), f)
  r = ilike::compile(f)
  truth = dnorm(0.3, 0, 1, log = TRUE) + dnorm(1, 0.3, 2, log = TRUE)
  expect_equal(ilike::evaluate_log(r, parameters = list(theta = 0.3), algorithm = "smc"), truth, tolerance = 1e-12)
  expect_equal(ilike::evaluate_log(r, parameters = list(theta = 0.3), algorithm = "typo"), truth, tolerance = 1e-12)
  expect_error(ilike::SMC_with_MCMC(r, algorithm = "typo"), "The setting particls in the algorithm section is not a setting")
  # a setting evaluation has is still taken from the section, unless given in the call
  apply_seed = function(seed = NULL, particles = NULL, given = character(0))
  {
    ilike:::apply_algorithm_settings("evaluate_log", list(seed = 5, particles = 100, other = 1), given, environment(),
                                     unknown = "ignore")
    seed
  }
  expect_equal(apply_seed(), 5)
  expect_equal(apply_seed(seed = 7, given = "seed"), 7)
})

# results_name: the value and each factor's own value are written (every call
# with a results_name ended R, from a null pointer in place of the index).
test_that("evaluate_log writes its value and the factors' to files", {
  skip_if_not_installed("hdf5r")
  f = tempfile(fileext = ".ilike")
  path = tempfile("evaluate_")
  dir.create(path)
  on.exit(unlink(c(f, path), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = 1.5 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 1)", "}"), f)
  exact = c(dnorm(0.4, log = TRUE), dnorm(1.5, 0.4, log = TRUE))
  expect_equal(ilike::evaluate_log(ilike::compile(f), results_name = "e", results_path = path, parameters = list(theta = 0.4)),
               sum(exact), tolerance = 1e-10)
  read = function(file, name) {
    h5 = hdf5r::H5File$new(file, mode = "r")
    on.exit(h5$close_all())
    if (name %in% hdf5r::h5attr_names(h5)) h5$attr_open(name)$read() else h5[[name]]$read()
  }
  written = list.files(path, recursive = TRUE, full.names = TRUE)
  expect_equal(read(written[basename(written) == "output.h5"], "log_likelihood"), sum(exact), tolerance = 1e-10)
  factors = sort(written[grepl("/iteration1/factor[12]_", written)])
  expect_length(factors, 2)
  expect_equal(sapply(factors, read, "log_likelihood", USE.NAMES = FALSE), exact, tolerance = 1e-10)
})
