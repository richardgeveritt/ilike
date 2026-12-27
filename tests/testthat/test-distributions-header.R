# The functions of inst/include/distributions.h that users' C++ calls, checked
# against R: the multivariate log-normal density, the log-normal density
# outside its support, and the truncated normal draws given as a matrix.

test_that("dmvlnorm, dlnorm outside the support, and the matrix form of rtnorm", {
  f = tempfile(fileext = ".cpp")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("// [[Rcpp::depends(RcppArmadillo)]]", "// [[Rcpp::depends(ilike)]]", "// [[Rcpp::depends(BH)]]", "// [[Rcpp::depends(dqrng)]]",
               "// [[Rcpp::depends(sitmo)]]", "#include <RcppArmadillo.h>", "#include <ilike.h>", "using namespace ilike;",
               "// [[Rcpp::export]]", "double header_dmvlnorm(arma::colvec x, arma::colvec mu, arma::mat S) { return dmvlnorm(x, mu, S); }",
               "// [[Rcpp::export]]", "double header_dmvlnorm_precomp(arma::colvec x, arma::colvec mu, arma::mat S)",
               "{ return dmvlnorm_using_precomp(x, mu, arma::inv_sympd(S), arma::log_det_sympd(S)); }",
               "// [[Rcpp::export]]", "double header_dlnorm(double x, double m, double s) { return dlnorm(x, m, s); }",
               "// [[Rcpp::export]]", "arma::mat header_rtnorm_matrix(int rows, int columns, double mean, double sd, double a, double b)",
               "{ RandomNumberGenerator rng; rng.seed(1); return rtnorm(rng, std::pair<size_t, size_t>(rows, columns), mean, sd, a, b); }",
               "// [[Rcpp::export]]", "arma::mat header_rtnorm_n(int n, double mean, double sd, double a, double b)",
               "{ RandomNumberGenerator rng; rng.seed(1); return rtnorm(rng, size_t(n), mean, sd, a, b); }"), f)
  # Compiled as compile() compiles a model, not by a plain Rcpp::sourceCpp(f):
  # under R CMD check the packages in LinkingTo (RcppArmadillo, BH, ...) are not
  # on the library path of the tests, so sourceCpp() stops at the first
  # Rcpp::depends line ("Package 'RcppArmadillo' ... is not available", the
  # GitHub check of 0.0.280.59 on macOS and Linux). The package's own route
  # finds their headers itself. It defines the functions in the global
  # environment, from which they are removed at the end.
  functions = globalenv()
  on.exit(suppressWarnings(rm(list = c("header_dmvlnorm", "header_dmvlnorm_precomp", "header_dlnorm", "header_rtnorm_matrix",
                                       "header_rtnorm_n"), envir = globalenv())), add = TRUE)
  ilike:::source_generated_cpp(f, f)

  # the density of x when log(x) ~ N(mu, S): the normal density of log(x), over the product of the elements of x
  x = c(1.5, 0.7)
  mu = c(0.2, -0.1)
  S = matrix(c(1, 0.3, 0.3, 0.5), 2)
  z = log(x) - mu
  exact = -sum(log(x)) - log(2*pi) - 0.5*log(det(S)) - 0.5*sum(z*solve(S, z))
  expect_equal(functions$header_dmvlnorm(x, mu, S), exact, tolerance = 1e-12)
  expect_equal(functions$header_dmvlnorm_precomp(x, mu, S), exact, tolerance = 1e-12)
  # with independent elements it is the sum of the univariate log-normal densities
  expect_equal(functions$header_dmvlnorm(x, mu, diag(c(0.49, 4))), sum(dlnorm(x, mu, c(0.7, 2), log = TRUE)), tolerance = 1e-12)
  # outside the support: a density of zero, not NaN
  expect_identical(functions$header_dmvlnorm(c(1.5, 0), mu, S), -Inf)
  expect_identical(functions$header_dmvlnorm_precomp(c(-1, 0.7), mu, S), -Inf)
  expect_identical(functions$header_dlnorm(0, 0, 1), -Inf)
  expect_identical(functions$header_dlnorm(-1, 0, 1), -Inf)
  expect_equal(functions$header_dlnorm(1.3, 0.2, 0.7), dlnorm(1.3, 0.2, 0.7, log = TRUE), tolerance = 1e-12)

  # N(3, 2^2) cut to [2, 5]: the limits are those of the variable (the draws were
  # 3 + 2 z with z cut to [2, 5], so between 7 and 13)
  draws = functions$header_rtnorm_matrix(5000, 2, 3, 2, 2, 5)
  expect_identical(dim(draws), c(5000L, 2L))
  expect_true(all((draws >= 2) & (draws <= 5)))
  a = (2 - 3)/2
  b = (5 - 3)/2
  exact_mean = 3 + 2*(dnorm(a) - dnorm(b))/(pnorm(b) - pnorm(a))
  expect_equal(mean(draws), exact_mean, tolerance = 0.02)
  # the same draws, in the same order, as the form that takes a number of draws
  expect_identical(as.numeric(draws), as.numeric(functions$header_rtnorm_n(10000, 3, 2, 2, 5)))
})
