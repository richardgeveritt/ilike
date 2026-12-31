# The special functions of inst/include/ilike_maths.h against R's, at ordinary and
# extreme values, and the random number generator of inst/include/ilike_random.h
# against dqrng's xoshiro256plus, which it was taken from. One small compilation.

maths_functions = function()
{
  f = tempfile(fileext = ".cpp")
  on.exit(unlink(f))
  one = function(name) c("// [[Rcpp::export]]", paste0("arma::colvec maths_", name, "(arma::colvec x) { for (double &v : x) v = ilike::maths::", name, "(v); return x; }"))
  writeLines(c("// [[Rcpp::depends(RcppArmadillo)]]", "// [[Rcpp::depends(ilike)]]", "// [[Rcpp::depends(BH)]]", "// [[Rcpp::depends(dqrng)]]",
               "// [[Rcpp::depends(sitmo)]]", "#include <RcppArmadillo.h>", "#include <ilike.h>", "#include <cstring>", "using namespace ilike;",
               one("normal_cdf"), one("log_normal_cdf"), one("normal_quantile"), one("log_normal_density"), one("digamma"),
               "// [[Rcpp::export]]", "arma::colvec maths_bessel(int order, arma::colvec x) { for (double &v : x) v = ilike::maths::bessel_i_scaled(order, v); return x; }",
               "// [[Rcpp::export]]", "double maths_mass(double a, double b) { return log_normal_mass(a, b); }",
               "// how many draws differ from dqrng's: after a seed, on another stream, and through a distribution",
               "// [[Rcpp::export]]", "int maths_streams(double seed)", "{",
               "  dqrng::random_64bit_wrapper<dqrng::xoshiro256plus> a, c; RandomNumberGenerator b, d;", "  int differ = 0;",
               "  for (int i = 0; i < 100; ++i) differ += a() != b();",
               "  a.seed(uint64_t(seed)); b.seed(uint64_t(seed)); c.seed(uint64_t(seed), 3); d.seed(uint64_t(seed), 3);",
               "  for (int i = 0; i < 1000; ++i) differ += (a() != b()) + (c() != d());",
               "  boost::random::normal_distribution<double> n1, n2;", "  for (int i = 0; i < 1000; ++i) differ += n1(a) != n2(b);", "  return differ;", "}"), f)
  ilike:::source_generated_cpp(f, f)
  names = c("normal_cdf", "log_normal_cdf", "normal_quantile", "log_normal_density", "digamma", "bessel", "mass", "streams")
  out = lapply(paste0("maths_", names), get, envir = globalenv())
  rm(list = paste0("maths_", names), envir = globalenv())
  stats::setNames(out, names)
}

test_that("the special functions agree with R's, and the generator with dqrng's", {
  m = maths_functions()
  value = function(f, x) as.vector(f(x))
  # the largest relative difference, where both are finite and not zero; the rest identical
  apart = function(new, r)
  {
    plain = is.finite(r) & (r != 0)
    expect_identical(is.nan(new), is.nan(r))
    expect_true(all((new == r)[!plain & !is.nan(r)]))
    max(abs(new[plain]/r[plain] - 1))
  }
  x = c(-Inf, -1e200, -1e5, seq(-37, 9, by = 0.37), 12, 30, 1e5, Inf, NaN)
  expect_lt(apart(value(m$normal_cdf, x), pnorm(x)), 2e-15)
  expect_lt(apart(value(m$log_normal_cdf, x), pnorm(x, log.p = TRUE)), 2e-15)
  # (the last bit depends on the compiler: whether c + 0.5*x*x is rounded once, by a
  # fused multiply-add, or twice)
  expect_lt(apart(value(m$log_normal_density, x), dnorm(x, log = TRUE)), 5e-16)
  p = c(-1, 0, 5e-324, 1e-300, 2^-85, 1e-10, seq(0.01, 0.99, by = 0.07), 1 - 1e-10, 1 - 2^-53, 1, 2, NaN)
  expect_lt(apart(value(m$normal_quantile, p), suppressWarnings(qnorm(p))), 2e-15)
  # (near 1.46, where digamma is zero, and below zero, R's is the less accurate)
  k = c(0, 1e-310, 1e-300, 1e-8, seq(0.05, 1.3, by = 0.13), 2.5, 7, 300, 1e10, 1e300, Inf, -1, -7, NaN)
  expect_lt(apart(value(m$digamma, k), suppressWarnings(digamma(k))), 1e-14)
  expect_equal(value(m$digamma, 0.5), -0.57721566490153286 - 2*log(2), tolerance = 1e-15)
  expect_equal(value(m$digamma, c(1.46, -0.5)), c(-0.0015805619870834521, 0.036489973978576520), tolerance = 1e-12)
  b = c(-1, 0, 1e-5, 0.3, 2, 11, 49.99, 50, 51, 300, 709, 720, 5000, 1e5, Inf, NaN)
  for (order in 0:1)
    expect_lt(apart(as.vector(m$bessel(order, b)), suppressWarnings(besselI(b, order, expon.scaled = TRUE))), 1e-14)
  # (above 1e5 R's are 0: against the asymptotic series summed with 60 digits)
  large = c(100001, 2e5, 1e7, 1e15, 1e300)
  expect_lt(apart(as.vector(m$bessel(0, large)), c(1.26156153016912576e-3, 8.92062615616739941e-4, 1.26156627677965918e-4, 1.26156626101008018e-8, 3.98942280401432678e-151)), 1e-14)
  expect_lt(apart(as.vector(m$bessel(1, large)), c(1.26155522240878300e-3, 8.92060385457413190e-4, 1.26156621370134376e-4, 1.26156626101007955e-8, 3.98942280401432678e-151)), 1e-14)

  # log(Phi(b) - Phi(a)): both limits far in a tail, one or both infinite
  expect_equal(m$mass(30, 31), pnorm(-30, log.p = TRUE) + log1p(-exp(pnorm(-31, log.p = TRUE) - pnorm(-30, log.p = TRUE))), tolerance = 1e-14)
  expect_equal(m$mass(-1, 2), log(pnorm(2) - pnorm(-1)), tolerance = 1e-14)
  expect_equal(c(m$mass(-Inf, Inf), m$mass(0, Inf), m$mass(-Inf, 0)), c(0, log(0.5), log(0.5)), tolerance = 1e-15)

  for (seed in c(0, 1, 2^52)) expect_identical(m$streams(seed), 0L)
})
