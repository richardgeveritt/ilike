# The special functions of inst/include/ilike_maths.h against R's, at ordinary and
# extreme values, and the random number generator of inst/include/ilike_random.h
# against the numbers of dqrng's xoshiro256plus (0.4.1), which it was taken from. One small compilation.

maths_functions = function()
{
  f = tempfile(fileext = ".cpp")
  on.exit(unlink(f))
  one = function(name) c("// [[Rcpp::export]]", paste0("arma::colvec maths_", name, "(arma::colvec x) { for (double &v : x) v = ilike::maths::", name, "(v); return x; }"))
  writeLines(c("// [[Rcpp::depends(RcppArmadillo)]]", "// [[Rcpp::depends(ilike)]]", "// [[Rcpp::depends(BH)]]",
               "#include <RcppArmadillo.h>", "#include <ilike.h>", "#include <cstring>", "using namespace ilike;",
               one("normal_cdf"), one("log_normal_cdf"), one("normal_quantile"), one("log_normal_density"), one("digamma"),
               "// [[Rcpp::export]]", "arma::colvec maths_bessel(int order, arma::colvec x) { for (double &v : x) v = ilike::maths::bessel_i_scaled(order, v); return x; }",
               "// [[Rcpp::export]]", "double maths_mass(double a, double b) { return log_normal_mass(a, b); }",
               "// three draws, after some that are skipped (stream: none if it is negative)",
               "// [[Rcpp::export]]", "std::vector<std::string> maths_streams(double seed, int stream, int skip)", "{",
               "  RandomNumberGenerator rng; if (stream < 0) rng.seed(uint64_t(seed)); else rng.seed(uint64_t(seed), uint64_t(stream));",
               "  for (int i = 0; i < skip; ++i) rng();", "  const uint64_t a = rng(), b = rng(), c = rng();", "  return {std::to_string(a), std::to_string(b), std::to_string(c)};", "}"), f)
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

  # the generator: after a seed, later on, and on other streams
  expect_identical(m$streams(1, -1, 0), c("201453059313051084", "16342930563397888806", "2922809869868169223"))
  expect_identical(m$streams(1, -1, 1000), c("11750179009101204299", "9250400666071506904", "16336141155091362319"))
  expect_identical(m$streams(123456789, -1, 0), c("12059086120572499294", "7479687096695844012", "8219788735716179686"))
  expect_identical(m$streams(1, 3, 0), c("11340837871145652162", "1200965689415470916", "16503943119440886205"))
  expect_identical(m$streams(1, 3, 1000), c("4042010624183474476", "15148631768088882748", "2714405078233143893"))
  expect_identical(m$streams(2^53 - 1, 7, 0), c("13284941574350528179", "15297773749844199353", "13111883617630577407"))
})
