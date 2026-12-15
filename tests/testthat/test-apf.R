# The auxiliary particle filter (TW1, dev/algorithms/state-space.md): a
# look-ahead H_t(x_t) is a factor of the filter's target at time t only, so
# generation t's weight gains log H_t(x_t) - log H_{t-1}(ancestor). Model and
# algorithms in inst/extdata/lang_ssm_apf.ilike (the linear-Gaussian model of
# helper-ssm.R's kf_log_likelihood).

apf_recipe <- function()
  ilike::compile(system.file("extdata", "lang_ssm_apf.ilike", package = "ilike"))

test_that("a constant look-ahead gives the bootstrap filter's estimate, and the optimal twist the exact likelihood", {

  recipe = apf_recipe()
  # a constant H changes no normalised weight, so the same resampling and the
  # same particles; it is added at the first step and removed at the last
  for (seed in 1:2)
  {
    bootstrap = suppressMessages(ilike::PF(recipe, algorithm = "bootstrap", seed = seed))
    constant = suppressMessages(ilike::PF(recipe, algorithm = "constant", seed = seed))
    expect_equal(constant, bootstrap, tolerance = 1e-10)
  }
  # H_t = p(y_{t+1:T} | x_t) with the proposals p(x_t | x_{t-1}, y_{t:T}) and
  # p(x_0 | y_{0:T}): every weight is the same, so the estimate is exact
  truth = kf_log_likelihood(c(0.5, 1.0, 0.2, -0.3, 0.8))
  expect_equal(suppressMessages(ilike::KF(recipe, algorithm = "kalman")), truth, tolerance = 1e-8)
  for (seed in 1:2)
    expect_equal(as.numeric(suppressMessages(ilike::PF(recipe, algorithm = "optimal", seed = seed))), truth, tolerance = 1e-8)
})

# (TW2) lookahead = predictive_mean(): the measurement at the transition's
# mean, from the kernel's Gaussian moments, against the same look-ahead
# written by hand (the same estimate with the same seed), for the transition
# written with numbers, with functions (linear) and as a nonlinear function
apf_variant <- function(dir, name, transition, functions)
{
  lines = readLines(system.file("extdata", "lang_ssm_apf.ilike", package = "ilike"))
  lines = sub("  transition x = linear_gaussian(0.9, 0.5)", transition, lines, fixed = TRUE)
  at = which(lines == "cpp {")
  lines = c(lines[1:at], functions, lines[(at + 1):length(lines)])
  f = file.path(dir, paste(name, ".ilike", sep = ""))
  writeLines(lines, f)
  ilike::compile(f)
}

same_predictive <- function(recipe)
  for (seed in 1:2)
    expect_equal(suppressMessages(ilike::PF(recipe, algorithm = "predictive", seed = seed)),
                 suppressMessages(ilike::PF(recipe, algorithm = "predictive_by_hand", seed = seed)), tolerance = 1e-10)

test_that("lookahead = predictive_mean() is the measurement at the transition's mean", {

  dir = tempfile("apf")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  same_predictive(apf_recipe())
  same_predictive(apf_variant(dir, "nonlinear", "  transition x = nonlinear_gaussian(function = cpp::tf, covariance = cpp::tq)",
                              c('Parameters tf(const Parameters &parameters) { arma::colvec v(1); v[0] = 0.9*parameters["x"][0]; return Parameters("x", v); }',
                                'arma::mat tq(const Parameters &parameters) { return arma::mat(1, 1, arma::fill::value(0.5)); }')))
  # a transition written by the user has no Gaussian moments
  user = apf_variant(dir, "user", "  transition x = density(simulate = cpp::ts, log = cpp::tl)",
                     c('Parameters ts(RandomNumberGenerator &rng, const Parameters &parameters) { return Parameters("x", rnorm(rng, 0.9*parameters["x"][0], sqrt(0.5))); }',
                       'double tl(const Parameters &proposed_parameters, const Parameters &parameters) { return dnorm(proposed_parameters["x"][0], 0.9*parameters["x"][0], sqrt(0.5)); }'))
  expect_error(suppressMessages(ilike::PF(user, algorithm = "predictive", seed = 1)), "needs a Gaussian transition model")
  skip_on_cran()
  same_predictive(apf_variant(dir, "functions", "  transition x = linear_gaussian(matrix = cpp::apf_matrix, covariance = cpp::tq)",
                              c('arma::mat apf_matrix(const Parameters &parameters) { return arma::mat(1, 1, arma::fill::value(0.9)); }',
                                'arma::mat tq(const Parameters &parameters) { return arma::mat(1, 1, arma::fill::value(0.5)); }')))
})

test_that("lookahead is refused where it does not apply", {

  dir = tempfile("apf")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  inner = file.path(dir, "inner.ilike")
  file.copy(system.file("extdata", "lang_ssm_apf.ilike", package = "ilike"), inner)
  # a built-in call: only a function written by the user is a look-ahead (TW1)
  lines = readLines(inner)
  writeLines(sub("lookahead = cpp::constant_lookahead", "lookahead = norm(x, 0, 1)", lines, fixed = TRUE),
             file.path(dir, "call.ilike"))
  expect_error(ilike::compile(file.path(dir, "call.ilike")), "lookahead is a built-in look-ahead \\(predictive_mean\\(\\)\\) or a function written by the user")
  # the correlated filter needs the bootstrap filter
  outer = file.path(dir, "outer.ilike")
  writeLines(c('import "inner.ilike" as inner',
               'model {',
               '  a ~ unif(0, 1)',
               '  factor filt = pf(inner, algorithm = "constant", particles = 20, correlated = crank_nicolson(sd = 0.1))',
               '}',
               'algorithm mcmc {',
               '  move = metropolis(norm_rw(a, 0.1))',
               '  termination = iterations(10)',
               '}'), outer)
  expect_error(suppressMessages(ilike::MCMC(ilike::compile(outer), seed = 1)),
               "lookahead.*correlated = crank_nicolson")
})

test_that("the fully adapted auxiliary particle filter is unbiased, with less variance than the bootstrap filter", {

  skip_on_cran()
  recipe = apf_recipe()
  truth = kf_log_likelihood(c(0.5, 1.0, 0.2, -0.3, 0.8))
  runs = 400
  adapted = sapply(1:runs, function(s) suppressMessages(ilike::PF(recipe, algorithm = "adapted",
                                                                   number_of_particles = 10, seed = s)))
  bootstrap = sapply(1:runs, function(s) suppressMessages(ilike::PF(recipe, algorithm = "bootstrap",
                                                                     number_of_particles = 10, seed = s)))
  # E[Z-hat] = Z: the ratio's mean is 1 (its standard error is below 0.01 here)
  expect_lt(abs(mean(exp(adapted - truth)) - 1), 0.03)
  expect_lt(var(adapted), var(bootstrap))
})
