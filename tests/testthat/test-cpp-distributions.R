# The distributions that a model's own C++ can call beside those of distributions.h
# (inst/include/ilike_cpp_distributions.h): densities against R's or an exact value, draws
# against the exact distribution, and a model's own functions of the same names.

compiled_functions = function(code, env = parent.frame())
{
  f = tempfile(fileext = ".cpp")
  writeLines(c("// [[Rcpp::depends(RcppArmadillo)]]", "// [[Rcpp::depends(ilike)]]", "// [[Rcpp::depends(BH)]]",
               "#include <RcppArmadillo.h>", "#include <ilike.h>", "using namespace ilike;", code), f)
  names = regmatches(code, regexpr("cppdist_[a-z_]+(?=\\()", code, perl = TRUE))
  # (the package's own route: see test-distributions-header.R)
  ilike:::source_generated_cpp(f, f)
  unlink(f)
  functions = mget(unique(names), envir = globalenv())
  rm(list = unique(names), envir = globalenv())
  functions
}

test_that("the distributions for a model's C++: densities and draws", {
  one = list(beta = 2, bern = 1, binom = 2, nbinom = 2, geom = 1, cauchy = 2, chisq = 1, invgamma = 2, weibull = 2, laplace = 2, logis = 2,
             halfnorm = 1, halfcauchy = 1, halft = 2, vonmises = 2)
  arguments = function(k) paste0("a[", seq_len(k) - 1, "]", collapse = ", ")
  cases = function(line) vapply(names(one), function(f) sprintf(line, f, f, arguments(one[[f]])), "")
  f = compiled_functions(c(
    "// [[Rcpp::export]]", "arma::colvec cppdist_d(std::string f, arma::colvec x, arma::colvec a)", "{", "arma::colvec v(x.n_elem);",
    "for (arma::uword i = 0; i < x.n_elem; ++i) {", cases("if (f == \"%s\") v[i] = d%s(x[i], %s);"),
    "if (f == \"t\") v[i] = (a.n_elem == 1) ? dt(x[i], a[0]) : dt(x[i], a[0], a[1], a[2]);", "if (f == \"dis\") v[i] = ddis(x[i], a); }", "return v; }",
    "// [[Rcpp::export]]", "arma::colvec cppdist_r(std::string f, int n, arma::colvec a)", "{", "RandomNumberGenerator rng; rng.seed(1);",
    cases("if (f == \"%s\") return r%s(rng, n, %s);"),
    "return (a.n_elem == 1) ? rt(rng, n, a[0]) : rt(rng, n, a[0], a[1], a[2]); }",
    "// [[Rcpp::export]]", "arma::colvec cppdist_single(std::string f, int n, arma::colvec a)", "{", "RandomNumberGenerator rng; rng.seed(1); arma::colvec v(n);",
    "for (double &x : v) {", cases("if (f == \"%s\") x = r%s(rng, %s);"), "if (f == \"t\") x = (a.n_elem == 1) ? rt(rng, a[0]) : rt(rng, a[0], a[1], a[2]); }", "return v; }",
    "// [[Rcpp::export]]", "double cppdist_dmany(std::string f, arma::mat x, double b, arma::mat m, arma::mat S, arma::mat V)", "{",
    "if (f == \"multinom\") return dmultinom(x, b, m);", "if (f == \"dirichlet\") return ddirichlet(x, m);", "if (f == \"mvt\") return dmvt(x, b, m, S);",
    "if (f == \"wishart\") return dwishart(x, b, S);", "if (f == \"invwishart\") return dinvwishart(x, b, S);",
    "if (f == \"matnorm\") return dmatnorm(x, m, S, V);", "return dlkj(x, b); }",
    "// (each draw in a column)",
    "// [[Rcpp::export]]", "arma::mat cppdist_rmany(std::string f, int n, double b, arma::mat m, arma::mat S, arma::mat V)", "{",
    "RandomNumberGenerator rng; rng.seed(1); arma::mat draws;", "for (int i = 0; i < n; ++i) {", "arma::mat x;",
    "if (f == \"multinom\") x = rmultinom(rng, b, m);", "if (f == \"dirichlet\") x = rdirichlet(rng, m);", "if (f == \"mvt\") x = rmvt(rng, b, m, S);",
    "if (f == \"wishart\") x = rwishart(rng, b, S);", "if (f == \"invwishart\") x = rinvwishart(rng, b, S);",
    "if (f == \"matnorm\") x = rmatnorm(rng, m, S, V);", "if (f == \"lkj\") x = rlkj(rng, 3, b);",
    "if (i == 0) draws.set_size(x.n_elem, n);", "draws.col(i) = arma::vectorise(x); }", "return draws; }",
    "// lists of numbers, expressions and whole numbers as arguments",
    "// [[Rcpp::export]]", "arma::colvec cppdist_forms(arma::colvec a)", "{", "const arma::colvec twice = 2.0*a; RandomNumberGenerator rng; rng.seed(1);",
    "return {ddirichlet({0.2, 0.3, 0.5}, 2.0*a) - ddirichlet({0.2, 0.3, 0.5}, twice), dmvt({0, 1}, 3, {0, 0}, {{2, 1}, {1, 2}}), dbinom(1, 3, 0.5),",
    "  double(rbeta(rng, 0, 1, 1).n_elem), rbinom(rng, 3, 1), rvonmises(rng, 2, 1e300), ilike::ilike_model_rvonmises(rng, 2, arma::datum::nan)}; }"))

  # densities against R's, inside the support, at its edges and outside
  half = function(d) function(x, ...) ifelse(x < 0, -Inf, log(2) + d(x, ...))
  exact = list(
    beta = list(function(x, a, b) dbeta(x, a, b, log = TRUE), list(c(2, 3.5), c(0.5, 0.5), c(1, 1)), c(0.001, 0.3, 0.999, -1, 2, Inf)),
    bern = list(function(x, p) dbinom(x, 1, p, log = TRUE), list(0.3, 0, 1), c(0, 1, 2, -1)),
    binom = list(function(x, n, p) dbinom(x, n, p, log = TRUE), list(c(12, 0.3), c(1000, 0.01), c(0, 0.5), c(5, 0), c(5, 1)), c(0, 1, 5, 12, 13, -1, Inf)),
    nbinom = list(function(x, n, p) dnbinom(x, n, p, log = TRUE), list(c(3, 0.3), c(2.5, 0.9), c(2, 1)), c(0, 1, 30, -1, Inf)),
    geom = list(function(x, p) dgeom(x, p, log = TRUE), list(0.3, 1), c(0, 1, 30, -1, Inf)),
    t = list(function(x, df, m = 0, s = 1) dt((x - m)/s, df, log = TRUE) - log(s), list(3, 0.5, c(4, 1, 2)), c(-50, 0, 1.3, 1e6, Inf, -Inf)),
    cauchy = list(function(x, m, s) dcauchy(x, m, s, log = TRUE), list(c(1, 2)), c(-50, 0, 1.3, 1e6, Inf)),
    chisq = list(function(x, k) dchisq(x, k, log = TRUE), list(3, 2, 0.7), c(0.001, 1, 60, -1, Inf)),
    invgamma = list(function(x, a, b) ifelse(x <= 0, -Inf, dgamma(1/x, a, rate = b, log = TRUE) - 2*log(x)), list(c(3, 2), c(0.5, 0.1)), c(0.01, 1, 60, 0, -1)),
    weibull = list(function(x, k, l) dweibull(x, k, l, log = TRUE), list(c(2, 3), c(1, 2), c(0.5, 1)), c(0.001, 1, 60, -1, Inf)),
    laplace = list(function(x, m, b) -log(2*b) - abs(x - m)/b, list(c(1, 2)), c(-50, 0, 1, 1e6, Inf)),
    logis = list(function(x, m, s) dlogis(x, m, s, log = TRUE), list(c(1, 2)), c(-5000, 0, 1, 1e6, Inf)),
    halfnorm = list(half(function(x, s) dnorm(x, 0, s, log = TRUE)), list(2), c(0, 1, 60, -1, Inf)),
    halfcauchy = list(half(function(x, s) dcauchy(x, 0, s, log = TRUE)), list(2), c(0, 1, 60, -1, Inf)),
    halft = list(half(function(x, df, s) dt(x/s, df, log = TRUE) - log(s)), list(c(3, 2)), c(0, 1, 60, -1, Inf)),
    vonmises = list(function(x, m, k) k*cos(x - m) - k - log(2*pi*besselI(k, 0, expon.scaled = TRUE)), list(c(1, 2), c(0, 0), c(0, 900)), c(-3, 0, 1, 7)))
  for (name in names(exact))
    for (a in exact[[name]][[2]])
    {
      x = exact[[name]][[3]]
      expect_equal(as.numeric(f$cppdist_d(name, x, a)), do.call(exact[[name]][[1]], c(list(x), a)), tolerance = 1e-10, label = paste(name, toString(a)))
      expect_true(is.nan(f$cppdist_d(name, NaN, a)))
    }
  expect_equal(as.numeric(f$cppdist_d("dis", c(0, 1, 2, 3, -1, 0.5), c(1, 0, 3))), c(log(0.25), -Inf, log(0.75), -Inf, -Inf, -Inf))

  # a parameter that is not valid: NaN for a density and for a draw
  wrong = list(beta = c(-1, 2), beta = c(1, NaN), bern = 1.2, binom = c(2.5, 0.5), binom = c(3, -0.1), nbinom = c(0, 0.5), nbinom = c(2, 0), geom = 0, t = 0, t = c(3, 0, -1),
               cauchy = c(0, 0), chisq = -1, invgamma = c(1, 0), weibull = c(0, 1), laplace = c(0, -1), logis = c(0, 0), halfnorm = -2, halfcauchy = 0,
               halft = c(3, 0), vonmises = c(0, -1))
  for (i in seq_along(wrong))
  {
    expect_true(is.nan(f$cppdist_d(names(wrong)[i], 1, wrong[[i]])), label = paste("density", names(wrong)[i], toString(wrong[[i]])))
    expect_true(is.nan(f$cppdist_r(names(wrong)[i], 1, wrong[[i]])), label = paste("draw", names(wrong)[i], toString(wrong[[i]])))
  }
  expect_true(is.nan(f$cppdist_d("dis", 0, c(-1, 2))))

  # draws: n at a time as one by one, and of the exact distribution
  n = 20000
  continuous = list(beta = list(c(2, 3.5), pbeta), beta = list(c(0.1, 0.2), pbeta), t = list(3, pt), t = list(c(4, 1, 2), function(q, df, m, s) pt((q - m)/s, df)),
                    cauchy = list(c(1, 2), pcauchy), chisq = list(3, pchisq), invgamma = list(c(3, 2), function(q, a, b) pgamma(1/q, a, rate = b, lower.tail = FALSE)),
                    weibull = list(c(2, 3), pweibull), laplace = list(c(1, 2), function(q, m, b) ifelse(q < m, 0.5*exp(-abs(q - m)/b), 1 - 0.5*exp(-abs(q - m)/b))),
                    logis = list(c(1, 2), plogis), halfnorm = list(2, function(q, s) 2*pnorm(q, 0, s) - 1), halfcauchy = list(2, function(q, s) 2*pcauchy(q, 0, s) - 1),
                    halft = list(c(3, 2), function(q, df, s) 2*pt(q/s, df) - 1),
                    vonmises = list(c(0, 1e15), function(q, m, k) pnorm(q, m, 1/sqrt(k))))
  for (i in seq_along(continuous))
  {
    name = names(continuous)[i]
    x = as.numeric(f$cppdist_r(name, n, continuous[[i]][[1]]))
    expect_identical(as.numeric(f$cppdist_single(name, 20, continuous[[i]][[1]])), x[1:20])
    expect_gt(suppressWarnings(do.call(ks.test, c(list(x, continuous[[i]][[2]]), continuous[[i]][[1]])))$p.value, 1e-3, label = name)
  }
  discrete = list(bern = list(0.3, function(x, p) dbinom(x, 1, p)), binom = list(c(12, 0.3), dbinom), binom = list(c(300, 0.02), dbinom), nbinom = list(c(2.5, 0.4), dnbinom), geom = list(0.3, dgeom))
  for (i in seq_along(discrete))
  {
    name = names(discrete)[i]
    x = as.numeric(f$cppdist_r(name, n, discrete[[i]][[1]]))
    expect_identical(as.numeric(f$cppdist_single(name, 20, discrete[[i]][[1]])), x[1:20])
    p = do.call(discrete[[i]][[2]], c(list(0:40), discrete[[i]][[1]]))
    k = which(p*n >= 10)
    rest = 1 - sum(p[k]) # (none for a Bernoulli)
    counts = c(vapply(k - 1, function(j) sum(x == j), 0), sum(!(x %in% (k - 1))))
    used = c(rep(TRUE, length(k)), rest > 1e-12)
    expect_identical(sum(counts[used]), as.numeric(n))
    expect_gt(suppressWarnings(chisq.test(counts[used], p = c(p[k], rest)[used], rescale.p = TRUE))$p.value, 1e-3, label = name)
  }
  # von Mises: the mean resultant length is I1(kappa)/I0(kappa)
  x = f$cppdist_r("vonmises", n, c(1, 2))
  expect_true(all(abs(x - 1) <= pi))
  expect_equal(mean(cos(x - 1)), besselI(2, 1)/besselI(2, 0), tolerance = 0.02)

  # vectors and matrices
  none = matrix(0, 1, 1)
  S = matrix(c(2, 0.5, 0.5, 1), 2)
  V = matrix(c(1, -0.3, 0.1, -0.3, 2, 0, 0.1, 0, 1.5), 3)
  m = matrix(c(1, -1), 2)
  d = function(name, x, b = 0, m = none, S = none, V = none) f$cppdist_dmany(name, as.matrix(x), b, as.matrix(m), S, V)
  expect_equal(d("multinom", c(1, 2, 3), 6, c(2, 3, 5)), dmultinom(c(1, 2, 3), prob = c(2, 3, 5), log = TRUE), tolerance = 1e-12)
  expect_identical(d("multinom", c(1, 2, 2), 6, c(2, 3, 5)), -Inf)
  expect_equal(d("dirichlet", c(0.2, 0.3, 0.5), m = c(1, 2, 3)), lgamma(6) - sum(lgamma(1:3)) + sum((0:2)*log(c(0.2, 0.3, 0.5))), tolerance = 1e-12)
  expect_identical(d("dirichlet", c(0.2, 0.3, 0.6), m = c(1, 2, 3)), -Inf)
  # in one dimension, the densities are those of one variable
  expect_equal(d("mvt", 1.3, 4, 1, matrix(4)), dt(0.15, 4, log = TRUE) - log(2), tolerance = 1e-12)
  expect_equal(d("wishart", 1.3, 4, S = matrix(2)), dgamma(1.3, 2, rate = 0.25, log = TRUE), tolerance = 1e-12)
  expect_equal(d("invwishart", 1.3, 4, S = matrix(2)), dgamma(1/1.3, 2, rate = 1, log = TRUE) - 2*log(1.3), tolerance = 1e-12)
  # two variables: t as a normal in the limit, and Wishart against its inverse (Jacobian |X|^-3)
  q = sum((c(0.3, 0.2) - m)*solve(S, c(0.3, 0.2) - m))
  expect_equal(d("mvt", c(0.3, 0.2), 1e9, m, S), -log(2*pi) - 0.5*log(det(S)) - 0.5*q, tolerance = 1e-6)
  X = matrix(c(1.5, -0.2, -0.2, 0.8), 2)
  expect_equal(d("invwishart", X, 5, S = S), d("wishart", solve(X), 5, S = solve(S)) - 3*log(det(X)), tolerance = 1e-10)
  Y = matrix(c(0.1, 0.5, -1, 0.3, 0.7, 2), 2)
  M = matrix(1:6/10, 2)
  K = kronecker(V, S)
  expect_equal(d("matnorm", Y, m = M, S = S, V = V), -3*log(2*pi) - 0.5*log(det(K)) - 0.5*sum(c(Y - M)*solve(K, c(Y - M))), tolerance = 1e-10)
  # a correlation matrix of two: (r + 1)/2 is Beta(eta, eta)
  expect_equal(d("lkj", matrix(c(1, 0.4, 0.4, 1), 2), 2), dbeta(0.7, 2, 2, log = TRUE) - log(2), tolerance = 1e-10)
  expect_identical(d("lkj", X, 2), -Inf)
  # not valid, and sizes that do not fit
  indefinite = matrix(c(1, 2, 2, 1), 2)
  expect_true(is.nan(d("mvt", m, 3, m, indefinite)))
  expect_true(is.nan(d("mvt", m, 3, m, -S))) # (its determinant is that of S)
  expect_true(is.nan(d("wishart", X, 0.5, S = S)))
  expect_true(is.nan(d("invwishart", X, 5, S = indefinite)))
  expect_true(is.nan(d("matnorm", Y, m = M, S = indefinite, V = V)))
  expect_true(is.nan(d("multinom", c(1, 2), 3, c(-1, 2))))
  expect_true(is.nan(d("dirichlet", c(0.5, 0.5), m = c(0, 1))))
  expect_true(is.nan(d("lkj", diag(2), 0)))
  expect_error(d("mvt", m, 3, c(1, 2, 3), S), "dmvt: the sizes of x, mu and Sigma do not fit together")
  expect_error(d("multinom", c(1, 2), 3, c(1, 2, 3)), "dmultinom: the counts and the probabilities differ in length")

  r = function(name, b = 0, m = none, S = none, V = none, draws = n) f$cppdist_rmany(name, draws, b, as.matrix(m), S, V)
  # the mean of the draws, to five standard errors of it
  mean_is = function(x, mean) expect_lt(max(abs(rowMeans(x) - c(mean))/(apply(x, 1, sd)/sqrt(ncol(x)) + 1e-12)), 5)
  for (size in c(10, 500))
  {
    x = r("multinom", size, c(2, 3, 5))
    expect_true(all(colSums(x) == size))
    mean_is(x, size*c(0.2, 0.3, 0.5))
    expect_equal(var(x[1, ]), size*0.2*0.8, tolerance = 0.06)
  }
  x = r("dirichlet", m = c(1, 2, 3))
  expect_equal(range(colSums(x)), c(1, 1))
  mean_is(x, c(1, 2, 3)/6)
  x = r("mvt", 8, m, S)
  mean_is(x, m)
  expect_equal(cov(t(x)), S*8/6, tolerance = 0.06)
  mean_is(r("wishart", 5, S = S), 5*S)
  mean_is(r("invwishart", 7, S = S), S/4)
  x = r("matnorm", m = M, S = S, V = V)
  mean_is(x, M)
  expect_equal(cov(t(x)), K, tolerance = 0.06)
  x = r("lkj", 2)
  expect_true(all(x[c(1, 5, 9), ] == 1))
  # (each correlation of three: (r + 1)/2 is Beta(eta + 1/2, eta + 1/2))
  for (k in c(2, 3, 6)) expect_gt(ks.test((x[k, ] + 1)/2, pbeta, 2.5, 2.5)$p.value, 1e-3)
  expect_true(all(is.nan(r("mvt", 3, m, indefinite, draws = 1))))
  expect_true(all(is.nan(r("wishart", 0.5, S = S, draws = 1))))
  expect_error(r("wishart", 5, S = Y, draws = 1), "rwishart: S must be a square matrix")

  forms = as.numeric(f$cppdist_forms(c(1, 2, 3)))
  expect_equal(forms, c(0, lgamma(2.5) - lgamma(1.5) - log(3*pi) - 0.5*log(3) - 2.5*log1p(2/9), log(3/8), 0, 3, 2, NaN), tolerance = 1e-12)
})

test_that("a model's own function with the name of one of ilike's is the one called", {
  skip_on_cran()
  f = compiled_functions(c(
    "double dbeta(double x, double a, double b) { return 1; }",
    "double dbinom(double x, int size, double p) { return 2; }",
    "double rlaplace(RandomNumberGenerator &rng, double m, double s) { return 3; }",
    "// templates, as for gradient = autodiff",
    "template <class T> T dt(const T &x, const T &df) { return T(4); }",
    "template <class T> T dcauchy(const T &x, double m, double s) { return T(5); }",
    "template <class G> double rinvgamma(G &rng, double a, double b) { return 6; }",
    "double ddirichlet(const arma::colvec &x, const arma::colvec &alpha) { return 7; }",
    "double dwishart(const arma::mat &x, double df, const arma::mat &S) { return 8; }",
    "// and names that the code of ilike's uses inside",
    "double draws = 9, where_valid = 10;",
    "// [[Rcpp::export]]", "arma::colvec cppdist_own(arma::colvec a)", "{", "RandomNumberGenerator rng;", "const arma::mat S = arma::eye(2, 2);",
    "return {dbeta(0.5, 2, 3), dbinom(1, 3, 0.5), rlaplace(rng, 0, 1), dt(0.5, 3.0), dcauchy(0.5, 0, 1), rinvgamma(rng, 1, 1), ddirichlet(2.0*a, a + 1.0), dwishart(2.0*S, 3, S + S),",
    "        draws, where_valid, dt(0.0, 1.0, 0.0, 1.0)}; }"))
  # (the last has the arguments of ilike's only)
  expect_equal(as.numeric(f$cppdist_own(c(0.1, 0.4))), c(1:10, -log(pi)), tolerance = 1e-12)
})

test_that("draws by ilike's functions are not taken for draws by R's", {
  draws = ilike:::cpp_draws_in_r
  for (f in c("rbeta(rng, 2, 3)", "rt(rng, 3)", "rt(rng, 10, 3)", "rbinom(rng, 5, 0.5)", "rlaplace(rng, 0, 1)", "rmultinom(rng, 5, p)"))
    expect_false(draws(paste0("Parameters f(RandomNumberGenerator &rng) { return Parameters(\"x\", ", f, "); }")), label = f)
  for (f in c("rbeta(1, 2, 3)", "rt(10, 3)", "R::rbinom(5, 0.5)"))
    expect_true(draws(paste0("Parameters f(RandomNumberGenerator &rng) { return Parameters(\"x\", ", f, "); }")), label = f)
})

test_that("the example of distributions in C++ gives the posterior of its model", {
  recipe = compile(system.file("extdata", "lang_cpp_distributions.ilike", package = "ilike"))
  x = -2:3
  y = c(-3.1, -1.8, 0.2, 2.1, 9.0, 6.2)
  target = function(b, l) -log(4) - abs(b)/2 - l - exp(-l) + sum(dt((y - b*x)/exp(l), 4, log = TRUE) - l)
  for (at in list(c(1.5, 0.2), c(-3, 1), c(0, -2)))
    expect_equal(evaluate_log(recipe, parameters = list(slope = at[1], log_sigma = at[2])), target(at[1], at[2]), tolerance = 1e-10)
  # the evidence and the posterior mean of the slope, by importance sampling from the prior and on a grid
  b = seq(-4, 8, by = 0.03)
  l = seq(-4, 5, by = 0.03)
  density = outer(b, l, Vectorize(function(b, l) exp(target(b, l))))
  directory = withr::local_tempdir()
  IS(recipe, number_of_importance_points = 20000, results_path = directory, results_name = "x", seed = 1)
  output = load_smc_output(file.path(directory, "x"), wide = TRUE)
  weight = exp(output$LogWeight - max(output$LogWeight))
  expect_equal(sum(output$slope*weight)/sum(weight), sum(b*density)/sum(density), tolerance = 0.03)
})
