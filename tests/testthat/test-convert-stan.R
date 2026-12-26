# Converting Stan programs to the ilike language (dev/plan.md 3.4, C230): the
# translated models' log densities against R's, and refusals.

stan_compile = function(program, data)
{
  f = tempfile(fileext = ".ilike")
  ilike::convert_stan_model(program, data, output = f)
  ilike::compile(f)
}

test_that("eight schools is translated, with the constraint on tau giving a half-Cauchy prior", {
  program = '
data { int<lower=0> J; array[J] real y; array[J] real<lower=0> sigma; }
parameters { real mu; real<lower=0> tau; vector[J] eta; }
transformed parameters { vector[J] theta = mu + tau * eta; }
model {
  mu ~ normal(0, 5);
  tau ~ cauchy(0, 5);
  eta ~ std_normal();
  y ~ normal(theta, sigma);
}
generated quantities { real z = mu; }'
  d = list(J = 8, y = c(28, 8, -3, 7, -1, 1, 18, 12), sigma = c(15, 10, 16, 11, 9, 11, 10, 18))
  expect_warning(text <- ilike::convert_stan_model(program, d), "generated quantities")
  expect_match(text, "tau ~ halfcauchy(5)", fixed = TRUE)
  expect_match(text, "move m = nuts([mu, tau, eta]", fixed = TRUE)
  recipe = suppressWarnings(stan_compile(program, d))
  P = list(mu = 1.5, tau = 3.2, eta = seq(-1, 1, length = 8))
  theta = P$mu + P$tau*P$eta
  truth = dnorm(P$mu, 0, 5, log = TRUE) + log(2) + dcauchy(P$tau, 0, 5, log = TRUE) + sum(dnorm(P$eta, log = TRUE)) +
    sum(dnorm(d$y, theta, d$sigma, log = TRUE))
  expect_equal(ilike::evaluate_log(recipe, parameters = P), truth, tolerance = 1e-10)
})

test_that("a regression with a matrix-vector product, logistic and negative binomial models", {
  set.seed(1)
  X = matrix(round(rnorm(12), 2), 6); y = round(rnorm(6), 2)
  program = '
data { int N; int K; matrix[N, K] X; vector[N] y; }
parameters { real alpha; vector[K] beta; real<lower=0> sigma; }
model {
  alpha ~ normal(0, 10); beta ~ normal(0, 2); sigma ~ exponential(1);
  y ~ normal(alpha + X * beta, sigma);
}'
  recipe = stan_compile(program, list(N = 6, K = 2, X = X, y = y))
  P = list(alpha = 0.3, beta = c(0.5, -0.7), sigma = 1.3)
  truth = dnorm(0.3, 0, 10, log = TRUE) + sum(dnorm(P$beta, 0, 2, log = TRUE)) + dexp(1.3, 1, log = TRUE) +
    sum(dnorm(y, P$alpha + X %*% P$beta, P$sigma, log = TRUE))
  expect_equal(ilike::evaluate_log(recipe, parameters = P), truth, tolerance = 1e-10)
  # bernoulli_logit with target += ..._lpmf, and neg_binomial_2
  program = '
data { int N; array[N] int z; vector[N] x; array[N] int counts; }
parameters { real a; real b; real<lower=0> phi; }
model {
  a ~ normal(0, 2);
  b ~ student_t(3, 0, 1);
  phi ~ gamma(2, 0.5);
  target += bernoulli_logit_lpmf(z | a + b * x);
  for (n in 1:N) counts[n] ~ neg_binomial_2(exp(a), phi);
}'
  d = list(N = 5, z = c(1, 0, 1, 1, 0), x = c(-1, 0.5, 2, 0.1, -0.3), counts = c(3, 0, 7, 2, 1))
  recipe = stan_compile(program, d)
  P = list(a = 0.4, b = -0.8, phi = 2.5)
  truth = dnorm(0.4, 0, 2, log = TRUE) + dt(-0.8, 3, log = TRUE) + dgamma(2.5, 2, 0.5, log = TRUE) +
    sum(dbinom(d$z, 1, plogis(P$a + P$b*d$x), log = TRUE)) + sum(dnbinom(d$counts, size = P$phi, mu = exp(P$a), log = TRUE))
  expect_equal(ilike::evaluate_log(recipe, parameters = P), truth, tolerance = 1e-10)
})

test_that("truncation, bounded parameters without priors, target += expressions and a simplex", {
  program = '
data { int N; array[N] int c; real w; }
parameters { real<lower=-1, upper=2> u; real<lower=0> s; simplex[3] p; }
model {
  s ~ normal(1, 2);
  w ~ normal(u, s) T[0, ];
  target += -0.5 * square(u);
  c ~ categorical(p);
}'
  d = list(N = 4, c = c(1, 3, 3, 2), w = 0.7)
  text = ilike::convert_stan_model(program, d)
  expect_match(text, "u ~ unif(-1, 2)", fixed = TRUE)
  expect_match(text, "p ~ dirichlet([1, 1, 1])", fixed = TRUE)
  expect_match(text, "s ~ tnorm(1, 2, 0, Inf)", fixed = TRUE)
  expect_match(text, "move m = nuts([u, s, p]", fixed = TRUE)
  recipe = stan_compile(program, d)
  P = list(u = 0.4, s = 1.1, p = c(0.2, 0.5, 0.3))
  truth = dunif(0.4, -1, 2, log = TRUE) + log(gamma(3)) + dnorm(1.1, 1, 2, log = TRUE) - pnorm(0, 1, 2, lower.tail = FALSE, log.p = TRUE) +
    dnorm(0.7, 0.4, 1.1, log = TRUE) - pnorm(0, 0.4, 1.1, lower.tail = FALSE, log.p = TRUE) - 0.5*0.4^2 + sum(log(P$p[d$c]))
  expect_equal(ilike::evaluate_log(recipe, parameters = P), truth, tolerance = 1e-10)
})

# (C2980)
test_that("a renewal equation: matrices filled from their earlier rows, slices that move, data of three dimensions", {
  program = 'data { int M; int N; int N0; int P; array[M] matrix[N, P] X; array[N] real si; array[N, M] int d; array[M] int start; array[M] int end; }
    transformed data { vector[N] rev; for (i in 1:N) rev[i] = si[N - i + 1]; }
    parameters { array[M] real<lower=0> mu; array[M] real<lower=0> y; vector[P] a; }
    transformed parameters { matrix[N, M] inf = rep_matrix(0, N, M); matrix[N, M] R = rep_matrix(0, N, M); matrix[N, M] adj = R;
      { matrix[N, M] total = rep_matrix(0, N, M);
        for (m in 1:M) {
          inf[1:N0, m] = rep_vector(y[m], N0); total[2:N0, m] = cumulative_sum(inf[2:N0, m]);
          R[ : , m] = mu[m] * exp(-X[m] * a); adj[1:N0, m] = R[1:N0, m];
          for (i in (N0 + 1):N) { real conv = dot_product(sub_col(inf, 1, m, i - 1), tail(rev, i - 1));
            total[i, m] = total[i - 1, m] + inf[i - 1, m]; adj[i, m] = ((50 - total[i, m]) / 50) * R[i, m]; inf[i, m] = adj[i, m] * conv; } } } }
    model { mu ~ normal(1, 1); y ~ normal(0, 1); a ~ normal(0, 1);
      for (m in 1:M) d[start[m]:end[m], m] ~ poisson(inf[start[m]:end[m], m]); }'
  set.seed(1)
  d = list(M = 2, N = 7, N0 = 3, P = 2, X = array(round(rnorm(28), 2), c(2, 7, 2)), si = c(0.5, 0.3, 0.1, 0.05, 0.03, 0.01, 0.01), d = matrix(rpois(14, 1), 7), start = c(2, 4), end = c(7, 6))
  recipe = stan_compile(program, d)
  truth = function(p)
  {
    o = sum(dnorm(p$mu, 1, 1, log = TRUE), dnorm(p$y, log = TRUE), dnorm(p$a, log = TRUE))
    for (m in 1:2)
    {
      I = total = numeric(7)
      I[1:3] = p$y[m]
      total[2:3] = cumsum(I[2:3])
      R = p$mu[m]*exp(-as.vector(d$X[m, , ] %*% p$a))
      for (i in 4:7) { total[i] = total[i - 1] + I[i - 1]; I[i] = (50 - total[i])/50*R[i]*sum(I[1:(i - 1)]*d$si[(i - 1):1]) }
      r = d$start[m]:d$end[m]
      o = o + sum(dpois(d$d[r, m], I[r], log = TRUE))
    }
    o
  }
  p = list(mu = c(1.2, 0.8), y = c(0.5, 2), a = c(0.3, -0.2))
  q = list(mu = c(0.6, 1.9), y = c(1.5, 0.7), a = c(-0.5, 0.4))
  value = function(p) ilike::evaluate_log(recipe, parameters = p)
  expect_equal(value(p) - value(q), truth(p) - truth(q), tolerance = 1e-10)
  g = ilike::check_gradient(recipe, p)
  expect_lt(max(abs(g$error)/pmax(1, abs(g$gradient))), 1e-6)
})

test_that("a variable read before its last assignment is not given its last value", {
  convert = function(body) ilike::convert_stan_model(paste0("parameters { vector[3] x; } transformed parameters { ", body, " } model { x ~ normal(0, 1); target += sum(b); }"))
  expect_error(convert("vector[3] a = x; vector[3] b = a; a[1] = 0;"), "a is read by another statement before the last assignment", fixed = TRUE)
  expect_error(convert("vector[3] b = x; for (i in 1:2) b[i] = b[i + 1] + 1; b[3] = 5;"), "cannot be joined", fixed = TRUE)
  # (fine: a is not changed after b reads it; b's own earlier elements are not changed)
  expect_error(convert("vector[3] a = x; vector[3] b; a[1] = 0; b = a;"), NA)
  expect_match(convert("vector[3] b = rep_vector(0, 3); b[1] = x[1]; for (i in 2:3) b[i] = b[i - 1] * x[i];"), "- 1] * x[", fixed = TRUE)
})

test_that("rows times vectors, local arrays of three dimensions, and slices of a length that changes with the data", {
  program = 'functions { real part(int y, real t, vector b) { vector[rows(b) + 1] u = append_row(rep_vector(0, 1), t - b); return categorical_lpmf(y + 1 | softmax(cumulative_sum(u))); } }
    data { int N; int I; int K; array[N] int ii; array[N] int y; array[I] int m; matrix[N, K] X; array[N] vector[K] u; }
    transformed data { array[I] int pos; pos[1] = 1; for (i in 2:I) pos[i] = pos[i - 1] + m[i - 1]; }
    parameters { vector[K] w; vector[sum(m) - 1] free; real t; }
    transformed parameters { vector[sum(m)] b; b[1:(sum(m) - 1)] = free; b[sum(m)] = -sum(free); }
    model { array[N, I, 3] real p; w ~ normal(0, 1); free ~ normal(0, 1); t ~ normal(0, 1);
      for (n in 1:N) { for (i in 1:I) { p[n, i, 1] = X[n] * w; for (k in 2:3) p[n, i, k] = k * t + p[n, i, 1]; } target += -square(p[n, ii[n], y[n] + 1]) + u[n]\' * w; }
      for (n in 1:N) target += part(y[n], t, segment(b, pos[ii[n]], m[ii[n]])); }'
  set.seed(2)
  d = list(N = 5, I = 2, K = 2, ii = c(1, 2, 2, 1, 2), y = c(1, 2, 0, 0, 1), m = c(1, 2), X = matrix(round(rnorm(10), 2), 5), u = matrix(round(rnorm(10), 2), 5))
  recipe = stan_compile(program, d)
  truth = function(p)
  {
    b = list(p$free[1], c(p$free[2], -sum(p$free)))
    o = sum(dnorm(unlist(p), log = TRUE)) + sum(d$u %*% p$w)
    for (n in 1:5)
    {
      first = sum(d$X[n, ]*p$w)
      e = cumsum(c(0, p$t - b[[d$ii[n]]]))
      o = o - (first + if (d$y[n] == 0) 0 else (d$y[n] + 1)*p$t)^2 + e[d$y[n] + 1] - log(sum(exp(e)))
    }
    o
  }
  p = list(w = c(0.4, -1), free = c(0.3, 0.9), t = 0.5)
  expect_equal(ilike::evaluate_log(recipe, parameters = p), truth(p), tolerance = 1e-10)
  g = ilike::check_gradient(recipe, p)
  expect_lt(max(abs(g$error)/pmax(1, abs(g$gradient))), 1e-6)
})

# (C2940) a Cholesky factor of correlations is written as the correlations R = L L'
test_that("cholesky_factor_corr parameters: the distribution of L is Stan's, with and without a prior", {
  program = function(prior) paste0('parameters { cholesky_factor_corr[3] L; vector<lower=0>[3] s; vector[3] m; }
    model { ', prior, ' s ~ exponential(1); m ~ multi_normal_cholesky(rep_vector(0, 3), diag_pre_multiply(s, L)); target += L[3, 1]; }')
  expect_warning(text <- ilike::convert_stan_model(program("L ~ lkj_corr_cholesky(2.5);")), "L is a Cholesky factor, written as its correlation matrix L_corr", fixed = TRUE)
  expect_match(text, "L_corr ~ lkj(2.5, 3)", fixed = TRUE)
  full = function(l) { L = diag(3); L[lower.tri(L)] = l; L[2, 2] = sqrt(1 - l[1]^2); L[3, 3] = sqrt(1 - l[2]^2 - l[3]^2); L } # (from its elements below the diagonal)
  lower = function(l) { R = tcrossprod(full(l)); R[lower.tri(R)] }
  jacobian = function(l) log(abs(det(sapply(1:3, function(k) { h = replace(numeric(3), k, 1e-5); (lower(l + h) - lower(l - h))/2e-5 }))))
  points = list(list(l = c(0.3, -0.5, 0.2), s = c(1, 2, 0.5), m = c(0.2, -1, 0.4)), list(l = c(-0.6, 0.1, 0.7), s = c(0.4, 1, 1.5), m = c(1, 0.3, -0.7)))
  for (eta in c(2.5, NA))
  {
    recipe = suppressWarnings(stan_compile(program(if (is.na(eta)) "" else "L ~ lkj_corr_cholesky(2.5);"), list()))
    difference = vapply(points, function(p)
    {
      L = full(p$l)
      stan = (if (is.na(eta)) 0 else sum((3 - 2:3 + 2*eta - 2)*log(diag(L)[2:3]))) - sum(p$s) - sum(log(p$s*diag(L))) - sum(forwardsolve(diag(p$s) %*% L, p$m)^2)/2 + L[3, 1]
      ilike::evaluate_log(recipe, parameters = list(L_corr = tcrossprod(L), s = p$s, m = p$m)) + jacobian(p$l) - stan
    }, numeric(1))
    expect_equal(difference[1], difference[2], tolerance = 1e-8)
  }
  expect_error(ilike::convert_stan_model("parameters { array[2] cholesky_factor_corr[3] L; } model { }"), "L is an array of Cholesky factors", fixed = TRUE)
})

test_that("cholesky_decompose, its products, and multivariate normal densities as terms", {
  program = 'data { int N; array[N] real x; vector[N] y; matrix[2, 2] V; }
    parameters { real<lower=0> a; real<lower=0> r; vector[N] z; vector[N] u; vector[N] w; vector[2] m; matrix[N, 2] e; }
    transformed parameters { vector[N] f; array[N] vector[2] uw; matrix[N, 2] g;
      { matrix[N, N] S = gp_exp_quad_cov(x, a, r); matrix[N, N] L; for (n in 1:N) S[n, n] = S[n, n] + 0.01; L = cholesky_decompose(S); f = L * z; g = L * e; }
      for (n in 1:N) { uw[n, 1] = u[n]; uw[n, 2] = w[n]; } }
    model { a ~ normal(0, 1); r ~ gamma(2, 1); z ~ normal(0, 1); m ~ normal(0, 1); to_vector(e) ~ normal(0, 2);
      for (n in 1:N) uw[n] ~ multi_normal(m, V);
      target += multi_normal_lpdf(uw | rep_vector(0, 2), square(a) * V);
      y ~ normal(f + g[, 2], 1); }'
  d = list(N = 4, x = c(0, 0.5, 1.2, 3), y = c(0.3, -1, 0.5, 2), V = rbind(c(2, 0.6), c(0.6, 1)))
  recipe = stan_compile(program, d)
  normal = function(y, m, S) { L = t(chol(S)); -log(2*pi) - sum(log(diag(L))) - sum(forwardsolve(L, y - m)^2)/2 }
  truth = function(p)
  {
    L = t(chol(p$a^2*exp(-outer(d$x, d$x, "-")^2/(2*p$r^2)) + diag(0.01, 4)))
    uw = cbind(p$u, p$w)
    sum(dnorm(c(p$a, p$z, p$m), log = TRUE)) + dgamma(p$r, 2, 1, log = TRUE) + sum(dnorm(p$e, 0, 2, log = TRUE)) +
      sum(apply(uw, 1, normal, p$m, d$V)) + sum(apply(uw, 1, normal, c(0, 0), p$a^2*d$V)) + sum(dnorm(d$y, L %*% p$z + (L %*% p$e)[, 2], 1, log = TRUE))
  }
  set.seed(1)
  p = list(a = 0.8, r = 1.5, z = rnorm(4), u = rnorm(4), w = rnorm(4), m = c(0.2, -0.4), e = matrix(rnorm(8), 4))
  q = list(a = 1.6, r = 0.7, z = rnorm(4), u = rnorm(4), w = rnorm(4), m = c(1, 0.4), e = matrix(rnorm(8), 4))
  value = function(p) ilike::evaluate_log(recipe, parameters = p)
  expect_equal(value(p) - value(q), truth(p) - truth(q), tolerance = 1e-9)
  g = ilike::check_gradient(recipe, p)
  expect_lt(max(abs(g$error)/pmax(1, abs(g$gradient))), 1e-6)
})

# (C2880) Stan's density of a parameter with bounds is the distribution's own, 0 outside the bounds
test_that("priors of every kind on bounded parameters", {
  program = '
parameters {
  real<lower=0> a; real<lower=-1> b; real<lower=0, upper=3> c; real<upper=5> d; real<lower=0> e; real<lower=0.2> f; real<lower=0> g;
  real<lower=0> h; real<lower=1> i; real<lower=0> j; real<lower=0> k; real<lower=0, upper=4> l; vector<lower=0>[3] v; vector<lower=0>[2] w;
}
model {
  a ~ cauchy(1, 2); b ~ student_t(4, 0, 1.5); c ~ gamma(2, 1); d ~ lognormal(0, 1); e ~ uniform(0, 100); f ~ beta(2, 2); g ~ double_exponential(1, 2);
  h ~ uniform(0, a); i ~ weibull(2, 1.5); j ~ logistic(1, 1); k ~ chi_square(3); l ~ uniform(1, 9);
  v[1] ~ normal(0, 1); for (n in 2:3) v[n] ~ gamma(2, 1);
  for (n in 1:2) w[n] ~ exponential(2);
}'
  expect_warning(text <- ilike::convert_stan_model(program), "is written as a term of the target beside a prior that is flat between the bounds", fixed = TRUE)
  for (line in c("a ~ flat(0, Inf)", "c ~ unif(0, 3)", "d ~ unif(0, 5)", "e ~ unif(0, 100)", "f ~ unif(0.2, 1)", "h ~ unif(0, a)", "k ~ chisq(3)", "l ~ unif(1, 4)", "v[i0] ~ flat(0, Inf)", "w[n] ~ exp(2)"))
    expect_match(text, line, fixed = TRUE)
  recipe = suppressWarnings(stan_compile(program, list()))
  value = function(p) ilike::evaluate_log(recipe, parameters = p)
  truth = function(p) with(p, dcauchy(a, 1, 2, log = TRUE) + dt(b/1.5, 4, log = TRUE) + dgamma(c, 2, 1, log = TRUE) + dlnorm(d, 0, 1, log = TRUE) + dbeta(f, 2, 2, log = TRUE) -
    abs(g - 1)/2 - log(a) + dweibull(i, 2, 1.5, log = TRUE) + dlogis(j, 1, 1, log = TRUE) + dchisq(k, 3, log = TRUE) + dnorm(v[1], log = TRUE) +
    sum(dgamma(v[2:3], 2, 1, log = TRUE)) + sum(dexp(w, 2, log = TRUE)))
  p = list(a = 1.2, b = -0.3, c = 0.6, d = 2, e = 30, f = 0.4, g = 0.7, h = 0.9, i = 1.4, j = 0.2, k = 1.1, l = 2, v = c(0.4, 1.3, 2), w = c(0.2, 0.9))
  q = list(a = 3, b = 1.5, c = 2.5, d = 0.4, e = 2, f = 0.9, g = 2.2, h = 2.8, i = 2.4, j = 3, k = 4, l = 3.5, v = c(1.6, 0.2, 0.7), w = c(1.5, 0.3))
  expect_equal(value(p) - value(q), truth(p) - truth(q), tolerance = 1e-10)
  g = ilike::check_gradient(recipe, p)
  expect_lt(max(abs(g$error)), 1e-5)
  for (outside in list(list(a = -0.1), list(b = -1.2), list(c = 3.1), list(d = -0.2), list(f = 0.1), list(h = 1.3), list(i = 0.9), list(l = 0.5), list(v = c(0.4, -1, 2)), list(v = c(-1, 1, 2))))
  {
    x = value(utils::modifyList(p, outside))
    expect_true(is.nan(x) || (x == -Inf)) # (the log of a negative number: ilike takes NaN as density 0)
  }
  # a distribution with a smaller support than the bounds, on one element
  part = 'parameters { vector[2] x; vector<lower=0>[2] y; } model { x ~ normal(0, 1); y[1] ~ beta(2, 3); y[2] ~ cauchy(1, 1); }'
  recipe = suppressWarnings(stan_compile(part, list()))
  at = function(y) ilike::evaluate_log(recipe, parameters = list(x = c(0, 0), y = y))
  expect_equal(at(c(0.3, 2)) - at(c(0.6, 0.5)), dbeta(0.3, 2, 3, log = TRUE) - dbeta(0.6, 2, 3, log = TRUE) + dcauchy(2, 1, 1, log = TRUE) - dcauchy(0.5, 1, 1, log = TRUE), tolerance = 1e-10)
  expect_identical(at(c(1.2, 1)), -Inf)
})

test_that("negative_infinity(), and log_sum_exp, short and long (by its partial sums)", {
  program = 'data { int n; } parameters { real<lower=0, upper=1> p; } transformed parameters { vector[n] l;
    for (i in 1:n) { if (i < 3) l[i] = negative_infinity(); else l[i] = binomial_lpmf(3 | i, p); } } model { target += log_sum_exp(l); }'
  recipe = stan_compile(program, list(n = 6))
  expect_equal(ilike::evaluate_log(recipe, parameters = list(p = 0.4)), log(sum(dbinom(3, 3:6, 0.4))), tolerance = 1e-12)
  # (C3160) the first terms are log(0)
  recipe = stan_compile(program, list(n = 300))
  for (p in c(0.02, 0.4)) expect_equal(ilike::evaluate_log(recipe, parameters = list(p = p)), log(sum(dbinom(3, 3:300, p))), tolerance = 1e-12)
  expect_lt(max(abs(ilike::check_gradient(recipe, list(p = 0.1))$error)), 1e-5)
  # of an expression
  recipe = stan_compile(sub("log_sum_exp(l)", "log_sum_exp(2 * l) + log_sum_exp(l)", program, fixed = TRUE), list(n = 60))
  expect_equal(ilike::evaluate_log(recipe, parameters = list(p = 0.4)), log(sum(dbinom(3, 3:60, 0.4)^2)) + log(sum(dbinom(3, 3:60, 0.4))), tolerance = 1e-12)
})

# (C2740) Stan's target has no normalising constant for bounds, which matters when they, or the normal's mean and sd, are parameters
test_that("bounds whose probability depends on parameters", {
  program = '
parameters { real<lower=0, upper=1> a; real<lower=0, upper=1 - a> b; real m; real<lower=0> tau; vector<lower=0>[2] x; real<lower=-1, upper=m> z; real<lower=0> h; }
model { m ~ normal(3, 1); tau ~ normal(0, 2); x ~ normal(m, tau); z ~ std_normal(); h ~ normal(0, tau); }'
  expect_warning(text <- ilike::convert_stan_model(program), "the density of x, z is written as a term of the target", fixed = TRUE)
  expect_match(text, "h ~ halfnorm(tau)", fixed = TRUE)
  recipe = suppressWarnings(stan_compile(program, list()))
  value = function(p) ilike::evaluate_log(recipe, parameters = p)
  truth = function(p) dnorm(p$m, 3, 1, log = TRUE) + dnorm(p$tau, 0, 2, log = TRUE) + sum(dnorm(p$x, p$m, p$tau, log = TRUE)) + dnorm(p$z, log = TRUE) +
    dnorm(p$h, 0, p$tau, log = TRUE)
  p = list(a = 0.3, b = 0.2, m = 1, tau = 0.5, x = c(0.4, 1.2), z = 0.1, h = 0.3)
  q = list(a = 0.8, b = 0.1, m = 2, tau = 1.5, x = c(2, 0.7), z = 1.4, h = 1)
  expect_equal(value(p) - value(q), truth(p) - truth(q), tolerance = 1e-10)
  p$b = 0.75
  expect_identical(value(p), -Inf)
})

# (C2790)
test_that("ordered vectors, a Dirichlet density as a term, arrays of simplexes, and slices that move with a loop", {
  program = r"(
data { int N; int K; vector[N] y; matrix[K, K] alpha; }
parameters { ordered[K] mu; positive_ordered[K] s; simplex[K] A1; simplex[K] A2; vector<lower=min(y) - sd(y)>[N] x; }
transformed parameters { array[K] simplex[K] A; A[1] = A1; A[2] = A2; }
model {
  mu ~ normal(0, 2);
  target += student_t_lpdf(s | 4, 0, 1);
  for (k in 1:K) target += dirichlet_lpdf(A[k] | alpha[k, : ]');
  for (t in 4:N) x[t] ~ normal(-sum(x[(t - 3):(t - 1)]), s[1]);
  y ~ normal(x, mu[K]^2);
})"
  d = list(N = 5, K = 2, y = c(0.3, 1, -0.2, 0.7, 1.1), alpha = rbind(c(2, 3), c(1.5, 4)))
  expect_warning(text <- ilike::convert_stan_model(program, d), "mu, s have a flat prior over the increasing vectors", fixed = TRUE)
  expect_match(text, "mu ~ ordered(K)", fixed = TRUE)
  expect_match(text, "s ~ ordered(flat(0, Inf), K)", fixed = TRUE)
  expect_match(ilike::convert_stan_model("parameters { array[2] simplex[3] A; } model { }"), "for (i0 in 1:2) A[i0, ] ~ dirichlet([1, 1, 1])", fixed = TRUE)
  recipe = suppressWarnings(stan_compile(program, d))
  value = function(p) ilike::evaluate_log(recipe, parameters = p)
  truth = function(p) sum(dnorm(p$mu, 0, 2, log = TRUE), dt(p$s, 4, log = TRUE), dnorm(d$y, p$x, p$mu[2]^2, log = TRUE)) +
    sum(sapply(4:5, function(t) dnorm(p$x[t], -sum(p$x[(t - 3):(t - 1)]), p$s[1], log = TRUE))) + sum((d$alpha - 1)*log(rbind(p$A1, p$A2))) +
    sum(lgamma(rowSums(d$alpha))) - sum(lgamma(d$alpha))
  p = list(mu = c(-1, 0.8), s = c(0.4, 1.2), A1 = c(0.3, 0.7), A2 = c(0.6, 0.4), x = c(0.1, 0.4, -0.3, 0.2, 0.5))
  q = list(mu = c(0.5, 1.5), s = c(1, 1.1), A1 = c(0.9, 0.1), A2 = c(0.2, 0.8), x = c(0.3, 0, 0.6, -0.1, 0.9))
  expect_equal(value(p) - value(q), truth(p) - truth(q), tolerance = 1e-10)
  p$mu = c(1, 0.8)
  expect_identical(value(p), -Inf)
})

test_that("parameters with no prior get flat ones, and a loop's limits keep their brackets", {
  program = '
data { int N; int K; vector[N] y; }
parameters { real a; vector[K] b; real<lower=0> s; real<upper=1> u; matrix[2, K] M; }
model { for (t in (K + 1):N) y[t] ~ normal(a + b[1] * y[t - 1] + b[2] * y[t - 2] + u + M[2, 1], s); }'
  d = list(N = 6, K = 2, y = c(0.5, 1, -1, 2, 0, 1))
  expect_warning(text <- ilike::convert_stan_model(program, d), "a, b, s, u, M have no prior in the program, so a flat one", fixed = TRUE)
  expect_match(text, "for (i0 in 1:2) for (j0 in 1:K) M[i0, j0] ~ flat()", fixed = TRUE)
  recipe = suppressWarnings(stan_compile(program, d))
  P = list(a = 0.1, b = c(0.3, -0.2), s = 1.5, u = 0.4, M = matrix(1:4/10, 2))
  mean = 0.1 + 0.3*d$y[2:5] - 0.2*d$y[1:4] + 0.4 + 0.2
  expect_equal(ilike::evaluate_log(recipe, parameters = P), sum(dnorm(d$y[3:6], mean, 1.5, log = TRUE)), tolerance = 1e-10)
  P$u = 1.1
  expect_identical(ilike::evaluate_log(recipe, parameters = P), -Inf)
})

test_that("transformed data are computed, and written as data if the model uses them", {
  program = '
/* a comment
   on two lines: it\'s `skipped` */
data { int N; int K; vector[N] x; vector[N] w; array[N] int g; matrix[N, K] A; array[2, 3] int cap; }
transformed data {
  vector[N] cx = (x - mean(x)) / sd(x);
  vector[N] lw;
  matrix[N, 3] X = [x\', w\', (x .* w)\']\';
  matrix[N, K + 1] B = append_col(rep_vector(1, N), A);
  matrix[K, K] C = A\' * A + diag_matrix(rep_vector(0.5, K));
  int half = N / 2;                  // integer division
  int seen = 0;
  array[2] int s;
  real unused = log10(100.0);
  vector[2] part = segment(x, 2, 2);
  for (i in 1:N) { real t = w[i]; lw[i] = log(t) + (g[i] == 2 ? 1 : 0); }
  for (i in 1:2) {
    s[i] = sum(cap[i]);
    if (s[i] > 0) seen += 1; else if (s[i] == 0) seen += 10; else seen = -1;
  }
}
parameters { real a; vector[3] b; vector[K] m; real<lower=0> sd1; }
model {
  a ~ normal(half, seen);
  b ~ normal(0, 1);
  m ~ multi_normal(part, C);
  sd1 ~ exponential(1);
  lw ~ normal(a + X * b, sd1);
  g ~ poisson_log(a * cx + B[1, 2]);
}'
  A = matrix(c(0.5, 1, -1, 2, 0.3, 0.1, -0.4, 1, 0, 2), 5)
  d = list(N = 5, K = 2, x = c(1, 2, 4, 3, 7), w = c(0.5, 2, 1, 3, 1.5), g = c(1, 2, 0, 2, 3), A = A, cap = rbind(c(0, 1, 1), c(0, 0, 0)))
  text = suppressWarnings(ilike::convert_stan_model(program, d))
  expect_match(text, "half = 2;", fixed = TRUE)
  expect_match(text, "seen = 11;", fixed = TRUE)
  expect_false(grepl("unused", text))
  recipe = stan_compile(program, d)
  P = list(a = 0.2, b = c(0.1, -0.2, 0.05), m = c(1, 3), sd1 = 1.3)
  S = crossprod(A) + diag(0.5, 2)
  r = P$m - c(2, 4)
  cx = (d$x - mean(d$x))/sd(d$x)
  truth = dnorm(0.2, 2, 11, log = TRUE) + sum(dnorm(P$b, log = TRUE)) - log(2*pi) - 0.5*log(det(S)) - 0.5*sum(r*solve(S, r)) + dexp(1.3, log = TRUE) +
    sum(dnorm(log(d$w) + (d$g == 2), 0.2 + cbind(d$x, d$w, d$x*d$w) %*% P$b, 1.3, log = TRUE)) + sum(dpois(d$g, exp(0.2*cx + A[1, 1]), log = TRUE))
  expect_equal(ilike::evaluate_log(recipe, parameters = P), truth, tolerance = 1e-10)
})

test_that("the generalised linear model distributions, and what the transformed data block cannot do", {
  X = matrix(c(1, 0.5, -1, 2, 0.3, 1, 0.2, -0.7), 4)
  d = list(N = 4, X = X, y = c(1, 0, 1, 1))
  recipe = stan_compile('data { int N; matrix[N, 2] X; array[N] int y; } parameters { real a; vector[2] b; }
                         model { a ~ normal(0, 1); b ~ normal(0, 1); y ~ bernoulli_logit_glm(X, a, b); y ~ poisson_log_glm(X, a, b); }', d)
  eta = 0.3 + X %*% c(0.5, -1)
  expect_equal(ilike::evaluate_log(recipe, parameters = list(a = 0.3, b = c(0.5, -1))),
               sum(dnorm(c(0.3, 0.5, -1), log = TRUE)) + sum(dbinom(d$y, 1, plogis(eta), log = TRUE)) + sum(dpois(d$y, exp(eta), log = TRUE)), tolerance = 1e-10)
  # (a long product is written with %*%)
  set.seed(1)
  X = matrix(round(rnorm(75), 2), 3)
  program = 'data { int N; int K; matrix[N, K] X; vector[N] y; } parameters { vector[K] b; } transformed parameters { vector[K] h = b / 2; }
             model { b ~ normal(0, 1); y ~ normal(X * h, 2); }'
  d = list(N = 3, K = 25, X = X, y = c(1, 0, 2))
  expect_match(ilike::convert_stan_model(program, d), "%*% h), 2)", fixed = TRUE)
  b = rnorm(25)
  expect_equal(ilike::evaluate_log(stan_compile(program, d), parameters = list(b = b)), sum(dnorm(b, log = TRUE)) + sum(dnorm(d$y, X %*% b/2, 2, log = TRUE)), tolerance = 1e-10)
  refuse = function(block, message)
    expect_error(ilike::convert_stan_model(paste0("data { int N; vector[N] y; } transformed data { ", block, " } parameters { real a; } model { a ~ normal(0, 1); y ~ normal(a, 1); }"),
                                           list(N = 2, y = c(1, 2))), message, fixed = TRUE)
  refuse("real z = bessel_first_kind(1, y[1]);", "transformed data: the function bessel_first_kind cannot be computed")
  refuse("real z = y[3];", "an index of y is outside 1 to 2")
  refuse("vector[3] z = y;", "z has 2 values where its declaration has 3")
  refuse("real z = y * y;", "* does not take these two vectors")
})

test_that("a program's functions: formulas, loops, matrices, densities, and calls on data", {
  program = '
functions {
  real growth(real t, real omega, real theta) { real p = t ^ omega; return p / (p + theta ^ omega); }
  vector line(real k, vector d, matrix A, vector t) { return (k + A * d) .* t; }
  real bent(real x, real a) {
    real z = x - a;
    if (z > 0) { z = 2 * z; return z; } else if (a > 10) return 0;
    z += 1;
    return z / 3;
  }
  vector steps(vector d, real m, int S) {      // each element from the one before
    vector[S] g; real last = m;
    for (i in 1:S) { if (d[i] > 0) g[i] = last + d[i]; else g[i] = last * d[i]; last = g[i]; }
    return g;
  }
  matrix cov2(vector s, real r) {
    matrix[2, 2] C;
    C[1, 1] = square(s[1]); C[2, 2] = square(s[2]); C[1, 2] = s[1] * s[2] * r; C[2, 1] = C[1, 2];
    return C;
  }
  real part_lpdf(real y, real m, real w) { return log_mix(w, normal_lpdf(y | m, 1), cauchy_lpdf(y | m, 2)); }
  real item(int y, real theta, vector beta) {
    vector[rows(beta) + 1] u = append_row(rep_vector(0, 1), theta - beta);
    return categorical_lpmf(y + 1 | softmax(cumulative_sum(u)));
  }
  matrix design(vector t, vector change, int N, int S) {
    matrix[N, S] A = rep_matrix(0, N, S); row_vector[S] a = rep_row_vector(0, S); int at = 1;
    for (i in 1:N) { while (at <= S && t[i] >= change[at]) { a[at] = 1; at = at + 1; } A[i] = a; }
    return A;
  }
}
data { int N; int S; vector[N] t; vector[S] change; vector[N] y; array[N] int g; array[N] int c; vector[2] z; }
transformed data { matrix[N, S] A = design(t, change, N, S); real top = max(A[2:N, 1]) + sum(A[ : , 2]); }
parameters { real k; vector[S] d; real<lower=0> omega; real<lower=0> theta; vector<lower=0>[2] s; real<lower=-1, upper=1> r; vector[2] beta; }
transformed parameters {
  vector[N] mean1 = line(k, d, A, t);
  vector[S] g1 = steps(d, k, S);
  vector[N] gf;
  for (n in 1:N) gf[n] = growth(t[n], omega, theta);
}
model {
  k ~ normal(top, 1); d ~ normal(0, 1); beta ~ normal(0, 1);
  omega ~ gamma(2, 1); theta ~ gamma(2, 1); s ~ exponential(1);
  z ~ multi_normal([k, 0.5]\', cov2(s, r));
  y ~ normal(mean1 + gf, 1);
  for (n in 1:N) {
    y[n] ~ part(bent(k, t[n]), 0.3);
    target += item(c[n], k, beta);
    y[n] ~ normal(g1[g[n]] + steps(d, 0.5, S)[g[n]], 2);
  }
  target += -0.5 * dot_self(g1) + dot_product(d, change) + mean(t) + normal_lpdf(d | k, 2) * 2;
}'
  d = list(N = 4, S = 3, t = c(1, 2, 3.5, 5), change = c(1.5, 3, 4), y = c(0.3, 1, -0.5, 2), g = c(1, 3, 2, 3), c = c(0, 2, 1, 2), z = c(0.4, 0.2))
  recipe = suppressWarnings(stan_compile(program, d))
  A = outer(d$t, d$change, ">=")*1
  log_density = function(k, d1, omega, theta, s, r, beta)
  {
    steps = function(m) { g = numeric(3); for (i in 1:3) { g[i] = if (d1[i] > 0) m + d1[i] else m*d1[i]; m = g[i] }; g }
    bent = function(x, a) { z = x - a; if (z > 0) 2*z else if (a > 10) 0 else (z + 1)/3 }
    S = matrix(c(s[1]^2, prod(s)*r, prod(s)*r, s[2]^2), 2)
    e = d$z - c(k, 0.5)
    g1 = steps(k)
    out = dnorm(k, max(A[2:4, 1]) + sum(A[, 2]), 1, log = TRUE) + sum(dnorm(c(d1, beta), log = TRUE)) + sum(dgamma(c(omega, theta), 2, 1, log = TRUE)) +
      sum(dexp(s, log = TRUE)) - log(2) - log(2*pi) - 0.5*log(det(S)) - 0.5*sum(e*solve(S, e)) +
      sum(dnorm(d$y, (k + A %*% d1)*d$t + d$t^omega/(d$t^omega + theta^omega), 1, log = TRUE)) -
      0.5*sum(g1^2) + sum(d1*d$change) + mean(d$t) + 2*sum(dnorm(d1, k, 2, log = TRUE))
    for (n in 1:4)
    {
      m = bent(k, d$t[n])
      p = exp(cumsum(c(0, k - beta)))
      out = out + log(0.3*dnorm(d$y[n], m) + 0.7*dcauchy(d$y[n], m, 2)) + log(p[d$c[n] + 1]/sum(p)) +
        dnorm(d$y[n], g1[d$g[n]] + steps(0.5)[d$g[n]], 2, log = TRUE)
    }
    out
  }
  for (P in list(list(k = 1.7, d = c(0.3, -0.4, 0.2), omega = 1.2, theta = 2, s = c(1, 0.7), r = 0.3, beta = c(0.2, -0.5)),
                 list(k = 4.2, d = c(-0.3, 0.4, -1), omega = 0.6, theta = 1, s = c(0.5, 2), r = -0.6, beta = c(1, 0))))
  {
    expect_equal(ilike::evaluate_log(recipe, parameters = P), do.call(log_density, stats::setNames(P, c("k", "d1", "omega", "theta", "s", "r", "beta"))), tolerance = 1e-10)
    expect_lt(max(ilike::check_gradient(recipe, P)$error), 1e-5)
  }
  # a formula keeps the loop of a vectorised statement
  expect_match(ilike::convert_stan_model('functions { vector twice(vector x, real a) { return 2 * x + a; } }
    data { int N; vector[N] x; vector[N] y; } parameters { real a; } model { a ~ normal(0, 1); y ~ normal(twice(x, a), 1); }', list(N = 2, x = 1:2, y = 1:2)),
    "for (i1 in 1:N) y[i1] ~ norm((2 * x[i1]) + a, 1)", fixed = TRUE)
})

test_that("densities of expressions and transformed variables, elements chosen by arrays, and branches known from the data", {
  program = '
data { int N; int J; vector[N] y; array[N] int g; vector[J] w; int prior_only; int form; }
parameters { vector[J] a; real<lower=0> s; real m; }
transformed parameters { vector[J] b = m + a .* w; }
model {
  a ~ normal(0, 1);
  b ~ normal(1, 2);                             // no Jacobian: a term of the target, as in Stan
  target += student_t_lpdf(s | 3, 0, 10) - 1 * student_t_lccdf(0 | 3, 0, 10);
  sum(a) ~ normal(0, 0.1);
  target += normal_lpdf(m | 0, 3);
  if (!prior_only) {
    if (form == 1) y ~ normal(b[g], 1); else y ~ normal(a[g] + m, (s * w)[g]);
  }
}'
  d = list(N = 4, J = 2, y = c(1, 0.5, -1, 2), g = c(1, 2, 2, 1), w = c(0.5, 2), prior_only = 0, form = 2)
  recipe = suppressWarnings(stan_compile(program, d))
  a = c(0.3, -0.6); s = 1.4; m = 0.2
  truth = sum(dnorm(a, log = TRUE)) + sum(dnorm(m + a*d$w, 1, 2, log = TRUE)) + log(2*dt(s/10, 3)/10) + dnorm(sum(a), 0, 0.1, log = TRUE) + dnorm(m, 0, 3, log = TRUE) +
    sum(dnorm(d$y, a[d$g] + m, s*d$w[d$g], log = TRUE))
  expect_equal(ilike::evaluate_log(recipe, parameters = list(a = a, s = s, m = m)), truth, tolerance = 1e-10)
})

# (C2720) variables assigned in parts, again, or within a loop
stan_same_density = function(program, d, points, log_density, gradient = TRUE)
{
  recipe = suppressWarnings(stan_compile(program, d))
  for (P in points) expect_equal(ilike::evaluate_log(recipe, parameters = P), do.call(log_density, P), tolerance = 1e-10)
  if (gradient) expect_lt(max(ilike::check_gradient(recipe, points[[1]])$error), 1e-5)
  invisible(recipe)
}

test_that("a series defined from its own earlier elements is one node: GARCH and ARMA models", {
  y = c(0.3, -1.2, 0.8, 2, -0.4, 0.1)
  stan_same_density('data { int T; vector[T] y; real s1; } parameters { real mu; real<lower=0> a0; real<lower=0, upper=1> a1; real<lower=0, upper=1> b1; }
    model { array[T] real sigma; sigma[1] = s1; for (t in 2:T) sigma[t] = sqrt(a0 + a1 * square(y[t - 1] - mu) + b1 * square(sigma[t - 1])); y ~ normal(mu, sigma); }',
    list(T = 6, y = y, s1 = 0.7), list(list(mu = 0.1, a0 = 0.5, a1 = 0.3, b1 = 0.6), list(mu = -1, a0 = 1.5, a1 = 0.1, b1 = 0.2)), function(mu, a0, a1, b1)
    { s = 0.7; for (t in 2:6) s[t] = sqrt(a0 + a1*(y[t - 1] - mu)^2 + b1*s[t - 1]^2); sum(dnorm(y, mu, s, log = TRUE)) })
  stan_same_density('data { int T; vector[T] y; } parameters { real mu; real phi; real theta; real<lower=0> sigma; }
    model { vector[T] nu; vector[T] err; mu ~ normal(0, 10); phi ~ normal(0, 2); theta ~ normal(0, 2); sigma ~ cauchy(0, 2.5);
      nu[1] = mu + phi * mu; err[1] = y[1] - nu[1]; for (t in 2:T) { nu[t] = mu + phi * y[t - 1] + theta * err[t - 1]; err[t] = y[t] - nu[t]; } err ~ normal(0, sigma); }',
    list(T = 6, y = y), list(list(mu = 0.2, phi = 0.5, theta = -0.4, sigma = 1.3)), function(mu, phi, theta, sigma)
    { e = y[1] - mu - phi*mu; for (t in 2:6) e[t] = y[t] - mu - phi*y[t - 1] - theta*e[t - 1]
      sum(dnorm(c(mu, phi, theta), 0, c(10, 2, 2), log = TRUE)) + log(2) + dcauchy(sigma, 0, 2.5, log = TRUE) + sum(dnorm(e, 0, sigma, log = TRUE)) })
})

test_that("nuts is given for an array of simplexes", { # (C3160)
  text = suppressWarnings(ilike::convert_stan_model("data { int n; int y[n]; int g[n]; } parameters { simplex[3] q[2]; } model { for (i in 1:n) y[i] ~ categorical(q[g[i]]); }", list(n = 4, y = c(1, 3, 2, 3), g = c(1, 1, 2, 2))))
  expect_match(paste(text, collapse = "\n"), "nuts([q]", fixed = TRUE)
})

test_that("a series that reads several of its earlier elements: a hidden Markov model's forward algorithm", {
  y = c(0.3, -1.2, 0.8, 2, -0.4, 0.1, 1.5, -0.2, 0.7, 2.2, -1, 0.4)
  stan_same_density('data { int T; int K; vector[T] y; } parameters { array[K] simplex[K] P; vector[K] m; }
    transformed parameters { array[T] vector[K] la;
      { array[K] real acc;
        for (k in 1:K) la[1][k] = -log(K) + normal_lpdf(y[1] | m[k], 1);
        for (t in 2:T) for (k in 1:K) { for (j in 1:K) acc[j] = la[t - 1, j] + log(P[j, k]) + normal_lpdf(y[t] | m[k], 1); la[t, k] = log_sum_exp(acc); } } }
    model { m ~ normal(0, 2); for (k in 1:K) P[k] ~ dirichlet(rep_vector(2, K)); target += log_sum_exp(la[T]); }',
    list(T = 12, K = 3, y = y), list(list(P = rbind(c(0.7, 0.2, 0.1), c(0.1, 0.8, 0.1), c(0.3, 0.3, 0.4)), m = c(-1, 0, 1.5))), function(P, m)
    { a = dnorm(y[1], m)/3; for (t in 2:12) a = as.numeric(a %*% P)*dnorm(y[t], m); sum(dnorm(m, 0, 2, log = TRUE)) + 3*lgamma(6) + sum(log(P)) + log(sum(a)) }, gradient = FALSE)
})

test_that("variables of a loop's pass, changed variables, ranges, slices and branches on parameters", {
  d = list(N = 5, K = 3, y = c(0.3, -1.2, 0.8, 2, -0.4), g = c(1, 3, 2, 1, 3), X = matrix(c(1, 0.5, -1, 2, 0.3, 0.1, -0.4, 1, 0, 2, 1, 1, 0.2, -0.3, 0.7), 5), s = c(0, 2, 0, 1, 3))
  stan_same_density('data { int N; int K; vector[N] y; array[N] int g; matrix[N, K] X; array[N] int s; }
    parameters { real a; vector[K] b; vector[K - 1] f; real<lower=0, upper=1> p; }
    transformed parameters {
      vector[K] free; vector[N] seen; vector[N] mu = X * b; matrix[N, K] M;
      free[1:K - 1] = f; free[K] = -sum(f);
      seen[1] = 0; for (n in 2:N) seen[n] = seen[n - 1] + s[n - 1];      // of the data only: computed
      for (n in 1:N) mu[n] = exp(mu[n] / 4) + a;                          // changed after it is assigned
      M = rep_matrix(b\', N) + a * X;
    }
    model {
      array[K] real ps; real total = 0;
      a ~ normal(0, 1); b ~ normal(0, 1); f ~ normal(0, 1);
      for (k in 1:K) total += b[k] * free[k];
      target += total;
      for (n in 1:N) {
        int j = g[n]; real m = a;
        for (k in 1:K) { m = m + b[k] * X[n, k]; ps[k] = log(0.25 * k) + normal_lpdf(y[n] | free[k], 1); }
        y[n] ~ normal(m + free[j], 1);
        target += log_sum_exp(ps) + M[n, j] * seen[n];
        if (s[n] > 0) target += bernoulli_lpmf(1 | p) + s[n] * log(p); else target += log_sum_exp(bernoulli_lpmf(1 | p) + 2 * log(p), log1m(p));
        if (m > 0) { m = 2 * m; target += -m; }
        target += 0.1 * m;
      }
      X[ , 2] ~ normal(mu, 1);
      y[2:4] ~ normal(b[1], 2);
    }', d, list(list(a = 0.3, b = c(0.2, -0.5, 1), f = c(0.4, -0.1), p = 0.3), list(a = -0.7, b = c(1, 0.5, -0.2), f = c(-1, 0.6), p = 0.8)), function(a, b, f, p)
    {
      free = c(f, -sum(f)); seen = c(0, cumsum(d$s)[1:4]); mu = exp((d$X %*% b)/4) + a
      out = sum(dnorm(c(a, b, f), log = TRUE)) + sum(b*free) + sum(dnorm(d$X[, 2], mu, 1, log = TRUE)) + sum(dnorm(d$y[2:4], b[1], 2, log = TRUE))
      for (n in 1:5)
      {
        m = a + sum(b*d$X[n, ]); j = d$g[n]
        out = out + dnorm(d$y[n], m + free[j], 1, log = TRUE) + log(sum(0.25*(1:3)*dnorm(d$y[n], free, 1))) + (b[j] + a*d$X[n, j])*seen[n] +
          (if (d$s[n] > 0) log(p) + d$s[n]*log(p) else log(p^3 + 1 - p))
        if (m > 0) { m = 2*m; out = out - m }
        out = out + 0.1*m
      }
      out
    })
})

test_that("matrices: a covariance function with its Cholesky factor, products and joined columns", {
  x = c(0.5, 1, 2.2)
  y = c(0.3, -0.2, 1)
  stan_same_density('data { int N; array[N] real x; vector[N] y; } parameters { real<lower=0> rho; real<lower=0> alpha; real<lower=0> sigma; }
    model { matrix[N, N] cov = gp_exp_quad_cov(x, alpha, rho) + diag_matrix(rep_vector(sigma, N)); matrix[N, N] L = cholesky_decompose(cov);
      rho ~ gamma(25, 4); alpha ~ normal(0, 2); sigma ~ normal(0, 1); y ~ multi_normal_cholesky(rep_vector(0, N), L); }',
    list(N = 3, x = x, y = y), list(list(rho = 5, alpha = 1.2, sigma = 0.4)), function(rho, alpha, sigma)
    { S = alpha^2*exp(-outer(x, x, "-")^2/(2*rho^2)) + diag(sigma, 3)
      dgamma(rho, 25, 4, log = TRUE) + 2*log(2) + dnorm(alpha, 0, 2, log = TRUE) + dnorm(sigma, log = TRUE) - 1.5*log(2*pi) - 0.5*log(det(S)) - 0.5*sum(y*solve(S, y)) })
  d = list(N = 3, X = cbind(c(1, 0.5, -1), c(0.2, 1, 2)), y = c(1, 3, 2))
  stan_same_density('data { int N; matrix[N, 2] X; array[N] int y; } transformed data { vector[N] ones = rep_vector(1, N); }
    parameters { matrix[2, 2] A; row_vector[2] a1; matrix[3, 2] B; }
    model { matrix[N, 3] v = append_col(ones, append_col(ones, tanh(X * A + rep_matrix(a1, N))) * B);
      to_vector(A) ~ normal(0, 2); a1 ~ normal(0, 1); to_vector(B) ~ normal(0, 1); for (n in 1:N) y[n] ~ categorical_logit(v[n]\'); }',
    d, list(list(A = matrix(c(0.1, 0.4, -0.3, 0.2), 2), a1 = c(0.5, -0.5), B = matrix(1:6/5, 3))), function(A, a1, B)
    { v = cbind(1, cbind(1, tanh(sweep(d$X %*% A, 2, a1, "+"))) %*% B)
      sum(dnorm(A, 0, 2, log = TRUE)) + sum(dnorm(c(a1, B), log = TRUE)) + sum(v[cbind(1:3, d$y)] - log(rowSums(exp(v)))) })
})

test_that("functions that cannot be translated are refused with a message", {
  refuse = function(functions, model, message)
    expect_error(ilike::convert_stan_model(paste0("functions { ", functions, " } data { int N; vector[N] y; } parameters { real a; } model { a ~ normal(0, 1); y ~ normal(a, 1); ", model, " }"),
                                           list(N = 2, y = c(1, 2))), message, fixed = TRUE)
  refuse("real f(real x) { return x < 0 ? 0 : f(x - 1); }", "target += f(a);", "the function f calls itself too many times")
  refuse("void f_lp(real x) { target += x; }", "target += f_lp(a);", "the function f_lp changes the target")
  refuse("vector f(real t, vector y, real a) { return -a * y; }", "target += sum(dae_bdf(f, y, y, 0, {1.0}, a)[1]);", "differential-algebraic equations")
  refuse("real f(real x) { real z = x; while (z > 1) z = z / 2; return z; }", "target += f(a);", "the function f cannot be translated here")
  refuse("real f(real x) { return x; }", "target += f(a, a);", "the function f is called with 2 argument(s), but takes 1")
})

test_that("choices, comparisons and logical operators become ifelse", {
  program = '
data { int N; vector[N] y; vector[N] x; array[N] int w; int k; }
parameters { real a; real b; vector[N] u; real<lower = 0, upper = (k > 2) ? 4 : 9> s; }
transformed parameters {
  vector[N] m;
  for (n in 1:N) m[n] = n == 1 ? 0 : w[n] && !(a > b) ? a * x[n] : n <= k || x[n] == 1 ? b : -a;
  real c = a > 0 ? log(a) : b < 0 ? -1 : (a >= b) + 2 * !w[1];
}
model {
  a ~ normal(0, 1); b ~ normal(0, 1);
  u ~ normal(w[2] != 0 ? m : y, 1);
  y ~ normal(k == 3 ? u : m, s);
  target += c;
}'
  d = list(N = 5, y = c(0.5, 1, -1, 2, 0), x = c(1, 2, -1, 1, 3), w = c(0, 1, 0, 0, 1), k = 3)
  recipe = stan_compile(program, d)
  for (ab in list(c(0.5, 1.2), c(1.2, 0.5), c(-0.5, -1), c(-1, 0.5)))
  {
    a = ab[1]; b = ab[2]; u = c(0.1, -0.3, 0.8, 1, 0.2)
    m = c(0, sapply(2:5, function(n) if ((d$w[n] != 0) && !(a > b)) a*d$x[n] else if ((n <= 3) || (d$x[n] == 1)) b else -a))
    c0 = if (a > 0) log(a) else if (b < 0) -1 else (a >= b) + 2*(!d$w[1])
    truth = dnorm(a, log = TRUE) + dnorm(b, log = TRUE) + sum(dnorm(u, m, 1, log = TRUE)) + sum(dnorm(d$y, u, 1.5, log = TRUE)) + c0 - log(4)
    expect_equal(ilike::evaluate_log(recipe, parameters = list(a = a, b = b, u = u, s = 1.5)), truth, tolerance = 1e-10)
  }
})

test_that("what cannot be translated is refused with a message", {
  d = list(N = 2, y = c(1, 2))
  refuse = function(program, message) expect_error(ilike::convert_stan_model(program, d), message, fixed = TRUE)
  refuse('data { int N; vector[N] y; } parameters { cov_matrix[N] S; } model { y ~ multi_normal(y, S); }',
         "the parameter S has no prior")
  refuse('data { int N; vector[N] y; } parameters { real b; } model { real m = b; for (n in 1:N) { y[n] ~ normal(m, 1); m = m + b; } }',
         "m: a value is used before it is assigned")
  refuse('data { int N; vector[N] y; } parameters { real<lower=0> s; } model { s ~ von_mises(1, 2); y ~ normal(0, s); }',
         "the prior of s is von_mises on a constrained range")
  refuse('data { int N; vector[N] y; } parameters { real mu; } model { mu ~ normal(0, 1); target += bessel_first_kind(1, mu); }',
         "the function bessel_first_kind cannot be translated")
  refuse('data { int N; vector[N] y; vector[N] z; } parameters { real mu; } model { mu ~ normal(0, 1); y ~ normal(mu, 1); }',
         "the data z is not in the data given")
  refuse('data { int N; vector[N] y; } parameters { real mu; } model { mu ~ normal(0, 1); y ~ normal(mu > y, 1); }',
         "the operator > is translated between numbers only")
})

# (C3260) an element of a variable with more elements than are written out (5000),
# in a scratch variable: only the elements that are read are written. The prior's
# code, the diagonal mass and the names of the adaptation's output must manage
# this size too.
test_that("a topic model with thousands of word probabilities is converted and moved by nuts", {
  skip_on_cran()
  set.seed(1)
  V = 1100; M = 2; N = 300
  d = list(V = V, M = M, N = N, w = sample(V, N, TRUE), doc = rep(1:2, each = N/2), alpha = rep(0.5, 5), beta = rep(0.7, V))
  program = "data { int V; int M; int N; array[N] int w; array[N] int doc; vector[5] alpha; vector[V] beta; }
parameters { array[M] simplex[5] theta; array[5] simplex[V] phi; }
model {
  for (m in 1:M) theta[m] ~ dirichlet(alpha);
  for (k in 1:5) phi[k] ~ dirichlet(beta);
  for (n in 1:N) { array[5] real gamma;
    for (k in 1:5) gamma[k] = log(theta[doc[n], k]) + log(phi[k, w[n]]);
    target += log_sum_exp(gamma); } }"
  folder = tempfile("lda"); dir.create(folder); f = file.path(folder, "lda.ilike")
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  text = ilike::convert_stan_model(program, d)
  writeLines(sub("iterations(3000)", "iterations(30)", sub("iterations(1000)", "iterations(20)", text, fixed = TRUE), fixed = TRUE), f)
  recipe = ilike::compile(f)
  rows = function(n, K) { x = matrix(rexp(n*K), n); x/rowSums(x) }
  p = list(theta = rows(M, 5), phi = rows(5, V))
  mix = rowSums(p$theta[d$doc, ]*t(p$phi[, d$w]))
  prior = function(x, a) nrow(x)*(lgamma(sum(a)) - sum(lgamma(a))) + sum(t(log(x))*(a - 1))
  expect_equal(ilike::evaluate_log(recipe, parameters = p), sum(log(mix)) + prior(p$theta, d$alpha) + prior(p$phi, d$beta), tolerance = 1e-12)
  gradient = (0.7 - 1)/p$phi
  for (n in 1:N) gradient[, d$w[n]] = gradient[, d$w[n]] + p$theta[d$doc[n], ]/mix[n]
  expect_equal(as.vector(ilike:::evaluate_gradient_log(recipe, p, "phi")), as.vector(gradient), tolerance = 1e-10)

  old = setwd(folder); on.exit(setwd(old), add = TRUE, after = FALSE)
  suppressWarnings(ilike::MCMC(recipe, results_name = "lda", seed = 1, initial_values = list(p)))
  adaptation = ilike::load_mcmc_adaptation("lda")
  mass = adaptation$final$Value[grepl("mass[", adaptation$final$Parameter, fixed = TRUE)]
  expect_length(mass, M*4 + 5*(V - 1))
  expect_true(all(is.finite(mass)) && all(mass > 0))

  # an index outside the variable is still refused when converting
  expect_error(ilike::convert_stan_model(sub("phi[k, w[n]]", "phi[k, 1101]", program, fixed = TRUE), d), "outside 1 to 1100")
})

# (C3270) log_sum_exp of sums of logs of probabilities is the log of the sum of their
# products; where these underflow, and for other factors, it is as before
test_that("log_sum_exp of sums of logs of probabilities is written with their products", {
  program = 'data { int N; array[N] int w; } parameters { simplex[2] theta; array[2] simplex[3] phi; }
    model { for (n in 1:N) { vector[2] g; for (k in 1:2) g[k] = log(theta[k]) + log(phi[k, w[n]]); target += log_sum_exp(g); } }'
  d = list(N = 4, w = c(1, 3, 2, 3))
  tiny = rbind(c(1e-200, 0.4, 0.6), c(1e-210, 0.7, 0.3))
  density = function(theta, phi) { l = log(theta) + log(phi[, d$w]); m = apply(l, 2, max); sum(m + log(colSums(exp(sweep(l, 2, m))))) + 2*log(2) }
  stan_same_density(program, d, list(list(theta = c(0.3, 0.7), phi = rbind(c(0.2, 0.3, 0.5), c(0.6, 0.1, 0.3))),
                                     # (the products of the first word are 0 as doubles)
                                     list(theta = c(1e-150, 1), phi = tiny), list(theta = c(1 - 1e-120, 1e-120), phi = rbind(tiny[1, ]*c(1e-110, 1, 1), tiny[2, ]))), density, gradient = FALSE)
  text = paste(ilike::convert_stan_model(program, d), collapse = "\n")
  expect_match(text, "ifelse(theta[1]*phi[1, w[n]] + theta[2]*phi[2, w[n]] > 1e-290, log(", fixed = TRUE)
  # a factor that may be negative or large, and a bound that is only a check
  other = function(declaration, more = "") paste(suppressWarnings(ilike::convert_stan_model(paste0("data { int N; } parameters { ", declaration,
    " } ", more, " model { for (n in 1:N) { vector[2] g; for (k in 1:2) g[k] = log(a[k]) + log(b[k]); target += log_sum_exp(g); } }"), list(N = 2))), collapse = "\n")
  expect_match(other("vector<lower=0, upper=1>[2] a; vector<lower=0, upper=1>[2] b;"), "1e-290", fixed = TRUE)
  expect_no_match(other("vector<lower=0>[2] a; vector<lower=0, upper=1>[2] b;"), "1e-290", fixed = TRUE)
  expect_no_match(other("vector[2] a; simplex[2] b;"), "1e-290", fixed = TRUE)
  expect_no_match(other("simplex[2] b; vector[2] x;", "transformed parameters { vector<lower=0, upper=1>[2] a; for (k in 1:2) a[k] = x[k]/2; }"), "1e-290", fixed = TRUE)
})

test_that("differential equations become ode(...), with the program's tolerances", {
  program = function(call, declare = "array[T] vector[2] z", signature = "vector decay(real t, vector x, real a, real b)", result = "vector[2] d")
    paste0("functions { ", signature, " { ", result, "; real loss = a * x[1]; d[1] = -loss; if (t > 1) d[2] = loss - b * x[2]; else d[2] = loss; return d; }
           real total(array[] real ts, real a, real b, vector x0) { array[3] vector[2] w = ode_rk45(decay, x0, 0, ts, a, b); return sum(w[3]); } }
           data { int T; array[T] real ts; array[T] real y; } parameters { real<lower=0> a; real<lower=0> b; vector<lower=0>[2] x0; }
           transformed parameters { ", declare, " = ", call, "; }
           model { a ~ normal(0, 1); b ~ normal(0, 1); x0 ~ normal(1, 1); for (n in 1:T) y[n] ~ normal(z[n, 1] + 2 * z[n, 2], 0.5); target += -0.1 * total(ts, a, b, x0); }")
  data = list(T = 3, ts = c(0.5, 1, 2.5), y = c(1.2, 1.9, 3.4))
  file = tempfile(fileext = ".ilike")
  convert = function(...) suppressWarnings(ilike::convert_stan_model(program(...), data, output = file, overwrite = TRUE))
  expect_true(any(grepl("solver = implicit(tolerance = 1e-6)", suppressWarnings(ilike::convert_stan_model(program("ode_bdf(decay, x0, 0, ts, a, b)"), data)), fixed = TRUE)))
  expect_error(ilike::convert_stan_model(program("ode_rk45(decay, x0, 0, y, a, b)"), data[c("T", "ts")]), "the data y")
  # two tolerances for one solver
  expect_error(convert("ode_rk45_tol(decay, x0, 0, ts, 1e-9, 1e-10, 500, a, b)"), "different tolerances")
  convert("ode_rk45(decay, x0, 0, ts, a, b)")
  text = readLines(file)
  # (the call in the function is of the same equation, for the same times: one node)
  expect_length(grep("<- ode(", text, fixed = TRUE), 1)
  expect_true(any(grepl("solver = rk45(tolerance = 1e-6)", text, fixed = TRUE)))
  p = list(a = 0.7, b = 0.4, x0 = c(1.5, 0.6))
  # the exact solution: x1 = c exp(-a t); x2 by its integral, with the loss of x2 after time 1
  one = function(t) 1.5*exp(-0.7*t)
  two = function(t) if (t <= 1) 0.6 + 1.5 - one(t) else
    (0.6 + 1.5 - one(1))*exp(-0.4*(t - 1)) + 0.7*1.5*exp(-0.4*t)*(exp((0.4 - 0.7)*t) - exp(0.4 - 0.7))/(0.4 - 0.7)
  z = cbind(one(data$ts), vapply(data$ts, two, 0))
  exact = sum(dnorm(data$y, z[, 1] + 2*z[, 2], 0.5, log = TRUE)) - 0.1*sum(z[3, ]) + sum(dnorm(c(0.7, 0.4), 0, 1, log = TRUE)) + 2*log(2) + sum(dnorm(p$x0, 1, 1, log = TRUE)) - 2*log(pnorm(1)) # (x0 is above 0)
  # (finer than the default, whose error is larger at a jump of the rates at the start of a step)
  writeLines(sub("tolerance = 1e-6", "tolerance = 1e-10, absolute_tolerance = 1e-10", text, fixed = TRUE), file)
  expect_equal(ilike::evaluate_log(ilike::compile(file), parameters = p), exact, tolerance = 1e-6)
})

test_that("an equation for each subject in a loop becomes ode(...) in a loop, however the program keeps the solutions", {
  start = "functions { vector pk(real t, vector x, real ka, real ke) { vector[2] d; d[1] = -ka * x[1]; d[2] = ka * x[1] - ke * x[2]; return d; } }
           data { int J; int T; array[T] real ts; array[J, T] real tj; vector[J] dose; matrix[J, T] y; }
           parameters { vector<lower=0>[J] ka; real<lower=0> ke; real<lower=0> s; }"
  priors = "ka ~ normal(1, 1); ke ~ normal(0, 1); s ~ normal(0, 1);"
  programs = list(
    paste(start, "transformed parameters { array[J, T] vector[2] z; for (j in 1:J) z[j] = ode_rk45(pk, [dose[j], 0]', 0, ts, ka[j], ke); }
          model {", priors, "for (j in 1:J) for (n in 1:T) y[j, n] ~ normal(z[j, n, 2], s); }"),
    paste(start, "transformed parameters { matrix[J, T] c; for (j in 1:J) { array[T] vector[2] z = ode_rk45(pk, [dose[j], 0]', 0, ts, ka[j], ke); for (n in 1:T) c[j, n] = z[n, 2]; } }
          model {", priors, "for (j in 1:J) y[j] ~ normal(c[j], s); }"),
    paste(start, "model {", priors, "for (j in 1:J) { array[T] vector[2] z = ode_rk45(pk, [dose[j], 0]', 0, tj[j], ka[j], ke); y[j] ~ normal(z[ : , 2], s); } }"))
  ts = c(0.5, 1, 2, 4)
  data = list(J = 3, T = 4, ts = ts, tj = rbind(ts, 1.5*ts, ts + 0.3), dose = c(3, 5, 2), y = matrix(c(1.1, 0.9, 1, 1.6, 2.2, 1.2, 1.9, 3.1, 1.1, 1.5, 2.8, 0.7), 3))
  p = list(ka = c(0.8, 1.5, 0.6), ke = 0.3, s = 0.7)
  exact = function(times)
    sum(vapply(1:3, function(j) sum(dnorm(data$y[j, ], data$dose[j]*p$ka[j]/(p$ka[j] - p$ke)*(exp(-p$ke*times[j, ]) - exp(-p$ka[j]*times[j, ])), p$s, log = TRUE)), 0)) +
    sum(dnorm(p$ka, 1, 1, log = TRUE)) - 3*log(pnorm(1)) + sum(dnorm(c(p$ke, p$s), log = TRUE)) + 2*log(2) # (the bounds)
  for (k in 1:3)
  {
    file = tempfile(fileext = ".ilike")
    ilike::convert_stan_model(programs[[k]], data, output = file)
    expect_length(grep("for (j in 1:J) [ode1_1[j], ode1_2[j]] <- ode(", readLines(file), fixed = TRUE), 1)
    expect_equal(ilike::evaluate_log(ilike::compile(file), parameters = p), exact(if (k == 3) data$tj else matrix(ts, 3, 4, byrow = TRUE)), tolerance = 1e-6)
  }
  refused = sub("0, ts, ka[j], ke)", "0, ts, ka[j], ke)", sub("for (j in 1:J) z[j] =", "for (j in 2:J) z[j] =", programs[[1]], fixed = TRUE), fixed = TRUE)
  expect_error(ilike::convert_stan_model(refused, data), "does not go from 1")
})

test_that("products of large matrices, as in a neural network, are written as sums over layers", {
  program = "data { int N; int M; int K; matrix[N, M] x; array[N] int y; }
             transformed data { int J = 5; vector[N] ones = rep_vector(1, N); matrix[N, M + 1] x1 = append_col(ones, x); }
             parameters { matrix[M, J] alpha; matrix[J, K - 1] beta; row_vector[J] alpha1; row_vector[K - 1] beta1; }
             model { matrix[N, K] v = append_col(ones, append_col(ones, tanh(x1 * append_row(alpha1, alpha))) * append_row(beta1, beta));
                     to_vector(alpha) ~ normal(0, 1); to_vector(beta) ~ normal(0, 1); alpha1 ~ normal(0, 1); beta1 ~ normal(0, 1);
                     for (n in 1:N) y[n] ~ categorical_logit(v[n]'); }"
  x = outer(1:30, 1:40, function(i, j) round(sin(i*j)^2, 3))
  data = list(N = 30, M = 40, K = 3, x = x, y = rep(1:3, 10))
  file = tempfile(fileext = ".ilike")
  ilike::convert_stan_model(program, data, output = file)
  text = readLines(file)
  expect_length(grep("layer1[", text, fixed = TRUE), 2)
  expect_lt(max(nchar(text[!grepl("^data", text)])), 600)
  p = list(alpha = outer(1:40, 1:5, function(i, j) cos(i + j)/5), beta = outer(1:5, 1:2, function(i, j) sin(i - j)), alpha1 = c(0.1, -0.2, 0.3, 0, 0.5), beta1 = c(0.4, -0.3))
  v = cbind(1, cbind(1, tanh(cbind(1, x) %*% rbind(p$alpha1, p$alpha))) %*% rbind(p$beta1, p$beta))
  exact = sum(v[cbind(1:30, data$y)] - log(rowSums(exp(v)))) + sum(dnorm(unlist(p), log = TRUE))
  recipe = ilike::compile(file)
  expect_equal(ilike::evaluate_log(recipe, parameters = p), exact, tolerance = 1e-10)
  expect_lt(max(ilike::check_gradient(recipe, parameters = p, variables = c("beta", "alpha1", "beta1"))$error), 1e-6)
})

test_that("a Kronecker density written with eigenvectors becomes matnorm(), and nothing else does", {
  program = function(term) paste0("functions { matrix mv(matrix A, matrix B, matrix V) { return transpose(A * transpose(B * V)); } }
    data { int n1; int n2; matrix[n2, n1] y; matrix[n1, n1] d; } parameters { real<lower=0> a; cholesky_factor_corr[n2] L; real<lower=0> s; }
    transformed parameters { matrix[n1, n1] S = a * exp(-d); matrix[n1, n1] Q1; vector[n1] R1; matrix[n2, n2] Q2; vector[n2] R2; matrix[n2, n1] E; matrix[n2, n2] C = multiply_lower_tri_self_transpose(L);
      for (i in 1:n1) S[i, i] = S[i, i] + 0.01;
      Q1 = eigenvectors_sym(S); R1 = eigenvalues_sym(S); Q2 = eigenvectors_sym(C); R2 = eigenvalues_sym(C);
      for (i in 1:n2) for (j in 1:n1) E[i, j] = R2[i] * R1[j] + square(s); }
    model { a ~ lognormal(0, 1); s ~ lognormal(0, 1); L ~ lkj_corr_cholesky(2); target += ", term, "; }")
  good = "-0.5 * sum(y .* mv(Q1, Q2, mv(transpose(Q1), transpose(Q2), y) ./ E)) - 0.5 * sum(log(E))"
  y = matrix(c(0.3, -0.5, 1.1, 0.2, 0.9, -1.2, 0.4, 0.1, -0.3, 0.8, 0.6, -0.7), 3)
  data = list(n1 = 4, n2 = 3, y = y, d = outer(1:4, 1:4, function(i, j) (i - j)^2/3))
  file = tempfile(fileext = ".ilike")
  suppressWarnings(ilike::convert_stan_model(program(good), data, output = file))
  expect_true(any(grepl("y ~ matnorm(0, L_corr, S, s^2)", readLines(file), fixed = TRUE)))
  recipe = ilike::compile(file)
  C = matrix(c(1, 0.3, -0.2, 0.3, 1, 0.4, -0.2, 0.4, 1), 3)
  value = function(a, s) ilike::evaluate_log(recipe, parameters = list(a = a, L_corr = C, s = s))
  exact = function(a, s) { K = kronecker(a*exp(-data$d) + 0.01*diag(4), C) + s^2*diag(12); -0.5*sum(y*solve(K, as.vector(y))) - 0.5*as.numeric(determinant(K)$modulus) + dlnorm(a, log = TRUE) + dlnorm(s, log = TRUE) }
  expect_equal(value(1.3, 0.6) - value(0.7, 1.1), exact(1.3, 0.6) - exact(0.7, 1.1), tolerance = 1e-9)
  # (the determinant's part with the wrong factor)
  expect_error(suppressWarnings(ilike::convert_stan_model(program(sub("- 0.5 * sum(log", "- 0.4 * sum(log", good, fixed = TRUE)), data)), "is not that density")
})

# (C3580) data_file: the data beside the converted file (as for BUGS, whose test is fuller)
test_that("a Stan program's data can be written to a file", {
  program = "data { int N; vector[N] y; array[N] int g; }\nparameters { vector[2] a; }\nmodel { a ~ normal(0, 1); for (i in 1:N) y[i] ~ normal(a[g[i]], 2); }"
  d = list(N = 3, y = c(0.5, 1, -1), g = c(1, 2, 2))
  f = tempfile(fileext = ".ilike"); data = tempfile(fileext = ".rds")
  on.exit(unlink(c(f, data)))
  ilike::convert_stan_model(program, d, output = f, data_file = data)
  expect_equal(readRDS(data), d[c("y", "g")])
  expect_equal(ilike::evaluate_log(ilike::compile(f), parameters = list(a = c(0.3, -0.2))),
               sum(dnorm(c(0.3, -0.2), log = TRUE)) + sum(dnorm(d$y, c(0.3, -0.2, -0.2), 2, log = TRUE)), tolerance = 1e-12)
})

# (C3790) a matrix times a vector whose elements are computed: the vector is a node, and numbers
# that differ between its elements become data
test_that("a product with a computed vector keeps the vector as a node", {
  set.seed(3)
  X = matrix(round(rnorm(7*6), 2), 7, 6); d = list(N = 7, K = 6, X = X, L = c(1.5, 2.25, 0.7, 3.125, 4.4, 0.35), y = round(rnorm(7), 2))
  program = 'functions { vector scaled(vector L, real s, real l) { int K = rows(L); vector[K] out; for (k in 1:K) out[k] = s^2 * exp(-0.5 * l^2 * L[k]); return out; }
                         vector approx(matrix X, real s, real l, vector z, vector L) { vector[cols(X)] w = sqrt(scaled(L, s, l)); return X * (w .* z); } }
             data { int N; int K; matrix[N, K] X; vector[K] L; vector[N] y; } parameters { real<lower=0> s; real<lower=0> l; vector[K] z; }
             model { vector[N] mu = 0.5 + approx(X, s, l, z, L); for (n in 1:N) mu[n] = 2 * mu[n]; s ~ normal(0, 1); l ~ normal(0, 1); z ~ normal(0, 1); y ~ normal(mu, 1); }'
  text = ilike::convert_stan_model(program, d)
  expect_true(any(grepl("%*% weights1", text, fixed = TRUE)))
  expect_equal(lengths(regmatches(paste(text, collapse = " "), gregexpr("exp(", paste(text, collapse = " "), fixed = TRUE))), 1)
  P = list(s = 1.3, l = 0.6, z = c(0.4, -1, 0.2, 1.1, -0.3, 0.8))
  recipe = stan_compile(program, d)
  log_density = function(P) ilike::evaluate_log(recipe, parameters = P)
  exact = function(P) sum(dnorm(unlist(P), log = TRUE)) + sum(dnorm(d$y, 1 + 2 * as.numeric(X %*% (sqrt(P$s^2 * exp(-0.5 * P$l^2 * d$L)) * P$z)), 1, log = TRUE))
  Q = list(s = 0.4, l = 1.2, z = rev(P$z))
  expect_equal(log_density(P) - log_density(Q), exact(P) - exact(Q), tolerance = 1e-10) # (the half-normal priors' constants apart)
  g = ilike::check_gradient(recipe, P)
  expect_lt(max(g$error / pmax(1, abs(g$gradient))), 1e-5)
})

# (C3820) softmax, log_softmax and categorical_logit do not overflow where the scores are large, as Stan's do not:
# the density and its gradient against R's, with the largest score taken out
test_that("softmax and categorical_logit are right at large scores", {
  d = list(N = 5, x = c(-1.2, 0.3, 0.9, 2, -0.4), y = c(1, 2, 3, 4, 2))
  recipe = stan_compile('data { int N; vector[N] x; array[N] int y; } parameters { vector[4] a; vector[4] b; }
                         model { a ~ normal(0, 1); b ~ normal(0, 1); for (n in 1:N) y[n] ~ categorical_logit(a + b * x[n]); target += log_softmax(a)[2]; target += softmax(b)[3]; }', d)
  l = function(v) { v = v - max(v); v - log(sum(exp(v))) }
  exact = function(P) sum(dnorm(unlist(P), log = TRUE)) + sum(sapply(1:5, function(n) l(P$a + P$b * d$x[n])[d$y[n]])) + l(P$a)[2] + exp(l(P$b)[3])
  slope = function(P) # (exact: e_y - softmax)
  {
    e = function(k) as.numeric(1:4 == k)
    g = sapply(1:5, function(n) e(d$y[n]) - exp(l(P$a + P$b * d$x[n]))); s = exp(l(P$b))
    c(-P$a + rowSums(g) + e(2) - exp(l(P$a)), -P$b + as.numeric(g %*% d$x) + s[3] * (e(3) - s))
  }
  base = list(a = c(0.3, -0.8, 1.1, 0.2), b = c(-0.5, 0.9, 0.1, 1.3))
  for (scale in c(1, 100, 500, 1000, 5000)) for (sign in c(1, -1)) # (about 1, and beyond 700 both ways)
  {
    P = lapply(base, `*`, scale * sign)
    expect_equal(ilike::evaluate_log(recipe, parameters = P), exact(P), tolerance = 1e-12)
    g = unlist(lapply(c("a", "b"), function(v) as.vector(ilike:::evaluate_gradient_log(recipe, P, v))))
    expect_lt(max(abs(g - slope(P))) / max(1, abs(slope(P))), 1e-12)
  }
  # all the scores moved together: the same probabilities
  P = list(a = base$a + 800, b = base$b)
  expect_equal(ilike::evaluate_log(recipe, parameters = P), exact(P), tolerance = 1e-12)
})

# (C3840) the log of an element of softmax: the gradient also where the element is between e^-355 and e^-700
test_that("the gradient of the log of a small softmax probability is right", {
  recipe = stan_compile('parameters { vector[3] a; } model { a ~ normal(0, 100); target += log(softmax(a)[2]); }', list())
  for (gap in c(1, 340, 400, 600, 690))
  {
    a = c(gap, 0, -gap / 3)
    p = exp(a - max(a)); p = p / sum(p)
    expect_equal(ilike::evaluate_log(recipe, parameters = list(a = a)), sum(dnorm(a, 0, 100, log = TRUE)) - gap - log(sum(exp(a - gap))), tolerance = 1e-12)
    expect_equal(as.vector(ilike:::evaluate_gradient_log(recipe, list(a = a), "a")), c(0, 1, 0) - p - a / 1e4, tolerance = 1e-12)
  }
})
