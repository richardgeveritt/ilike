# The evidence, for each kind of factor that was checked only on moments or
# draws (decision 7 of dev/inventory.md, owner, 2026-12-27). A distribution is
# used here on the data, with a parameter t ~ lnorm(0, 0.5) in it, so that its
# normalising constant, which moments do not see, is in the integral.

evidence_t = function(log_likelihood, h = NULL)
{
  t = exp(seq(-5, 5, by = 0.0005))
  l = vapply(t, log_likelihood, 1) + dnorm(log(t), 0, 0.5, log = TRUE)
  max(l) + log(sum(exp(l - max(l)))*0.0005)
}
evidence_run = function(lines, algorithm, particles, seeds, move = "  move m = metropolis(norm_rw(t, 0.5), transform = auto)")
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f))
  sequence = "  sequence = annealing(power, [0, 0.3, 1])"
  writeLines(c(lines, "algorithm is {", "}", "algorithm smc {", move, sequence, "  termination = iterations(3)", "}",
               "algorithm backward {", "  weighting = backward", "  kernel = norm_rw(t, 0.4)", sequence, "}"), f)
  recipe = suppressMessages(ilike::compile(f))
  mean(vapply(seeds, function(seed) as.numeric(suppressMessages(switch(algorithm,
    is = ilike::IS(recipe, algorithm = "is", number_of_importance_points = particles, seed = seed),
    smc = ilike::SMC_with_MCMC(recipe, algorithm = "smc", number_of_particles = particles, seed = seed),
    backward = ilike::SMC(recipe, algorithm = "backward", number_of_particles = particles, seed = seed)))), 1))
}

S = matrix(c(2, 0.5, 0.5, 1), 2)
W = matrix(c(3, 0.8, 0.8, 1.5), 2)
x = c(0.7, -0.4)
lmvgamma = function(a) 0.5*log(pi) + lgamma(a) + lgamma(a - 0.5)
log_det = function(M) as.numeric(determinant(M)$modulus)
p3 = function(t) c(t, 1, 2)/(t + 3)
evidence_kinds = list(
  binom = list("n = 7", "n ~ binom(10, t / (1 + t))", function(t) dbinom(7, 10, t/(1 + t), log = TRUE)),
  bern = list("b = [1, 0, 1]", "for (i in 1:3) b[i] ~ bern(t / (1 + t))", function(t) sum(dbinom(c(1, 0, 1), 1, t/(1 + t), log = TRUE))),
  pois = list("n = 3", "n ~ pois(t)", function(t) dpois(3, t, log = TRUE)),
  negbinom = list("n = 3", "n ~ negbinom(t, 0.4)", function(t) dnbinom(3, t, 0.4, log = TRUE)),
  geom = list("n = 3", "n ~ geom(t / (1 + t))", function(t) dgeom(3, t/(1 + t), log = TRUE)),
  categorical = list("k = [1, 3, 1]", "for (i in 1:3) k[i] ~ categorical([t, 1, 2])", function(t) sum(log(p3(t)[c(1, 3, 1)]))),
  multinom = list("n = [4, 1, 3]", "n ~ multinom(8, [t, 1, 2])", function(t) dmultinom(c(4, 1, 3), prob = p3(t), log = TRUE)),
  dirichlet = list("q = [0.5, 0.2, 0.3]", "q ~ dirichlet([t, 2 * t, 1])", function(t) { a = c(t, 2*t, 1); lgamma(sum(a)) - sum(lgamma(a)) + sum((a - 1)*log(c(0.5, 0.2, 0.3))) }),
  mvnorm = list("x = [0.7, -0.4]", "x ~ mvnorm([t, 0], [[2 * t, 0.5 * t], [0.5 * t, t]])", function(t) { d = x - c(t, 0); -log(2*pi) - 0.5*log_det(t*S) - 0.5*sum(d*solve(t*S, d)) }),
  mvt = list("x = [0.7, -0.4]", "x ~ mvt(5, [t, 0], [[2 * t, 0.5 * t], [0.5 * t, t]])",
             function(t) { d = x - c(t, 0); lgamma(3.5) - lgamma(2.5) - log(5*pi) - 0.5*log_det(t*S) - 3.5*log(1 + sum(d*solve(t*S, d))/5) }),
  wishart = list("W = [[3, 0.8], [0.8, 1.5]]", "W ~ wishart(5, [[2 * t, 0.5 * t], [0.5 * t, t]])",
                 function(t) log_det(W) - 0.5*sum(diag(solve(t*S, W))) - 5*log(2) - 2.5*log_det(t*S) - lmvgamma(2.5)),
  invwishart = list("W = [[3, 0.8], [0.8, 1.5]]", "W ~ invwishart(6, [[2 * t, 0.5 * t], [0.5 * t, t]])",
                    function(t) 3*log_det(t*S) - 6*log(2) - lmvgamma(3) - 4.5*log_det(W) - 0.5*sum(diag(solve(W, t*S)))),
  # (in two dimensions the correlation is 2 Beta(eta, eta) - 1)
  lkj = list("R = [[1, 0.6], [0.6, 1]]", "R ~ lkj(t)", function(t) (t - 1)*log(1 - 0.36) - (2*t - 1)*log(2) - lbeta(t, t)),
  matnorm = list("X = [[0.7, 0.1], [-0.4, 1.2]]", "X ~ matnorm([[t, 0], [0, 0]], [[2 * t, 0.5 * t], [0.5 * t, t]], [[1, 0.3], [0.3, 1]])",
                 function(t) { D = matrix(c(0.7, -0.4, 0.1, 1.2), 2) - matrix(c(t, 0, 0, 0), 2); V = matrix(c(1, 0.3, 0.3, 1), 2)
                   -2*log(2*pi) - log_det(V) - log_det(t*S) - 0.5*sum(diag(solve(V, t(D)) %*% solve(t*S, D))) }))

test_that("the evidence from IS and SMC for each special distribution on the data is the exact integral", {
  skip_on_cran()
  for (name in names(evidence_kinds))
  {
    kind = evidence_kinds[[name]]
    lines = c(paste("data {", kind[[1]], "}"), "model {", "  t ~ lnorm(0, 0.5)", paste0("  ", kind[[2]]), "}")
    exact = evidence_t(kind[[3]])
    expect_lt(abs(evidence_run(lines, "is", 20000, 1) - exact), 0.05, label = paste(name, "IS"))
    if (name %in% c("mvt", "invwishart", "dirichlet"))
      expect_lt(abs(evidence_run(lines, "smc", 3000, 1:2) - exact), 0.08, label = paste(name, "SMC_with_MCMC"))
    if (name == "dirichlet")
      expect_lt(abs(evidence_run(lines, "backward", 3000, 1:3) - exact), 0.12, label = paste(name, "SMC backward"))
  }
})
