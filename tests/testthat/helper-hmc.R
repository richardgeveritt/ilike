# Shared by test-hmc.R and test-hug-hop.R (moved from test-hmc.R, C498): the
# smoothing model with its exact Gaussian posterior, a run of MCMC on it, and
# the check of a chain against that posterior.

hmc_smooth = function()
{
  y = c(1.2, 0.4, -0.3, 0.8, 2.1, 1.7); K = 6
  L = matrix(0, K, K)
  for (k in 1:(K - 1)) L[c(k, k + 1), c(k, k + 1)] = L[c(k, k + 1), c(k, k + 1)] + matrix(c(1, -1, -1, 1), 2)
  Q = diag(K)/100 + 2*L + diag(K)
  S = solve(Q)
  list(K = K, S = S, m = solve(Q, y),
       covariance = paste0("[", paste(apply(S, 1, function(r) paste0("[", paste(signif(r, 8), collapse = ", "), "]")), collapse = ", "), "]"),
       lines = readLines(system.file("extdata", "lang_model_smooth.ilike", package = "ilike")))
}

hmc_run = function(model, move, name, iterations = 4000, algorithm = "mcmc", extra = character(0))
{
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(model$lines[seq_len(grep("^algorithm", model$lines) - 1)], paste0("algorithm ", algorithm, " {"),
               paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), extra, "}"), f)
  unlink(name, recursive = TRUE)
  ilike::MCMC(ilike::compile(f), results_name = name, seed = 1, initial_values = list(list(theta = rep(0, model$K))))
  o = ilike::load_mcmc_output(name)
  list(theta = sapply(1:model$K, function(k) o$Value[o$Dimension == k]))
}

expect_posterior = function(model, theta, burn = 1000, mean_tolerance = 0.1, sd_tolerance = 0.05)
{
  theta = theta[-(1:burn), ]
  expect_lt(max(abs(colMeans(theta) - model$m)/sqrt(diag(model$S))), mean_tolerance)
  expect_equal(apply(theta, 2, sd), sqrt(diag(model$S)), tolerance = sd_tolerance)
}
