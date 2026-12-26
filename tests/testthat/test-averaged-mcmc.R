# (C312, dev/plan.md 3.22 U5b) MHAAR-RB: move m = averaged(proposal, latent = z,
# points = M, refresh = true), a joint move on the parameters and a latent
# variable whose elements are independent given them (Andrieu, Yildirim,
# Doucet & Chopin, arXiv 2101.01253, Algorithm 4)

averaged_model = function(move, T = 50, latent = NULL, data = NULL, iterations = 5000)
{
  set.seed(1); z = rnorm(T, 1.5, 1); y = round(rnorm(T, z, 1), 3)
  prec = 1/100 + T/2
  list(lines = c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  theta ~ norm(0, 10)",
                 if (is.null(latent)) paste0("  for (t in 1:", T, ") z[t] ~ norm(theta, 1)") else latent,
                 if (is.null(data)) paste0("  for (t in 1:", T, ") y[t] ~ norm(z[t], 1)") else data, "}",
                 "algorithm mcmc {", paste0("  move m = ", move), paste0("  termination = iterations(", iterations, ")"), "}"),
       y = y, mean = (sum(y)/2)/prec, var = 1/prec, T = T)
}

test_that("averaged moves: the refusals", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "averaged_output"), recursive = TRUE), add = TRUE)
  move = "averaged(norm_rw(theta, 0.3), latent = z, points = 3)"
  writeLines(averaged_model(move, T = 10, latent = c("  z[1] ~ norm(theta, 1)", "  for (t in 2:10) z[t] ~ norm(z[t - 1], 1)"))$lines, f)
  # (C409) a chain z[t] ~ … z[t - 1] is no longer refused: the statements
  # become the path model and the move MHAAR on the path
  expect_no_error(suppressMessages(ilike::compile(f)))
  writeLines(averaged_model("averaged(norm_rw(theta, 0.3), latent = z, points = 1)", T = 10)$lines, f)
  expect_error(ilike::compile(f), "a whole number of at least 2", fixed = TRUE)
  writeLines(averaged_model("averaged(norm_rw(z, 0.3), latent = z, points = 3)", T = 10)$lines, f)
  expect_error(ilike::compile(f), "the proposal changes z", fixed = TRUE)
  # a data term reading two elements of z
  model = averaged_model(move, T = 10, data = "  for (t in 1:9) y[t] ~ norm(z[t] + z[t + 1], 1)", iterations = 5)
  model$lines[1] = paste0("data { y = [", paste(model$y[1:9], collapse = ", "), "] }")
  writeLines(model$lines, f)
  expect_error(ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "averaged_output", seed = 1,
                           initial_values = list(list(theta = 0, z = rep(0, 10)))),
               "has a term reading more than one element of z", fixed = TRUE)
  # (C381) a parameter of an unknown normalising constant, as the latent or
  # moved by the proposal: refused (its weights and ratio would lack Z; before,
  # an ising field's beta as the latent took beta's posterior without Z)
  g = lattice(3)
  for (move in c("averaged(norm_rw(theta, 0.3), latent = beta, points = 3)", "averaged(norm_rw(beta, 0.3), latent = z, points = 3)")) {
    writeLines(c(paste0("data { ", g$data, "; x = [1, 1, 0, 0, 1, 1, 0, 0, 1] }"), "model {", "  theta ~ norm(0, 1)",
                 "  beta ~ unif(0, 1)", "  for (t in 1:3) z[t] ~ norm(theta, 1)", "  x ~ ising(beta, nb, nn)", "}", "algorithm mcmc {",
                 paste0("  move m = ", move), "}"), f)
    expect_error(ilike::compile(f), "a parameter of the normalising constant of x's distribution", fixed = TRUE)
  }
})

test_that("averaged moves: the posterior of theta and z in the Gaussian latent model, and of a Bernoulli latent model", {
  skip_on_cran()
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "averaged_output"), recursive = TRUE), add = TRUE)
  # ((C379) and MHAAR-RB-1, the intermediate at the midpoint, with no refresh)
  for (refresh in c("refresh = true", "refresh = false", "at = midpoint")) {
    model = averaged_model(paste0("averaged(norm_rw(theta, 0.3), latent = z, points = 5, ", refresh, ")"))
    writeLines(model$lines, f)
    unlink("averaged_output", recursive = TRUE)
    ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "averaged_output", seed = 1,
                initial_values = list(list(theta = 0, z = rep(0, model$T))))
    o = ilike::load_mcmc_output("averaged_output")
    a = o$Value[(o$ParameterName == "theta") & (o$Iteration > 500)]
    expect_equal(mean(a), model$mean, tolerance = 0.03)
    expect_equal(sd(a), sqrt(model$var), tolerance = 0.1)
    # z_t given y: mean (E[theta | y] + y_t)/2, sd sqrt(1/2 + var(theta | y)/4)
    zz = o[(o$ParameterName == "z") & (o$Iteration > 500), ]
    expect_lt(max(abs(tapply(zz$Value, zz$Dimension, mean) - (model$mean + model$y)/2)), 0.15)
    expect_equal(mean(tapply(zz$Value, zz$Dimension, sd)), sqrt(0.5 + model$var/4), tolerance = 0.05)
  }
  # a discrete latent: z_t ~ bern(theta), y_t ~ norm(z_t, 1)
  T = 30; set.seed(2); z = rbinom(T, 1, 0.3); y = round(rnorm(T, z, 1), 3)
  grid = seq(0.0005, 0.9995, by = 0.001)
  lp = sapply(grid, function(th) sum(log(th * dnorm(y, 1, 1) + (1 - th) * dnorm(y, 0, 1)))); p = exp(lp - max(lp)); p = p / sum(p)
  writeLines(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  theta ~ unif(0, 1)",
               paste0("  for (t in 1:", T, ") z[t] ~ bern(theta)"), paste0("  for (t in 1:", T, ") y[t] ~ norm(z[t], 1)"), "}",
               "algorithm mcmc {", "  move m = averaged(norm_rw(theta, 0.2), latent = z, points = 4)", "  termination = iterations(20000)", "}"), f)
  unlink("averaged_output", recursive = TRUE)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "averaged_output", seed = 1,
              initial_values = list(list(theta = 0.5, z = rep(0, T))))
  o = ilike::load_mcmc_output("averaged_output")
  a = o$Value[(o$ParameterName == "theta") & (o$Iteration > 1000)]
  expect_equal(mean(a), sum(p * grid), tolerance = 0.03)
  expect_equal(sd(a), sqrt(sum(p * grid^2) - sum(p * grid)^2), tolerance = 0.1)
})

# (L9, dev/algorithms/unnormalised.md) averaged(…) { z[t] ~ … }: the
# candidates drawn from a q given by the user, with q's density in the weights
test_that("averaged moves with q given by the user", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "averaged_output"), recursive = TRUE), add = TRUE)
  base = "averaged(norm_rw(theta, 0.3), latent = z, points = 5)"
  writeLines(averaged_model(paste0(base, " {\n    for (t in 1:10) y[t] ~ norm(z[t], 1)\n  }"), T = 10)$lines, f)
  expect_error(ilike::compile(f), "holds the candidates' distribution q", fixed = TRUE)
  writeLines(averaged_model(paste0(base, " {\n    for (t in 1:10) z[t] ~ norm(z[t], 1)\n  }"), T = 10)$lines, f)
  expect_error(ilike::compile(f), "reads z itself", fixed = TRUE)
  skip_on_cran() # 5,000 iterations
  # a q shifted from the target's conditional (mean (y_t + theta)/2, sd 0.71)
  # but wider: without q's density in the weights the shift would bias theta
  model = averaged_model(paste0(base, " {\n    for (t in 1:50) z[t] ~ norm(y[t] + 1, 2)\n  }"))
  writeLines(model$lines, f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = "averaged_output", seed = 1,
              initial_values = list(list(theta = 0, z = rep(0, model$T))))
  o = ilike::load_mcmc_output("averaged_output")
  a = o$Value[(o$ParameterName == "theta") & (o$Iteration > 500)]
  expect_equal(mean(a), model$mean, tolerance = 0.03)
  expect_equal(sd(a), sqrt(model$var), tolerance = 0.1)
})

# u is integrated out by importance sampling, so exp(-3 (u - s)^2) is an estimated factor of s
estimated_h = c("  u ~ norm(0, 1)", "  factor h += -3 * (u - s)^2", "  integrate u with is(points = 4)")
averaged_estimate_run = function(model, move, initial, more = character(0), iterations = 30000)
{
  f = tempfile(fileext = ".ilike"); name = basename(tempfile("averaged_estimate"))
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(model, "algorithm mcmc {", paste("  move m =", move), more, paste0("  termination = iterations(", iterations, ")"), "}"), f)
  ilike::MCMC(suppressMessages(ilike::compile(f)), results_name = name, seed = 1, initial_values = list(initial))
  o = ilike::load_mcmc_output(name)
  s = o$Value[(o$ParameterName == "s") & (o$Iteration > 500)]
  error = function(x) sd(tapply(x, ceiling(seq_along(x) / 1000), mean)) / sqrt(length(x) / 1000)
  c(mean = mean(s), se = error(s), var = var(s), se_var = error((s - mean(s))^2))
}

test_that("averaged moves that change a parameter of an estimated factor have the exact posterior", {
  # (before, the current point's estimate was used at the proposed one: mean 0.29 and variance 0.66 here)
  skip_on_cran()
  model = c("data { y = [0.9] }", "model {", "  s ~ norm(0, 1)", "  for (i in 1:1) z[i] ~ norm(s, 1)", "  for (i in 1:1) y[i] ~ norm(z[i], 1)", estimated_h, "}")
  precision = 1 + 1/2 + 6/7
  for (extra in c("", ", refresh = false", ", at = midpoint, refresh = false"))
  {
    r = averaged_estimate_run(model, paste0("averaged(norm_rw(s, 1.2), latent = z, points = 3", extra, ")"), list(s = 0.3, z = 0.2))
    expect_lt(abs(r[["mean"]] - 0.45/precision), 4*r[["se"]])
    expect_lt(abs(r[["var"]] - 1/precision), 4*r[["se_var"]])
    expect_lt(r[["se"]], 0.02)
  }
})

test_that("averages over the paths of a filter, beside an estimated factor, have the exact posterior", {
  skip_on_cran()
  y = c(2.4, 1.5, 2.6)
  model = c("data { y = [2.4, 1.5, 2.6] }", "model {", "  s ~ norm(0, 1)", "  x[1] ~ norm(s, 1)", "  for (t in 2:3) x[t] ~ norm(0.5 * x[t - 1] + s, 0.8)", "  for (t in 1:3) y[t] ~ norm(x[t], 0.7)", estimated_h, "}")
  # y given s is normal, with mean s times (1, 1.5, 1.75)
  A = rbind(c(1, 0, 0), c(0.5, 1, 0), c(0.25, 0.5, 1))
  V = A %*% diag(c(1, 0.64, 0.64)) %*% t(A) + 0.49*diag(3); b = c(1, 1.5, 1.75)
  precision = 1 + 6/7 + sum(b * solve(V, b)); mean = sum(b * solve(V, y))/precision
  without = sum(b * solve(V, y))/(precision - 6/7)
  expect_gt(abs(mean - without), 0.05)
  for (extra in c("", ", paths = 3", ", at = midpoint"))
  {
    r = averaged_estimate_run(model, paste0("averaged(norm_rw(s, 0.8), latent = x, points = 5", extra, ")"), list(s = 0.3, x = c(0, 0, 0)), iterations = 20000)
    expect_lt(abs(r[["mean"]] - mean), 4*r[["se"]])
    expect_lt(abs(r[["var"]] - 1/precision), 4*r[["se_var"]])
    expect_lt(r[["se"]], 0.02)
  }
})

test_that("an averaged move beside an estimated factor inside SMC keeps the evidence and the posterior", {
  skip_on_cran()
  model = c("data { y = [0.9] }", "model {", "  s ~ norm(0, 1)", "  for (i in 1:1) z[i] ~ norm(s, 1)", "  for (i in 1:1) y[i] ~ norm(z[i], 1)", estimated_h, "}")
  f = tempfile(fileext = ".ilike"); name = basename(tempfile("averaged_estimate_smc"))
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c(model, "algorithm smc {", "  move m = averaged(norm_rw(s, 1.2), latent = z, points = 3)", "  termination = iterations(5)", "  sequence = annealing(power, [0, 0.3, 0.6, 1], factors = [y])", "}"), f)
  z = ilike::SMC(suppressMessages(ilike::compile(f)), results_name = name, number_of_particles = 20000, seed = 1)
  g = seq(-8, 8, by = 0.001)
  p = dnorm(g) * dnorm(0.9, g, sqrt(2)) * exp(-3/7 * g^2)/sqrt(7)
  o = ilike::load_smc_output(name); o = o[(o$Target == max(o$Target)) & (o$ParameterName == "s"), ]
  w = exp(o$LogWeight - max(o$LogWeight)); w = w/sum(w)
  expect_lt(abs(as.numeric(z) - log(sum(p)*0.001)), 0.03)
  expect_lt(abs(sum(w*o$Value) - sum(p*g)/sum(p)), 0.025)
  expect_lt(abs(sum(w*o$Value^2) - sum(p*g^2)/sum(p)), 0.03)
})
