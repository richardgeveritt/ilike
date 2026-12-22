# SMC() and weighting = backward (TW-S1, dev/interface.md "One SMC
# function"; SMCGeneric since TW-S0). Model: lang_smc_backward.ilike, the
# conjugate model of lang_marginal_smc.ilike.

backward_file = function() system.file("extdata", "lang_smc_backward.ilike", package = "ilike")

backward_exact = function() {
  y = c(1.2, 0.4, 2.1, 1.5, 0.9); n = length(y)
  S = diag(n) + 2
  list(log_evidence = -0.5*n*log(2*pi) - 0.5*as.numeric(determinant(S)$modulus) - 0.5*as.numeric(t(y) %*% solve(S) %*% y),
       mean = sum(y)/(0.5 + n), sd = sqrt(1/(0.5 + n)))
}

test_that("SMC() runs each weighting as the function it stands for, and the refusals", {

  recipe = suppressMessages(ilike::compile(backward_file()))
  # the same run as the existing functions (same seed)
  expect_identical(as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "marginal", number_of_particles = 50, seed = 1))),
                   as.numeric(suppressMessages(ilike::SMC_marginal(recipe, algorithm = "marginal", number_of_particles = 50, seed = 1))))
  expect_identical(as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "invariant", number_of_particles = 50, seed = 1))),
                   as.numeric(suppressMessages(ilike::SMC_with_MCMC(recipe, algorithm = "invariant", number_of_particles = 50, seed = 1))))
  # without a weighting: a kernel is marginal SMC (lang_marginal_smc.ilike's sections have none)
  marginal = suppressMessages(ilike::compile(system.file("extdata", "lang_marginal_smc.ilike", package = "ilike")))
  expect_identical(as.numeric(suppressMessages(ilike::SMC(marginal, algorithm = "fixed", number_of_particles = 50, seed = 1))),
                   as.numeric(suppressMessages(ilike::SMC_marginal(marginal, algorithm = "fixed", number_of_particles = 50, seed = 1))))
  # weighting = backward runs (a short run)
  expect_true(is.finite(as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "langevin", number_of_particles = 50, seed = 1)))))
  # (TW-S2) rejuvenation moves beside the kernel run; not with marginal weighting
  expect_true(is.finite(as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "rejuvenated", number_of_particles = 50, seed = 1)))))
  expect_error(suppressMessages(ilike::SMC(recipe, algorithm = "rejuvenated", weighting = "marginal", number_of_particles = 50, seed = 1)),
               "rejuvenat")
  # the other functions refuse the weightings they do not run
  expect_error(suppressMessages(ilike::SMC_with_MCMC(recipe, algorithm = "random_walk", number_of_particles = 50, seed = 1)),
               "run it with SMC\\(\\)")
  expect_error(suppressMessages(ilike::SMC_marginal(recipe, algorithm = "random_walk", number_of_particles = 50, seed = 1,
                                                    weighting = "invariant")), "run it with SMC\\(\\)")
  # the language
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  lines = readLines(backward_file())
  writeLines(sub("weighting = backward$", "weighting = sideways", lines), f)
  expect_error(ilike::compile(f), "weighting is invariant, marginal or backward")
  writeLines(sub("weighting = backward(reverse)", "weighting = backward(other)", lines, fixed = TRUE), f)
  expect_error(ilike::compile(f), "the backward kernel is reverse")
})

test_that("weighting = backward: parallel = TRUE gives exactly the sequential run", {
  # the draws keep one stream; the work at each particle (the target, the
  # kernel's gradients and densities) is shared between threads. A symmetric
  # kernel, a gradient-based one, one whose covariance depends on the point,
  # and a twisted one with its pilot runs
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, "smc_backward_par"), recursive = TRUE), add = TRUE)
  writeLines(c("model { sigma ~ gamma(2, 1)", "  for (i in 1:3) y[i] ~ norm(0, sigma) }", "data { y = [0.5, -1.2, 0.8] }",
               "algorithm metric {", "  weighting = backward", "  kernel = langevin(sigma, 1, 0.3, expanded_mean = TRUE)",
               "  sequence = annealing(power, [0, 0.1, 0.5, 1])", "}"), f)
  recipe = suppressMessages(ilike::compile(backward_file()))
  metric = suppressMessages(ilike::compile(f))
  controlled = suppressMessages(ilike::compile(system.file("extdata", "lang_smc_controlled.ilike", package = "ilike")))
  run = function(recipe, algorithm, parallel) {
    unlink("smc_backward_par", recursive = TRUE)
    z = suppressMessages(ilike::SMC(recipe, algorithm = algorithm, number_of_particles = 200, seed = 2, parallel = parallel,
                                    results_name = "smc_backward_par"))
    output = ilike::load_smc_output("smc_backward_par")
    output$Time = NULL
    list(as.numeric(z), output)
  }
  for (case in list(list(recipe, "random_walk"), list(recipe, "langevin"), list(metric, "metric"),
                    list(controlled, "controlled")))
    expect_identical(run(case[[1]], case[[2]], TRUE), run(case[[1]], case[[2]], FALSE))
  # rejuvenation moves draw as they evaluate: in chunks of grain_size
  # particles, each with its own stream (200 particles, chunks of 64)
  expect_no_warning(parallel <- run(recipe, "rejuvenated", TRUE))
  expect_identical(parallel, run(recipe, "rejuvenated", FALSE))
  expect_error(ilike::SMC(recipe, algorithm = "rejuvenated", number_of_particles = 20, grain_size = 0), "grain_size")
})

test_that("weighting = backward: the evidence is unbiased with a random walk and with an unadjusted Langevin kernel (and marginal SMC with it)", {

  skip_on_cran() # 60 short runs and one long one
  recipe = suppressMessages(ilike::compile(backward_file()))
  exact = backward_exact()
  # on the scale of Z: E[Z-hat] = Z, for any forward kernel with a density
  # (and marginal SMC with the Langevin kernel, allowed with TW-S1)
  # (TW-S2: and with rejuvenation moves)
  for (algorithm in c("random_walk", "langevin", "marginal", "rejuvenated")) {
    z = sapply(1:30, function(s) exp(as.numeric(suppressMessages(
      ilike::SMC(recipe, number_of_particles = 200, algorithm = algorithm, seed = s))) - exact$log_evidence))
    expect_lt(abs(mean(z) - 1), 3*sd(z)/sqrt(length(z)))
  }
  # the posterior of theta[1] + theta[2]
  on.exit(unlink("smc_backward", recursive = TRUE), add = TRUE)
  suppressMessages(ilike::SMC(recipe, number_of_particles = 2000, algorithm = "random_walk", seed = 1, results_name = "smc_backward"))
  output = ilike::load_smc_output("smc_backward")
  last = output[output$Target == max(output$Target), ]
  first = last[last$Dimension == 1, ]
  second = last[last$Dimension == 2, ]
  w = exp(first$LogWeight - max(first$LogWeight)); w = w/sum(w)
  s = first$Value + second$Value
  m = sum(w*s)
  expect_equal(m, exact$mean, tolerance = 0.05)
  expect_equal(sqrt(sum(w*(s - m)^2)), exact$sd, tolerance = 0.1)
})
