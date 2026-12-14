# Controlled SMC for static targets (TW-S3, dev/algorithms/smc.md): SMC()
# with weighting = backward, a Langevin forward kernel twisted by a fitted
# log-quadratic policy. Model: lang_smc_controlled.ilike, a logistic
# regression whose exact log evidence (a fine grid) is -21.10535.

controlled_file = function() system.file("extdata", "lang_smc_controlled.ilike", package = "ilike")
controlled_exact = -21.10535

test_that("controlled SMC for a static target: no fit is the untwisted sampler, and the refusals", {

  recipe = suppressMessages(ilike::compile(controlled_file()))
  for (seed in 1:2)
    expect_equal(as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "controlled_none", number_of_particles = 50, seed = seed))),
                 as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "untwisted", number_of_particles = 50, seed = seed))),
                 tolerance = 1e-8)
  expect_true(is.finite(as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "controlled", number_of_particles = 50, seed = 1)))))
  # refused: an adaptive target, the other weightings, iapf
  dir = tempfile("controlled")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  lines = readLines(controlled_file())
  f = file.path(dir, "f.ilike")
  at = which(lines == "  twisting = controlled(iterations = 3)")
  writeLines(append(lines, "  target = cess(0.9)", after = at), f)
  expect_error(suppressMessages(ilike::SMC(ilike::compile(f), algorithm = "controlled", number_of_particles = 50, seed = 1)),
               "fixed schedule")
  expect_error(suppressMessages(ilike::SMC(recipe, algorithm = "controlled", weighting = "marginal", number_of_particles = 50, seed = 1)),
               "twisting is for weighting = backward")
  lines[at] = "  twisting = iapf(k = 2)"
  writeLines(lines, f)
  expect_error(suppressMessages(ilike::SMC(ilike::compile(f), algorithm = "controlled", number_of_particles = 50, seed = 1)),
               "for particle filters")
})

test_that("controlled SMC for a static target is unbiased, with less variance than without twisting", {

  skip_on_cran() # 2 x 40 short runs
  # (measured, 400 particles: variance of the log estimate 0.018 with three
  # fits against 0.042 without twisting; at 1000 particles 0.0047 against
  # 0.0149. A controlled run costs its pilot runs too: on this easy
  # two-dimensional target the untwisted sampler with the same total number
  # of particles does as well)
  recipe = suppressMessages(ilike::compile(controlled_file()))
  runs = 40
  controlled = sapply(1:runs, function(s) as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "controlled", number_of_particles = 400, seed = s))))
  untwisted = sapply(1:runs, function(s) as.numeric(suppressMessages(ilike::SMC(recipe, algorithm = "untwisted", number_of_particles = 400, seed = s))))
  z = exp(controlled - controlled_exact)
  expect_lt(abs(mean(z) - 1), 3*sd(z)/sqrt(runs))
  expect_lt(var(controlled), var(untwisted))
})
