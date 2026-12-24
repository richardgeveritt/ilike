# (dev/algorithms/smc.md OA2b) SMC with MCMC moves in rounds (Syed et al.,
# arXiv-2408.12057): round 1 the section as written, each later round a fixed
# schedule with round_growth times the steps, at equal increments of the
# barrier estimated by the previous round, its moves tuned on the previous
# round's populations (the adaptation record, test-smc-adaptation-record.R).

rounds_recipe <- function()
{
  ilike::compile(system.file("extdata", "lang_abc_smc.ilike", package = "ilike"))
}

test_that("optimise_schedule places equal increments of the barrier", {
  n = 100
  # a constant loss of ESS: the barrier is linear in the step, so the new
  # schedule interpolates the old one at equally spaced steps
  schedule = c(0, 0.1, 0.3, 0.6, 1)
  cess = rep(50, 4)
  x = ilike:::optimise_schedule(schedule, cess, n, 8)
  expect_length(x, 9)
  expect_equal(x[c(1, 3, 5, 7, 9)], schedule)
  expect_true(all(diff(x) > 0))
  # the steps that lose more ESS get more points
  y = ilike:::optimise_schedule(c(0, 0.5, 1), c(99, 10), n, 4)
  expect_equal(y[c(1, 5)], c(0, 1))
  expect_lt(sum(y[-1] < 0.5), sum(y[-1] > 0.5))
  # a schedule from Inf keeps Inf and its first finite point
  z = ilike:::optimise_schedule(c(Inf, 2, 0.5, 0.05), c(80, 50, 50), n, 6)
  expect_length(z, 7)
  expect_equal(z[c(1, 2, 7)], c(Inf, 2, 0.05))
  expect_true(all(diff(z[-1]) < 0))
})

test_that("rounds = 1 is the plain run, and rounds give each round's results", {
  recipe = rounds_recipe()
  plain = ilike::SMC_with_MCMC(recipe, algorithm = "abc_smc", number_of_particles = 200, seed = 1)
  one = ilike::SMC_with_MCMC(recipe, algorithm = "abc_smc", number_of_particles = 200, seed = 1, rounds = 1)
  expect_identical(as.numeric(one), as.numeric(plain))
  expect_null(attr(one, "rounds"))

  z = ilike::SMC_with_MCMC(recipe, algorithm = "abc_smc", number_of_particles = 200, seed = 1, rounds = 3)
  table = attr(z, "rounds")
  expect_equal(table$round, 1:3)
  expect_equal(table$steps[2:3], table$steps[1]*c(2, 4))
  expect_equal(table$log_evidence[3], as.numeric(z))
  expect_identical(attr(z, "log_evidence_adaptive"), as.numeric(plain))
  schedules = attr(z, "schedules")
  expect_length(schedules, 3)
  # each round from Inf to round 1's last tolerance (chosen by its stable termination)
  for (s in schedules)
    expect_equal(s[c(1, length(s))], schedules[[1]][c(1, length(schedules[[1]]))])
  expect_equal(lengths(schedules), table$steps + 1)
  # the internal records are not returned
  expect_null(attr(z, "adaptation_record"))
  expect_null(attr(z, "schedule", exact = TRUE))
  # round_growth; the schedule record when asked for
  w = ilike::SMC_with_MCMC(recipe, algorithm = "abc_smc", number_of_particles = 200, seed = 1, rounds = 2,
                           round_growth = 1.5, record_schedule = TRUE)
  expect_equal(attr(w, "rounds")$steps[2], ceiling(1.5*table$steps[1]))
  expect_equal(attr(w, "schedule", exact = TRUE), attr(w, "schedules")[[2]])
})

test_that("rounds are refused where they do not apply", {
  recipe = rounds_recipe()
  run = function(...) ilike::SMC_with_MCMC(recipe, algorithm = "abc_smc", number_of_particles = 200, seed = 1, ...)
  expect_error(run(rounds = 0), "positive whole number")
  expect_error(run(rounds = 2.5), "positive whole number")
  expect_error(run(rounds = 2, round_growth = 0.5), "at least 1")
  expect_error(run(rounds = 2, waste_free_chains = 20), "waste_free_chains")
  expect_error(run(rounds = 2, unbiased = TRUE), "not available together")
})

test_that("rounds after a round of one target", {
  file = tempfile(fileext = ".ilike")
  on.exit(unlink(file), add = TRUE)
  run = function(move)
  {
    writeLines(c("data { y = 1.2 }", "model {", "  mu ~ norm(0, 2)", "  y ~ norm(mu, 0.5)", "}", "algorithm s {", paste("  move m =", move), "  sequence = annealing(power, [0, 1])", "}"), file)
    suppressMessages(ilike::SMC_with_MCMC(file, number_of_particles = 100, rounds = 3, seed = 1))
  }
  # moves that adapt have no particles to adapt to in round 2: said so
  expect_error(run("metropolis(norm_rw(mu, 1), smc_adapt = gaussian(2.38))"), "round 1 had only one target", fixed = TRUE)
  # moves that do not adapt need none
  z = run("metropolis(norm_rw(mu, 1))")
  expect_equal(attr(z, "rounds")$steps, c(1, 2, 4))
  expect_true(is.finite(as.numeric(z)))
})

test_that("rounds can be set in the algorithm section", {
  file = tempfile(fileext = ".ilike")
  writeLines(sub("particles = 1000", "particles = 200\n  rounds = 2",
                 readLines(system.file("extdata", "lang_abc_smc.ilike", package = "ilike")), fixed = TRUE), file)
  z = ilike::SMC_with_MCMC(file, algorithm = "abc_smc", seed = 1)
  expect_equal(nrow(attr(z, "rounds")), 2)
})

# the exact log evidence of lang_smc_rounds.ilike (conjugate: each group's
# observations are N(0, I + 100 J)), from the data in the file
rounds_example_log_z <- function(file)
{
  text = readLines(file)
  values = function(name) as.numeric(strsplit(gsub(paste0("^ *", name, " = \\[|\\].*$"), "", grep(paste0("^ *", name, " = \\["), text, value = TRUE)), ",")[[1]])
  y = values("y")
  g = values("g")
  total = 0
  for (j in unique(g))
  {
    yj = y[g == j]
    n = length(yj)
    total = total - n/2*log(2*pi) - 0.5*log(1 + 100*n) - 0.5*(sum((yj - mean(yj))^2) + n*mean(yj)^2/(1 + 100*n))
  }
  total
}

test_that("the last round's estimate of the evidence is unbiased with tuned moves", {
  skip_on_cran()
  # the case a fixed schedule gets wrong when its moves' scale is tuned within
  # the run (about 3.7% too high at 40 steps): here each round's scale comes
  # from the previous round's particles
  file = system.file("extdata", "lang_smc_rounds.ilike", package = "ilike")
  log_z = rounds_example_log_z(file)
  recipe = ilike::compile(file)
  # (over 1000 runs, seeds 10, 20, …: mean 1.012, s.e. 0.008; sd of log 0.25)
  estimates = vapply(1:200, function(s) as.numeric(ilike::SMC_with_MCMC(recipe, algorithm = "rounds", number_of_particles = 200, seed = 10*s)), numeric(1))
  ratio = exp(estimates - log_z)
  expect_lt(abs(mean(ratio) - 1), 3*sd(ratio)/sqrt(length(ratio)))
  expect_lt(sd(estimates), 0.4)
})
