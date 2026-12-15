# (dev/algorithms/smc.md OA2a) the populations an SMC with MCMC moves gives its
# adaptors. With record_adaptation = TRUE in the recipe the result carries
# them (attribute "adaptation_record", an external pointer, and
# "adaptation_schedule", each population's value of the sequence variable).
# Given back as adaptation_source, with adaptation_map (the population for
# each step, 1-based), they replace the run's own population in the adaptors'
# update: round-based SMC (OA2b) adapts each round from the previous round's
# particles, so that a round's moves are fixed before it starts. These are
# set by the R code that runs rounds, not by users.

adaptation_recipe <- function()
{
  ilike::compile(system.file("extdata", "lang_abc_smc.ilike", package = "ilike"))
}

adaptation_run <- function(recipe, seed)
{
  ilike::SMC_with_MCMC(recipe, algorithm = "abc_smc", number_of_particles = 200, seed = seed)
}

test_that("the adaptor populations are not returned unless asked for", {
  z = adaptation_run(adaptation_recipe(), seed = 1)
  expect_null(attr(z, "adaptation_record"))
  expect_null(attr(z, "adaptation_schedule"))
})

test_that("adapting from a run's own recorded populations reproduces the run", {
  recipe = adaptation_recipe()
  recipe$record_adaptation = TRUE
  first = adaptation_run(recipe, seed = 2)
  schedule = attr(first, "adaptation_schedule")
  expect_true(inherits(attr(first, "adaptation_record"), "externalptr"))
  # one population at each step's adaptation, at that step's tolerance:
  # the tolerances fall from the first finite one
  expect_gt(length(schedule), 1)
  expect_true(all(is.finite(schedule)))
  expect_true(all(diff(schedule) <= 0))
  # the same seed, with each step's adaptors given the first run's population
  # at the same step, which is the population the run has itself
  replay = adaptation_recipe()
  replay$adaptation_source = attr(first, "adaptation_record")
  replay$adaptation_map = seq_along(schedule)
  second = adaptation_run(replay, seed = 2)
  expect_identical(as.numeric(second), as.numeric(first))
  # another seed, adapting from the first run's populations: a different run
  replay$adaptation_map = seq_along(schedule)
  third = adaptation_run(replay, seed = 3)
  expect_true(is.finite(as.numeric(third)))
})

test_that("a run with more steps than its matched populations is refused", {
  recipe = adaptation_recipe()
  recipe$record_adaptation = TRUE
  first = adaptation_run(recipe, seed = 4)
  replay = adaptation_recipe()
  replay$adaptation_source = attr(first, "adaptation_record")
  replay$adaptation_map = 1L
  expect_error(adaptation_run(replay, seed = 4), "more steps")
  replay$adaptation_map = 0L
  expect_error(adaptation_run(replay, seed = 4), "positive integers")
})

test_that("recording the adaptor populations is refused where a step depends on its own particles otherwise", {
  recipe = adaptation_recipe()
  recipe$record_adaptation = TRUE
  expect_error(ilike::SMC_with_MCMC(recipe, algorithm = "abc_smc", number_of_particles = 200, seed = 5,
                                    waste_free_chains = 20),
               "waste_free_chains")
})
