# (dev/algorithms/smc.md OA1) the schedule history of an SMC with MCMC moves:
# with record_schedule = TRUE in the recipe (set by the code that runs
# rounds), the result carries the schedule, each step's conditional ESS and
# the estimated global barrier, sum_t sqrt(log N - log CESS_t)
# (Syed et al., arXiv-2408.12057). Without it the result is unchanged.

schedule_history_run <- function(algorithm_file, record, seed = 1)
{
  filename_model = system.file("extdata", "test_gaussian_posterior.ilike", package = "ilike")
  filename_algorithm = system.file("extdata", algorithm_file, package = "ilike")
  recipe = ilike::compile(c(filename_model, filename_algorithm))
  if (record)
    recipe$record_schedule = TRUE
  ilike::SMC_with_MCMC(recipe, results_name = "", number_of_particles = 2000, seed = seed)
}

# the exact discrepancy D = log(1 + Var G) of the step from power p to q, for
# prior N(1,1) and the N(1 | theta, 1) likelihood: pi_p = N(1, 1/(1+p)) and
# G proportional to exp(-(q-p)(theta-1)^2/2), so with s2 = 1/(1+p), a = q-p,
# D = log(1 + a s2) - log(1 + 2 a s2)/2
exact_step_discrepancy <- function(p, q)
{
  s2 = 1/(1+p)
  a = q - p
  log(1 + a*s2) - 0.5*log(1 + 2*a*s2)
}

test_that("the schedule history is not returned unless asked for", {
  z = schedule_history_run("test_smc_annealing.ilike", record = FALSE)
  expect_null(attr(z, "schedule"))
  expect_null(attr(z, "cess"))
  expect_null(attr(z, "barrier"))
})

test_that("a fixed schedule's history has its schedule and the exact discrepancies", {
  z = schedule_history_run("test_smc_annealing.ilike", record = TRUE)
  schedule = c(0, 0.25, 0.5, 0.75, 1)
  expect_equal(attr(z, "schedule"), schedule)
  cess = attr(z, "cess")
  expect_length(cess, 4)
  expect_true(all(cess > 0 & cess <= 2000))
  d = log(2000) - log(cess)
  exact = exact_step_discrepancy(schedule[-5], schedule[-1])
  # Monte Carlo error of each D (about 0.02 here) with 2000 particles: well
  # below 0.01
  expect_lt(max(abs(d - exact)), 0.01)
  expect_equal(attr(z, "barrier"), sum(sqrt(d)))
  expect_lt(abs(attr(z, "barrier") - sum(sqrt(exact))), 0.03)
})

test_that("an adaptive schedule's conditional ESS is the cess target's", {
  z = schedule_history_run("test_smc_adaptive_cess.ilike", record = TRUE)
  schedule = attr(z, "schedule")
  cess = attr(z, "cess")
  expect_equal(schedule[1], 0)
  expect_equal(schedule[length(schedule)], 1)
  expect_true(all(diff(schedule) > 0))
  expect_length(cess, length(schedule) - 1)
  # every step chosen by bisection has CESS 0.95 N (to the bisection's
  # precision); the last, which reaches power 1, has at least that
  steps = length(cess)
  if (steps > 1)
    expect_equal(cess[-steps], rep(0.95*2000, steps - 1), tolerance = 0.01)
  expect_gte(cess[steps], 0.95*2000*(1 - 0.01))
})
