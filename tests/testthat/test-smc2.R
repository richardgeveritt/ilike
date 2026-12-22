# SMC^2 (dev/plan.md 3.21 (c2'), C256; Chopin, Jacob & Papaspiliopoulos): an
# outer SMC taking in one observation at a time (data tempering, whole
# observations) with a particle filter as a factor; each outer particle's
# filter is kept between the steps (weighted by the new observation at the
# reweighting, resampled and propagated at the move stage), and a PMMH
# proposal runs a new filter through the observations so far. With
# data(..., anneal = true) (3.21 (c2''), F1) a step may take in a share r of
# the next observation: the target is the geometric bridge between the two
# extended targets (the filter's estimate of the observation's ratio to the
# power r). With pf(inner, increase = exchange(...)) (F2) the filters get more
# particles when the moves' acceptance rate falls (the exchange step)

smc2_files = function(n, outer_particles, inner_particles, anneal = "false", extra = character(0), schedule = NULL,
                      pf = "pf(inner)", algorithm = NULL, inner_file = "inner.ilike", transition_proposal = FALSE)
{
  set.seed(4); x = numeric(n); x[1] = rnorm(1)
  for (t in 2:n) x[t] = 0.7*x[t-1] + rnorm(1, 0, sqrt(0.5))
  y = round(x + rnorm(n), 3)
  d = tempfile(); dir.create(d)
  inner = function(meas, alg) c("model {", "  x ~ norm(0, 1)",
                                "  transition x = linear_gaussian(matrix = cpp::transition_matrix, covariance = 0.5)", meas,
                                paste0("  time = ssm(index = i, first_index = 0, last_index = ", n - 1, ", time = t, initial_time = 0,"),
                                "             time_difference = dt, time_step = 1, predictions_per_update = 1)", "}", "cpp {",
                                "arma::mat transition_matrix(const Parameters &parameters) { arma::mat A(1, 1); A(0, 0) = parameters[\"a\"][0]; return A; }",
                                "double meas(const Parameters &parameters, const Data &data) { return dnorm(data[\"y\"][0], parameters[\"x\"][0], 1.0); }",
                                # (a proposal that is not the transition: the weights then evaluate
                                # the transition density from each particle's ancestor, previous_self)
                                "Parameters proposal_state(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data) {",
                                "  return Parameters(\"x\", rnorm(rng, parameters[\"a\"][0]*parameters[\"x\"][0], 1.0)); }",
                                "double log_proposal(const Parameters &proposed, const Parameters &parameters, const Data &data) {",
                                "  return dnorm(proposed[\"x\"][0], parameters[\"a\"][0]*parameters[\"x\"][0], 1.0); }",
                                "}", alg)
  writeLines(inner("  factor obs = density(log = cpp::meas)",
                   c("algorithm filter {", paste0("  particles = ", inner_particles),
                     if (transition_proposal) "  transition_proposal = density(simulate = cpp::proposal_state, log = cpp::log_proposal)", "}")),
             file.path(d, "inner.ilike"))
  writeLines(inner("  factor obs = linear_gaussian(data = y, state = x, matrix = 1, covariance = 1)", c("algorithm kalman {", "}")),
             file.path(d, "inner_kf.ilike"))
  outer = function(import, factor, alg) c(paste0("import \"", import, "\" as inner"),
                                          paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  a ~ unif(-1, 1)",
                                          paste0("  factor filter = ", factor), "}", alg)
  if (is.null(schedule))
    schedule = paste0("[", paste(format((0:n)/n, digits = 15), collapse = ", "), "]")
  if (is.null(algorithm))
    algorithm = c("algorithm smc {", "  move m = metropolis(norm_rw(a, 0.3))", "  termination = iterations(2)",
                  paste0("  sequence = data(fraction, ", schedule, ", factors = [filter], anneal = ", anneal, ")"),
                  paste0("  particles = ", outer_particles), extra, "}")
  writeLines(outer(inner_file, pf, algorithm), file.path(d, "smc2.ilike"))
  writeLines(outer("inner_kf.ilike", "kf(inner)", character(0)), file.path(d, "kf.ilike"))
  d
}

# (C434) the filters' nested output: one run per stored outer state (each
# move iteration of each particle), the filter's most recent generation
# weighted by an observation; at target k the last iteration's filter is
# weighted by observation k (the observation the target takes in), the
# earlier iterations' by observation k - 1 (the target their moves were made
# under). With the bootstrap filter, resampled at every step, a generation
# weighted by observation j has weights proportional to N(y_j; x, 1)
test_that("SMC^2 writes each stored state's filter, weighted by the target's observation, and it loads", {
  d = smc2_files(5, 30, 20)
  on.exit(unlink(c(d, "smc2_nested"), recursive = TRUE), add = TRUE)
  suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d, "smc2.ilike")), results_name = "smc2_nested", seed = 1))
  set.seed(4); x = numeric(5); x[1] = rnorm(1)
  for (t in 2:5) x[t] = 0.7*x[t-1] + rnorm(1, 0, sqrt(0.5))
  y = round(x + rnorm(5), 3)
  o = ilike::load_smc_output("smc2_nested", wide = TRUE)
  n = ilike::load_smc_output("smc2_nested", nesting_level = 1, factor = 2, wide = TRUE)
  normalised = function(v, g) v - ave(v, g, FUN = function(z) max(z) + log(sum(exp(z - max(z)))))
  for (k in sort(unique(o$Target)))
  {
    ok = o[o$Target == k, ]; nk = n[n$ExternalTarget == k, ]
    expect_identical(as.vector(table(factor(nk$ExternalIndex, levels = seq_len(nrow(ok))))), rep(20L, nrow(ok)))
    inner = nk$LogWeight - ok$LogWeight[nk$ExternalIndex]
    j = ifelse(nk$ExternalIteration == max(ok$Iteration), k, k - 1)
    expect_equal(inner, normalised(dnorm(y[j], nk$x_1, 1, log = TRUE), nk$ExternalIndex), tolerance = 1e-10, ignore_attr = TRUE)
  }
})

test_that("SMC^2 gives the evidence and the posterior of a state-space model", {
  skip_on_cran()
  d = smc2_files(20, 400, 100)
  on.exit(unlink(c(d, "smc2_output"), recursive = TRUE), add = TRUE)
  # exact: the Kalman filter's likelihood integrated over a ~ unif(-1, 1)
  rk = ilike::compile(file.path(d, "kf.ilike"))
  grid = seq(-0.999, 0.999, length.out = 400)
  ll = sapply(grid, function(a) suppressMessages(ilike::evaluate_log(rk, parameters = list(a = a))))
  m = max(ll)
  exact_log_z = m + log(sum(exp(ll - m))*(grid[2] - grid[1]))
  w = exp(ll - m); exact_mean = sum(w*grid)/sum(w)
  z = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d, "smc2.ilike")), results_name = "smc2_output", seed = 1))
  expect_lt(abs(z - exact_log_z), 0.2)
  o = ilike::load_smc_output("smc2_output")
  o = o[o$Target == max(o$Target), ]
  w = exp(o$LogWeight - max(o$LogWeight))
  expect_equal(sum(w*o$Value)/sum(w), exact_mean, tolerance = 0.1)
  # moving only at the steps with resampling, as in the SMC^2 paper (C257)
  d2 = smc2_files(20, 400, 100, extra = c("  resampling = ess(0.5)", "  move_only_after_resampling = true"))
  on.exit(unlink(d2, recursive = TRUE), add = TRUE)
  z = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d2, "smc2.ilike")), seed = 1))
  expect_lt(abs(z - exact_log_z), 0.2)
  # each observation annealed in, with an adaptive target from [0, 1]: the
  # whole observations become points of the schedule (F1)
  d3 = smc2_files(20, 400, 100, anneal = "true", extra = "  target = cess(0.9)", schedule = "[0, 1]")
  on.exit(unlink(c(d3, "smc2_anneal_output"), recursive = TRUE), add = TRUE)
  z = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d3, "smc2.ilike")), results_name = "smc2_anneal_output", seed = 1))
  expect_lt(abs(z - exact_log_z), 0.2)
  o = ilike::load_smc_output("smc2_anneal_output")
  expect_gt(max(o$Target), 20) # (steps within observations)
  o = o[o$Target == max(o$Target), ]
  w = exp(o$LogWeight - max(o$LogWeight))
  expect_equal(sum(w*o$Value)/sum(w), exact_mean, tolerance = 0.1)
  # the exchange step (F2): filters of 10 particles, doubled while the moves'
  # acceptance rate is below 0.6, up to 400
  d4 = smc2_files(20, 400, 10, pf = "pf(inner, increase = exchange(below = 0.6, max = 400))")
  on.exit(unlink(c(d4, "smc2_exchange_output"), recursive = TRUE), add = TRUE)
  z = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d4, "smc2.ilike")), results_name = "smc2_exchange_output", seed = 1))
  expect_lt(abs(z - exact_log_z), 0.2)
  x = ilike::load_smc_inner_particles("smc2_exchange_output")
  expect_equal(x$particles_before[1], 10)
  expect_equal(tail(x$particles_after, 1), 400)
  expect_true(all(x$acceptance_rate[x$particles_after > x$particles_before] < 0.6))
  o = ilike::load_smc_output("smc2_exchange_output")
  o = o[o$Target == max(o$Target), ]
  w = exp(o$LogWeight - max(o$LogWeight))
  expect_equal(sum(w*o$Value)/sum(w), exact_mean, tolerance = 0.1)
})

test_that("SMC^2's exchange step, never triggered, is the run without it", {
  d1 = smc2_files(6, 30, 10)
  d2 = smc2_files(6, 30, 10, pf = "pf(inner, increase = exchange(below = 0))")
  on.exit(unlink(c(d1, d2), recursive = TRUE), add = TRUE)
  z1 = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d1, "smc2.ilike")), seed = 1))
  z2 = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d2, "smc2.ilike")), seed = 1))
  expect_identical(z1, z2)
})

test_that("SMC^2's exchange step refuses what it cannot do", {
  d = smc2_files(5, 20, 10, pf = "pf(inner, increase = exchange(below = 0.2))",
                 algorithm = c("algorithm mcmc {", "  move m = metropolis(norm_rw(a, 0.3))", "  termination = iterations(5)", "}"))
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  expect_error(suppressMessages(ilike::MCMC(ilike::compile(file.path(d, "smc2.ilike")), seed = 1)),
               "is for SMC^2", fixed = TRUE)
  d2 = smc2_files(5, 20, 10, pf = "pf(inner, increase = exchange(below = 0.2, multiply = 1))")
  on.exit(unlink(d2, recursive = TRUE), add = TRUE)
  expect_error(suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d2, "smc2.ilike")), seed = 1)),
               "must be more than 1", fixed = TRUE)
  d3 = smc2_files(5, 20, 10, pf = "pf(inner, increase = exchange(multiply = 3))")
  on.exit(unlink(d3, recursive = TRUE), add = TRUE)
  expect_error(ilike::compile(file.path(d3, "smc2.ilike")), "the acceptance rate below which the filters get more particles", fixed = TRUE)
})

test_that("SMC^2 with anneal = true on whole observations is the run without it", {
  d1 = smc2_files(6, 30, 10)
  d2 = smc2_files(6, 30, 10, anneal = "true")
  on.exit(unlink(c(d1, d2, "smc2_id1", "smc2_id2"), recursive = TRUE), add = TRUE)
  z1 = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d1, "smc2.ilike")), results_name = "smc2_id1", seed = 1))
  z2 = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d2, "smc2.ilike")), results_name = "smc2_id2", seed = 1))
  expect_identical(z1, z2)
  o1 = ilike::load_smc_output("smc2_id1"); o2 = ilike::load_smc_output("smc2_id2")
  expect_identical(o1$Value, o2$Value)
  expect_identical(o1$LogWeight, o2$LogWeight)
})

test_that("SMC^2 refuses a fixed schedule that passes a whole observation", {
  d = smc2_files(5, 20, 10, anneal = "true", schedule = "[0, 0.1, 1]")
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  expect_error(suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d, "smc2.ilike")), seed = 1)),
               "a fixed schedule must contain every whole observation", fixed = TRUE)
})

# (dev/plan.md 3.21 (c2'''), C265) SMC^2 with a Kalman filter: the increments
# are the exact predictive densities, so this is IBIS with an exact
# likelihood; with anneal = true, exact geometric bridges between posteriors
smc2_kf_exact = function(d)
{
  rk = ilike::compile(file.path(d, "kf.ilike"))
  grid = seq(-0.999, 0.999, length.out = 400)
  ll = sapply(grid, function(a) suppressMessages(ilike::evaluate_log(rk, parameters = list(a = a))))
  m = max(ll); w = exp(ll - m)
  c(log_z = m + log(sum(w)*(grid[2] - grid[1])), mean = sum(w*grid)/sum(w))
}

test_that("SMC^2 with a Kalman filter gives the exact evidence and posterior", {
  d = smc2_files(20, 400, 100, pf = "kf(inner)", inner_file = "inner_kf.ilike")
  on.exit(unlink(c(d, "smc2_kf_output"), recursive = TRUE), add = TRUE)
  exact = smc2_kf_exact(d)
  z = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d, "smc2.ilike")), results_name = "smc2_kf_output", seed = 1))
  expect_lt(abs(z - exact[["log_z"]]), 0.15)
  o = ilike::load_smc_output("smc2_kf_output")
  o = o[o$Target == max(o$Target), ]
  w = exp(o$LogWeight - max(o$LogWeight))
  expect_equal(sum(w*o$Value)/sum(w), exact[["mean"]], tolerance = 0.05)
  # anneal = true on whole observations is the same run
  d2 = smc2_files(20, 400, 100, anneal = "true", pf = "kf(inner)", inner_file = "inner_kf.ilike")
  on.exit(unlink(d2, recursive = TRUE), add = TRUE)
  expect_identical(suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d2, "smc2.ilike")), seed = 1)), z)
})

test_that("SMC^2 with a Kalman filter anneals each observation in, with an adaptive target", {
  skip_on_cran()
  d = smc2_files(20, 1000, 100, anneal = "true", extra = "  target = cess(0.9)", schedule = "[0, 1]",
                 pf = "kf(inner)", inner_file = "inner_kf.ilike")
  on.exit(unlink(c(d, "smc2_kf_anneal_output"), recursive = TRUE), add = TRUE)
  exact = smc2_kf_exact(d)
  z = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d, "smc2.ilike")), results_name = "smc2_kf_anneal_output", seed = 1))
  expect_lt(abs(z - exact[["log_z"]]), 0.15)
  o = ilike::load_smc_output("smc2_kf_anneal_output")
  expect_gt(max(o$Target), 20)
})

# (dev/plan.md 3.21 (c2'''), C266) SMC^2 with an ensemble Kalman filter:
# each outer particle keeps its ensemble between steps (moved on at the move
# stage, as a particle filter's particles are); the same approximate target
# as MCMC or annealed SMC with the same enkf(...) factor, close to the exact
# one on this linear-Gaussian model with 100 members
smc2_enkf_factor = "enkf(inner, ensemble_members = 100, shifter = \"stochastic\")"

test_that("SMC^2 with an ensemble Kalman filter gives the evidence and posterior", {
  skip_on_cran()
  d = smc2_files(20, 200, 100, pf = smc2_enkf_factor, inner_file = "inner_kf.ilike")
  on.exit(unlink(c(d, "smc2_enkf_output"), recursive = TRUE), add = TRUE)
  exact = smc2_kf_exact(d)
  z = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d, "smc2.ilike")), results_name = "smc2_enkf_output", seed = 1))
  expect_lt(abs(z - exact[["log_z"]]), 0.25)
  o = ilike::load_smc_output("smc2_enkf_output")
  o = o[o$Target == max(o$Target), ]
  w = exp(o$LogWeight - max(o$LogWeight))
  expect_equal(sum(w*o$Value)/sum(w), exact[["mean"]], tolerance = 0.05)
})

test_that("SMC^2 with an ensemble Kalman filter and anneal = true on whole observations is the run without it", {
  factor = "enkf(inner, ensemble_members = 20, shifter = \"stochastic\")"
  d1 = smc2_files(6, 30, 10, pf = factor, inner_file = "inner_kf.ilike")
  d2 = smc2_files(6, 30, 10, anneal = "true", pf = factor, inner_file = "inner_kf.ilike")
  on.exit(unlink(c(d1, d2), recursive = TRUE), add = TRUE)
  z1 = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d1, "smc2.ilike")), seed = 1))
  z2 = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d2, "smc2.ilike")), seed = 1))
  expect_identical(z1, z2)
})

# (dev/plan.md 3.21 (c2'''), C267) the exchange step for the ensemble filter's
# size: ensembles of 10 members, doubled while the moves' acceptance rate is
# below 0.6, up to 200. The ensemble filter's estimate is biased, so each
# exchange is an importance-sampling step from the target with the old size
# to the one with the new size; the run ends on the 200-member target.
test_that("SMC^2 with an ensemble Kalman filter grows the ensembles by the exchange step", {
  skip_on_cran()
  factor = "enkf(inner, ensemble_members = 10, shifter = \"stochastic\", increase = exchange(below = 0.6, max = 200))"
  d = smc2_files(20, 400, 100, pf = factor, inner_file = "inner_kf.ilike")
  on.exit(unlink(c(d, "smc2_enkf_exchange_output"), recursive = TRUE), add = TRUE)
  exact = smc2_kf_exact(d)
  z = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d, "smc2.ilike")), results_name = "smc2_enkf_exchange_output", seed = 1))
  expect_lt(abs(z - exact[["log_z"]]), 0.3)
  x = ilike::load_smc_inner_particles("smc2_enkf_exchange_output")
  expect_equal(x$particles_before[1], 10)
  expect_equal(tail(x$particles_after, 1), 200)
  expect_true(all(x$acceptance_rate[x$particles_after > x$particles_before] < 0.6))
  o = ilike::load_smc_output("smc2_enkf_exchange_output")
  o = o[o$Target == max(o$Target), ]
  w = exp(o$LogWeight - max(o$LogWeight))
  expect_equal(sum(w*o$Value)/sum(w), exact[["mean"]], tolerance = 0.05)
})

test_that("SMC^2's exchange step for an ensemble Kalman filter, never triggered, is the run without it", {
  base = "enkf(inner, ensemble_members = 20, shifter = \"stochastic\""
  d1 = smc2_files(6, 30, 10, pf = paste0(base, ")"), inner_file = "inner_kf.ilike")
  d2 = smc2_files(6, 30, 10, pf = paste0(base, ", increase = exchange(below = 0))"), inner_file = "inner_kf.ilike")
  on.exit(unlink(c(d1, d2), recursive = TRUE), add = TRUE)
  z1 = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d1, "smc2.ilike")), seed = 1))
  z2 = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d2, "smc2.ilike")), seed = 1))
  expect_identical(z1, z2)
})

# (C270) parallel outer moves with a Kalman or ensemble Kalman filter: a copy
# of the filter in each chunk group, drawing from the chunk's streams, so a
# parallel run gives exactly the sequential one (as for particle filters, G5)
test_that("SMC^2 with Kalman or ensemble Kalman filters gives the same run in parallel", {
  for (factor in c("kf(inner)", "enkf(inner, ensemble_members = 20, shifter = \"stochastic\")")) {
    d = smc2_files(6, 200, 10, pf = factor, inner_file = "inner_kf.ilike")
    on.exit(unlink(d, recursive = TRUE), add = TRUE)
    r = suppressMessages(ilike::compile(file.path(d, "smc2.ilike")))
    expect_identical(suppressMessages(ilike::SMC_with_MCMC(r, seed = 1, parallel = TRUE, grain_size = 64)),
                     suppressMessages(ilike::SMC_with_MCMC(r, seed = 1, parallel = FALSE, grain_size = 64)))
  }
})

# (dev/efficiency.md item 3) a following particle filter's output keeps its
# last generation rich: when an outer particle's move ran on a group's copy of
# the filter, its inner particles are repointed to the main filter; run
# sequentially, the main filter draws from each group's generator instead
test_that("SMC^2 with a particle filter gives the same run in parallel, waste-free too", {
  for (extra in c("", "  waste_free_chains = 20")) {
    d = smc2_files(6, 200, 10, extra = if (extra == "") character(0) else extra)
    on.exit(unlink(c(d, "smc2_pf_s", "smc2_pf_p"), recursive = TRUE), add = TRUE)
    r = suppressMessages(ilike::compile(file.path(d, "smc2.ilike")))
    z = suppressMessages(ilike::SMC_with_MCMC(r, results_name = "smc2_pf_s", seed = 1, parallel = FALSE, grain_size = 8))
    z_par = suppressWarnings(suppressMessages(ilike::SMC_with_MCMC(r, results_name = "smc2_pf_p", seed = 1, parallel = TRUE, grain_size = 8)))
    expect_identical(z_par, z)
    s = ilike::load_smc_output("smc2_pf_s"); p = ilike::load_smc_output("smc2_pf_p"); s$Time = NULL; p$Time = NULL
    expect_identical(p, s)
    unlink(c("smc2_pf_s", "smc2_pf_p"), recursive = TRUE)
  }
})

# (dev/bugs.md, 2026-11-29) a filter whose proposal is not the transition
# weights each particle with the transition density from its ancestor
# (previous_self); in a copied output (a waste-free chain's kept states) that
# pointer pointed into the original output, whose particles were recycled, and
# the run stopped ("variable 'a' not found") or read another particle
test_that("waste-free SMC^2 with a filter's transition proposal runs, the same in parallel", {
  d = smc2_files(6, 100, 20, extra = "  waste_free_chains = 10", transition_proposal = TRUE)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  r = suppressMessages(ilike::compile(file.path(d, "smc2.ilike")))
  z = suppressMessages(ilike::SMC_with_MCMC(r, seed = 1, grain_size = 8))
  expect_true(is.finite(z))
  expect_identical(suppressWarnings(suppressMessages(ilike::SMC_with_MCMC(r, seed = 1, grain_size = 8, parallel = TRUE))), z)
})

test_that("SMC^2 refuses a Kalman filter's steady_state (C276)", {
  d = smc2_files(6, 50, 10, pf = "kf(inner, steady_state = 1e-9)", inner_file = "inner_kf.ilike")
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  expect_error(suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d, "smc2.ilike")), seed = 1)), "steady_state is not available")
})

# (dev/efficiency.md W4) waste-free SMC^2: the rich waste-free move (W2) with
# estimated factors. Each of the N states of the M chains is a particle with
# its own filter (as an ordinary SMC^2 with N particles holds), the PMMH
# kernel leaving the extended target invariant; the exchange step reads the
# waste-free step's own acceptance rate (the fraction of its moves accepted)
test_that("waste-free SMC^2 with Kalman or ensemble Kalman filters gives the same run in parallel", {
  for (factor in c("kf(inner)", "enkf(inner, ensemble_members = 20, shifter = \"stochastic\")")) {
    d = smc2_files(6, 200, 10, pf = factor, inner_file = "inner_kf.ilike", extra = "  waste_free_chains = 20")
    on.exit(unlink(d, recursive = TRUE), add = TRUE)
    r = suppressMessages(ilike::compile(file.path(d, "smc2.ilike")))
    expect_identical(suppressMessages(ilike::SMC_with_MCMC(r, seed = 1, parallel = TRUE, grain_size = 4)),
                     suppressMessages(ilike::SMC_with_MCMC(r, seed = 1, parallel = FALSE, grain_size = 4)))
  }
})

test_that("waste-free SMC^2 with a particle filter and the exchange step gives the evidence and the posterior", {
  skip_on_cran()
  d = smc2_files(20, 1000, 10, pf = "pf(inner, increase = exchange(below = 0.6, max = 400))",
                 extra = "  waste_free_chains = 100")
  on.exit(unlink(c(d, "smc2_wf_output"), recursive = TRUE), add = TRUE)
  exact = smc2_kf_exact(d)
  z = suppressMessages(ilike::SMC_with_MCMC(ilike::compile(file.path(d, "smc2.ilike")), results_name = "smc2_wf_output", seed = 1))
  expect_lt(abs(z - exact[["log_z"]]), 0.2)
  o = ilike::load_smc_output("smc2_wf_output")
  o = o[o$Target == max(o$Target), ]
  w = exp(o$LogWeight - max(o$LogWeight))
  expect_equal(sum(w*o$Value)/sum(w), exact[["mean"]], tolerance = 0.05)
  x = ilike::load_smc_inner_particles("smc2_wf_output")
  expect_equal(x$particles_before[1], 10)
  expect_equal(tail(x$particles_after, 1), 400)
  expect_true(all(x$acceptance_rate[x$particles_after > x$particles_before] < 0.6))
  # the rate is the moves' (not the fraction of states that differ from
  # their chain's start, which is near 1 for chains of 10 states)
  expect_lt(min(x$acceptance_rate), 0.5)
})

# (smc2.md CF) continue_SMC on SMC^2: each particle's filter at the stored
# run's end is read back (a particle filter's particles and weights, an
# ensemble Kalman filter's members; a Kalman filter is run again through the
# old rows), so the continuation goes on as the stored run would have.
# smc2_halves writes beside smc2_files' model one over its first m
# observations (the outer data, the filter's last_index, the schedule)
smc2_halves = function(d, m, inner_file = "inner.ilike")
{
  full = readLines(file.path(d, "smc2.ilike"))
  y = eval(parse(text = paste0("c(", sub(".*\\[(.*)\\].*", "\\1", grep("^data", full, value = TRUE)), ")")))
  n = length(y)
  first = sub("data \\{ y = \\[.*\\] \\}", paste0("data { y = [", paste(y[1:m], collapse = ", "), "] }"), full)
  # (the schedule as smc2_files writes it, [0.000…, …]; before 2026-12-19 this pattern looked for "[0, " and missed it, so
  # the first part kept the full run's points and ended with its last observation committed twice over)
  first = sub("\\[0(\\.0+)?, [^]]*\\]", paste0("[", paste(format((0:m)/m, digits = 15), collapse = ", "), "]"), first)
  stopifnot(any(grepl(paste0(", ", format(1/m, digits = 15)), first, fixed = TRUE)))
  first = sub(inner_file, sub(".ilike", "_first.ilike", inner_file), first, fixed = TRUE)
  writeLines(first, file.path(d, "first.ilike"))
  inner = readLines(file.path(d, inner_file))
  writeLines(sub(paste0("last_index = ", n - 1), paste0("last_index = ", m - 1), inner, fixed = TRUE),
             file.path(d, sub(".ilike", "_first.ilike", inner_file)))
  list(first = file.path(d, "first.ilike"), y = y)
}

test_that("continue_SMC on SMC^2: refusals, and the filters' stored sizes are taken up", {
  d = smc2_files(6, 30, 10, pf = "pf(inner, increase = exchange(below = 0.9, max = 40))")
  on.exit(unlink(c(d, "smc2_cont_a", "smc2_cont_b"), recursive = TRUE), add = TRUE)
  h = smc2_halves(d, 4)
  r = ilike::compile(h$first)
  suppressMessages(ilike::SMC_with_MCMC(r, results_name = "smc2_cont_a", seed = 1))
  # a filter whose time line is not the old rows' (here one observation longer)
  wrong = r
  m = which(sapply(wrong$factor[[2]]$algorithmic_likelihood$model$method, function(x) !is.null(x$ssm)))
  wrong$factor[[2]]$algorithmic_likelihood$model$method[[m]]$ssm$parameters$last_index = 4
  expect_error(suppressMessages(ilike::continue_SMC("smc2_cont_a", list(y = h$y[5:6]), wrong, results_name = "smc2_cont_b")),
               "each row is one observation")
  z = suppressMessages(ilike::continue_SMC("smc2_cont_a", list(y = h$y[5:6]), r, results_name = "smc2_cont_b", seed = 2))
  expect_true(is.finite(z))
  # the continuation's filters start from the stored run's last number of particles (the exchange step may
  # then grow it)
  size = function(results, iteration) {
    file = file.path(results, "ilike_smc", iteration, "factor2_smc", "output.h5")
    f = hdf5r::H5File$new(file, mode = "r"); on.exit(f$close_all())
    g = f[["iteration"]][[names(f[["iteration"]])[1]]]
    length(g[["unnormalised_log_weights"]]$read()) / length(f[["log_likelihood"]]$read())
  }
  last = function(results) paste0("iteration", max(as.integer(sub("iteration", "", list.files(file.path(results, "ilike_smc"), "^iteration")))))
  expect_gt(size("smc2_cont_a", last("smc2_cont_a")), 10)
  expect_equal(size("smc2_cont_b", "iteration1"), size("smc2_cont_a", last("smc2_cont_a")))
})

test_that("continue_SMC on SMC^2 with particle, Kalman and ensemble Kalman filters: two parts against the exact answer", {
  skip_on_cran()
  for (case in list(list(pf = "pf(inner)", inner = "inner.ilike", tolerance = 0.2),
                    list(pf = "kf(inner)", inner = "inner_kf.ilike", tolerance = 0.15),
                    list(pf = "enkf(inner, ensemble_members = 100, shifter = \"stochastic\")", inner = "inner_kf.ilike", tolerance = 0.25)))
  {
    d = smc2_files(20, 400, 100, pf = case$pf, inner_file = case$inner)
    on.exit(unlink(c(d, "smc2_cont_1", "smc2_cont_2"), recursive = TRUE), add = TRUE)
    unlink(c("smc2_cont_1", "smc2_cont_2"), recursive = TRUE)
    exact = smc2_kf_exact(d)
    h = smc2_halves(d, 10, case$inner)
    r = ilike::compile(h$first)
    suppressMessages(ilike::SMC_with_MCMC(r, results_name = "smc2_cont_1", seed = 1))
    z = suppressMessages(ilike::continue_SMC("smc2_cont_1", list(y = h$y[11:20]), r, results_name = "smc2_cont_2", seed = 2))
    expect_lt(abs(attr(z, "log_evidence") - exact[["log_z"]]), case$tolerance)
    o = ilike::load_smc_output("smc2_cont_2")
    o = o[o$Target == max(o$Target), ]
    o = o[o$Iteration == max(o$Iteration), ]
    w = exp(o$LogWeight - max(o$LogWeight))
    expect_equal(sum(w*o$Value)/sum(w), exact[["mean"]], tolerance = 0.05)
  }
})

test_that("continue_SMC on SMC^2 with a Kalman filter: its stored mean and covariance give exactly the run that reruns it", {
  d = smc2_files(6, 30, 10, pf = "kf(inner)", inner_file = "inner_kf.ilike")
  on.exit(unlink(c(d, "smc2_kf_a", "smc2_kf_b", "smc2_kf_c", "smc2_kf_d"), recursive = TRUE), add = TRUE)
  unlink(c("smc2_kf_a", "smc2_kf_b", "smc2_kf_c", "smc2_kf_d"), recursive = TRUE)
  h = smc2_halves(d, 4, "inner_kf.ilike")
  r = ilike::compile(h$first)
  suppressMessages(ilike::SMC_with_MCMC(r, results_name = "smc2_kf_a", seed = 1))
  # a copy of the stored run without the states (as an earlier version wrote it): the filter is run again instead
  dir.create("smc2_kf_b")
  file.copy(file.path("smc2_kf_a", list.files("smc2_kf_a")), "smc2_kf_b", recursive = TRUE)
  iterations = list.files(file.path("smc2_kf_b", "ilike_smc"), "^iteration")
  final = iterations[which.max(as.integer(sub("iteration", "", iterations)))]
  f = hdf5r::H5File$new(file.path("smc2_kf_b", "ilike_smc", final, "factor2_kf", "output.h5"), mode = "r+")
  expect_true("posterior" %in% names(f))
  f$link_delete("posterior")
  f$close_all()
  z1 = suppressMessages(ilike::continue_SMC("smc2_kf_a", list(y = h$y[5:6]), r, results_name = "smc2_kf_c", seed = 2))
  z2 = suppressMessages(ilike::continue_SMC("smc2_kf_b", list(y = h$y[5:6]), r, results_name = "smc2_kf_d", seed = 2))
  expect_identical(as.numeric(z1), as.numeric(z2))
})

test_that("continue_SMC on SMC^2 with ssm(…, last_index = length(y) - 1): the same run as with the last index raised", {
  d = smc2_files(6, 30, 10, pf = "kf(inner)", inner_file = "inner_kf.ilike")
  on.exit(unlink(c(d, "smc2_len_a", "smc2_len_b", "smc2_len_c", "smc2_len_d"), recursive = TRUE), add = TRUE)
  unlink(c("smc2_len_a", "smc2_len_b", "smc2_len_c", "smc2_len_d"), recursive = TRUE)
  h = smc2_halves(d, 4, "inner_kf.ilike")
  r = ilike::compile(h$first)
  inner = file.path(d, "inner_kf_first.ilike")
  writeLines(sub("last_index = 3", "last_index = length(y) - 1", readLines(inner), fixed = TRUE), inner)
  sized = ilike::compile(h$first)
  m = which(sapply(sized$factor[[2]]$algorithmic_likelihood$model$method, function(x) !is.null(x$ssm)))
  expect_false(is.null(sized$factor[[2]]$algorithmic_likelihood$model$method[[m]]$last_index_size))
  suppressMessages(ilike::SMC_with_MCMC(r, results_name = "smc2_len_a", seed = 1))
  suppressMessages(ilike::SMC_with_MCMC(sized, results_name = "smc2_len_b", seed = 1))
  z1 = suppressMessages(ilike::continue_SMC("smc2_len_a", list(y = h$y[5:6]), r, results_name = "smc2_len_c", seed = 2))
  z2 = suppressMessages(ilike::continue_SMC("smc2_len_b", list(y = h$y[5:6]), sized, results_name = "smc2_len_d", seed = 2))
  expect_identical(as.numeric(z1), as.numeric(z2))
})

# (smc2.md CF, left item) a data sequence over two filters, or over a filter and a likelihood written as
# statements: two series y and z sharing a. smc2_mixed writes the model over the first m of n = 20 observations
# (second = "filter": z through a second Kalman filter; "statements": z[i] ~ norm(a, 1), so the sequence takes
# the data in the given order)
smc2_mixed = function(m, second, particles = 400, order = TRUE)
{
  set.seed(5)
  n = 20
  series = function() { x = numeric(n); x[1] = rnorm(1); for (t in 2:n) x[t] = 0.7*x[t-1] + rnorm(1, 0, sqrt(0.5)); round(x + rnorm(n), 3) }
  y = series(); z = series()
  d = tempfile(); dir.create(d)
  inner = function(v) c("model {", "  x ~ norm(0, 1)", "  transition x = linear_gaussian(matrix = cpp::transition_matrix, covariance = 0.5)",
                        paste0("  factor obs = linear_gaussian(data = ", v, ", state = x, matrix = 1, covariance = 1)"),
                        paste0("  time = ssm(index = i, first_index = 0, last_index = ", m - 1, ", time = t, initial_time = 0,"),
                        "             time_difference = dt, time_step = 1, predictions_per_update = 1)", "}", "cpp {",
                        "arma::mat transition_matrix(const Parameters &parameters) { arma::mat A(1, 1); A(0, 0) = parameters[\"a\"][0]; return A; }",
                        "}", "algorithm kalman {", "}")
  writeLines(inner("y"), file.path(d, "iy.ilike"))
  writeLines(inner("z"), file.path(d, "iz.ilike"))
  writeLines(c("import \"iy.ilike\" as iy", if (second == "filter") "import \"iz.ilike\" as iz",
               paste0("data { y = [", paste(y[1:m], collapse = ", "), "]; z = [", paste(z[1:m], collapse = ", "), "] }"),
               "model {", "  a ~ unif(-1, 1)", "  factor fy = kf(iy)",
               if (second == "filter") "  factor fz = kf(iz)" else "  for (i in 1:length(z)) z[i] ~ norm(a, 1)", "}",
               "algorithm smc {", "  move m = metropolis(norm_rw(a, 0.3))", "  termination = iterations(2)",
               paste0("  sequence = data(fraction, [", paste(format((0:m)/m, digits = 15), collapse = ", "), "]",
                      if (order) ", order = given", ")"),
               paste0("  particles = ", particles), "}"), file.path(d, "mixed.ilike"))
  list(file = file.path(d, "mixed.ilike"), y = y, z = z, d = d)
}

test_that("continue_SMC on SMC^2 over a filter and a likelihood written as statements needs order = given, then continues", {
  for (order in c(FALSE, TRUE))
  {
    h = smc2_mixed(4, "statements", particles = 30, order = order)
    on.exit(unlink(c(h$d, "smc2_mix_a", "smc2_mix_b"), recursive = TRUE), add = TRUE)
    unlink(c("smc2_mix_a", "smc2_mix_b"), recursive = TRUE)
    r = ilike::compile(h$file)
    suppressMessages(ilike::SMC_with_MCMC(r, results_name = "smc2_mix_a", seed = 1))
    more = list(y = h$y[5:6], z = h$z[5:6])
    if (!order)
      expect_error(suppressMessages(ilike::continue_SMC("smc2_mix_a", more, r, results_name = "smc2_mix_b")), "order = given")
    else
    {
      z = suppressMessages(ilike::continue_SMC("smc2_mix_a", more, r, results_name = "smc2_mix_b", seed = 2))
      expect_true(is.finite(z))
      expect_equal(attr(z, "start"), 4/6)
    }
  }
})

test_that("continue_SMC on SMC^2 over two filters, or a filter and statements: two parts against the exact answer", {
  skip_on_cran()
  for (second in c("filter", "statements"))
  {
    full = smc2_mixed(20, second)
    h = smc2_mixed(10, second)
    on.exit(unlink(c(full$d, h$d, "smc2_mix_1", "smc2_mix_2"), recursive = TRUE), add = TRUE)
    unlink(c("smc2_mix_1", "smc2_mix_2"), recursive = TRUE)
    # (the model only: evaluate_log takes no SMC settings)
    l = readLines(full$file)
    writeLines(l[seq_len(grep("^algorithm smc", l) - 1)], full$file)
    rf = ilike::compile(full$file)
    grid = seq(-0.999, 0.999, length.out = 400)
    ll = sapply(grid, function(a) suppressMessages(ilike::evaluate_log(rf, parameters = list(a = a))))
    mx = max(ll); w = exp(ll - mx)
    exact = c(log_z = mx + log(sum(w)*(grid[2] - grid[1])), mean = sum(w*grid)/sum(w))
    r = ilike::compile(h$file)
    suppressMessages(ilike::SMC_with_MCMC(r, results_name = "smc2_mix_1", seed = 1))
    z = suppressMessages(ilike::continue_SMC("smc2_mix_1", list(y = h$y[11:20], z = h$z[11:20]), r, results_name = "smc2_mix_2", seed = 2))
    # (C2020) tolerances from the spread over seeds (1, 11, 21, 31, both cases,
    # before and after C2020 changed the first generation's random numbers):
    # the log evidence within 0.26 of the exact one, the mean within 5.3%;
    # one run over the first 10 observations alone has a log-evidence sd of
    # about 0.14. (C2100) Over 30 seeds the continued run's log-evidence
    # error has sd 0.10 (two filters) and 0.18 (filter and statements; one
    # seed in 20 beyond 0.35, at -0.41), and the mean sd 0.010 and 0.013,
    # with no bias beyond the Monte Carlo error: the log evidence within
    # 0.6 (about 3.3 sd), the mean within 8% (at least 3 sd)
    expect_lt(abs(attr(z, "log_evidence") - exact[["log_z"]]), 0.6)
    o = ilike::load_smc_output("smc2_mix_2")
    o = o[o$Target == max(o$Target), ]
    o = o[o$Iteration == max(o$Iteration), ]
    v = exp(o$LogWeight - max(o$LogWeight))
    expect_equal(sum(v*o$Value)/sum(v), exact[["mean"]], tolerance = 0.08)
  }
})
