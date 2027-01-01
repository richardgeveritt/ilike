# Chunked generations (dev/plan.md 2.6a). An importance sampler with a fixed
# target simulates and weights its points grain_size at a time, with reused
# particle objects, and keeps the points as numbers. One chunk (grain_size at
# least the number of points) must give exactly the results of the unchunked
# path (recipe$force_rich_generations = TRUE); other chunk sizes change the
# random numbers but not what is estimated.

chunk_recipe <- function(files, rich = FALSE)
{
  recipe = compile_old(system.file("extdata", files, package = "ilike"))
  recipe$force_rich_generations = rich
  recipe
}

# the loaded output without the wall-clock time
loaded_without_time <- function(results_name)
{
  o = ilike::load_smc_output(results_name)
  o[, setdiff(names(o), "Time")]
}

weighted_moments <- function(output)
{
  w = exp(output$LogWeight - max(output$LogWeight)); w = w/sum(w)
  m = sum(w*output$Value)
  c(mean = m, var = sum(w*(output$Value - m)^2))
}

test_that("chunked IS with one chunk gives exactly the unchunked results and output", {
  on.exit(unlink(c("chunk_one", "chunk_rich"), recursive = TRUE), add = TRUE)

  z_chunked = ilike::IS(chunk_recipe("test_gaussian_posterior.ilike"), results_name = "chunk_one",
                        number_of_importance_points = 500, seed = 3, grain_size = 1000)
  z_rich = ilike::IS(chunk_recipe("test_gaussian_posterior.ilike", rich = TRUE), results_name = "chunk_rich",
                     number_of_importance_points = 500, seed = 3, grain_size = 1000)
  expect_identical(z_chunked, z_rich)
  expect_identical(loaded_without_time("chunk_one"), loaded_without_time("chunk_rich"))
  # the factor outputs (prior and likelihood, both exact)
  for (f in c("factor1_exact.h5", "factor2_exact.h5"))
  {
    f1 = hdf5r::H5File$new(file.path("chunk_one", "ilike_smc", "iteration1", f), "r")
    f2 = hdf5r::H5File$new(file.path("chunk_rich", "ilike_smc", "iteration1", f), "r")
    x1 = f1[["log_likelihood"]]$read(); x2 = f2[["log_likelihood"]]$read()
    f1$close_all(); f2$close_all()
    expect_length(x1, 500)
    expect_identical(x1, x2)
  }
})

test_that("chunked IS gives the right evidence and posterior for chunk sizes that do and do not divide the number of points", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally

  on.exit(unlink("chunk_sizes", recursive = TRUE), add = TRUE)

  recipe = chunk_recipe("test_gaussian_posterior.ilike")
  for (grain_size in c(1, 7, 255, 1999))
  {
    z = ilike::IS(recipe, results_name = "chunk_sizes", number_of_importance_points = 2000,
                  seed = 2, grain_size = grain_size)
    expect_equal(as.numeric(z), dnorm(1, 1, sqrt(2), log = TRUE), tolerance = 0.05)
    moments = weighted_moments(ilike::load_smc_output("chunk_sizes"))
    expect_equal(unname(moments["mean"]), 1, tolerance = 0.1)
    expect_equal(unname(moments["var"]), 0.5, tolerance = 0.1)
    unlink("chunk_sizes", recursive = TRUE)
  }
})

test_that("chunked IS with a proposal that is evaluated, and without factor output", {
  on.exit(unlink(c("chunk_prop", "chunk_prop_rich"), recursive = TRUE), add = TRUE)

  files = c("test_gaussian_posterior.ilike", "test_is_proposal_norm.ilike")
  z_chunked = ilike::IS(chunk_recipe(files), results_name = "chunk_prop", write_factor_output = FALSE,
                        number_of_importance_points = 300, seed = 1, grain_size = 300)
  z_rich = ilike::IS(chunk_recipe(files, rich = TRUE), results_name = "chunk_prop_rich", write_factor_output = FALSE,
                     number_of_importance_points = 300, seed = 1, grain_size = 300)
  expect_identical(z_chunked, z_rich)
  expect_identical(loaded_without_time("chunk_prop"), loaded_without_time("chunk_prop_rich"))
  expect_false(dir.exists(file.path("chunk_prop", "ilike_smc", "iteration1")))
})

test_that("adaptive SMC choosing its targets from adaptive summaries gives exactly the results of the rich weighting", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally

  on.exit(unlink(c("chunk_cess", "chunk_cess_rich"), recursive = TRUE), add = TRUE)

  files = c("test_gaussian_posterior.ilike", "test_smc_adaptive_cess.ilike")
  z = ilike::SMC_with_MCMC(chunk_recipe(files), results_name = "chunk_cess", number_of_particles = 500,
                           smc_iterations_to_store = 100, seed = 1, grain_size = 500)
  z_rich = ilike::SMC_with_MCMC(chunk_recipe(files, rich = TRUE), results_name = "chunk_cess_rich",
                                number_of_particles = 500, smc_iterations_to_store = 100, seed = 1, grain_size = 500)
  expect_identical(z, z_rich)
  expect_identical(loaded_without_time("chunk_cess"), loaded_without_time("chunk_cess_rich"))
})

# SMC with MCMC moves keeps its moved generations flat (dev/plan.md 2.6a, G3)
# when every factor can be restored from its adaptive summary: the results
# and output must be exactly those of the per-particle path.
smc_flat_and_rich <- function(files, results_name, number_of_particles, extra_algorithm = NULL)
{
  if (!is.null(extra_algorithm))
  {
    algorithm = tempfile(fileext = ".ilike")
    writeLines(extra_algorithm, algorithm)
    files = c(system.file("extdata", files, package = "ilike"), algorithm)
  }
  else
  {
    files = system.file("extdata", files, package = "ilike")
  }
  out = list()
  for (rich in c(FALSE, TRUE))
  {
    recipe = compile_old(files)
    recipe$force_rich_generations = rich
    name = paste0(results_name, if (rich) "_rich" else "")
    # one chunk: the per-particle path has a single random-number stream
    z = ilike::SMC_with_MCMC(recipe, results_name = name, number_of_particles = number_of_particles,
                             smc_iterations_to_store = 100, seed = 1, grain_size = number_of_particles)
    out[[length(out) + 1]] = list(z = z, output = loaded_without_time(name))
  }
  out
}

test_that("SMC with MCMC moves on flat generations gives exactly the per-particle results (annealing, chains of 5)", {
  on.exit(unlink(c("chunk_smc", "chunk_smc_rich"), recursive = TRUE), add = TRUE)
  out = smc_flat_and_rich(c("test_gaussian_posterior.ilike", "test_smc_annealing.ilike"), "chunk_smc", 300)
  expect_identical(out[[1]]$z, out[[2]]$z)
  expect_identical(out[[1]]$output, out[[2]]$output)
})

test_that("SMC with Langevin moves on flat generations gives exactly the per-particle results", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally

  on.exit(unlink(c("chunk_smc_mala", "chunk_smc_mala_rich"), recursive = TRUE), add = TRUE)
  out = smc_flat_and_rich("test_gaussian_posterior.ilike", "chunk_smc_mala", 300,
                          c("/***mh_proposal,ilike::langevin(theta,1,0.5)***/", "",
                            "/***mcmc_termination,ilike::iterations(3)***/", "",
                            "/***smc_sequence,ilike::annealing(power,c(0,0.3,1))***/"))
  expect_identical(out[[1]]$z, out[[2]]$z)
  expect_identical(out[[1]]$output, out[[2]]$output)
})

# Parallel runs (dev/plan.md 2.6a, G4): the chunks are shared between threads;
# the results must be exactly those of the sequential run with the same seed
# and grain_size, whatever the number of threads.
test_that("parallel IS and SMC with MCMC moves give exactly the sequential results", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally

  names = c("par_is_seq", "par_is_par", "par_smc_seq", "par_smc_par")
  on.exit(unlink(names, recursive = TRUE), add = TRUE)

  recipe = chunk_recipe("test_gaussian_posterior.ilike")
  z_seq = ilike::IS(recipe, results_name = "par_is_seq", number_of_importance_points = 3000,
                    seed = 4, grain_size = 100)
  z_par = ilike::IS(recipe, results_name = "par_is_par", number_of_importance_points = 3000,
                    seed = 4, grain_size = 100, parallel = TRUE)
  expect_identical(z_par, z_seq)
  expect_identical(loaded_without_time("par_is_par"), loaded_without_time("par_is_seq"))

  recipe = chunk_recipe(c("test_gaussian_posterior.ilike", "test_smc_annealing.ilike"))
  z_seq = ilike::SMC_with_MCMC(recipe, results_name = "par_smc_seq", number_of_particles = 1000,
                               smc_iterations_to_store = 100, seed = 4, grain_size = 64)
  z_par = ilike::SMC_with_MCMC(recipe, results_name = "par_smc_par", number_of_particles = 1000,
                               smc_iterations_to_store = 100, seed = 4, grain_size = 64, parallel = TRUE)
  expect_identical(z_par, z_seq)
  expect_identical(loaded_without_time("par_smc_par"), loaded_without_time("par_smc_seq"))
})

test_that("parallel runs refuse models that call R, and warn when a run cannot be parallel", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally

  expect_error(ilike::IS(compile_old(system.file("extdata", "test_rforms_gaussian_posterior.ilike", package = "ilike")),
                         number_of_importance_points = 10, parallel = TRUE),
               "cannot be called from parallel threads")
  # (C1970) a synthetic likelihood's estimator is copied per group of chunks:
  # the run is parallel, with the sequential results (until C1970 it was
  # sequential, with a warning)
  recipe = compile_old(system.file("extdata", "test_sbi_sl.ilike", package = "ilike"))
  z_seq = ilike::IS(recipe, number_of_importance_points = 20, seed = 1, grain_size = 8)
  expect_no_warning(z_par <- ilike::IS(recipe, number_of_importance_points = 20, seed = 1, grain_size = 8, parallel = TRUE))
  expect_identical(z_par, z_seq)
})

# (C1970) simulation-based density factors (synthetic likelihoods, scoring
# rules, forecasts) in parallel: each group of chunks moves its particles with
# its own copy of the factor, drawing from the chunk's stream, and the outputs
# kept are pointed back at the original, so parallel = sequential exactly.
test_that("simulation-based density factors give exactly the sequential results in parallel", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally

  names = c("sbi_mcmc_s", "sbi_mcmc_p", "sbi_net_s", "sbi_net_p")
  model = tempfile(fileext = ".ilike")
  network = tempfile(fileext = ".ilike")
  on.exit(unlink(c(names, model, network), recursive = TRUE), add = TRUE)
  ext = function(f) system.file("extdata", f, package = "ilike")

  # pseudo-marginal MCMC on a synthetic likelihood, four chains
  writeLines(c(readLines(ext("test_sbi_sl.ilike")),
               "algorithm a { move m = metropolis(norm_rw(theta, 0.5))", "  termination = iterations(100) }"), model)
  recipe = suppressMessages(ilike::compile(model))
  initial = lapply(c(0.2, 0.4, 0.6, 0.8), function(theta) list(theta = theta))
  ilike::MCMC(recipe, results_name = "sbi_mcmc_s", initial_values = initial, seed = 1, grain_size = 1)
  expect_no_warning(ilike::MCMC(recipe, results_name = "sbi_mcmc_p", initial_values = initial, seed = 1,
                                grain_size = 1, parallel = TRUE))
  mcmc = function(name) { o = ilike::load_mcmc_output(name); o[, setdiff(names(o), "Time")] }
  expect_identical(mcmc("sbi_mcmc_p"), mcmc("sbi_mcmc_s"))

  # SMC over the data on a prequential energy score with a network forecast
  # (rows drawn as they enter, reverse-mode gradients, the thermostat's moves,
  # whose momentum and friction each particle keeps, its momentum drawn afresh
  # when smc_adapt changes the mass), cut to two fractions, two moves and 40
  # particles
  text = readLines(ext("lang_prequential_network.ilike"))
  text = sub("termination = iterations(20)", "termination = iterations(2)", text, fixed = TRUE)
  text = sub("[0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1]", "[0, 0.1, 0.2]", text, fixed = TRUE)
  text = sub("particles = 100", "particles = 40", text, fixed = TRUE)
  writeLines(text, network)
  recipe = suppressMessages(ilike::compile(network))
  z_seq = suppressMessages(ilike::SMC_with_MCMC(recipe, results_name = "sbi_net_s", seed = 2, grain_size = 8))
  # (the first generation is simulated sequentially, hence the warning)
  z_par = suppressWarnings(suppressMessages(ilike::SMC_with_MCMC(recipe, results_name = "sbi_net_p", seed = 2,
                                                                 grain_size = 8, parallel = TRUE)))
  expect_identical(z_par, z_seq)
  expect_identical(loaded_without_time("sbi_net_p"), loaded_without_time("sbi_net_s"))
})


# Parallel outer algorithms whose likelihood is estimated by an inner particle
# filter, and a parallel particle filter (dev/plan.md 2.6b, G5): each group of
# chunks has its own copy of the inner estimators, drawing from the chunk's
# stream, so parallel = sequential exactly.
test_that("IS with a PF likelihood, PMMH with several chains and PF give exactly the sequential results in parallel", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally

  names = c("g5_is_s", "g5_is_p", "g5_mcmc_s", "g5_mcmc_p", "g5_pf_s", "g5_pf_p")
  on.exit(unlink(names, recursive = TRUE), add = TRUE)
  ext = function(f) system.file("extdata", f, package = "ilike")

  recipe = compile_old(ext("test_algorithmic_pf.ilike"))
  z_seq = ilike::IS(recipe, results_name = "g5_is_s", number_of_importance_points = 200, seed = 1, grain_size = 16)
  z_par = ilike::IS(recipe, results_name = "g5_is_p", number_of_importance_points = 200, seed = 1, grain_size = 16,
                    parallel = TRUE)
  expect_identical(z_par, z_seq)
  expect_identical(loaded_without_time("g5_is_p"), loaded_without_time("g5_is_s"))
  nested = function(name) { o = ilike::load_smc_output(name, nesting_level = 1, factor = 2); o[, setdiff(names(o), "Time")] }
  expect_identical(nested("g5_is_p"), nested("g5_is_s"))

  algorithm = tempfile(fileext = ".ilike")
  writeLines(c("/***m_proposal,ilike::norm_rw(a,0.5)***/", "", "/***mcmc_termination,ilike::iterations(100)***/"), algorithm)
  recipe = compile_old(c(ext("test_algorithmic_pf.ilike"), algorithm))
  initial = lapply(c(0.2, 0.4, 0.6, 0.8), function(a) list(a = a))
  ilike::MCMC(recipe, results_name = "g5_mcmc_s", initial_values = initial, seed = 1, grain_size = 1)
  ilike::MCMC(recipe, results_name = "g5_mcmc_p", initial_values = initial, seed = 1, grain_size = 1, parallel = TRUE)
  mcmc = function(name) { o = ilike::load_mcmc_output(name); o[, setdiff(names(o), "Time")] }
  expect_identical(mcmc("g5_mcmc_p"), mcmc("g5_mcmc_s"))

  recipe = compile_old(ext("test_kf_linear_gaussian.ilike"))
  z_seq = ilike::PF(recipe, results_name = "g5_pf_s", number_of_particles = 1000, seed = 1)
  z_par = ilike::PF(recipe, results_name = "g5_pf_p", number_of_particles = 1000, seed = 1, parallel = TRUE)
  expect_identical(z_par, z_seq)
  expect_identical(loaded_without_time("g5_pf_p"), loaded_without_time("g5_pf_s"))
})

test_that("an inner particle filter can run in parallel inside a single-chain PMMH", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally

  on.exit(unlink(c("g5_pm_s", "g5_pm_p"), recursive = TRUE), add = TRUE)
  ext = function(f) system.file("extdata", f, package = "ilike")
  model_with = function(parallel)
  {
    f = tempfile(fileext = ".ilike")
    lines = sub('ilike::pf\\("test_algorithmic_inner_ssm.ilike",500\\)',
                paste0('ilike::pf("', ext("test_algorithmic_inner_ssm.ilike"), '",500,1,', parallel, ')'),
                readLines(system.file("extdata", "old_format", "test_algorithmic_pf.ilike", package = "ilike")))
    writeLines(lines, f)
    f
  }
  algorithm = tempfile(fileext = ".ilike")
  writeLines(c("/***m_proposal,ilike::norm_rw(a,0.5)***/", "", "/***mcmc_termination,ilike::iterations(100)***/"), algorithm)
  ilike::MCMC(compile_old(c(model_with(0), algorithm)), results_name = "g5_pm_s",
              initial_values = list(list(a = 0.5)), seed = 1)
  ilike::MCMC(compile_old(c(model_with(1), algorithm)), results_name = "g5_pm_p",
              initial_values = list(list(a = 0.5)), seed = 1)
  mcmc = function(name) { o = ilike::load_mcmc_output(name); o[, setdiff(names(o), "Time")] }
  expect_identical(mcmc("g5_pm_p"), mcmc("g5_pm_s"))
})

# (C2180) in parallel each chunk of particles is weighted as soon as it is
# moved: the same weights, whatever they read (the ancestor, for a proposal's
# density or a transition density; a look-ahead; exact observations)
test_that("a parallel particle filter equals the sequential one with a proposal, a look-ahead and exact observations", {
  on.exit(unlink(c("fuse_s", "fuse_p"), recursive = TRUE), add = TRUE)
  cases = list(c("lang_pf_user.ilike", "proposal_filter"), c("lang_ssm_apf.ilike", "adapted"), c("lang_ssm_sde_exact.ilike", "bridges"))
  for (case in cases)
  {
    recipe = ilike::compile(system.file("extdata", case[1], package = "ilike"))
    run = function(name, parallel) suppressMessages(ilike::PF(recipe, results_name = name, number_of_particles = 300, seed = 3,
                                                              algorithm = case[2], parallel = parallel))
    unlink(c("fuse_s", "fuse_p"), recursive = TRUE)
    expect_no_warning(z <- run("fuse_p", TRUE))
    expect_identical(z, run("fuse_s", FALSE))
    expect_identical(loaded_without_time("fuse_p"), loaded_without_time("fuse_s"))
  }
})

# Waste-free SMC (Dau and Chopin; dev/plan.md 2.7): M chains of N/M states
# per step, all states the next generation.
test_that("waste-free SMC targets the posterior and gives the evidence, the same in parallel", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally

  on.exit(unlink(c("wf_s", "wf_p"), recursive = TRUE), add = TRUE)
  algorithm = tempfile(fileext = ".ilike")
  writeLines(c("/***m_proposal,ilike::norm_rw(theta,1)***/", "", "/***mcmc_termination,ilike::iterations(1)***/", "",
               "/***smc_sequence,ilike::annealing(power,c(0,1))***/", "", "/***adaptive_target,ilike::cess(0.9)***/"), algorithm)
  recipe = compile_old(c(system.file("extdata", "test_gaussian_posterior.ilike", package = "ilike"), algorithm))
  z = ilike::SMC_with_MCMC(recipe, results_name = "wf_s", number_of_particles = 2000, waste_free_chains = 200,
                           smc_iterations_to_store = 100, seed = 2, grain_size = 16)
  expect_equal(as.numeric(z), dnorm(1, 1, sqrt(2), log = TRUE), tolerance = 0.02)
  o = ilike::load_smc_output("wf_s")
  final = o[o$Target == max(o$Target), ]
  expect_equal(nrow(final), 2000)
  moments = weighted_moments(final)
  expect_equal(unname(moments["mean"]), 1, tolerance = 0.1)
  expect_equal(unname(moments["var"]), 0.5, tolerance = 0.1)

  z_par = ilike::SMC_with_MCMC(recipe, results_name = "wf_p", number_of_particles = 2000, waste_free_chains = 200,
                               smc_iterations_to_store = 100, seed = 2, grain_size = 16, parallel = TRUE)
  expect_identical(z_par, z)
  expect_identical(loaded_without_time("wf_p"), loaded_without_time("wf_s"))

  expect_error(ilike::SMC_with_MCMC(recipe, number_of_particles = 2000, waste_free_chains = 300, seed = 2),
               "must divide the number of particles")
})

# (C2320) the default chunk of a waste-free run is about 64 particles' worth of
# chains: 64 chains would put few, long chains in one chunk, on one thread
test_that("waste-free SMC's default grain_size follows the length of the chains; one given is kept", {
  f = tempfile(fileext = ".ilike")
  model = c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 1)", "}",
            "algorithm smc {", "  move m = metropolis(norm_rw(theta, 1))", "  termination = iterations(1)",
            "  sequence = annealing(power, [0, 0.5, 1])", "  particles = 800", "  waste_free_chains = 40")
  writeLines(c(model, "}"), f)
  recipe = suppressMessages(ilike::compile(f))
  # (the recipe that a run is given, stopped just before it, as write_algorithm() does)
  chunk = function(...)
  {
    state = ilike:::.ilike_env
    state$describing = TRUE
    on.exit(state$describing <- NULL)
    withRestarts(withCallingHandlers(suppressMessages(ilike::SMC_with_MCMC(recipe, ...)),
                                     ilike_prepared_run = function(c) invokeRestart("prepared", c$run$recipe$waste_free_chunk_size)), prepared = function(x) x)
  }
  expect_identical(chunk(), 4)                                                        # chains of 20 states
  expect_identical(chunk(number_of_particles = 10000, waste_free_chains = 100), 1)    # chains longer than 64
  expect_identical(chunk(number_of_particles = 100, waste_free_chains = 100), 64)     # chains of one state
  expect_null(chunk(grain_size = 64))
  run = function(...) as.numeric(suppressMessages(ilike::SMC_with_MCMC(recipe, seed = 1, ...)))
  z = run()
  expect_identical(run(parallel = TRUE), z)
  expect_false(identical(run(grain_size = 64), z)) # an argument given is kept
  writeLines(c(model, "  grain_size = 64", "}"), f) # and so is a setting in the file
  recipe_64 = suppressMessages(ilike::compile(f))
  expect_identical(as.numeric(suppressMessages(ilike::SMC_with_MCMC(recipe_64, seed = 1))), run(grain_size = 64))
})

# (dev/efficiency.md W2) waste-free SMC with a parameter sequence. An ABC
# kernel (y ~ abc_uniform(theta, epsilon)) has a two-number summary from which
# its value at any tolerance is computed and (W5, F2) its output restored, so
# its generations are flat; a factor that reads the sequence parameter with
# no summary (y ~ norm(theta, epsilon)) is kept through the points (W5, route
# F: evaluated afresh at each point), so its generations are flat too.
# parallel = sequential on both; the evidence and posterior are exact
waste_free_abc = function(particles, chains, kernel = "abc_uniform(theta, epsilon)", tolerances = "[Inf, 2, 1, 0.5]")
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = 0.9 }", "model {", "  theta ~ norm(0, 1)", paste0("  y ~ ", kernel), "}",
               "algorithm smc {", "  move a = metropolis(norm_rw(theta, 0.5))", "  termination = iterations(3)",
               paste0("  sequence = parameter(epsilon, ", tolerances, ")"), paste0("  particles = ", particles),
               if (chains > 0) paste0("  waste_free_chains = ", chains), "}"), f)
  suppressMessages(compile_old(f))
}

# (W5, route F) five observations y[i] ~ N(theta, s) with theta ~ N(0, 1),
# along s = 10 to 1 (fixed steps, or chosen by the CESS); at s = 1 the
# evidence and posterior are exact
route_f_model = function(particles, chains, adaptive = FALSE)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.9, 1.1, 0.4, 1.7, 0.2] }", "model {", "  theta ~ norm(0, 1)",
               "  for (i in 1:5) y[i] ~ norm(theta, s)", "}", "algorithm smc {", "  move a = metropolis(norm_rw(theta, 0.5))",
               "  termination = iterations(5)",
               if (adaptive) c("  sequence = parameter(s, [10, 1])", "  target = cess(0.9)") else "  sequence = parameter(s, [10, 5, 2, 1])",
               paste0("  particles = ", particles), if (chains > 0) paste0("  waste_free_chains = ", chains), "}"), f)
  suppressMessages(compile_old(f))
}

test_that("a parameter sequence with no summary keeps flat generations (W5, route F): the rich run, parallel = sequential", {
  on.exit(unlink(c("wfr_s", "wfr_p", "wfr_r", "wfr_rp"), recursive = TRUE), add = TRUE)
  recipe = waste_free_abc(200, 20, kernel = "norm(theta, epsilon)", tolerances = "[10, 3, 1]")
  z = suppressMessages(ilike::SMC_with_MCMC(recipe, results_name = "wfr_s", seed = 3, grain_size = 4))
  z_par = suppressMessages(ilike::SMC_with_MCMC(recipe, results_name = "wfr_p", seed = 3, grain_size = 4, parallel = TRUE))
  expect_identical(z_par, z)
  expect_identical(loaded_without_time("wfr_p"), loaded_without_time("wfr_s"))
  # the factor evaluated at the points gives the values the rich particles
  # hold, and the flat and rich moves draw the same numbers: the same run as
  # the rich waste-free move (W2), which is itself the same in parallel
  rich = recipe; rich$force_rich_generations = TRUE
  expect_identical(suppressMessages(ilike::SMC_with_MCMC(rich, results_name = "wfr_r", seed = 3, grain_size = 4)), z)
  expect_identical(suppressMessages(ilike::SMC_with_MCMC(rich, results_name = "wfr_rp", seed = 3, grain_size = 4, parallel = TRUE)), z)
  expect_identical(loaded_without_time("wfr_r"), loaded_without_time("wfr_s"))
  expect_identical(loaded_without_time("wfr_rp"), loaded_without_time("wfr_s"))
  # an ordinary SMC (no waste-free chains) and an adaptive sequence likewise
  ordinary = waste_free_abc(200, 0, kernel = "norm(theta, epsilon)", tolerances = "[10, 3, 1]")
  z1 = suppressMessages(ilike::SMC_with_MCMC(ordinary, seed = 3, grain_size = 4))
  expect_identical(suppressMessages(ilike::SMC_with_MCMC(ordinary, seed = 3, grain_size = 4, parallel = TRUE)), z1)
  ordinary$force_rich_generations = TRUE
  expect_identical(suppressMessages(ilike::SMC_with_MCMC(ordinary, seed = 3, grain_size = 4)), z1)
  adaptive = route_f_model(200, 0, adaptive = TRUE)
  z2 = suppressMessages(ilike::SMC_with_MCMC(adaptive, seed = 3, grain_size = 4))
  expect_identical(suppressMessages(ilike::SMC_with_MCMC(adaptive, seed = 3, grain_size = 4, parallel = TRUE)), z2)
  adaptive$force_rich_generations = TRUE
  expect_identical(suppressMessages(ilike::SMC_with_MCMC(adaptive, seed = 3, grain_size = 4)), z2)
})

test_that("ABC-SMC with a tolerance sequence keeps flat generations (W5, F2), parallel = sequential", {
  on.exit(unlink(c("wff_s", "wff_p"), recursive = TRUE), add = TRUE)
  recipe = waste_free_abc(200, 20)
  z = suppressMessages(ilike::SMC_with_MCMC(recipe, results_name = "wff_s", seed = 3, grain_size = 4))
  z_par = suppressMessages(ilike::SMC_with_MCMC(recipe, results_name = "wff_p", seed = 3, grain_size = 4, parallel = TRUE))
  expect_identical(z_par, z)
  expect_identical(loaded_without_time("wff_p"), loaded_without_time("wff_s"))
  # (C2020) the rich route, forced, now draws its first generation from the
  # same chunk streams as the flat one, and moves the same way: the same results
  # (before C2020 its first generation came from one sequential stream, and the
  # results differed)
  rich = recipe; rich$force_rich_generations = TRUE
  expect_identical(suppressMessages(ilike::SMC_with_MCMC(rich, seed = 3, grain_size = 4)), z)
  # and an ordinary ABC-SMC (no waste-free chains) likewise
  ordinary = waste_free_abc(200, 0)
  z1 = suppressMessages(ilike::SMC_with_MCMC(ordinary, seed = 3, grain_size = 4))
  ordinary$force_rich_generations = TRUE
  expect_identical(suppressMessages(ilike::SMC_with_MCMC(ordinary, seed = 3, grain_size = 4)), z1)
})

test_that("waste-free SMC with a parameter sequence has the exact evidence and posterior", {
  skip_on_cran()
  on.exit(unlink("wfr", recursive = TRUE), add = TRUE)
  # theta ~ N(0, 1) truncated to [0.4, 1.4]; Z = (Phi(1.4) - Phi(0.4))/(2 epsilon)
  exact = (pnorm(1.4) - pnorm(0.4))/(2*0.5)
  recipe = waste_free_abc(2000, 200)
  z = sapply(1:10, function(seed) {
    unlink("wfr", recursive = TRUE)
    as.numeric(suppressMessages(ilike::SMC_with_MCMC(recipe, results_name = "wfr", seed = seed)))
  })
  # (rich generations, before W5: 20 seeds gave a mean Z/Z_exact of 1.009, log Z sd 0.042; an ordinary SMC
  # 0.999, 0.037. Flat (W5), with one move per particle: 1.000, 0.079; ordinary 1.000, 0.033)
  expect_equal(mean(exp(z)), exact, tolerance = 0.04)
  o = ilike::load_smc_output("wfr")
  m = smc_weighted_moments_by_target(o[o$ParameterName == "theta", ])
  zz = integrate(dnorm, 0.4, 1.4)$value
  m1 = integrate(function(x) x*dnorm(x), 0.4, 1.4)$value/zz
  expect_equal(unname(m[nrow(m), "mean"]), m1, tolerance = 0.05)
})

test_that("a parameter sequence kept through the points (W5, route F) gives the evidence and the posterior", {
  skip_on_cran()
  on.exit(unlink("route_f", recursive = TRUE), add = TRUE)
  y = c(0.9, 1.1, 0.4, 1.7, 0.2); n = length(y)
  exact = -0.5*n*log(2*pi) - 0.5*log(1 + n) - 0.5*(sum(y^2) - sum(y)^2/(1 + n))
  # (10 seeds each, 2000 particles: mean Z/Z_exact 1.000 ordinary, 0.976 waste-free with 200 chains, log Z sd
  # 0.015 and 0.034; the same numbers as rich generations, which give the same runs. The waste-free posterior
  # mean varies more, about 0.03 between seeds: each chain's 10 states are correlated)
  z = suppressMessages(ilike::SMC_with_MCMC(route_f_model(2000, 0, adaptive = TRUE), results_name = "route_f", seed = 1))
  expect_lt(abs(z - exact), 0.1)
  o = ilike::load_smc_output("route_f")
  m = smc_weighted_moments_by_target(o[o$ParameterName == "theta", ])
  expect_equal(unname(m[nrow(m), "mean"]), sum(y)/(1 + n), tolerance = 0.05)
  expect_equal(unname(m[nrow(m), "var"]), 1/(1 + n), tolerance = 0.15)
  z_wf = suppressMessages(ilike::SMC_with_MCMC(route_f_model(2000, 200, adaptive = TRUE), seed = 1))
  expect_lt(abs(z_wf - exact), 0.15)
})

# (C960) a copy of a plate (each parallel group's copy of the factors, when a
# factor has an inner algorithm) keeps all its generated functions: before,
# the minibatch and per-term gradients, the maximum and an ABC kernel's summary
# were lost, so a parallel run fell back to exact gradients and lost early stopping
test_that("a copy of a factor written as statements keeps every generated function", {
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.3, 1.1, -0.4, 2.0]", "       z = 0.9 }", "model {", "  theta ~ norm(0, 1)",
               "  for (i in 1:4) y[i] ~ norm(theta, 1)", "  z ~ abc_uniform(theta, 0.5)", "}"), f)
  recipe = ilike::compile(f)
  prepared = ilike:::prepare_recipe(recipe, NULL, list())
  for (k in 2:3)
  {
    held = ilike:::do_plate_functions(prepared$recipe, prepared$constants, k)
    expect_identical(held$copy, held$original)
  }
  expect_true(all(c("rows_gradients", "term_gradients") %in% ilike:::do_plate_functions(prepared$recipe, prepared$constants, 2)$original))
  expect_true("summary" %in% ilike:::do_plate_functions(prepared$recipe, prepared$constants, 3)$original)
})

# (C1764) MCMC with given initial values evaluates them as its first
# generation, which cannot be simulated in chunks; that cheap step alone made
# a parallel run warn that part of it was sequential, though its chains ran
# in parallel
test_that("MCMC with given initial values and parallel = TRUE does not warn that it ran sequentially", {
  f = tempfile(fileext = ".ilike")
  name = basename(tempfile("par_given_"))
  on.exit(unlink(c(f, name), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = [0.5, 1.0, 1.5] }",
               "model { theta ~ norm(0, 10); for (i in 1:3) y[i] ~ norm(theta, 1) }",
               "algorithm a { move m = metropolis(norm_rw(theta, 1))", "  termination = iterations(50) }"), f)
  r = suppressMessages(ilike::compile(f))
  expect_no_warning(suppressMessages(ilike::MCMC(r, results_name = name, number_of_chains = 4,
                                                 initial_values = rep(list(list(theta = 0)), 4), parallel = TRUE, seed = 1)))
})

# (C2020) SMC's first generation kept whole is simulated in chunks when its
# factors allow it (here an annealed energy score, through a copy of the
# factor per group of chunks). Its weights must start at 1/N, as on the
# per-particle path: a first build left them at 1, which shifted every
# evidence estimate by log N while parallel and sequential still agreed. The
# evidence is checked against importance sampling from the prior.
test_that("SMC with its first generation simulated in chunks estimates the evidence importance sampling gives", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally
  names = c("c2020_smc", "c2020_is")
  on.exit(unlink(names, recursive = TRUE), add = TRUE)
  recipe = suppressMessages(ilike::compile(system.file("extdata", "lang_energy_score.ilike", package = "ilike")))
  z_smc = suppressMessages(ilike::SMC_with_MCMC(recipe, algorithm = "smc", results_name = "c2020_smc", seed = 3, grain_size = 8))
  z_is = suppressMessages(ilike::IS(recipe, algorithm = "mcmc", results_name = "c2020_is", number_of_importance_points = 20000, seed = 3))
  expect_lt(abs(as.numeric(z_smc) - as.numeric(z_is)), 0.5)
})
