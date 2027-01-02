# load_smc_output() and load_mcmc_output(), read by the core (src/results_reader.cpp): against what the file holds, read by hdf5r.

in_output_folder = function(code)
{
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  force(code)
}

test_that("the tables hold what the file holds", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f))
  writeLines(c("data { y = [0.5, 1.5] }", "model {", "  a ~ norm(0, 1)", "  for (j in 1:2) b[j] ~ norm(a, 1)", "  for (i in 1:2) y[i] ~ norm(b[i], 1)", "}",
               "algorithm chain { move m = metropolis(norm_rw([a, b], 0.5)); termination = iterations(30) }",
               "algorithm smc { sequence = annealing(power, [0, 0.3, 1]); particles = 25; move m = metropolis(norm_rw([a, b], 0.5)) }"), f)
  r = ilike::compile(f)
  in_output_folder({
    ilike::MCMC(r, algorithm = "chain", results_name = "c", number_of_chains = 3, burn_in = 4, thin = 2, seed = 1)
    h = hdf5r::H5File$new("c/ilike_smc/output.h5", mode = "r")
    stored = h[["iteration/2/vector_points"]]$read() # (one column for each point)
    h$close_all()
    wide = ilike::load_mcmc_output("c", wide = TRUE)
    expect_named(wide, c("ExternalIndex", "Time", "Iteration", "Chain", "a_1", "b_1", "b_2"))
    expect_identical(unname(as.matrix(wide[5:7])), t(stored))
    expect_identical(wide$Chain, rep(1:3, each = nrow(wide)/3))
    expect_identical(wide$Iteration, rep(seq_len(nrow(wide)/3), 3))
    expect_identical(attributes(wide)[c("burn_in", "thin")], list(burn_in = 4L, thin = 2L))
    long = ilike::load_mcmc_output("c")
    expect_identical(long$Value, as.vector(stored))
    expect_identical(long$ParameterName, rep(c("a", "b", "b"), nrow(wide)))
    expect_identical(long$Dimension, rep(c(1L, 1L, 2L), nrow(wide)))
    gg = ilike::load_mcmc_output("c", ggmcmc = TRUE)
    expect_identical(gg$Parameter, factor(rep(c("a_1", "b_1", "b_2"), nrow(wide))))
    expect_identical(attr(gg, "nChains"), 3L)
    expect_identical(gg$value, long$Value)

    ilike::SMC(r, algorithm = "smc", results_name = "s", seed = 1)
    wide = ilike::load_smc_output("s", wide = TRUE)
    targets = sort(unique(wide$Target))
    expect_length(targets, 2)
    h = hdf5r::H5File$new("s/ilike_smc/output.h5", mode = "r")
    for (t in targets)
    {
      x = wide[wide$Target == t, ]
      w = h[[paste0("iteration/", t, "/unnormalised_log_weights")]]$read()
      expect_equal(x$LogWeight, w - log(sum(exp(w - max(w)))) - max(w), tolerance = 1e-13)
      expect_identical(unname(as.matrix(x[c("a_1", "b_1", "b_2")])), t(h[[paste0("iteration/", t, "/vector_points")]]$read()))
      expect_identical(ilike::load_smc_output("s", which.targets = t)$Value, as.vector(t(as.matrix(x[c("a_1", "b_1", "b_2")]))))
    }
    h$close_all()
    expect_identical(ilike::ilike_pivot_longer(wide), ilike::load_smc_output("s"))
    expect_error(ilike::load_smc_output("s", which.targets = 99), "none of the requested targets")
    expect_error(ilike::load_smc_output("s", external_log_weights = c(0, 0, 0)), "cannot share equally")
    expect_error(ilike::load_mcmc_output("none"), "does not exist")
    dir.create("empty/ilike_smc", recursive = TRUE)
    expect_error(ilike::load_mcmc_output("empty"), "HDF5 output file not found")
  })
})

test_that("the runs inside another algorithm are lined up with its points", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f))
  writeLines(c("model {", "  x ~ norm(0, 1)", "  transition x = linear_gaussian(a, 0.5)", "  factor obs = linear_gaussian(y, x, 1, 1)",
               "  time = ssm(i, 0, 2, t, 0, dt, 1, 1)", "}"), file.path(dirname(f), "inner_states.ilike"))
  on.exit(unlink(file.path(dirname(f), "inner_states.ilike")), add = TRUE)
  writeLines(c("import \"inner_states.ilike\" as inner", "data { y = [0.3, 0.1, -0.5] }", "model {", "  a ~ unif(0, 1)", "  factor lik = pf(inner, particles = 8)", "}", "algorithm is { importance_points = 5 }"), f)
  r = suppressMessages(ilike::compile(f))
  in_output_folder({
    suppressMessages(ilike::IS(r, results_name = "o", seed = 1))
    outer = ilike::load_smc_output("o", wide = TRUE)
    number = as.integer(sub("factor([0-9]+)_smc", "\\1", grep("^factor[0-9]+_smc$", list.files("o/ilike_smc/iteration1"), value = TRUE)))
    wide = ilike::load_smc_output("o", nesting_level = 1, factor = number, wide = TRUE)
    long = ilike::load_smc_output("o", nesting_level = 1, factor = number)
    expect_identical(long$Value, wide$x_1)
    expect_identical(sort(unique(wide$ExternalIndex)), 1:5)
    expect_identical(wide$ExternalParticle, outer$Particle[wide$ExternalIndex])
    expect_identical(unique(wide$ExternalTarget), 1)
    # the weights of each outer point's run sum to its own weight, at every time
    sums = tapply(exp(wide$LogWeight), list(wide$Target, wide$ExternalIndex), sum)
    for (t in seq_len(nrow(sums)))
      expect_equal(as.vector(sums[t, ]), exp(outer$LogWeight), tolerance = 1e-12)
    expect_identical(unique(ilike::load_smc_output("o", nesting_level = 1, factor = number)$ExternalTargetParameters), outer$TargetParameters[1])
    chains = ilike::load_smc_output("o", nesting_level = 1, factor = number, as.mcmc = TRUE, ggsmc = FALSE, external_target_parameters = "given")
    expect_identical(unique(chains$ExternalTargetParameters), "given")
    expect_error(ilike::load_smc_output("o", nesting_level = 1, factor = 99), "No nested output for factor 99")
    suppressMessages(ilike::IS(r, results_name = "without", seed = 1, write_factor_output = FALSE))
    expect_error(ilike::load_smc_output("without", nesting_level = 1), "write_factor_output = FALSE")
    expect_error(ilike::load_kf_output("o"), "no Kalman filter output")
    expect_error(ilike::load_smc_tuning("o"), "used no esjd adaptation")
    expect_error(ilike::load_mcmc_diagnostics("o"), "holds no diagnostics")
  })
})
