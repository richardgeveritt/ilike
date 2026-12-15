test_that("IS with likelihoods computed by KF, PF and EnKF (algorithmic_likelihood)", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally

  on.exit(for (k in c("kf","pf","enkf")) unlink(paste("algorithmic_is_", k, sep=""), recursive=TRUE), add=TRUE)

  truth = algorithmic_truth()
  # The fixtures name the inner model by a path relative to the outer file
  # (resolved relative to the working directory before).
  for (method in c("kf", "pf", "enkf"))
  {
    name = paste("algorithmic_is_", method, sep = "")
    z = ilike::IS(compile_old(algorithmic_model_file(method)), results_name = name,
                  number_of_importance_points = 1000, seed = 1)
    expect_equal(as.numeric(z), unname(truth["log_evidence"]), tolerance = 0.02)
    o = ilike::load_smc_output(name)
    w = exp(o$LogWeight - max(o$LogWeight)); w = w/sum(w)
    expect_equal(sum(w*o$Value), unname(truth["mean"]), tolerance = 0.1)
  }
})

test_that("MCMC with a likelihood computed by a PF (pseudo-marginal) targets the posterior", {
  skip_on_cran() # slow (over 3 s); runs on CI and locally

  on.exit(unlink("algorithmic_mcmc_pf", recursive=TRUE), add=TRUE)

  truth = algorithmic_truth()
  algorithm = tempfile(fileext = ".ilike")
  writeLines(c("/***m_proposal,ilike::norm_rw(a,0.5)***/", "", "/***mcmc_termination,ilike::iterations(3000)***/"), algorithm)
  ilike::MCMC(compile_old(c(algorithmic_model_file("pf"), algorithm)), results_name = "algorithmic_mcmc_pf",
              initial_values = list(list(a = 0.5)), seed = 1)
  o = ilike::load_mcmc_output("algorithmic_mcmc_pf")
  expect_equal(mean(o$Value), unname(truth["mean"]), tolerance = 0.1)
})

test_that("a missing inner model file gives a clear message", {

  model = tempfile(fileext = ".ilike")
  outer = readLines(system.file("extdata", "old_format", "test_algorithmic_kf.ilike", package = "ilike"))
  outer = sub("test_algorithmic_inner_ssm.ilike", "no_such_inner_model.ilike", outer, fixed = TRUE)
  writeLines(outer, model)
  expect_error(compile_old(model), "no_such_inner_model.ilike.*not found")
})

test_that("nested output: the particle filter's final points and weights inside IS and PMMH", {
  # The particle filter inside an algorithmic likelihood keeps its final
  # generation by default and writes it for every outer point; loaded with
  # nesting_level = 1, the inner points carry outer weight + inner weight, so
  # they are a weighted sample from p(x_T | y) (exact: the Kalman filter
  # averaged over the posterior of a).
  skip_on_cran()
  on.exit(unlink(c("nested_is", "nested_pmmh"), recursive = TRUE), add = TRUE)
  truth = algorithmic_final_state_truth()

  ilike::IS(compile_old(algorithmic_model_file("pf")), results_name = "nested_is",
            number_of_importance_points = 1000, seed = 1)
  outer = ilike::load_smc_output("nested_is")
  nested = ilike::load_smc_output("nested_is", nesting_level = 1, factor = 2)
  expect_equal(nrow(nested), 1000*500)
  # the inner weights of each outer point add up to its outer weight
  expect_equal(as.vector(tapply(exp(nested$LogWeight), nested$ExternalIndex, sum)), exp(outer$LogWeight), tolerance = 1e-8)
  expect_equal(nested_final_state_moments(nested), truth, tolerance = 0.1)

  algorithm_file = tempfile(fileext = ".ilike")
  writeLines(c("/***m_proposal,ilike::norm_rw(a,0.5)***/", "", "/***mcmc_termination,ilike::iterations(3000)***/"), algorithm_file)
  on.exit(unlink(algorithm_file), add = TRUE)
  ilike::MCMC(compile_old(c(algorithmic_model_file("pf"), algorithm_file)), results_name = "nested_pmmh",
              initial_values = list(list(a = 0.5)), seed = 1)
  chain = ilike::load_mcmc_output("nested_pmmh")
  nested = ilike::load_smc_output("nested_pmmh", as.mcmc = TRUE, nesting_level = 1, factor = 2)
  expect_equal(nrow(nested), nrow(chain)*500)
  expect_equal(nested_final_state_moments(nested), truth, tolerance = 0.15)
})

test_that("nested output: every inner generation and its ancestors when asked for", {
  # third argument of ilike::pf larger than the number of generations: all
  # are kept, with ancestor indices (what particle Gibbs with ancestor
  # sampling needs)
  skip_on_cran()
  d = tempfile(); dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  file.copy(system.file("extdata", "test_algorithmic_inner_ssm.ilike", package = "ilike"), d)
  outer_file = file.path(d, "outer.ilike")
  writeLines(sub('ilike::pf("test_algorithmic_inner_ssm.ilike",500)', 'ilike::pf("test_algorithmic_inner_ssm.ilike",50,100)',
                 readLines(system.file("extdata", "old_format", "test_algorithmic_pf.ilike", package = "ilike")), fixed = TRUE), outer_file)
  ilike::IS(compile_old(outer_file), results_name = "o", results_path = d, number_of_importance_points = 20, seed = 1)
  nested = ilike::load_smc_output(file.path(d, "o"), nesting_level = 1, factor = 2)
  expect_equal(sort(unique(nested$Target)), 1:5)
  expect_equal(nrow(nested), 5*20*50)
  for (t in 2:5)
  {
    a = nested$AncestorIndex[nested$Target == t]
    expect_true(all(a >= 1 & a <= 50))
  }
})

# (C374) a filter's factors receive all the data of the file that runs them;
# at each index only the series (a row for every index) are cut to their
# row, and other data (here a vector of two the outer model does not read)
# are passed whole. Taking row t of every variable stopped the run with an
# index out of bounds (pf, kf, enkf and ssm(…, path = x) alike).
test_that("filters on an inner model: data other than the series are passed whole", {
  dir = tempfile("series")
  dir.create(dir)
  on.exit(unlink(c(dir, "series_output"), recursive = TRUE), add = TRUE)
  file.copy(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"), file.path(dir, "inner.ilike"))
  f = file.path(dir, "outer.ilike")
  out = "series_output"
  y = "y = [0.5, 1.0, 0.2, -0.3, 0.8]"
  chain = function(data, factor, moves = "  move m = metropolis(norm_rw(a, 0.3))") {
    writeLines(c('import "inner.ilike" as inner', paste0("data { ", data, " }"), "model {", "  a ~ unif(0, 1)",
                 paste0("  factor latent = ", factor), "}", "algorithm mcmc {", moves, "  termination = iterations(200)", "}"), f)
    unlink(out, recursive = TRUE)
    ilike::MCMC(suppressMessages(compile_old(f)), results_name = out, seed = 1, initial_values = list(list(a = 0.5)))
    ilike::load_mcmc_output(out)
  }
  for (factor in c("pf(inner, particles = 5)", "kf(inner)", "enkf(inner, ensemble_members = 20, shifter = \"stochastic\")"))
    expect_identical(chain(paste0(y, "; w = [0.4, 0.1]"), factor)$Value, chain(y, factor)$Value)
  o = chain(paste0(y, "; w = 0.4"), "ssm(inner, path = x)",
            c("  move m = metropolis(norm_rw(a, 0.3))", "  move c = conditional_smc(x, particles = 5, path = backward)"))
  expect_true(all(is.finite(o$Value)))
})

# (IF2, C419) an imported file runs with its own constants: its defaults,
# overridden from the outer run by the import's name; a constant of the same
# name in the outer file does not reach it. A setting taken from the inner
# file's algorithm section (particles = n) reads the inner file's constants.
test_that("an imported file has its own constants, given from the outer run by the import's name", {
  dir = tempfile("imported")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  inner = readLines(system.file("extdata", "lang_algorithmic_inner.ilike", package = "ilike"))
  with_constant = sub("^algorithm filter \\{ particles = 500 \\}", "constants { int n = 200 }\nalgorithm filter { particles = n }", inner)
  outer = function(name, inner_lines, constants = NULL) {
    writeLines(inner_lines, file.path(dir, paste0(name, "_inner.ilike")))
    f = file.path(dir, paste0(name, ".ilike"))
    writeLines(c(paste0('import "', name, '_inner.ilike" as inner'), constants, "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }",
                 "model {", "  a ~ unif(0, 1)", "  factor filt = pf(inner)", "}"), f)
    suppressMessages(compile_old(f))
  }
  ev = function(recipe, ...) ilike::evaluate_log(recipe, parameters = list(a = 0.5), seed = 1, ...)
  fixed = ev(outer("fixed", inner))                     # particles = 500 written in the inner file
  r = outer("constant", with_constant, "constants { real n = 0.5 }")  # (the outer n does not clash)
  expect_identical(ev(r, model_parameter_list = list(inner = list(n = 500))), fixed)
  expect_false(identical(ev(r), fixed))                 # the inner default, 200 particles
  expect_identical(ev(r), ev(outer("plain", with_constant)))
  expect_error(ev(r, model_parameter_list = list(inner = list(m = 4))), "the imported file inner has no constant m \\(its constants: n\\)")
  expect_error(ev(r, model_parameter_list = list(inner = list(n = 2.5))), "The constant n of the imported file inner is declared int")
  expect_error(ev(r, model_parameter_list = list(inner = 3)), "The constants of the imported file inner are given as a list")
  no_default = outer("no_default", sub("int n = 200", "int n", with_constant))
  expect_error(ev(no_default), "The imported file inner has constants with no default that are not given: n")
  expect_identical(ev(no_default, model_parameter_list = list(inner = list(n = 500))), fixed)
})
