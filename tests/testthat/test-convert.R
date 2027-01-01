# convert_ilike_file() (dev/ilike-language.md section 5, I3c): converted
# recipes give the same runs as the old files.

# (0.0.3.3) the old-format originals are kept in extdata/old_format for the
# converter's tests; the language files (lang_*.ilike) are in extdata
# (the runs they are compared with are those of the old format's own parser, as
# stored numbers: helper-old-format.R)

conv_ext = function(f) vapply(f, function(one) {
  old = system.file("extdata", "old_format", one, package = "ilike")
  if (nzchar(old)) old else system.file("extdata", one, package = "ilike")
}, character(1), USE.NAMES = FALSE)

conv_compile = function(files)
{
  out = file.path(tempfile("converted"), "recipe.ilike")
  dir.create(dirname(out))
  suppressWarnings(ilike::convert_ilike_file(conv_ext(files), out))
  ilike::compile(out)
}

conv_mcmc = function(recipe, name, start, ...)
{
  on.exit(unlink(name, recursive = TRUE), add = TRUE)
  ilike::MCMC(recipe, results_name = name, seed = 2, initial_values = list(start), ...)
  ilike::load_mcmc_output(name)$Value
}

test_that("converted recipes give the same MCMC runs (factor names, sweeps, weights, adaptors)", {
  skip_on_cran()
  sets = list(list(c("test_gaussian_posterior.ilike", "test_m_proposal_prior.ilike"), list(theta = 1),
                   10000, c(0.22761125374180180, 0.68729790977733862, 0.49873048548820709, 0.49873048548820709), 0.26667284042368367, 9842.200313967418),
              list(c("test_gaussian_posterior_two_params.ilike", "test_gibbs_m_proposal.ilike"), list(theta1 = 1, theta2 = 1),
                   20000, c(0.227611253741801800, 1.459686656035536823, 0.039043829452670265, 1.459686656035536823), 0.70318216030874736, 19712.981611943949),
              list(c("test_gaussian_posterior_two_params.ilike", "test_gibbs_mh_proposal_langevin.ilike"), list(theta1 = 1, theta2 = 1),
                   20000, c(0.227611253741801800, 1.459686656035536823, 0.039043829452670265, 1.459686656035536823), 1.149311222180752, 19829.415714229373),
              list(c("test_gaussian_posterior.ilike", "test_sweep_stochastic.ilike"), list(theta = 1),
                   10000, c(1.45968665603553682, 1.45968665603553682, -0.43231451917114572, 0.10953538765925297), 0.6842657760120392, 10060.576726120378),
              list(c("test_gaussian_posterior.ilike", "test_mh_proposal.ilike"), list(theta = 1),
                   10000, c(0.22761125374180180, 0.68729790977733862, 0.49873048548820709, 0.49873048548820709), 0.28511920174906236, 10027.030597604271))
  for (k in seq_along(sets))
  {
    s = sets[[k]]
    expect_stored_chain(conv_mcmc(conv_compile(s[[1]]), paste0("conv_new_", k), s[[2]]), s[[3]], s[[4]], s[[5]], s[[6]], label = paste(s[[1]], collapse = " + "))
  }
})

test_that("converted SMC, state-space and nested recipes give the same results", {
  skip_on_cran()
  on.exit(unlink(c("conv_smc", "conv_nested"), recursive = TRUE), add = TRUE)
  smc = ilike::SMC_with_MCMC(conv_compile(c("test_gaussian_posterior.ilike", "test_smc_annealing_factor.ilike")), results_name = "conv_smc",
                             number_of_particles = 200, smc_iterations_to_store = 100, seed = 1)
  expect_equal(as.numeric(smc), -1.2766366202043233, tolerance = 1e-8)
  expect_equal(as.numeric(ilike::KF(conv_compile("test_kf_linear_gaussian.ilike"))), -6.7252595994282398, tolerance = 1e-12)
  nested = ilike::IS(conv_compile("test_algorithmic_pf.ilike"), results_name = "conv_nested", number_of_importance_points = 50, seed = 1)
  expect_equal(as.numeric(nested), -6.5202646858121049, tolerance = 1e-8)
  # constants p1, p2 given by position, as in the old format
  expect_stored_chain(conv_mcmc(conv_compile(c("test_gaussian_posterior_vector.ilike", "test_imh_proposal_mvnorm_2d.ilike")), "conv_pl_new",
                                list(theta = c(1, 1)), constants = list(c(1, 1), diag(2))),
                      20000, c(0.22761125374180180, 1.68776857695501725, 0.40395976730949668, 0.81143257571086846), 0.80474680058365455, 19866.518512873212)
})

test_that("the converter writes readable files and refuses what the language cannot express", {
  out = file.path(tempfile("converted"), "recipe.ilike")
  dir.create(dirname(out))
  text = suppressMessages(ilike::convert_ilike_file(conv_ext(c("test_gaussian_posterior_two_params.ilike", "test_gibbs_m_proposal.ilike")), out))
  expect_true(any(grepl("^  move m1 = metropolis\\(norm_rw\\(theta1, 1\\), factors = \\[f1, f2\\]\\)$", text)))
  expect_true(any(grepl("^cpp \\{$", text)))
  expect_error(ilike::convert_ilike_file(conv_ext("test_gaussian_posterior.ilike"), out), "exists: use overwrite = TRUE")
  # R expressions: calls to R (or functions in an r section when the language cannot read them directly)
  text = ilike::convert_ilike_file(conv_ext("test_rforms_gaussian_posterior.ilike"), out, overwrite = TRUE)
  expect_true(any(grepl("prior f1 = density\\(log = r::dnorm\\(parameters\\$", text)))
  expect_true(any(grepl("^ilike_converted_1 = function\\(variable, parameters\\) \\{$", text)))
  expect_error(ilike::convert_ilike_file(conv_ext("lang_builtins.ilike"), out, overwrite = TRUE), "already in the ilike language")
  # an algorithm file on its own: factor numbers become names, with a warning
  warnings = character(0)
  withCallingHandlers(ilike::convert_ilike_file(conv_ext("test_gibbs_m_proposal.ilike"), out, overwrite = TRUE),
                      warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_true(length(warnings) == 2 && all(grepl("are not in these files", warnings)))
})

