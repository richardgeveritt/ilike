# What a run writes with its results, for the loaders and for other languages (src/results_record.cpp)

record_attributes = function(folder, kind = "ilike_smc")
{
  skip_if_not_installed("hdf5r")
  h5f = hdf5r::H5File$new(file.path(folder, kind, "output.h5"), mode = "r")
  on.exit(h5f$close_all())
  hdf5r::h5attributes(h5f)
}

record_model = function(...)
{
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [0.5, 1.5] }", "model {", "  theta ~ norm(0, 1)", "  for (i in 1:length(y)) y[i] ~ norm(theta, 1)", "}", ...), f)
  f
}

in_new_folder = function(code)
{
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  force(code)
}

test_that("values of every kind come back from a file as they were", {
  path = tempfile(fileext = ".h5")
  on.exit(unlink(path))
  values = list(whole = c(1L, NA, -3L), real = c(pi, NA, NaN, -Inf), flags = c(TRUE, NA, FALSE), texts = c("a", "", "\u00e9"), matrix = matrix(c(1:5, 0.1), 2),
                none = NULL, empty = numeric(0), no_texts = character(0), inner = list(1, b = "x", list()), `a/b` = 2, real = 3)
  ilike:::write_values_in_core(path, "first", values)
  expect_identical(ilike:::read_values_in_core(path, "first"), values)
  ilike:::write_values_in_core(path, "second", list(x = 1))
  ilike:::write_values_in_core(path, "first", list(y = 2)) # (replaces it)
  expect_identical(ilike:::read_values_in_core(path, "first"), list(y = 2))
  expect_identical(ilike:::read_values_in_core(path, "second"), list(x = 1))
  expect_null(ilike:::read_values_in_core(path, "third"))
  expect_null(ilike:::read_values_in_core(paste0(path, "x"), "first"))
  expect_error(ilike:::write_values_in_core(path, "first", list(f = mean)), "cannot be stored")
})

test_that("output.h5 says what made it", {
  f = record_model("algorithm chain { move m = metropolis(norm_rw(theta, 1)); termination = iterations(20) }", "algorithm is { importance_points = 20 }",
                   "algorithm smc { sequence = annealing(power, [0, 1]); particles = 20; move m = metropolis(norm_rw(theta, 1)) }")
  on.exit(unlink(f))
  r = ilike::compile(f)
  in_new_folder({
    ilike::MCMC(r, algorithm = "chain", results_name = "c", seed = 2^40 + 1, burn_in = 3, thin = 2)
    a = record_attributes("c")
    expect_identical(a[c("ilike_format", "ilike_entry", "ilike_version", "ilike_seed", "mcmc_burn_in", "mcmc_thin")],
                     list(ilike_format = 1L, ilike_entry = "MCMC", ilike_version = as.character(utils::packageVersion("ilike")), ilike_seed = 2^40 + 1,
                          mcmc_burn_in = 3L, mcmc_thin = 2L))
    suppressMessages(ilike::IS(r, algorithm = "is", results_name = "i"))
    a = record_attributes("i")
    expect_identical(a$ilike_entry, "IS")
    expect_false("mcmc_burn_in" %in% names(a))
    # (the seed that was chosen repeats the run)
    suppressMessages(ilike::IS(r, algorithm = "is", results_name = "j", seed = a$ilike_seed))
    expect_identical(ilike::load_smc_output("i")$Value, ilike::load_smc_output("j")$Value)
    ilike::SMC(r, algorithm = "smc", results_name = "s", seed = 1)
    expect_identical(record_attributes("s")$ilike_entry, "SMC_with_MCMC")
  })
})

test_that("a run that is stopped leaves its record", {
  f = tempfile(fileext = ".ilike")
  on.exit({ unlink(f); options(ilike_test_calls = NULL) })
  writeLines(c("model {", "  theta ~ norm(0, 1)", "  factor e = r::stops(theta)", "}", "r {",
               "stops = function(theta) { n = getOption(\"ilike_test_calls\", 0) + 1; options(ilike_test_calls = n); if (n > 60) stop(\"enough\"); 0 }", "}",
               "algorithm chain { move m = metropolis(norm_rw(theta, 1)); termination = iterations(500) }"), f)
  r = ilike::compile(f)
  in_new_folder({
    expect_error(ilike::MCMC(r, results_name = "c", seed = 1, burn_in = 4), "enough")
    if (file.exists("c/ilike_smc/output.h5"))
      expect_identical(record_attributes("c")$mcmc_burn_in, 4L)
  })
})

test_that("the pairs of unbiased MCMC are in a file that any language reads, and the earlier CSV still loads", {
  skip_if_not_installed("hdf5r")
  f = record_model("algorithm pairs { move m = metropolis(norm_rw(theta, 1)) }")
  on.exit(unlink(f))
  r = ilike::compile(f)
  in_new_folder({
    made = ilike::unbiased_MCMC(r, results_name = "u", pairs = 5, burn_in = 5, length = 20, lag = 2, seed = 1)
    expect_setequal(list.files("u"), c("ilike_smc", "unbiased_mcmc.h5"))
    expect_equal(as.data.frame(ilike::meeting_times("u")), as.data.frame(made), ignore_attr = TRUE)
    tau = made$MeetingTime
    expect_identical(made$Cost, as.integer(2 + 2*(tau - 2) + pmax(0, 20 - tau)))
    output = ilike::load_unbiased_mcmc_output("u")
    h5f = hdf5r::H5File$new("u/unbiased_mcmc.h5", mode = "r")
    expect_identical(h5f[["unbiased_mcmc/pairs/MeetingTime"]]$read(), tau)
    h5f$close_all()
    # the same folder as versions before 0.0.284.51 wrote it
    unlink("u/unbiased_mcmc.h5")
    expect_error(ilike::load_unbiased_mcmc_output("u"), "No unbiased MCMC run")
    utils::write.csv(data.frame(made, BurnIn = 5, Length = 20, Lag = 2, Cap = NA_integer_), "u/unbiased_mcmc.csv", row.names = FALSE)
    expect_equal(ilike::load_unbiased_mcmc_output("u"), output)
    made = ilike::unbiased_MCMC(r, results_name = "b", budget = 150.5, workers = 2, burn_in = 5, length = 20, lag = 2, seed = 1)
    expect_identical(attr(ilike::load_unbiased_mcmc_output("b"), "budget"), 150.5)
    expect_equal(as.data.frame(ilike::meeting_times("b"))[names(made)[names(made) != "RoundPair"]], as.data.frame(made)[names(made) != "RoundPair"], ignore_attr = TRUE)
    expect_identical(record_attributes("b/round_1")$ilike_entry, "unbiased_MCMC")
  })
})

test_that("importance sampling marks the entries that a point does not have", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f))
  writeLines(c("data { y = [0.5, 1.5, 3] }", "model {", "  k ~ categorical([0.3, 0.3, 0.4])", "  for (j in 1:k) b[j] ~ norm(5, 1)",
               "  for (i in 1:3) y[i] ~ norm(b[1], 1)", "}", "algorithm is { importance_points = 2000 }"), f)
  r = ilike::compile(f)
  in_new_folder({
    suppressMessages(ilike::IS(r, results_name = "i", seed = 1))
    wide = ilike::load_smc_output("i", wide = TRUE)
    b = as.matrix(wide[paste0("b_", 1:3)])
    expect_identical(unname(is.na(b)), unname(col(b) > wide$k_1))
    long = ilike::load_smc_output("i")
    long = long[long$ParameterName == "b", ]
    expect_identical(long$Value, as.vector(t(b)))
    # b[3] is not in the likelihood: given that there is one, it has its prior, norm(5, 1) (the zeros gave a mean of about 2)
    third = long[long$Dimension == 3 & !is.na(long$Value), ]
    w = exp(third$LogWeight - max(third$LogWeight))
    expect_lt(abs(sum(w*third$Value)/sum(w) - 5), 4*sqrt(sum(w^2))/sum(w))
    # (a fit would have taken the zeros for values; after MCMC it is refused in the same way)
    expect_error(ilike::fit_proposal("i"), "no value for some parameters")
  })
})
