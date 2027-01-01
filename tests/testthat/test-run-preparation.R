# The recipe of a compiled file made ready for a run (prepare_recipe(); src/run_preparation.cpp):
# the section chosen, the constants, those of imported files, and what comes back to R. Few
# compilations: one model with constants of every type, and an imported file.

prepared = function(...) ilike:::prepare_recipe(...)

test_that("the section, the constants and their types", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("constants {", "  int n = 3", "  real s = 1", "  vector v = [1, 2]", "  matrix M", "  string w = \"a\"", "  logical b = true", "}",
               "data { y = 1 }", "model {", "  theta ~ exp(1)", "  factor f = density(log = cpp::ll)", "}",
               "algorithm one {", "  move = metropolis(norm_rw(theta, s))", "  termination = iterations(5)", "  chains = 2", "}",
               "algorithm two { likelihood = [f] }", "algorithm three { transform = auto }",
               "cpp {", "double ll(const Parameters &parameters, const Data &data) { return -parameters[\"s\"][0] * parameters[\"theta\"][0]; }", "}"), f)
  r = ilike::compile(f)
  p = prepared(r, "one", list(M = diag(2), s = 2))
  expect_identical(names(p), c("recipe", "constants", "settings"))
  expect_identical(p$settings, list(chains = 2))
  expect_identical(p$constants$M, diag(2))
  expect_identical(c(p$constants$s, p$constants$n), c(2, 3))
  expect_null(p$recipe$algorithms)
  expect_null(p$recipe$source)
  expect_identical(p$recipe$order_of_mcmc, r$algorithms$one$order_of_mcmc)
  expect_identical(p$recipe$ilike_section_methods, "mcmc_termination")
  # what does not change is the same object, functions included
  expect_identical(p$recipe$factor, r$factor)
  # the value that the C++ reads is the run's
  value = function(...) ilike::evaluate_log(r, algorithm = "one", parameters = list(theta = 1), index = matrix(2), ...)
  expect_equal(value(constants = list(M = diag(2), s = 2)), -2)
  expect_equal(value(constants = list(M = diag(2))), -1)

  expect_error(prepared(r, NULL, list()), "The recipe has several algorithms (one, two, three): choose one with algorithm = \"...\".", fixed = TRUE)
  expect_error(prepared(r, "four", list()), "The recipe has no algorithm called four (algorithms: one, two, three).", fixed = TRUE)
  expect_error(prepared(r, "two", list()), "is for EnKF and IENKI", fixed = TRUE)
  expect_error(prepared(r, "three", list()), "transform = ... in an algorithm section is for IENKI", fixed = TRUE)
  expect_identical(prepared(r, "three", list(), transform_allowed = TRUE)$settings, list())
  expect_error(prepared(r, "one", list(1, 2)), "are given by name", fixed = TRUE)
  expect_warning(prepared(r, "one", list(zzz = 1, s = 2)), "constants: zzz is not used: not declared", fixed = TRUE)

  # each type: a value of a wrong kind, as it is named in the message
  wrong = function(...) conditionMessage(tryCatch(suppressWarnings(prepared(r, "one", list(...))), error = function(e) e))
  long = as.numeric(1:3000)
  for (case in list(list(list(n = 2.5), "The constant n is declared int, but its value is 2.5."), list(list(n = NA_real_), "but its value is NA."), list(list(n = NA_integer_), "but its value is NA."),
                    list(list(n = NaN), "but its value is NaN."), list(list(s = c(1, 2)), "is declared real, but its value is 2 numbers."),
                    list(list(s = "a"), "its value is a string."), list(list(s = TRUE), "its value is logical."), list(list(s = sum), "its value is function."),
                    list(list(v = diag(2)), "is declared vector, but its value is a 2 x 2 matrix."), list(list(M = array(1, c(1, 2, 2))), "is declared matrix, but its value is a 1 x 2 x 2 matrix."),
                    list(list(w = 100000), "is declared string, but its value is 1e+05."), list(list(b = 0.1 + 0.2), "its value is 0.3."), list(list(b = 123456), "its value is 123456."),
                    list(list(s = long), "its value is 3000 numbers."), list(list(s = list(1)), "its value is list.")))
    expect_match(do.call(wrong, case[[1]]), case[[2]], fixed = TRUE)
  # long values are given back as they are, not copied
  expect_identical(prepared(r, "one", list(v = long))$constants$v, long)
  e = tryCatch(prepared(r, "four", list()), error = function(e) e)
  expect_identical(class(e), c("simpleError", "error", "condition"))
  expect_null(conditionCall(e))
})

test_that("a constant fixed when compiling: the model is compiled again, here and in an imported file", {
  inner = system.file("extdata", "lang_ssm_one_line.ilike", package = "ilike")
  f = tempfile(fileext = ".ilike"); g = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, g)), add = TRUE)
  writeLines(c("constants { int n = 2 }", "data { y = [0.4, 0.1, 0.3] }", "model {", "  theta ~ norm(0, 1)", "  for (i in 1:n) y[i] ~ norm(theta, 1)", "}"), f)
  r = ilike::compile(f)
  if (!is.null(r$compiled_constants$n))
  {
    expect_silent(prepared(r, NULL, list(n = 2)))
    expect_message(p <- prepared(r, NULL, list(n = 3)), "Compiling the model again with n = 3", fixed = TRUE)
    expect_equal(p$constants$n, 3)
    r$source = NULL
    expect_error(prepared(r, NULL, list(n = 3)), "The constant n was fixed when the recipe was compiled", fixed = TRUE)
  }
  writeLines(c("constants { real a = 0.5\n real q }", "data { vector y }", "model {", "  x ~ norm(0, 1)", "  transition x = linear_gaussian(matrix = cpp::A, covariance = cpp::Q)",
               "  factor obs = linear_gaussian(y, x, 1, 1)", "  time = ssm(i, 0, 1, t, 0, dt, 1, 1)", "}",
               "cpp { arma::mat A(const Parameters &parameters) { arma::mat m(1, 1); m(0, 0) = parameters[\"a\"][0]; return m; }",
               "arma::mat Q(const Parameters &parameters) { arma::mat m(1, 1); m(0, 0) = parameters[\"q\"][0]; return m; } }"), g)
  # (forward slashes, on Windows too: in a quoted string of the language a backslash starts an escape)
  writeLines(c(paste0("import \"", gsub("\\", "/", g, fixed = TRUE), "\" as inner"), "data { y = [0.1, 0.4] }", "model {", "  b ~ norm(0, 1)", "  factor f = kf(inner)", "}"), f)
  r = ilike::compile(f)
  expect_error(prepared(r, NULL, list()), "The imported file inner has constants with no default that are not given: q. Give them from the run as constants = list(inner = list(q = ...)).", fixed = TRUE)
  expect_error(prepared(r, NULL, list(inner = 3)), "The constants of the imported file inner are given as a list", fixed = TRUE)
  expect_error(prepared(r, NULL, list(inner = list(zzz = 3))), "the imported file inner has no constant zzz (its constants: a, q).", fixed = TRUE)
  expect_error(prepared(r, NULL, list(inner = list(q = "a"))), "The constant q of the imported file inner is declared real, but its value is a string.", fixed = TRUE)
  value = function(a) ilike::evaluate_log(r, parameters = list(b = 0), constants = list(inner = list(q = 1, a = a)), index = matrix(2))
  # y1 and y2 are Gaussian, with x2 = a x1 + noise: exactly
  exact = function(a) { V = matrix(c(1, a, a, a^2 + 1), 2) + diag(2); y = c(0.1, 0.4); -log(2*pi) - 0.5*log(det(V)) - 0.5*sum(y*solve(V, y)) }
  expect_equal(value(0.5), exact(0.5), tolerance = 1e-10)
  expect_equal(value(-0.8), exact(-0.8), tolerance = 1e-10)
})

test_that("options: given in the call, by the section, or by default; and refused where they are wrong", {
  f = tempfile(fileext = ".ilike")
  path = tempfile("runs_")
  dir.create(path)
  on.exit(unlink(c(f, path), recursive = TRUE), add = TRUE)
  writeLines(c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 1)", "}",
               "algorithm a {", "  move = metropolis(norm_rw(theta, 1))", "  termination = iterations(12)", "  chains = 2", "  thin = 3", "  importance_points = 20", "}"), f)
  r = ilike::compile(f)
  stored = function(...)
  {
    unlink(file.path(path, "o"), recursive = TRUE)
    ilike::MCMC(r, results_name = "o", results_path = path, seed = 1, ...)
    o = ilike::load_mcmc_output(file.path(path, "o"))
    c(length(unique(o$Chain)), max(o$Iteration))
  }
  expect_identical(as.numeric(stored()), c(2, 4))
  expect_identical(as.numeric(stored(thin = 2)), c(2, 6))
  # nothing given for an option asks for its default, not the section's
  expect_identical(as.numeric(stored(thin = NULL, number_of_chains = NULL)), c(1, 12))
  expect_identical(ilike::IS(r, seed = 1, grain_size = Inf), ilike::IS(r, seed = 1, grain_size = 1e6))

  expect_error(ilike::MCMC(r, grain_size = "a"), "MCMC: grain_size is one number.", fixed = TRUE)
  expect_error(ilike::MCMC(r, grain_size = -1), "MCMC: grain_size is a number, 0 or more.", fixed = TRUE)
  expect_error(ilike::MCMC(r, parallel = NA), "MCMC: parallel is TRUE or FALSE.", fixed = TRUE)
  expect_error(ilike::evaluate_log(r, parameters = list(theta = 0), index = "a"), "evaluate_log: index holds the numbers of factors", fixed = TRUE)
  writeLines(sub("  importance_points = 20", "", readLines(f)), f)
  expect_error(ilike::IS(f), "IS: number_of_importance_points is needed: give it in the call, or importance_points = ... in the algorithm section.", fixed = TRUE)

  # a folder that exists is not touched, and one with nothing in it does not stay
  expect_error(ilike::MCMC(r, results_name = "o", results_path = path), "already exists - cannot overwrite", fixed = TRUE)
  expect_true(length(list.files(file.path(path, "o"))) > 0)
  expect_error(ilike::MCMC(r, results_name = "p", results_path = path, thin = 0), "thin must be a positive whole number", fixed = TRUE)
  expect_false(dir.exists(file.path(path, "p")))
  expect_error(ilike::MCMC(r, results_name = "p", results_path = file.path(path, "none")), "does not exist.", fixed = TRUE)
  expect_error(ilike::MCMC(r, results_name = file.path(path, "p")), "results_name is the name of a folder made in results_path, not a path", fixed = TRUE)
})

test_that("SMC() finds the sampler that runs a section, and the samplers check their options", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("constants { vector w = [0, 0.4, 1] }", "data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 1)", "}",
               "algorithm moves {", "  move = metropolis(norm_rw(theta, 1))", "  sequence = annealing(p, w)", "  particles = 30", "}",
               "algorithm kernel {", "  kernel = norm_rw(theta, 1)", "  sequence = annealing(p, [0, 1])", "  particles = 30", "}",
               "algorithm back {", "  kernel = norm_rw(theta, 1)", "  weighting = backward", "  sequence = annealing(p, [0, 1])", "  particles = 30", "}",
               "algorithm tree {", "  move = metropolis(norm_rw(theta, 1))", "  tree = node(theta)", "  sequence = annealing(p, [0, 1])", "  particles = 30", "}"), f)
  r = ilike::compile(f)
  found = function(...) ilike:::from_core(ilike:::smc_weighting_in_core(r, ...))
  expect_identical(c(found("moves", NULL), found("kernel", NULL), found("back", NULL), found("tree", NULL)), c("invariant", "marginal", "backward", "invariant"))
  expect_identical(found("kernel", "backward"), "backward")
  expect_error(found("tree", "marginal"), "SMC: with tree = ..., the weighting is each node's: node(..., weighting = marginal, kernel = k)", fixed = TRUE)
  expect_error(found("moves", "other"), "SMC: weighting is \"invariant\", \"backward\" or \"marginal\".", fixed = TRUE)
  quiet = function(...) suppressMessages(ilike::SMC(r, seed = 1, ...))
  expect_identical(quiet(algorithm = "moves"), suppressMessages(ilike::SMC_with_MCMC(r, algorithm = "moves", seed = 1)))
  expect_identical(quiet(algorithm = "back"), suppressMessages(ilike::SMC_marginal(r, algorithm = "back", seed = 1)))
  # the sequence's values from a constant, and from one given for the run
  steps = function(...) attr(quiet(algorithm = "moves", record_schedule = TRUE, ...), "schedule")
  expect_equal(steps(), c(0, 0.4, 1))
  expect_equal(steps(constants = list(w = c(0, 1))), c(0, 1))
  # steps kept in memory: none is refused (it ended R), and any large number is all of them
  expect_error(quiet(algorithm = "moves", smc_iterations_to_store = 0), "smc_iterations_to_store is at least 1.", fixed = TRUE)
  expect_identical(quiet(algorithm = "moves", smc_iterations_to_store = Inf), quiet(algorithm = "moves"))
  expect_error(ilike::SMC(r, algorithm = "moves", number_of_particles = "a"), "SMC_with_MCMC: number_of_particles is one number.", fixed = TRUE)
})
