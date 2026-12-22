# (C2070) The ensemble Kalman methods do their members' own work (drawing,
# moving, simulating the predicted measurements) in chunks of grain_size
# members, each chunk with its own random numbers, in parallel threads with
# parallel = TRUE. A parallel run gives the sequential run's numbers for the
# same seed and grain_size; with one chunk (members <= grain_size) nothing
# changes. Short runs: identity checks only.

enk_parallel_file = function(lines)
{
  f = tempfile(fileext = ".ilike")
  writeLines(lines, f)
  r = suppressMessages(compile(f))
  unlink(f)
  r
}

enk_parallel_filter = function(extra = character(0))
{
  enk_parallel_file(c(
    "data { y = [0.5, 1.0, 0.2, -0.3, 0.8, 0.1, -0.4, 0.6] }",
    "model {",
    "  x ~ norm(0, 1)",
    "  transition x = nonlinear_gaussian(function = cpp::f, covariance = cpp::q)",
    "  factor obs = nonlinear_gaussian(data = y, function = cpp::h, covariance = cpp::r)",
    "  time = ssm(i, 0, 7, t, 0, dt, 1, 1)",
    "}",
    "cpp {",
    "Parameters f(const Parameters &parameters) { arma::colvec v(1); v[0] = 0.9*std::sin(parameters[\"x\"][0]) + 0.1*parameters[\"x\"][0]; return Parameters(\"x\", v); }",
    "arma::mat q(const Parameters &parameters) { arma::mat Q(1,1); Q(0,0) = 0.5; return Q; }",
    "Data h(const Parameters &parameters) { arma::colvec v(1); v[0] = parameters[\"x\"][0]; return Data(\"y\", v); }",
    "arma::mat r(const Parameters &parameters) { arma::mat R(1,1); R(0,0) = 1.0; return R; }",
    "}",
    "algorithm enkf {",
    "  shifter = stochastic()",
    extra,
    "}"))
}

test_that("EnKF: members in chunks, in parallel, give the sequential results", {
  r = enk_parallel_filter()
  run = function(...) ilike::EnKF(r, number_of_ensemble_members = 40, seed = 1,
                                  write_to_file_at_each_iteration = FALSE, ...)
  whole = run()
  # one chunk: as before (the default grain_size is larger than 40)
  expect_identical(run(grain_size = 40), whole)
  expect_identical(run(grain_size = 40, parallel = TRUE), whole)
  # five chunks: other random numbers, the same in parallel
  chunked = run(grain_size = 8)
  expect_false(identical(chunked, whole))
  expect_true(is.finite(chunked))
  expect_identical(run(grain_size = 8, parallel = TRUE), chunked)
  # a last chunk shorter than the others
  expect_identical(run(grain_size = 7, parallel = TRUE), run(grain_size = 7))
  # with the outer parameters given
  expect_identical(ilike::EnKF(r, number_of_ensemble_members = 40, seed = 2, grain_size = 8, parallel = TRUE,
                               fixed_parameter_list = list(), write_to_file_at_each_iteration = FALSE),
                   ilike::EnKF(r, number_of_ensemble_members = 40, seed = 2, grain_size = 8,
                               write_to_file_at_each_iteration = FALSE))
})

test_that("IENKI and MFDS: members in chunks, in parallel, give the sequential results", {
  r = enk_parallel_file(c(
    "data { y = [1.0, -0.5] }",
    "model {",
    "  theta ~ mvnorm([0, 0], [[1, 0], [0, 1]])",
    "  factor obs = linear_gaussian(data = y, state = theta, matrix = [[1, 0], [0, 1]], covariance = [[1, 0], [0, 1]])",
    "}",
    "algorithm enki {",
    "  sequence = annealing(power, [0, 0.25, 0.5, 1])",
    "  shifter = stochastic()",
    "}"))
  run = function(...) ilike::IENKI(r, number_of_ensemble_members = 50, seed = 1,
                                   write_to_file_at_each_iteration = FALSE, ...)
  whole = run()
  expect_identical(run(grain_size = 50, parallel = TRUE), whole)
  chunked = run(grain_size = 8)
  expect_false(identical(chunked, whole))
  expect_identical(run(grain_size = 8, parallel = TRUE), chunked)

  m = enk_parallel_file(c(
    "data { y = [0.3, 1.4, 0.9] }",
    "model {",
    "  theta ~ lnorm(0, 1)",
    "  for (i in 1:3) y[i] ~ norm(log(theta), 1)",
    "}",
    "algorithm mfds {",
    "  iterations = 4",
    "  shifter = stochastic()",
    "}"))
  mfds = function(...)
  {
    name = basename(tempfile("mfds_parallel_"))
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    ilike::MFDS(m, results_name = name, number_of_ensemble_members = 50, seed = 1, ...)
    ilike::load_enk_output(name)
  }
  whole = mfds()
  expect_identical(mfds(grain_size = 50, parallel = TRUE)$Value, whole$Value)
  chunked = mfds(grain_size = 8)
  expect_false(identical(chunked$Value, whole$Value))
  expect_identical(mfds(grain_size = 8, parallel = TRUE)$Value, chunked$Value)
  expect_error(mfds(grain_size = 0), "grain_size must be a positive whole number")
})

test_that("enkf(...) as a likelihood: members in chunks, in parallel, give the sequential chain", {
  inner = tempfile(fileext = ".ilike")
  outer = tempfile(fileext = ".ilike")
  on.exit(unlink(c(inner, outer)), add = TRUE)
  writeLines(c(
    "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }",
    "model {",
    "  x ~ norm(0, 1)",
    "  transition x = nonlinear_gaussian(function = cpp::f, covariance = cpp::q)",
    "  factor obs = nonlinear_gaussian(data = y, function = cpp::h, covariance = cpp::r)",
    "  time = ssm(i, 0, 4, t, 0, dt, 1, 1)",
    "}",
    "cpp {",
    "Parameters f(const Parameters &parameters) { arma::colvec v(1); v[0] = parameters[\"a\"][0]*parameters[\"x\"][0]; return Parameters(\"x\", v); }",
    "arma::mat q(const Parameters &parameters) { arma::mat Q(1,1); Q(0,0) = 0.5; return Q; }",
    "Data h(const Parameters &parameters) { arma::colvec v(1); v[0] = parameters[\"x\"][0]; return Data(\"y\", v); }",
    "arma::mat r(const Parameters &parameters) { arma::mat R(1,1); R(0,0) = 1.0; return R; }",
    "}"), inner)
  chain = function(parallel)
  {
    writeLines(c(
      paste0("import \"", basename(inner), "\" as inner"),
      "data { y = [0.5, 1.0, 0.2, -0.3, 0.8] }",
      "model {",
      "  a ~ unif(0, 1)",
      paste0("  factor filt = enkf(inner, ensemble_members = 30, shifter = \"stochastic\", parallel = ", parallel, ", grain_size = 8)"),
      "}",
      "algorithm mcmc {",
      "  move m = metropolis(norm_rw(a, 0.1))",
      "  termination = iterations(100)",
      "}"), outer)
    r = suppressMessages(compile(outer))
    name = basename(tempfile("enkf_parallel_"))
    on.exit(unlink(name, recursive = TRUE), add = TRUE)
    suppressMessages(ilike::MCMC(r, results_name = name, seed = 1))
    ilike::load_mcmc_output(name)$Value
  }
  expect_identical(chain("true"), chain("false"))
})

test_that("parallel = TRUE refuses models that call R", {
  r = enk_parallel_file(c(
    "data { y = [1.0] }",
    "model {",
    "  theta ~ norm(0, 1)",
    "  factor obs = linear_gaussian(data = y, state = theta, matrix = r::one(), covariance = 1)",
    "}",
    "r {",
    "one = function() matrix(1, 1, 1)",
    "}",
    "algorithm enki { shifter = stochastic() }"))
  expect_error(ilike::IENKI(r, number_of_ensemble_members = 20, seed = 1, parallel = TRUE, grain_size = 5),
               "parallel = TRUE needs a model written in C\\+\\+")
})
