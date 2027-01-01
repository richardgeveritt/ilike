# The seed of a run: the default (src/run_preparation.cpp), and R's own generator, which a run sets
# from its seed only when the model draws in R (prepare_run() in R/entry_points.R).

model_file = function(..., env = parent.frame())
{
  f = tempfile(fileext = ".ilike")
  do.call("on.exit", list(substitute(unlink(f), list(f = f)), add = TRUE), envir = env)
  writeLines(c(...), f)
  f
}

test_that("the default seed is a whole number below 2^53, another at each call", {
  seeds = vapply(1:2000, function(i) ilike:::default_seed(), numeric(1))
  expect_true(all(seeds >= 0 & seeds < 2^53 & seeds == round(seeds)))
  expect_identical(anyDuplicated(seeds), 0L)
  expect_true(all(seeds + 1 != seeds))
  # (spread over the whole range, not next to each other as the clock's are)
  expect_gt(min(diff(sort(seeds))), 1000)
  expect_lt(abs(mean(seeds)/2^53 - 0.5), 0.04)
  expect_true(rdtsc_seed() < 2^53)
})

test_that("a seed that is not one number is refused", {
  recipe = ilike::compile(system.file("extdata", "lang_ssm_one_line.ilike", package = "ilike"))
  run = function(seed) suppressMessages(as.numeric(ilike::PF(recipe, number_of_particles = 5, seed = seed)))
  for (seed in list("a", "5", NA, NA_real_, TRUE, Inf, NaN, c(1, 2), numeric(0), list(1)))
    expect_error(run(seed), "seed is one whole number.", fixed = TRUE)
  expect_identical(run(5), run(5L))
})

test_that("C++ that draws from R's generator is told from C++ that draws from ilike's", {
  draws = ilike:::cpp_draws_in_r
  yes = c("double x = R::rnorm(0.0, 1.0);", "x = R::runif (a, b);", "Rcpp::NumericVector x = Rcpp::rnorm(10, 0.0, 1.0);", "NumericVector x = rnorm(10);",
          "x = runif(n);", "arma::mat x = arma::randn(3, 3);", "arma::mat x = arma::randn<arma::mat>(3, 3);", "arma::vec x(3, arma::fill::randu);", "x.randn();",
          "double u = unif_rand();", "auto s = Rcpp::sample(5, 2);", "arma::mvnrnd(m, S)")
  no = c("double f(RandomNumberGenerator &rng) { return rnorm(rng, 0.0, 1.0); }", "double f(RandomNumberGenerator & g) { return runif(g); }",
         "ilike::rnorm(rng, 0.0, 1.0)", "// R::rnorm(0, 1)\ndouble x = 1;", "/* arma::randn(3)\n */ int k;", "x = my_rnorm(3);", "R::dnorm(x, 0, 1, true)",
         "Rcpp::rownames(x)", "double operand(double x);", "x = rexp(rng_of(k), 1.0);", "")
  # (rexp(rng_of(k)): neither a number nor a name, so left)
  for (code in yes) expect_true(draws(code), label = code)
  for (code in no) expect_false(draws(code), label = code)
})

test_that("a run leaves R's generator as it was, unless the model draws in R", {
  statements = c("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  y ~ norm(theta, 1)", "}",
                 "algorithm a {", "  move = metropolis(norm_rw(theta, 1))", "  termination = iterations(5)", "  sequence = annealing(p, [0, 1])", "}")
  plain = ilike::compile(model_file(statements))
  expect_false(plain$draws_in_r)
  state = function(run) { set.seed(3); suppressMessages(run); .Random.seed }
  before = state(NULL)
  expect_identical(state(ilike::MCMC(plain, seed = 1)), before)
  expect_identical(state(ilike::MCMC(plain)), before)
  expect_identical(state(ilike::IS(plain, number_of_importance_points = 10, seed = 1)), before)
  expect_identical(state(ilike::SMC(plain, number_of_particles = 10, seed = 1)), before)
  expect_identical(state(ilike::evaluate_log(plain, parameters = list(theta = 0), seed = 1)), before)
  # without a seed two runs differ
  runs = replicate(2, suppressMessages(as.numeric(ilike::IS(plain, number_of_importance_points = 10))))
  expect_false(runs[1] == runs[2])

  # starting values drawn in the call of MCMC follow its seed, and R's generator is put back
  first = function(before, seed)
  {
    path = tempfile("seed_"); dir.create(path); on.exit(unlink(path, recursive = TRUE))
    set.seed(before)
    suppressMessages(ilike::MCMC(plain, initial_values = list(list(theta = rnorm(1))), results_name = "o", results_path = path, seed = seed))
    expect_identical(.Random.seed, { set.seed(before); .Random.seed })
    ilike::load_mcmc_output(file.path(path, "o"))$Value
  }
  expect_identical(first(1, 4), first(2, 4))
  expect_false(identical(first(1, 4), first(1, 5)))

  # a simulator that draws from R's generator in C++: the run repeats, whatever the state before
  with_cpp = function(draw) ilike::compile(model_file("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  factor s = sbi(sl(5), simulate = cpp::sim, data = y)", "}", "cpp {",
    "Data sim(RandomNumberGenerator &rng, const Parameters &parameters) {", "  arma::colvec y(1);", paste0("  y(0) = parameters[\"theta\"][0] + ", draw, ";"), "  return Data(\"y\", y);", "}", "}"))
  value = function(recipe, before, ...) { set.seed(before); suppressMessages(as.numeric(ilike::IS(recipe, number_of_importance_points = 20, seed = 4, ...))) }
  for (draw in c("R::rnorm(0.0, 1.0)", "arma::randn()"))
  {
    recipe = with_cpp(draw)
    expect_true(recipe$draws_in_r && recipe$cpp_draws_in_r && !recipe$uses_r_functions, label = draw)
    expect_identical(value(recipe, 1), value(recipe, 2), label = draw)
    # (one importance point: nothing is shared between threads)
    one = function(parallel) suppressMessages(as.numeric(ilike::IS(recipe, number_of_importance_points = 1, seed = 4, parallel = parallel)))
    expect_warning(one(TRUE), "draws from R's random number generator", fixed = TRUE)
    expect_silent(one(FALSE))
  }
  expect_false(with_cpp("rnorm(rng, 0.0, 1.0)")$draws_in_r)
})

test_that("a model with functions in R, and one that imports it, set R's generator", {
  inner = model_file("data { y = 1 }", "model {", "  theta ~ norm(0, 1)", "  factor s = sbi(sl(5), simulate = r::seed_test_sim, data = y)", "}",
                     "r {", "seed_test_sim = function(parameters) list(y = parameters$theta + rnorm(1))", "}")
  recipe = ilike::compile(inner)
  expect_true(recipe$draws_in_r)
  expect_false(recipe$cpp_draws_in_r)
  value = function(before) { set.seed(before); suppressMessages(as.numeric(ilike::IS(recipe, number_of_importance_points = 10, seed = 4))) }
  expect_identical(value(1), value(2))
  # an imported file's functions count as the file's own
  linear = readLines(system.file("extdata", "lang_ssm_one_line.ilike", package = "ilike"))
  # (forward slashes, on Windows too: in a quoted string of the language a backslash starts an escape)
  outer = function(inside) ilike::compile(model_file(paste0("import \"", gsub("\\", "/", inside, fixed = TRUE), "\" as inner"), "data { y = [0.1, 0.4] }", "model {", "  a ~ unif(-1, 1)",
                                                     "  factor f = kf(inner)", "}", env = sys.frame(sys.nframe())))
  plain = model_file(linear)
  drawing = model_file(linear, "cpp {", "double unused_draw() { return R::rnorm(0.0, 1.0); }", "}")
  expect_false(outer(plain)$draws_in_r)
  expect_true(outer(drawing)$draws_in_r && outer(drawing)$cpp_draws_in_r)
  # (looked for in all that a recipe holds)
  expect_true(ilike:::recipe_uses_r_functions(list(a = 1, factor = list(list(model = list(cpp_draws_in_r = TRUE)))), "cpp_draws_in_r"))
  expect_false(ilike:::recipe_uses_r_functions(list(a = 1, factor = list(list(model = list(cpp_draws_in_r = FALSE)))), "cpp_draws_in_r"))
})
