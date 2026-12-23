# Converting PyMC models to the ilike language (dev/interface.md 3.4b). The
# models are built by pymc_models/models.py, which writes pymc_models/cases.json: their
# descriptions, the converted texts, and PyMC's log densities at two points.
# So the densities are checked without Python, the translation with any Python,
# and the reading of the models with a Python that has PyMC.

pymc_cases = function()
{
  skip_if_not_installed("jsonlite")
  jsonlite::fromJSON(test_path("pymc_models", "cases.json"), simplifyVector = FALSE)
}

expect_pymc_density = function(case)
{
  f = tempfile(fileext = ".ilike")
  writeLines(case$text, f)
  recipe = ilike::compile(f)
  for (point in case$points)
  {
    P = lapply(point$parameters, function(x) as.numeric(unlist(x)))
    # (the largest rounding error is that of a sum of about 30 terms of size 10 to 100)
    expect_lt(abs(ilike::evaluate_log(recipe, parameters = P) - point$log_density), 1e-9)
  }
}

skip_without_python = function(module = NULL)
{
  skip_on_cran()
  skip_on_ci()
  skip_if_not(reticulate::py_available(initialize = TRUE), "no Python")
  if (!is.null(module)) skip_if_not(reticulate::py_module_available(module), paste("no Python with", module))
}

# a Python script holding a model, converted
convert_script = function(lines, ...)
{
  f = tempfile(fileext = ".py")
  writeLines(c("import numpy as np", "import pymc as pm", lines), f)
  ilike::convert_pymc_model(f, ...)
}

test_that("converted models have PyMC's log density: a regression with groups and counts, and every distribution", {
  cases = pymc_cases()
  for (name in c("counts", "distributions")) expect_pymc_density(cases[[name]])
})

test_that("converted models have PyMC's log density: the other models", {
  skip_on_cran()
  cases = pymc_cases()
  for (name in setdiff(names(cases), c("counts", "distributions"))) expect_pymc_density(cases[[name]])
})

test_that("the stored descriptions are translated to the stored texts, with only Python's standard library", {
  cases = pymc_cases()
  skip_without_python()
  reticulate::py_run_string(paste0("
import json, sys
sys.dont_write_bytecode = True
def ilike_pymc_texts(folder, file):
    sys.path.insert(0, folder)
    from ilike_pymc import translate
    cases = json.load(open(file, encoding = 'utf-8'))
    return {k: translate(v['description'])[0] for k, v in cases.items()}
"))
  texts = reticulate::py$ilike_pymc_texts(system.file("python", package = "ilike"), normalizePath(test_path("pymc_models", "cases.json")))
  expect_identical(names(texts), names(cases))
  for (name in names(cases)) expect_identical(texts[[name]], cases[[name]]$text)
})

test_that("the models are read from PyMC as stored", {
  cases = pymc_cases()
  skip_without_python("pymc")
  models = reticulate::import_from_path("models", path = test_path("pymc_models"), convert = FALSE)
  for (name in names(cases))
  {
    text = withCallingHandlers(ilike::convert_pymc_model(models[[name]]()), warning = function(w) {
      expect_match(conditionMessage(w), "left out, since no distribution of the model reads them: spread", fixed = TRUE)
      invokeRestart("muffleWarning")
    })
    expect_match(text, "^// ilike-version: ")
    expect_identical(sub("^[^\n]*\n", "", text), cases[[name]]$text)
  }
})

test_that("a script is run and its model converted, written to a file and sampled", {
  skip_without_python("pymc")
  script = c("def data():", "    return np.array([28.0, 8, -3, 7, -1, 1, 18, 12]), np.array([15.0, 10, 16, 11, 9, 11, 10, 18])",
             "y, s = data()", "with pm.Model() as schools:", "    mu = pm.Normal('mu', 0, 5)", "    tau = pm.HalfCauchy('tau', 5)",
             "    eta = pm.Normal('eta', 0, 1, shape=8)", "    pm.Normal('y', mu + tau * eta, s, observed=y)")
  f = tempfile(fileext = ".ilike")
  text = convert_script(script, output = f)
  expect_identical(paste(readLines(f), collapse = "\n"), text)
  expect_error(convert_script(script, output = f), "exists (use overwrite = TRUE to replace it)", fixed = TRUE)
  expect_error(convert_script(c(script, "with pm.Model() as other:", "    pm.Normal('x')")), "several PyMC models (other, schools)", fixed = TRUE)
  expect_match(convert_script(c(script, "with pm.Model() as other:", "    pm.Normal('x')"), name = "other"), "x ~ norm(0, 1)", fixed = TRUE)
  expect_error(convert_script("x = 1"), "builds no PyMC model", fixed = TRUE)
  expect_error(convert_script("x = 1", name = "model"), "has no variable model", fixed = TRUE)
  # the posterior means of eight schools (mu 4.4, tau 3.6)
  old = setwd(tempdir())
  on.exit(setwd(old))
  # (one transition diverges, near tau = 0)
  suppressWarnings(ilike::MCMC(ilike::compile(f), results_name = "pymc_schools", seed = 1,
                               initial_values = list(list(mu = 0, tau = 1, eta = rep(0, 8)))))
  chain = ilike::load_mcmc_output("pymc_schools")
  chain = chain[chain$Iteration > 1000, ]
  expect_equal(mean(chain$Value[chain$ParameterName == "mu"]), 4.4, tolerance = 0.15)
  expect_equal(mean(chain$Value[chain$ParameterName == "tau"]), 3.6, tolerance = 0.15)
})

test_that("what cannot be translated is refused with a message naming the variable", {
  skip_without_python("pymc")
  refuse = function(model, message)
    expect_error(convert_script(c("with pm.Model() as model:", paste0("    ", c("y2 = np.array([1.0, 2.0])", model)))), message, fixed = TRUE)
  refuse("pm.Flat('f')", "f: an improper flat prior")
  refuse("pm.Normal('A', 0, 1, shape=(2, 2))", "A: variables with more than one dimension")
  refuse("pm.MvNormal('v', np.zeros(2), np.eye(2))", "v: the distribution MultivariateNormal cannot be translated")
  refuse("pm.Geometric('g', 0.3)", "g: a geometric distribution is translated for observed variables only")
  refuse("pm.Mixture('y', w=[0.5, 0.5], comp_dists=[pm.Normal.dist(0, 1), pm.Normal.dist(3, 1)], observed=y2)", "y: the distribution Mixture")
  refuse("pm.Censored('y', pm.Normal.dist(0, 1), lower=0, upper=None, observed=y2)", "y: the distribution Censored")
  refuse("pm.Normal('y', pm.Normal.dist(0, 1), 1, observed=y2)", "y: a random variable that is not one of the model's named variables")
  refuse("pm.CustomDist('y', pm.Normal('m'), logp=lambda v, m: -(v - m)**2, class_name='NormalRV', observed=y2)", "y: the distribution CustomDist")
  refuse("pm.Normal('y', pm.Normal('m'), 1, observed=y2, total_size=10)", "y: the distribution MinibatchRandomVariable")
  refuse(c("x = pm.Normal('x')", "pm.Potential('p', -x**2)"), "pm.Potential (p) cannot be translated yet")
  refuse("pm.Normal('c', 0, 1, shape=2, transform=pm.distributions.transforms.ordered, initval=[0, 1])", "the transform given to c (Ordered)")
  refuse("pm.Normal('y', pm.math.erf(pm.Normal('m')), 1, observed=y2)", "y: the function Erf cannot be translated")
  refuse(c("a = pm.Normal('a', shape=2)", "k = pm.Bernoulli('k', 0.5)", "pm.Normal('y', a[k], 1, observed=y2)"),
         "y: an index that depends on a random variable cannot be translated")
  expect_error(ilike::convert_pymc_model("no_such_file.py"), "model is the name of a Python script", fixed = TRUE)
  expect_error(ilike::convert_pymc_model(list()), "model is the name of a Python script", fixed = TRUE)
  expect_error(ilike::convert_pymc_model(reticulate::r_to_py(1)), "not a PyMC model", fixed = TRUE)
})
