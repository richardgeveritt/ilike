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
    P = lapply(point$parameters, function(x) if (is.list(x[[1]])) do.call(rbind, lapply(x, unlist)) else as.numeric(unlist(x)))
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
  writeLines(c("import numpy as np", "import pymc as pm", "import pytensor", "import pytensor.tensor as pt", lines), f)
  ilike::convert_pymc_model(f, ...)
}

test_that("converted models have PyMC's log density: groups and counts, every distribution of one variable, matrices", {
  cases = pymc_cases()
  for (name in c("counts", "distributions", "matrices")) expect_pymc_density(cases[[name]])
})

test_that("converted models have PyMC's log density: the other models", {
  skip_on_cran()
  cases = pymc_cases()
  for (name in setdiff(names(cases), c("counts", "distributions", "matrices"))) expect_pymc_density(cases[[name]])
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
      expect_match(conditionMessage(w), if (name == "potentials") "terms added by pm.Potential (smooth, centre, square), so its density is not normalised"
                                        else if (name == "truncated") "t_above, gamma_below, between: a prior that is flat between the limits"
                                        else if (name == "log_densities") "terms added by pm.Potential (normal, checked, each, student, binomial, logit, mixed)"
                                        else if (name == "factors") "terms added by pm.Potential (volume)"
                                        else if (name == "softmaxes") "terms added by pm.Potential (log_m, logs)"
                                        else if (name == "switches") "terms added by pm.Potential (limit)"
                                        else if (name == "mixtures") "slab: a flat prior, with the mixture's density as a term of the model"
                                        else if (name == "ordered") "each, cut, own: a flat prior on the increasing vectors"
                                        else "left out, since no distribution of the model reads them: spread", fixed = TRUE)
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
  # (C3580) the data in a file of their own
  data = tempfile(fileext = ".rds"); g = tempfile(fileext = ".ilike")
  convert_script(script, output = g, data_file = data)
  expect_equal(readRDS(data)$y, c(28, 8, -3, 7, -1, 1, 18, 12))
  point = list(mu = 1, tau = 2, eta = 1:8/10)
  expect_equal(ilike::evaluate_log(ilike::compile(g), parameters = point), ilike::evaluate_log(ilike::compile(f), parameters = point), tolerance = 1e-12)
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
  expect_warning(text <- convert_script(c("with pm.Model() as model:", "    f = pm.Flat('f', shape=2)", "    s = pm.HalfFlat('s')", "    pm.Normal('y', f, s, observed=np.array([1.0, 2.0]))")),
                 "the flat prior of f, s is improper", fixed = TRUE)
  expect_match(text, "for (i in 1:2) f[i] ~ flat()\n  s ~ flat(0, Inf)\n", fixed = TRUE)
  refuse("pm.Normal('A', 0, 1, shape=(2, 2, 2))", "A: variables with more than two dimensions")
  refuse("pm.MvNormal('v', np.zeros(2), np.array([np.eye(2), 2 * np.eye(2)]))", "v: data with more than two dimensions")
  refuse("pm.LKJCorr('C', eta=2, n=3)", "C: the distribution")
  refuse("pm.Geometric('g', 0.3)", "g: a geometric distribution is translated for observed variables only")
  refuse("pm.Mixture('y', w=[0.5, 0.5], comp_dists=pm.Dirichlet.dist([[1, 2], [2, 1]]), observed=[0.5, 0.5])", "y: a mixture of distributions of vectors (Dirichlet)")
  refuse("pm.Mixture('y', w=[0.5, 0.5], comp_dists=[pm.VonMises.dist(0, 1), pm.Normal.dist(3, 1)], observed=y2)", "y: the distribution VonMises cannot be written as an expression")
  refuse("pm.Mixture('x', w=[0.5, 0.5], comp_dists=[pm.HalfNormal.dist(1), pm.Normal.dist(3, 1)])", "x: a mixture is translated for observed variables")
  refuse("pm.Mixture('y', w=[0.5, 0.5], comp_dists=[pm.LogNormal.dist(0, 1), pm.Normal.dist(0, 1)], observed=[0.0, 1.0])", "y: the data have a value of 0, at the limit")
  refuse("pm.HurdlePoisson('y', psi=0.5, mu=1, observed=[0, 1])", "y: the distribution Hurdle")
  refuse("pm.Censored('y', pm.Normal.dist(0, 1), lower=0, upper=None, observed=y2)", "y: the distribution Censored")
  refuse("pm.Normal('y', pm.Normal.dist(0, 1), 1, observed=y2)", "y: a random variable that is not one of the model's named variables")
  refuse("pm.CustomDist('y', pm.Normal('m'), logp=lambda v, m: -(v - m)**2, class_name='NormalRV', observed=y2)", "y: the distribution CustomDist")
  refuse("pm.Normal('y', pm.Normal('m'), 1, observed=y2, total_size=10)", "y: the distribution MinibatchRandomVariable")
  refuse("pm.Truncated('y', pm.StudentT.dist(nu=3, mu=pm.Normal('m')), lower=0, observed=y2)", "y: a truncated StudentT distribution is translated if its parameters and limits are known numbers")
  refuse("pm.Truncated('x', pm.Poisson.dist(3), lower=1)", "x: a truncated distribution of whole numbers is translated for observed variables only")
  refuse(c("a = pm.Normal('a')", "f = pytensor.scan(lambda last, a: a * last, outputs_info=[pt.as_tensor(1.0)], non_sequences=[a], n_steps=2)[0]",
           "g = pytensor.scan(lambda last: a * last, outputs_info=[pt.as_tensor(1.0)], n_steps=2)[0]", "pm.Normal('y', f + g, 1, observed=y2)"),
         "y: a scan with a random variable in its step (if it is the model's, give it in non_sequences)")
  refuse(c("from pytensor.scan.utils import until", "a = pm.Normal('a')", "f = pytensor.scan(lambda last, a: (a * last, until(last > 5)), outputs_info=[pt.as_tensor(1.0)], non_sequences=[a], n_steps=2)[0]",
           "pm.Normal('y', f[:2], 1, observed=y2)"), "y: a scan that stops on a condition")
  refuse(c("s = pm.HalfNormal('s', shape=2)", "pm.Normal('y', pt.linalg.inv(pt.diag(s))[0], 1, observed=y2)"), "y: a matrix inverse, or the solution")
  refuse("pm.Normal('c', 0, 1, shape=2, transform=pm.distributions.transforms.Ordered(ascending=False), initval=[1, 0])", "the transform given to c (Ordered)")
  refuse("pm.Gamma('c', 2, 1, shape=2, transform=pm.distributions.transforms.Ordered(positive=True), initval=[2, 3])", "the transform given to c (ChainedTransform)")
  refuse("pm.Normal('c', 0, 1, shape=(2, 2), transform=pm.distributions.transforms.ordered, initval=[[0, 1], [0, 1]])", "the transform given to c (Ordered)")
  refuse("pm.Normal('y', pm.math.erf(pm.Normal('m')), 1, observed=y2)", "y: the function Erf cannot be translated")
  # (in Python the index -1 is the last element)
  refuse(c("a = pm.Normal('a', shape=2)", "k = pm.Bernoulli('k', 0.5)", "pm.Normal('y', a[k - 1], 1, observed=y2)"),
         "y: an index computed from random variables is translated only if")
  refuse(c("a = pm.Normal('a', shape=3)", "k = pm.Bernoulli('k', 0.5)", "pm.Normal('y', a[k:k + 2].sum(), 1, observed=y2)"), "y: a slice")
  refuse("pm.LKJCholeskyCov('c', n=2, eta=1, sd_dist=pm.Normal.dist(1))", "c: the distribution Normal of the standard deviations of LKJCholeskyCov")
  refuse(c("L, _, _ = pm.LKJCholeskyCov('c', n=8, eta=1, sd_dist=pm.HalfNormal.dist(1))", "pm.Normal('y', pt.dot(L, pm.Normal('z', shape=8))[:2], 1, observed=y2)"),
         "y: the Cholesky factor of a covariance matrix of 8 variables is too long")
  refuse(c("s = pm.HalfNormal('s')", "t = pm.HalfNormal('t')", "S = pt.stacklists([[s, 0.1], [0.1, t]])", "pm.Normal('y', pt.linalg.cholesky(S)[1], 1, observed=y2)"),
         "y: the Cholesky factor of a matrix whose elements have no expression in common")
  refuse(c("n = pm.Poisson('n', 3)", "pm.DiscreteUniform('k', 0, n)"), "k: a discrete uniform distribution is translated only if its limits")
  expect_error(ilike::convert_pymc_model("no_such_file.py"), "model is the name of a Python script", fixed = TRUE)
  expect_error(ilike::convert_pymc_model(list()), "model is the name of a Python script", fixed = TRUE)
  expect_error(ilike::convert_pymc_model(reticulate::r_to_py(1)), "not a PyMC model", fixed = TRUE)
})

# (C3840) softmax and its log at large scores: adding a number to every score changes no probability, so the
# density and its gradient, the priors' apart, are those at moderate scores (which PyMC's density checks above)
test_that("softmax converted from PyMC does not overflow", {
  skip_on_cran()
  case = pymc_cases()$softmaxes
  f = tempfile(fileext = ".ilike")
  writeLines(case$text, f)
  recipe = ilike::compile(f)
  P = lapply(case$points[[1]]$parameters, function(x) if (is.list(x[[1]])) do.call(rbind, lapply(x, unlist)) else as.numeric(unlist(x)))
  rest = function(P) ilike::evaluate_log(recipe, parameters = P) - sum(dnorm(unlist(P), log = TRUE))
  slope = function(P, v) as.vector(ilike:::evaluate_gradient_log(recipe, P, v)) + as.vector(P[[v]])
  for (by in c(-2000, -800, -400, 400, 800, 2000))
  {
    Q = P; Q$a = P$a + by
    expect_equal(rest(Q), rest(P), tolerance = 1e-9)
    for (v in names(P)) expect_equal(slope(Q, v), slope(P, v), tolerance = 1e-8)
  }
})
