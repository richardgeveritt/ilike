# Converting PyMC models to the ilike language (dev/interface.md 3.4b). The
# conversion itself is in Python (inst/python/ilike_pymc), since reading a PyMC
# model needs Python anyway and a Python package can then use the same code;
# this is its R interface.

#' Convert a PyMC model to the ilike language
#'
#' Translates a PyMC model into a model in the ilike language, with a data
#' section holding the model's data, so that it can be run by any of ilike's
#' algorithms. The conversion reads the model that PyMC has built, not its
#' Python code, so the code may use loops, functions and any Python package.
#' It needs a Python with PyMC installed (version 6 or later), found by the
#' reticulate package: set the environment variable RETICULATE_PYTHON to
#' choose one.
#'
#' If \code{model} is a file, the whole script is run. Anything else it does,
#' such as sampling, is done too, unless it is under
#' \code{if __name__ == "__main__":}. The model must be built outside the
#' script's functions.
#'
#' What is translated: random variables that are numbers or vectors, with the
#' distributions Normal, LogNormal, HalfNormal, Exponential, Gamma,
#' InverseGamma, ChiSquared, Beta, Weibull, StudentT, HalfStudentT, Cauchy,
#' HalfCauchy, Laplace, Logistic, VonMises, Uniform, TruncatedNormal (and
#' Truncated of a Normal), Poisson, Bernoulli, Binomial, NegativeBinomial and,
#' for observed variables, Geometric; arithmetic and the functions exp, log,
#' sqrt, abs, invlogit (sigmoid), log1p, expm1, sin, cos, tanh, gammaln,
#' minimum and maximum; indexing by numbers, slices and data; matrix products,
#' sums, stack and concatenate; Data and Deterministic. Indices, which count
#' from 0 in PyMC, count from 1 in the converted file, and an observed
#' Geometric, which counts trials in PyMC, counts the failures before the
#' success. Calculations on data alone are done by Python, and their results
#' are written in the data section as data1, data2 and so on. Partly missing
#' data are translated as PyMC treats them: the data y become y_observed, and
#' the missing values a parameter y_unobserved. Names that ilike
#' cannot read are changed, and listed at the top of the file. A Deterministic
#' that no distribution reads is left out, with a warning.
#'
#' Anything else stops with a message naming the variable: among others, flat
#' priors, variables with two dimensions or more, multivariate distributions,
#' Categorical, mixtures, Censored, Potential, time series distributions,
#' Gaussian processes, CustomDist, minibatches, and transforms other than
#' PyMC's own.
#'
#' An algorithm section is added with a NUTS move on all the parameters (with
#' dual averaging of the step over the first 1000 iterations), when none of
#' them is discrete.
#'
#' @param model The PyMC model: the name of a Python script that builds it, or the model itself, as an object of the reticulate package.
#' @param output (optional) The file to write.
#' @param overwrite (optional) If TRUE, an existing output file is replaced.
#' @param name (optional) When \code{model} is a script: the Python variable that holds the model, needed when the script builds more than one.
#' @return Invisibly, the converted text.
#' @export
convert_pymc_model <- function(model, output = NULL, overwrite = FALSE, name = NULL)
{
  script = is.character(model)
  if (script && ((length(model) != 1) || !file.exists(model)))
    stop("convert_pymc_model: model is the name of a Python script, or a PyMC model held by reticulate.")
  if (!script && !inherits(model, "python.builtin.object"))
    stop("convert_pymc_model: model is the name of a Python script, or a PyMC model held by reticulate.")
  if (!is.null(output) && file.exists(output) && !overwrite)
    stop("convert_pymc_model: ", output, " exists (use overwrite = TRUE to replace it).")
  if (!reticulate::py_module_available("pymc"))
    stop("convert_pymc_model: the Python used by reticulate has no PyMC. Install it there (for example with ",
         "reticulate::py_install(\"pymc\")), or set the environment variable RETICULATE_PYTHON to a Python that has it, ",
         "before Python starts.")
  converter = pymc_converter()
  if (script) model = normalizePath(model)
  result = reticulate::py_to_r(converter$`_convert_for_r`(model, name, as.character(current_ilike_version())))
  if (nzchar(result$error))
    stop("convert_pymc_model: ", result$error)
  for (note in unlist(result$notes))
    warning("convert_pymc_model: ", note)
  if (!is.null(output))
  {
    connection = file(output, "wb")
    on.exit(close(connection))
    writeLines(enc2utf8(result$text), connection, useBytes = TRUE)
  }
  invisible(result$text)
}

# the Python code, as a module whose results stay Python objects
pymc_converter <- function()
  reticulate::import_from_path("ilike_pymc", path = system.file("python", package = "ilike", mustWork = TRUE), convert = FALSE)
