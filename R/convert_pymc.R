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
#' What is translated: random variables that are numbers, vectors or matrices,
#' with the distributions Normal, LogNormal, HalfNormal, Exponential, Gamma,
#' InverseGamma, ChiSquared, Beta, Weibull, StudentT, HalfStudentT, Cauchy,
#' HalfCauchy, Laplace, Logistic, VonMises, Uniform, Flat and HalfFlat (improper: with a warning), TruncatedNormal (and
#' Truncated of a Normal), Poisson, Bernoulli, Binomial, NegativeBinomial,
#' Categorical, DiscreteUniform between known numbers and, for observed
#' variables, Geometric, and the distributions on vectors (or on each row of a matrix) MvNormal, MvStudentT, Dirichlet and
#' Multinomial; LKJCholeskyCov; arithmetic and the functions exp, log,
#' sqrt, abs, invlogit (sigmoid), log1p, expm1, sin, cos, tanh, gammaln,
#' minimum, maximum, softmax and log_softmax; comparisons and switch; indexing by numbers, slices, data and discrete
#' variables; matrix products, transposes, diagonals, sums, stack and
#' concatenate, and, in the mean and covariance of MvNormal and MvStudentT,
#' inverses and solutions of linear systems; Cholesky factors; series built by pytensor.scan;
#' pm.logp; Data, Deterministic and Potential.
#' Indices and the values of a Categorical variable, which count from 0 in PyMC,
#' count from 1 in the converted file, as do those of a DiscreteUniform (a
#' comment in the file says what to add), and an observed Geometric, which counts
#' trials in PyMC, counts the failures before the success. A Potential becomes
#' terms of a named factor (factor name += ...), with a warning: the model's
#' density is then not normalised, so an estimate of the evidence includes the
#' unknown normalising constant.
#'
#' An LKJCholeskyCov, which is the Cholesky factor of a covariance matrix in
#' PyMC, becomes two parameters, the matrix of correlations and the vector of
#' standard deviations (chol_corr and chol_stds for a variable chol): the prior
#' and the posterior are the same, in other coordinates. The distribution of
#' the standard deviations must be one of positive numbers. A switch becomes
#' ifelse(condition, a, b).
#'
#' The Cholesky factor of a matrix that depends on parameters (pt.linalg.cholesky)
#' is written as two matrices of deterministic nodes, covariance1 and factor1,
#' each element of the factor from those before it. An MvNormal given that
#' factor as chol uses the covariance matrix itself.
#'
#' A series built by pytensor.scan becomes a deterministic node that reads its own
#' earlier elements (series1, one for each state of the scan), its first values
#' included. The scan must have a known number of steps, states that are numbers
#' or vectors, and the parameters that its step reads given in non_sequences.
#'
#' A distribution cut at limits by pm.Truncated is translated if its parameters
#' and limits are known numbers: a parameter then has a flat prior between the
#' limits, with the density as a term of the model, and data have their
#' distribution, with the log of the probability between the limits taken away.
#' A StudentT, Cauchy or Laplace around 0 cut at 0 becomes a half distribution or
#' an exponential one, whatever its scale.
#'
#' Calculations on data alone are done by Python, and their results
#' are written in the data section as data1, data2 and so on. Partly missing
#' data are translated as PyMC treats them: the data y become y_observed, and
#' the missing values a parameter y_unobserved. Names that ilike
#' cannot read are changed, and listed at the top of the file. A Deterministic
#' that no distribution reads is left out, with a warning.
#'
#' Anything else stops with a message naming the variable: among others,
#' variables with more than two dimensions, Wishart, LKJCorr,
#' Censored, time series distributions, Gaussian
#' processes, CustomDist,
#' minibatches, mixtures of different distributions of vectors or with a
#' covariance matrix for each component, and transforms other than PyMC's own and
#' ordered (increasing).
#'
#' An algorithm section is added with a NUTS move on all the parameters (with
#' dual averaging of the step and a diagonal mass matrix learnt over the first 1000 iterations), unless nuts
#' cannot move them: when some are discrete,
#' or when the degrees of freedom of an MvStudentT or the parameter eta of an
#' LKJCholeskyCov are random. A comment at the
#' end of the file then says why.
#'
#' @param model The PyMC model: the name of a Python script that builds it, or the model itself, as an object of the reticulate package.
#' @param output (optional) The file to write.
#' @param overwrite (optional) If TRUE, an existing output file is replaced.
#' @param name (optional) When \code{model} is a script: the Python variable that holds the model, needed when the script builds more than one.
#' @param data_file (optional) A file to write the data to (as an RDS file), for data too large to write as text. The vectors and matrices go there, and the converted file reads them when it is run; the numbers become constants of the file.
#' @return Invisibly, the converted text.
#' @export
convert_pymc_model <- function(model, output = NULL, overwrite = FALSE, name = NULL, data_file = NULL)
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
  result = reticulate::py_to_r(converter$`_convert_for_r`(model, name, as.character(current_ilike_version()), !is.null(data_file)))
  if (nzchar(result$error))
    stop("convert_pymc_model: ", result$error)
  for (note in unlist(result$notes))
    warning("convert_pymc_model: ", note)
  if (!is.null(data_file)) # (C3580)
  {
    section = data_file_sections(lapply(result$data, function(x) if (length(dim(x)) == 2) x else as.numeric(x)), data_file, overwrite, "convert_pymc_model", converted_number)
    result$text = sub("//@data@//", paste(section, collapse = "\n"), result$text, fixed = TRUE)
  }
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
