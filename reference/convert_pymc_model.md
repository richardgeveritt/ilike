# Convert a PyMC model to the ilike language

Translates a PyMC model into a model in the ilike language, with a data
section holding the model's data, so that it can be run by any of
ilike's algorithms. The conversion reads the model that PyMC has built,
not its Python code, so the code may use loops, functions and any Python
package. It needs a Python with PyMC installed (version 6 or later),
found by the reticulate package: set the environment variable
RETICULATE_PYTHON to choose one.

## Usage

``` r
convert_pymc_model(model, output = NULL, overwrite = FALSE, name = NULL)
```

## Arguments

- model:

  The PyMC model: the name of a Python script that builds it, or the
  model itself, as an object of the reticulate package.

- output:

  (optional) The file to write.

- overwrite:

  (optional) If TRUE, an existing output file is replaced.

- name:

  (optional) When `model` is a script: the Python variable that holds
  the model, needed when the script builds more than one.

## Value

Invisibly, the converted text.

## Details

If `model` is a file, the whole script is run. Anything else it does,
such as sampling, is done too, unless it is under
`if __name__ == "__main__":`. The model must be built outside the
script's functions.

What is translated: random variables that are numbers or vectors, with
the distributions Normal, LogNormal, HalfNormal, Exponential, Gamma,
InverseGamma, ChiSquared, Beta, Weibull, StudentT, HalfStudentT, Cauchy,
HalfCauchy, Laplace, Logistic, VonMises, Uniform, TruncatedNormal (and
Truncated of a Normal), Poisson, Bernoulli, Binomial, NegativeBinomial
and, for observed variables, Geometric; arithmetic and the functions
exp, log, sqrt, abs, invlogit (sigmoid), log1p, expm1, sin, cos, tanh,
gammaln, minimum and maximum; indexing by numbers, slices and data;
matrix products, sums, stack and concatenate; Data and Deterministic.
Indices, which count from 0 in PyMC, count from 1 in the converted file,
and an observed Geometric, which counts trials in PyMC, counts the
failures before the success. Calculations on data alone are done by
Python, and their results are written in the data section as data1,
data2 and so on. Partly missing data are translated as PyMC treats them:
the data y become y_observed, and the missing values a parameter
y_unobserved. Names that ilike cannot read are changed, and listed at
the top of the file. A Deterministic that no distribution reads is left
out, with a warning.

Anything else stops with a message naming the variable: among others,
flat priors, variables with two dimensions or more, multivariate
distributions, Categorical, mixtures, Censored, Potential, time series
distributions, Gaussian processes, CustomDist, minibatches, and
transforms other than PyMC's own.

An algorithm section is added with a NUTS move on all the parameters
(with dual averaging of the step over the first 1000 iterations), when
none of them is discrete.
