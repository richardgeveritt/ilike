# Convert a Stan program to the ilike language

Translates a Stan program into a model in the ilike language, with a
data section holding the data given, so that it can be run by any of
ilike's algorithms. What is translated: the blocks data, parameters,
transformed parameters and model (generated quantities are left out,
with a warning; a program's own functions are translated as described
below). The transformed data block is computed from the data (with
loops, if, and Stan's common functions of numbers, vectors and
matrices), and those of its variables that the model uses are written as
data. In the other blocks: declarations of int, real, vector,
row_vector, matrix, simplex, cov_matrix and corr_matrix variables,
arrays of them (`array[N] real` and the older `real y[N]`), with lower
and upper bounds; for loops; assignments (as deterministic nodes);
sampling statements, vectorised ones included (as loops over the
elements), with truncation `T[a, b]` for normal; target += with a log
density function (y ~ dist(...) written as target += dist_lpdf(y \|
...)) or an expression; arithmetic, comparisons, !, && and \|\|, and
choices a ? b : c (as ifelse), element-wise functions (exp, log, sqrt,
square, inv_logit, logit, inv, fabs, abs, log1p, expm1, lgamma, sin,
cos, tanh, fmin, fmax, pow), and matrix-vector products X \* beta whose
inner length is known from the data. Distributions: normal, std_normal,
lognormal, gamma, inv_gamma, beta, exponential, uniform, cauchy,
student_t, double_exponential, logistic, weibull, chi_square, von_mises,
poisson, poisson_log, bernoulli, bernoulli_logit, binomial,
binomial_logit, neg_binomial, neg_binomial_2, bernoulli_logit_glm,
poisson_log_glm, normal_id_glm, categorical, multinomial, dirichlet,
multi_normal, multi_student_t, wishart, inv_wishart, lkj_corr. A
constrained parameter's prior becomes the distribution on its support
(normal with bounds: tnorm; normal(0, s), cauchy(0, s) and student_t(nu,
0, s) with lower = 0: halfnorm, halfcauchy, halft), or, where ilike has
none, a flat prior between the bounds with the density as a term of the
target, which is what Stan computes; a parameter with both bounds and no
prior gets the uniform distribution, a simplex the uniform Dirichlet, an
ordered or positive_ordered vector a flat distribution over the
increasing vectors, ordered(K) (its own densities are then terms of the
target), and a correlation matrix lkj(1); any other parameter with no
prior gets a flat one, as in Stan, with a warning. Anything else (while,
other constraints) stops with a message naming the statement.

## Usage

``` r
convert_stan_model(
  model,
  data = list(),
  output = NULL,
  overwrite = FALSE,
  data_file = NULL
)
```

## Arguments

- model:

  The Stan program: a file name, or the program as a character string.

- data:

  A list with the data, named as in the data block.

- output:

  (optional) The file to write.

- overwrite:

  (optional) If TRUE, an existing output file is replaced.

- data_file:

  (optional) A file to write the data to (as an RDS file), for data too
  large to write as text. The vectors and matrices go there, and the
  converted file reads them when it is run; the numbers become constants
  of the file.

## Value

Invisibly, the converted text.

## Details

Calls of the program's own functions (its functions block) are
translated where they are used. A function that only computes a formula,
with if and local variables, is replaced by the formula, so that a
vectorised statement stays a loop. One with loops, assignments to
elements or matrices is run when converting, on the names of the
parameters, and each element of its result becomes an expression (for
results of up to 200 elements, whose sizes and loops depend on the data
only). Functions f_lpdf and f_lpmf can be used with ~ or target +=. Not
translated: functions that change the target (\_lp).

Differential equations solved by ode_rk45, ode_ckrk, ode_adams or
ode_bdf, their \_tol forms, or the older integrate_ode_rk45,
integrate_ode_adams and integrate_ode_bdf, become z \<- ode(drift =
[...](https://rdrr.io/r/base/dots.html), ...), and the tolerances given
go to the algorithm section, in solver = rk45(...), or implicit(...) for
bdf, Stan's method for stiff equations. The times must be data. One
solved in a loop, for each subject, becomes `[u[j], v[j]] <- ode(...)`
in a loop.

A product of large matrices is written as sums, with a node for each
part that is itself a sum. A term of the target written with
eigenvectors_sym() and eigenvalues_sym() of two matrices becomes y ~
matnorm(0, U, V, v) if it is that density, which is checked by running
the program at random values.

A parameter `cholesky_factor_corr[K] L` is written as its correlation
matrix, L_corr ~ lkj(eta, K) for L ~ lkj_corr_cholesky(eta), which is
the same model: initial values and results are of L_corr. L, and
cholesky_decompose(S), are deterministic nodes where the program reads
their elements.

A variable of the transformed parameters or model block that is assigned
in parts (`s[1] = a;` and a loop from 2), or changed after it is
assigned, becomes one deterministic node, with ifelse for its parts; a
series may be defined from its own earlier elements. One used within a
pass of a loop is written into the statements that read it, and one that
depends on the data only is computed. A variable that is read before it
is changed again is refused, as a node has one value. Data of three
dimensions, `x[a, b, c]`, become one matrix, the matrices `x[1, , ]`,
`x[2, , ]`, ... one below the other. if statements choose between terms
of the target.

The ilike model has normalised densities, so its evidence is that of the
model, unless it has flat priors, which are improper; Stan's target
drops constants, which does not change the posterior. An algorithm
section is added with a NUTS move on all the parameters (with dual
averaging of the step and a diagonal mass matrix learnt over the first
1000 iterations), when they can all be moved by it.
