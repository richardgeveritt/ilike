---
name: ilike
description: Write, check and run statistical models and inference algorithms with the ilike R package (Bayesian computation with intractable likelihoods). Use when the user wants to write or fix a .ilike file, run MCMC, SMC, importance sampling, particle filters, ensemble Kalman methods, ABC or synthetic likelihood with ilike, or load ilike output.
---

# Writing ilike models

ilike is an R package. A model, its data and the settings of the inference
algorithms are written in a `.ilike` file, in the **ilike language**, and the
file is compiled with `ilike::compile()`. The language is specific to ilike:
it looks a little like Stan or BUGS but is neither, so never guess its syntax.
Take it from the documentation and the example files below, and check every
file you write by compiling it.

## Documentation

- The language, models and distributions, with the syntax and an example of
  every algorithm, move and setting, in one file (read this before writing a file): https://richardgeveritt.github.io/ilike_documentation/llms-core.txt
- The whole book (also every argument and default, what is refused, tutorials,
  writing C++ functions, output): https://richardgeveritt.github.io/ilike_documentation/llms-full.txt
- Index with links to each chapter: https://richardgeveritt.github.io/ilike_documentation/llms.txt
- The R functions (arguments of `MCMC`, `SMC_with_MCMC`, `load_mcmc_output`, …):
  `?ilike::MCMC` in R, or https://richardgeveritt.github.io/ilike/llms.txt
- Example files that compile with the installed version of ilike:
  `Rscript -e 'cat(system.file("extdata", package = "ilike"))'` gives their
  folder; the files named `lang_*.ilike` are the clearest. Start from the
  example closest to the user's model.

If the documentation and an example disagree, the installed package is right:
compile and see.

## Workflow

1. Read `llms-core.txt` (or the chapter you need) and find the closest example.
2. Write the file. Keep the model and the algorithm in one file unless the
   user already has them apart.
3. Check it: `Rscript <this skill's folder>/scripts/check_ilike.R model.ilike`.
   This compiles the file and prints either `OK` or the error, with file, line
   and column. Fix and repeat until it prints `OK`. Compiling takes a few
   seconds the first time.
4. The arguments of built-in functions (moves, proposals, …) are checked only
   when an algorithm starts, so also run it briefly: give the number of
   iterations or particles as a constant (`constants { int n_iter = 10000 }`,
   `termination = iterations(n_iter)`) and run with a small value, e.g.
   `MCMC("model.ilike", constants = list(n_iter = 100), results_path = tempdir(), results_name = "check", seed = 1)`.
   For a real run, use `number_of_chains = 4, check_chains = TRUE`: it warns when the chains disagree (R-hat above 1.05).
   `write_model("model.ilike", format = "markdown")` writes the model as
   equations without compiling it (state-space models, simulators and
   integrated variables too): use it to check that the file says what
   the user meant, and to show them the model. What it cannot write exactly
   it lists under "Not described".
   `write_algorithm(MCMC("model.ilike", number_of_chains = 4), format = "markdown")`
   writes the algorithm that this call would run (settings, defaults used,
   each move's proposal and acceptance probability, adaptation) without
   running it: use it to check that a sampler is set up as the user meant.
   It takes calls to `MCMC()`, `SMC()`, `IS()`, `PF()`,
   `KF()`, `EnKF()`, `IENKI()`, `MFDS()`, `maximise()` and `unbiased_MCMC()`.
5. Only then hand the file to the user, with the R code that runs it and loads
   the output (`load_mcmc_output()`, `load_smc_output()`). For IS and SMC,
   check `load_smc_output()`'s column `ParetoK` (the Pareto k-hat of each
   target's weights): above 0.7 the weights are unreliable even when `ISESS`
   looks fine. `resampling = khat(0.7)` resamples when it gets too high;
   `target = khat(0.5)` chooses steps by the k-hat of each step's weights
   (it sees only the tail: with a bounded likelihood `cess(…)` is safer, or
   `all_of(khat(0.5), cess(0.9))`, a step both accept; `all_of` also
   combines resampling rules, resampling when any asks).
   `smoothing = pareto` (a section setting for IS, SMC and particle filters,
   or `is(…, smoothing = pareto)` inside a model; off by default) Pareto
   smooths the weights: lower variance, but a biased evidence, so not for
   pseudo-marginal MCMC or SMC². `pareto(when = resampling)` or
   `pareto(when = not_resampling)` smooths only at the steps that resample,
   or only at those that do not; `pareto(use = adaptation)` smooths only
   the weights the moves' adaptation, or adaptive IS's proposal fits, read (the
   estimates stay exact); it rarely helps. `pareto(above = 0.5)` smooths only the
   generations whose raw k-hat is at least 0.5. With `adapt = amis` it smooths the combined weights of all the runs. Not with `is(…, by = element)`. In SMC with MCMC moves each row is a particle (its
   move's final state) with its `LogWeight`, and a target's weights sum to 1;
   with `waste_free_chains` every state of a chain is a particle.

A user who prefers not to write R code can run the file in an app in their
browser: `ilike::ilike_app("model.ilike")` edits, checks and runs it (MCMC,
SMC, IS, the filters, IENKI, Laplace, INLA and maximise) and plots the results, and has a
chat assistant of its own. Its Results tab keeps the results in a folder for the
`load_` functions, or downloads them as CSV or `.rds` files. The output of `KF()` is loaded by `load_kf_output()`.

## Rules that are easy to get wrong

- Sections: `constants { }`, `data { }`, `parameters { }` (optional), `model { }`,
  `cpp { }` / `r { }` / `py { }` / `jl { }`, and `algorithm <name> { }`. No
  header line; an optional `// ilike-version: a.b.c.d` comment names the
  package version the file was written for.
- Every name a statement reads must be a parameter with a distribution, data, a constant or a node. There
  are no built-in constants: write `constants { pi = 3.141592653589793 }`. `compile()` gives a message
  for a name it cannot find ("xx is not defined in the file"): treat it as an error in the file.
- A range goes up: `for (i in 3:1)` is empty (a message says so), unlike R. Give every element of a
  vector a distribution: one that is left out is 0 in draws from the prior and has a flat prior in moves.
- With `data = cpp::f`, name each variable that `f` returns in the data section, with its type (`real y`,
  `vector y`, ...); otherwise its statement would be a prior, and the run stops.
- `prior p = density(simulate = ...)` alone is enough only for importance sampling from the prior and for
  filters: give `log = ...` too for MCMC, SMC with moves, or another proposal (they stop without it).
- A path held by `ssm`, `pf` or `forward`, or drawn by `conditional_smc`, `sample_path`, `ffbs`, `pimh` or
  `averaged`: every measurement of the path belongs in the state-space model. These moves are refused when
  another factor (`d ~ norm(x[3], 1)`, or a function or simulator that reads x) reads the path as well.
- Loop a likelihood over its data's size, `for (i in 1:length(y)) y[i] ~ …`, not over a number or a
  constant: that size is read at run time (needed by `tune_rate(score = "log")` and continuing a run
  with new data); a loop that reads a parameter by its index (`theta[i]`) keeps the size fixed, and so
  does a loop to a number that reads the data to their end (other data must then have the same size).
- New observations after an SMC over the data (`sequence = data(fraction, …, order = given)`):
  `continue_SMC("old_results", data = list(y = new_rows), recipe, results_name = "new")` continues
  from the stored final generation (returns log p(new | old); `attr(, "log_evidence")` the total);
  exact factors, prequential scoring rules (their old terms are kept) and SMC^2 filters (`pf`, `kf`,
  `enkf`, `forward` taken in by the data sequence: each row one more observation, `last_index`
  raised for you; no `order = given` needed; not `path = x`; an HMM written as statements only
  with loops to `length(y)`); sbi factors (sl, scoring rules, ABC kernels): with `store_output = TRUE`
  their final simulations are put back exactly; with FALSE (default) the continuation restarts from the
  previous point of the sequence and draws new simulations (exchange weights, some ESS lost, a warning;
  with a filter in the sequence it starts where the run ended: only for estimates outside the sequence), so use TRUE in a run you will continue (FALSE: smaller files);
  the continuation's own run keeps its simulations by default (`continue_SMC(..., store_output = TRUE)`);
  a kernel score or mmd needs `bandwidth = ...`. wasserstein_abc, mmd_abc, `integrate u with is(...)` and
  `normaliser = sav(...)` outside the sequence continue by the exchange restart (warning); debias refused. `ssm(..., last_index = length(y) - 1, ...)` reads
  the number of times from the data at run time.
- A model that exists in Stan, PyMC or BUGS/JAGS/NIMBLE: convert it with `convert_stan_model()`,
  `convert_pymc_model()` (a script or a model; needs a Python with PyMC) or `convert_bugs_model()`
  rather than by hand; they stop, naming what they cannot translate. `data_file = "x.rds"` writes large data beside the file.
- Data from a file: one function gives all of them, `data = r::read_all()` with `read_all = function() readRDS("x.rds")` (a named
  list) in the `r` section, and the names declared in the data section (`matrix X`, `vector y`).
- Distributions are named as in R without the `d`/`r` prefix and use R's
  parameterisation: `norm(mean, sd)` takes a **standard deviation** (not a
  precision as in BUGS), `gamma(shape, rate)`, `mvnorm(mean, covariance)`.
- An improper flat prior is `mu ~ flat()` or, with a limit, `s ~ flat(0, Inf)`. It cannot be drawn from: give MCMC
  `initial_values`, and IS or SMC a proposal (`fit_proposal(..., prior_weight = 0)`); the evidence then means nothing on its own.
- A vector in increasing order (mixture means, so that labels cannot swap) is `mu ~ ordered(norm(0, 5), 3)`: 3 sorted draws,
  written for the whole vector with its length (`lang_ordered_mixture.ilike`). `ordered(3)` is the flat, improper version.
- A choice inside a model statement is `ifelse(condition, a, b)`, e.g. `ifelse(t >= k, late, early)`; only the value
  chosen is computed (`lang_change_point.ilike`). `> >= < <= == != && || !` are allowed only in that condition; elsewhere use `step(x)`
  (1 if x >= 0) and `equals(a, b)`. There are no `if` statements.
- Over an index: `sum(k in 1:n, x[k])`, `max(k in 1:n, x[k])`, `min(k in 1:n, x[k])`, with `k` a new name and a range known
  from the data. `max(a, b)` and `min(a, b)` take two numbers; `max(x)` of a whole vector is refused. All have gradients.
- Name what many observations share as a node (`g <- X %*% w`, then `g[i]`; `theta[j] <- sum(...)`, then `theta[group[i]]`):
  nodes with sums or matrix products read in a loop are computed once in an evaluation. Written inside each observation, they are computed again for each.
- A node may read its own earlier elements: `for (t in 1:T) s[t] <- ifelse(t == 1, s1, sqrt(a + b * y[t - 1]^2 + c * s[t - 1]^2))`
  (GARCH, moving averages). The first element must not read an earlier one, hence the `ifelse`.
- An ordinary differential equation: `[u, v] <- ode(drift = [(a - b * v) * u, (-c + d * u) * v], initial = [u0, v0],
  times = ts, initial_time = 0, time = t)`, outside loops (`<-`, not `~`). Inside `drift`, `u` and `v` are the state now and `t` the time
  (name it only if read); elsewhere `u[n]` is the solution at `ts[n]`. Or one name, `z <- ode(...)`: `z[k]` inside, `z[n, k]` elsewhere.
  `times` is data, increasing. Exact gradients, so use `nuts`, with initial values near plausible ones. In the algorithm section,
  `solver = rk45(tolerance = 1e-6, max_steps = 100000)` (default), `rk4(steps = 10)`, or, only for a stiff equation, `implicit(tolerance = 1e-6)` (`lang_ode.ilike`).
  For subjects j: `for (j in 1:J) [u[j], v[j]] <- ode(drift = [...], initial = [...], times = ts[j, ])` (or common `ts`), read as
  `u[j, n]` (`lang_ode_subjects.ilike`). If the rates jump at a known time, include it in `times`. A state with noise is `~ sde(...)`, for a filter.
- A matrix whose rows and columns are both correlated (multi-output Gaussian processes) is `Y ~ matnorm(M, U, V, v)`: U the covariance of the
  rows, V of the columns, v optional noise. Much faster than `mvnorm` on the stacked vector.
- A discrete parameter (its prior is `bern`, `binom`, `categorical`, `pois`, `geom`, `negbinom` or `multinom`) is moved by `gibbs(z)` or
  `gibbs(n, values = [...])`, `metropolis(flip(z[j]))` on elements that are 0 or 1, `metropolis(grid_rw(n, [...]))`, `locally_balanced`,
  `gibbs_with_gradients`, `discrete_langevin`, or a proposal of your own. Random walks and gradient-based moves (`norm_rw`, `langevin`,
  `hmc`, `nuts`, ...) on it are refused when the file is compiled.
- Indices start at 1, as in R. Vectors are `[1, 2, 3]`, matrices are written
  row by row: `[[1, 0.5], [0.5, 2]]`. Names may not contain `.`.
- Functions in other languages need their prefix: `cpp::f`, `r::f`, `py::f`,
  `jl::f`. In C++ code, the density functions of ilike (`dnorm`, …) return the
  **log** density, and a log likelihood has the signature
  `double f(const Parameters &parameters, const Data &data)`.
- In C++ there are draws `r…(rng, …)` and LOG densities `d…(x, …)`, with R's names and
  arguments, for norm, tnorm, lnorm, exp, gamma (rate), pois, unif, beta, bern, binom,
  nbinom, geom, t (`df` or `df, location, scale`), cauchy, chisq, invgamma, weibull,
  laplace, logis, halfnorm, halfcauchy, halft, vonmises, dis (categories from 0),
  multinom, dirichlet, mvnorm, mvt, wishart, invwishart, matnorm and lkj; example
  `lang_cpp_distributions.ilike`. For others use Boost's with `rng`. Never draw with
  R's or Rcpp's generators. Stop with `ilike::stop("…")`, print with
  `ilike::message("…")`, and return the `weights` of moves as `arma::colvec`, not
  Rcpp's `stop`, `Rcout` and `NumericVector`, which work only in R.
- In C++, a copy of a `Parameters` (`Parameters q = parameters;`, `merge`, `duplicate`)
  shares its matrices with the original: writing `q["x"](0) = …` changes the caller's
  parameters even through `const Parameters &`, silently corrupting a run. Take
  `parameters.deep_copy()` before changing values.
- C++ has no `Inf`: in a `cpp { }` section write `arma::datum::inf`, so a
  log density of zero (outside the support) is `return -arma::datum::inf;`.
  `Inf` is right only outside C++ (model statements, settings); example
  `lang_cpp_prior.ilike`. A target of NaN there (a prior of -Inf plus a
  likelihood that is NaN) counts as zero density, with a warning from IS and
  SMC that is expected in that case.
  Ensemble Kalman methods (EnKF, IENKI, MFDS, `enkf`) instead stop with an
  error if a member's predicted measurement is NaN: keep the measurement
  function defined where the prior has mass (e.g. `transform = auto`).
- EnKF, IENKI and `enkf` use only the factors they can predict measurements
  from: `linear_gaussian(...)`, `nonlinear_gaussian(...)` or a simulator in
  `sbi(...)`, and refuse a model with any other (`likelihood = [f]` leaves one out on
  purpose). For them write `y ~ norm(theta, 1)` as
  `factor f = linear_gaussian(y, theta, 1, 1)` (data, state, matrix, covariance).
  `KF` and `kf` take `linear_gaussian` only. Neither takes a `NaN` observation.
- `hmc` and `nuts` are not for a factor estimated by simulation, even one that gives a gradient (a
  generator in `sbi(...)`), and `bps`, `zig_zag` and `boomerang` are not exact with one: use `langevin` or `barker`.
  (`integrate i with is(..., as = P)` is not such a factor: its points are the variable `P`, so all of these moves suit it.)
- `weighting = marginal` needs a `kernel` that moves every variable at once
  (`mvnorm_rw([a, b], ...)`).
- `weighting = backward` with a random walk needs a posterior that is not zero at the edge of
  a parameter's range (not `s ~ gamma(2, 2)`): use `marginal`, or moves with `transform = auto`.
- A move that steps a whole probability vector (`p ~ dirichlet(...)`) needs `transform = auto`, and its covariance
  then has one row fewer than p has elements: `metropolis(mvnorm_rw(p, 0.5*diag(2)), transform = auto)` for three.
- In SMC use `smc_adapt = ...` on the moves: `adapt = ...` is refused there (it is for `MCMC()`). `MCMC()` ignores
  `smc_adapt` with a message: use `adapt = scaled_am()` or another `adapt` there.
- `categorical(p)` and `multinom(n, p)` divide `p` by its sum, and `grid(values, log_weights)` its weights.
- `x ~ grid(values, log_weights)` works in any model (its arguments read no parameter). Move it with
  `gibbs(x)`, `gibbs(x[j])` or (a single number) `metropolis(grid_rw(x, values))`, never a random walk; the same for a block declared
  with `x[i] in {0, 1}` (`gibbs(x[i], values = [0, 1])`).
- Keep `refresh` above 0 in `bps` and `boomerang`.
- Settings are expressions known before the run: no arithmetic on parameters
  outside model statements.
- Values the user should be able to change (proposal scales, numbers of
  iterations, prior parameters) go in `constants { }` and are given with
  `constants = list(...)` when running.
  C++ functions read them as `parameters["name"]` (a proposal also as
  `proposal_parameters["name"]`), and data may be one: `data { y = observed }`.
  In a file imported by another, a constant with the name of a variable of the
  importing model takes that variable's value.
- `MFDS` is not a default: do not choose it unless the model is one of these. On its own it is good only for models close to
  linear over the whole prior, with normal noise and a normal prior; elsewhere it can settle far too wide, with no sign of it.
  - A hierarchical model with Gaussian data in groups, a mean that is expensive to evaluate, up to about 4 parameters a group
    and one mode in each: `MFDS`, with moves for the hyperparameters only in its section (example
    `lang_mfds_hierarchical.ilike`); write it centred, `theta[k] ~ norm(mu, tau)`. When the mean is cheap, use `nuts`.
  - `correct = TRUE` weights its draws to the exact posterior (also of ABC with `gaussian_abc`), and warns when they are poor.
- ABC with few simulations and few parameters: rounds of `IS()`, the first from the prior, then each with
  `proposal = fit_proposal("<the last round's results>")` (4 or 5 rounds), looking at the effective sample size; or ABC-SMC.
- An approximate or earlier run (`MFDS`, `IENKI`, `MCMC`, `Laplace`) becomes an importance
  proposal with `q = fit_proposal(fit)`, then `IS(file, proposal = q, seed = <another>)` or
  `SMC_with_MCMC(file, proposal = q)`; keep its `prior_weight` above 0 unless the prior is improper.
- Choosing an algorithm (the book's chapter "Choosing an algorithm" says why):
  few smooth parameters: `metropolis(mvnorm_rw(theta, S), adapt = scaled_am())`;
  (on `hmc`, `nuts` and `hug`, `am()` learns the covariance only and keeps the step given, with a warning: use
  `scaled_am()` or `dual_averaging` to adapt the step)
  many, with gradients (generated from model statements): `nuts([a, b], step = 0.1,
  adapt = dual_averaging(until = iterations(1000), mass = diagonal))`, or MALA with
  `adapt = precondition(…)` (`lang_nuts.ilike`); hierarchical: write it non-centred
  or integrate the lower level out (independent random effects with a continuous distribution: `integrate u with is(points = 64,
  by = element, random_numbers = rqmc)`, quasi-random points, far less variable; `lang_random_effects_rqmc.ilike`), or give `nuts`/`hmc`/`langevin` `metric = hierarchical(upper = [v],
  lower = [x], features = [1, v])` with `adapt = score_fit()` (langevin: Riemannian MALA, or SGLD under unadjusted);
  a limit that depends on another parameter is written in the prior (`b ~ unif(0, 1 - a)`), and `nuts([a, b], ...)` keeps inside it
  (`transform = auto`, its default; limits that are data too; `lang_moving_limits.ilike`);
  `nuts` also moves a Dirichlet vector, or a matrix with Dirichlet rows (`q[k, ] ~ dirichlet(a)`, the length of `a` known when compiling), on
  an unconstrained scale; another way for a probability vector with gradients: `theta[k] ~ gamma(alpha[k], 1)`, `p = theta / sum(theta)`, and
  `langevin(theta, 1, s, metric = expanded_mean)` (SGRLD under unadjusted with subsample); several modes or the evidence: `SMC()`
  (`weighting = invariant`: MCMC moves, as `SMC_with_MCMC`; `weighting = backward` with `kernel = langevin(…)` or a random walk:
  Del Moral–Doucet–Jasra weights, unbiased for any kernel with a density (priors with bounded support and likelihoods that are zero in places included, at the cost of extra draws in those runs), and MH moves beside the kernel rejuvenate
  after resampling, and `twisting = controlled(iterations = 3)` with a fixed schedule is controlled SMC (`lang_smc_controlled.ilike`);
  the same `weighting`, `kernel` and `twisting` go in `integrate u with smc(…)`;
  `weighting = marginal`, as `SMC_marginal`;
  `lang_smc_backward.ilike`), e.g. `SMC_with_MCMC` with
  `sequence = annealing(power, [0, 1])`, `target = cess(0.9)`, `smc_adapt = gaussian(2.38)`
  (`power` is the name of the sequence's own variable: any name that is not a variable of the model, such as
  `annealing(beta, [0, 1])`. A section with no `sequence`, and `repeat(T)`, call it `power` automatically: with a model
  parameter called `power`, write `sequence = annealing(beta, [0, 1])` or `repeat(T, variable = beta)`)
  (from one likelihood to another, e.g. correcting an `enkf` likelihood to a `pf` one: `annealing(power, [0, …, 1],
  factors = [f], from = [e])`, the `from` factors raised to 1 - power)
  (or, for a spiked likelihood where annealing fails, nested sampling: `sequence = nested_sampling(l)`,
  `target = cess(0.37)`, `termination = remaining(1e-4)`, random-walk moves; `nested_sampling_weights()` gives
  the weighted posterior sample, `lang_nested_sampling.ilike`; `estimator = path` picks path sampling, the
  same names as IENKI's; for an unbiased evidence with an adaptive target and tuned moves, `rounds = 3` in the
  section: round 1 as written, then fixed schedules of 2× and 4× its steps placed by its ESS losses, each
  round's moves tuned on the previous round's particles; value = last round's, attributes `rounds`, `schedules`,
  `log_evidence_adaptive`; `round_growth` sets the 2×; one annealing/parameter sequence only, no `adapt = …`,
  esjd/score_fit tuning, waste-free, subspaces or transformations (`lang_smc_rounds.ilike`); a hierarchical model by divide-and-conquer SMC: `tree = node(mu0, nodes(mu))` in the
  `smc` section, every element of every variable in exactly one node, each node annealing its own terms in
  with the moves on its subtree's variables, run by `SMC()` with `weighting = invariant`; a node's settings
  `prior = norm(0, 10)` (numbers; not at the root), `proposal = norm(sum(j in 1:4, mu[j]) / 4, 0.5)` (may read
  the children's variables), `moves = [m1]`, `particles = n`, `schedule = [0, …, 1]`, `mixture = k` (the merge weighs k·N tuples at the schedule's first point after 0 and keeps N), `weighting = backward |
  marginal` with `kernel = k` (`move k = metropolis_hastings(langevin(mu0, 1, 0.3))`, on the node's subtree only;
  a section-level weighting or kernel is refused with a tree), and `node g = nodes(…)`
  used by name; `tree = automatic` builds the tree from the model statements (top-level parameters at the root,
  a subtree per group) and `dc_tree(recipe, algorithm)` shows a section's tree without running it; `parallel = TRUE`
  runs sibling nodes at the same time (same results); `integrate u with smc(…, tree = node(nodes(u)))` (or
  `tree = automatic`) makes the tree the unbiased estimate of p(y | θ) for pseudo-marginal MCMC on θ
  (`lang_dc_pmmh.ilike`; move a positive θ with `transform = auto`); the result's
  attribute `nodes` has each node's log evidence, `lang_dc_smc.ilike`);
  parameters of a state-space model: PMMH, `pf(inner, correlated = crank_nicolson(sd = 0.2))`
  (`lang_algorithmic_pf.ilike`) or `pf(inner, particles = 32, random_numbers = rqmc)` (sequential quasi-Monte Carlo:
  unbiased, far less variable; bootstrap filter with built-in Gaussian draws only; `lang_algorithmic_pf_rqmc.ilike`),
  size an estimated factor (pf particles, enkf members, sl simulations) with `estimate_variability(recipe,
  parameters = list(…))` at a point near the posterior mean: multiply the size by its `scale` (aims at a relative
  variance of the estimate of 1.5, or with `criterion = "log_sd"` at an sd of the log estimate of 1.2; heed its
  heavy-tail warning), states by `KF` (linear-Gaussian) or `PF`; a state taking the values 1..K (a hidden
  Markov model): `x ~ categorical(p0)`, `transition x = categorical(matrix = P)` (row i: the next value's distribution
  from i, rows summing to 1; numbers, an expression of the parameters or `cpp::P`), and `factor lik = forward(inner)`,
  the exact likelihood by the forward algorithm (O(T K^2); `lang_finite_state.ilike`); its gradient in θ is exact (Fisher's identity) when every term has one: P as
  numbers/an expression, measurements as templates with `gradient = autodiff`, state read by `int(value_of(parameters["x"][0]))`;
  also: a state of several variables (one `transition v = categorical(matrix = …)` each; joint values, `path = [x, v]`),
  `predictions_per_update`/`bridges` (steps between observations), SMC² (`sequence = data(…)`), and on statements
  measurements reading `x[t - 1]`, several variables (`integrate [x, v] with forward`, `ffbs([x, v])`) and rows `x[t, d]`;
  on statements, steps between observations are steps of x with measurements at some only, `for (j in 1:M) y[j] ~ …(x[tau[j]])`
  (tau data given as values, or `x[2 * j]`; times known when compiling), which may also read `x[tau[j] - 1]`;
  in inner files a measurement reading the previous state is `factor obs = density(log = cpp::f, …, previous = [x])`,
  its functions reading `parameters["previous_x"]` (no term at the first time: give the first observation its own factor),
  exact with `predictions_per_update`/`bridges` for one or several variables; a transition written as
  `density(simulate = …, log = cpp::g, gradient = autodiff, second_gradient = autodiff)` (g a template) gives exact Hessians too
  (plain `autodiff` uses forward mode below 10 elements and forward-over-reverse from 10, for factors and transitions;
  `autodiff(forward)`/`autodiff(reverse)` force one);
  exact Hessians on both routes (statements: through the vectors' elements);
  its maximum likelihood estimate: `move a = lbfgs(θ, factors = [lik])` run with `maximise()`, with its exact Hessian
  (standard errors) when measurements have `second_gradient = autodiff` and P is numbers/an expression/a template;
  exact paths of such a state: `forward(inner, path = x)` with `move s = sample_path(x)` (θ moves on the summed-out
  likelihood, `lang_finite_state_paths.ilike`), or `ssm(inner, path = x)` with `move f = ffbs(x)` (an exact Gibbs
  draw of the whole path; prefer it to `conditional_smc` for a finite state);
  or with no inner file, as statements `x[1] ~ categorical(p0)`, `for (t in 2:T) x[t] ~ categorical(P[x[t - 1], ])`,
  `y[t] ~ …(x[t])` and `integrate x with forward` (K from p0, known when compiling; P data or a node written by rows, `P[k, ] <- …`; exact gradients;
  `lang_finite_state_statements.ilike`),
  or `ffbs(x)` on the same statements without `integrate`;
  independent discrete variables (a mixture's allocations): one statement `for (i in 1:n) z[i] ~ categorical(q)` and
  `integrate z with enumeration` (q a Dirichlet vector, data, or written out, `[theta, 1 - theta]`) sum each z[i] out exactly (gradients too; `sample_path(z)` draws them;
  `forward_backward()` gives p(z_i = k | y); `lang_mixture_enumeration.ilike`);
  `forward_backward(recipe, parameters = list(…))` gives the exact filtering/smoothing probabilities (T x K), the
  Viterbi path and the log-likelihood (`pairwise = TRUE` for p(x_t, x_{t+1} | y)); `forward_backward(recipe,
  results_directory = …, burn_in = …)` averages the smoothing over an MCMC run's points (no drawn paths needed);
  with Gaussian measurements (or other data through a latent Gaussian observation: in the inner file
  `factor obs = linear_gaussian(data = w, state = x, …)` with w not data and `z ~ pois(exp(w))`, then
  `enkf(inner, ensemble_members, shifter = stochastic, latent_draws = 100, sweeps = 5)`, the draws quasi-random by default,
  `correlated = crank_nicolson(sd = 0.1)` available; enkf only), faster
  (latent paths from it: `enkf(…, path = x [, lag = L])` with `move m = sample_path(x)`, the ensemble Kalman smoother,
  x given an initial value with one row per time; from R `EnKF(…, smoother = TRUE)`, attribute `smoothed`)
  but approximate: ensemble MCMC, `enkf(inner, ensemble_members = 20, shifter = "stochastic",
  estimator = "unbiased_gaussian", correlated = crank_nicolson(sd = 0.2))` (`lang_algorithmic_enkf.ilike`;
  unbiased_gaussian needs more members than the measurement's size plus 3; with the default estimator,
  a measurement covariance written as numbers or an expression, not `cpp::f`, lets MCMC stop the filter
  early for proposals it will reject; `random_numbers = rqmc` makes the estimate less variable for the same
  members, best with a power of 2 members, all draws built-in Gaussians, not with `correlated` or
  unbiased_gaussian, `lang_algorithmic_enkf_rqmc.ilike`); a better filter:
  `transition_proposal = density(…)` and the auxiliary particle filter's `lookahead = predictive_mean()` (Gaussian transitions) or `lookahead = cpp::f`
  (log of an approximation to p(y_{t+1} | x_t), a measurement's arguments, given the *next* time's data;
  unbiased for any f; not with `correlated`, SMC² or particle Gibbs; `lang_ssm_apf.ilike`); much better still, for
  Gaussian transitions and a `norm`/`mvnorm` state prior: `twisting = controlled(iterations = 3)` (controlled SMC) or
  `twisting = iapf(k = 3, tau = 0.5)` (iterated APF), pilot runs fitting a log-quadratic policy, the last run's
  estimate returned (still unbiased; no transition_proposal or lookahead with it; `lang_ssm_csmc.ilike`); in PMMH
  (`pf(inner)`), `controlled(…, warm_start = "fixed")` fits once at the first value and keeps the policy (exact, cheap;
  "previous" refits from the last policy: not exact); the bootstrap filter is often as good unless it needs many particles;
  a state of d variables needs at least d(d+1)/2 + d + 1 particles for the fit (fewer: untwisted, with a warning), or
  `controlled(…, diagonal = true)` with 2d + 1 (approximate, much cheaper in high dimension);
  a state following an SDE: `x ~ sde(drift = [f1, f2], diffusion = Sigma)` beside `x ~ norm(…)`, the drift as expressions of
  `x[1]`, `x[2]` (or `[u, v] ~ sde(…)` with `u`, `v`), or in two parts, `linear = A, nonlinear = [g1, g2]`: prefer these
  (`lang_ssm_sde_drift.ilike`). `nonlinear = cpp::gamma` also works (`arma::colvec f(const arma::colvec &x, const Parameters&)`;
  `flow`, `inverse_flow` add `double h`); the step h = time_step/predictions_per_update; in the algorithm section
  `scheme = lie_trotter()` (default), `strang()` (more accurate; with a cpp nonlinear part it needs `flow`, `inverse_flow` and
  `log_jacobian`), `linear_noise()` (good for small noise and long steps; needs expressions) or `euler_maruyama()`; for a stiff drift, `lie_trotter(stiff = true)`
  or `linear_noise(stiff = true)`, or its fast linear part in `linear`; `bridges = B` there
  makes each of B steps per observation interval a filter generation (measurements only at observation times), so
  `twisting = controlled(…)` fits a policy at every step (no lookahead with bridges; `lang_ssm_sde.ilike`); exact
  observations: `[y, u] ~ sde(…)` with y a data name (u latent; no prior on y, no measurement factor; `y ~ sde(…)` observes
  all; with `twisting = controlled(…)` (one latent variable), not with lookahead; `lang_ssm_sde_exact.ilike`); `strang()` with
  exact observations needs a nonlinear part acting on each variable separately: expressions `nonlinear = [g_y, g_u]`, the rest in
  `linear`, or `flow = [cpp::f_y, cpp::f_u]`, `inverse_flow = […]`, `log_jacobian = […]` one per variable in the state's order (twisting with strang works, the
  policy in w = flow^{-1}(x'); `lang_ssm_sde_fhn.ilike`, FitzHugh–Nagumo); with bridges and noise on the latent
  variable only, the first pilot run (psi = 1) can collapse: `controlled(…, start = "coarse")` fits the first policy on
  points from the filter without bridges (needs bridges; particle filters only); a simulator:
  ABC-SMC, `sequence = parameter(epsilon, [Inf, e])` (`lang_abc_smc.ilike`); Ising/Potts:
  `exchange(…)`; discrete: `gibbs(…)`; many observations: SGLD with control variates
  (`lang_sgld.ilike`; with momentum: `unadjusted(adaptive_langevin(…, subsample = m))`, which learns the friction, or
  `unadjusted(sghmc(…, friction = C, noise = B))`, SGHMC, with `noise = estimate` to estimate B from half-minibatches;
  minibatches and zeroth-order gradients also work on a transformed scale, `unadjusted(langevin(s, 1, h, subsample = m),
  transform = [log(s)])`, with the built-in transforms, and in SMC sections with annealing, with
  `adapt = control_variate(…)` too); exact, for very many observations and few parameters:
  `bps(theta, subsample = 1, bound = user(cpp::f), adapt = control_variate(centre = start))` with a bound that
  holds for every observation (`lang_pdmp_subsample.ilike`); latent Gaussian field: `integrate x with laplace()` and `INLA`.
  ilike has no parallel tempering.
- Several importance proposals (multiple importance sampling): `proposal = mixture([norm(theta, -4, 1),
  norm(theta, 4, 1)])` or `mixture(k in 1:K, mvnorm(theta, centres[k, ], S))` (K known when compiling),
  with `weights`, `allocation = systematic` (default; or `stratified`, `residual`, `multinomial`),
  `heuristic = balance` (default, the deterministic-mixture weight; or `power(2)`, `maximum`, `none`) and
  `label = name` (default `component`, a variable written with the points; not a model variable's name), and
  `groups = P` or `[g1, …]` (partial balance heuristic: each point weighted over its own group, cost/P; each
  group must cover the target; more variance). All-Gaussian components are evaluated together (fast); for a
  grid of centres pass a matrix constant at compile time (`lang_mis_grid.ilike`).
  Components are built-in proposals of the same variables. `IS()` then returns attributes `components`
  and `relative_variance`; `IS("file.ilike", proposal = "mixture(…)")` replaces the section's proposal
  (files only, not a compiled recipe); `SMC_with_MCMC()` likewise draws its first generation from it, and
  `sequence = annealing(…)` then starts the path at the mixture (balance heuristic only; result attribute
  `components`). Naming the label (`label = component`) with annealing instead anneals each particle from
  its own component, the label fixed (Medina-Aguayo and Everitt's balance-heuristic SMC; any heuristic;
  gradient-based moves allowed, as on the path from the mixture; `move g = gibbs(component, values = [1, …, J])`
  moves the label); `resampling = ess(0)` with a fixed schedule is its AIS version, e.g. on an adaptive run's
  schedule: `SMC_with_MCMC(…, record_schedule = TRUE)` gives attribute `schedule`, then `annealing(power, betas)`
  with `betas` in `constants` (`lang_mis.ilike`).
  Population Monte Carlo: `SMC_marginal()` with `kernel = norm_rw(…)` and `sequence = repeat(T)` (T generations
  at the target, deterministic-mixture weights; returns the average of the generations' estimates, attribute
  `iterations`; a `proposal = …` is allowed for the first generation). Adaptive IS: `IS()` with `iterations = T`
  and `adapt = means` (APIS: a Gaussian mixture's means move; average of the runs; attribute `component_means`)
  or `adapt = amis` (a fitted Gaussian each run, all points reweighted; consistent; attribute `weighted_sample`);
  proposals Gaussian of one variable or a balance mixture of them. LAIS: MCMC chains' states as centres,
  `mixture_centres(load_mcmc_output(dir), "theta", burn_in, thin)`, given to `compile(…, constants =
  list(centres = …, K = …))` for `mixture(k in 1:K, mvnorm(theta, centres[k, ], S))` (`lang_mis_grid.ilike`).
- The variance of an evidence estimate from one run: `IS()`, `SMC_with_MCMC()` and `PF()` return the
  attribute `relative_variance` (var(Zhat)/Z^2, Lee and Whiteley) and `distinct_ancestors`. It needs
  `resampling_scheme = multinomial` in the algorithm section (a filter's: the inner file's); with the
  default, stratified, it is `NA` (other schemes make it far too small). `resampling = ess(p)` is fine
  (attribute `variance_note` says it is outside the paper's theory). `distinct_ancestors = 1` means it is
  uninformative (exactly 1): use more particles. Compare results with `as.numeric()`.
- Delayed acceptance: `surrogate s = …` in the model section (anything a `factor` could be: `cpp::f`,
  `pf(inner, particles = 50)`, `kf(approx)`, `sbi(…)`) is a cheap approximation that is NOT part of the
  target; `move m = metropolis(q, screen = [s])` (also `metropolis_hastings`, `independent_mh`, `exchange`) accepts
  first on prior × s, and only then evaluates the move's own factors, correcting for s. Exact posterior
  whatever s is. Never list a surrogate in `factors = […]`. `screen = [[s1], [s2]]` gives several stages;
  `screen_prior = false` keeps the priors out of the first. In `exchange` the auxiliary simulation runs only
  for proposals that pass the screens. `gradient = [theta, s]` (with `screen`) takes a gradient proposal's
  drift from those factors (list the priors; s needs `density(log = cpp::f, gradient = cpp::g)`).
  `MCMC()` and `SMC_with_MCMC()` (surrogates are never weighted; `surrogate s = … for lik` anneals s with
  lik, otherwise it is not annealed; not IS or other SMC), not with
  unadjusted moves or element loops in the same algorithm; `load_mcmc_diagnostics()` gives
  `stages_passed` (`lang_delayed_acceptance.ilike`).
  A cheap simulation continued: `factor lik = sbi(…, seeds = first)` gives lik the random numbers of the
  surrogate `first` (both ABC sbi factors, same number of points); the full simulator must draw the cheap
  part with the same calls, in the same order, then continue.
  Delayed-acceptance ABC-SMC: in SMC_with_MCMC, `smc_adapt = [gaussian(2.38), pass(eps1, A)]` on the
  screened move chooses the screen's ABC tolerance eps1 before each step so that A particles pass stage 1
  (eps1 is the surrogate's tolerance_variable; its tolerance is a placeholder). `target = unique(U)` keeps U distinct particles
  at each resampling; `initial_points = A` (expensive models only) starts SMC from A points copied N/A times.
  Multifidelity ABC: `factor mf = multifidelity(low = sbi(…), high = sbi(…), continuation = [eta1, eta2])`
  runs the expensive sbi only with probability eta; unbiased; signed when eta1 < 1 (IS gives a Sign column).
  `surrogate s = fitted(lik, variables = [theta])`: a quadratic refit from the population (SMC) or along the
  chain (MCMC; only during burn_in if set). `refresh` redraws a screen's surrogates at the current point each
  iteration; in MCMC() it is ON by default for estimated surrogates (an estimate that can be 0 otherwise biases
  the chain); do not set refresh = false with an ABC/sbi surrogate. Off by default in SMC (not needed).
- Unbiased MCMC (pairs of coupled chains with a lag, unbiased estimates whatever the start): an
  algorithm section with `estimator = unbiased(burn_in = k, length = l, lag = L)` and `pairs = n`
  (optional `cap = T` stops pairs not met by T; the estimate is then refused unless
  `capped = "truncate"`, which is biased and warns; or `workers = W, budget = B` instead of pairs:
  each worker runs pairs until its cost reaches B, and unbiased_estimate averages per worker,
  which is unbiased; never pool the kept pairs yourself),
  and NO `termination`, run with `unbiased_MCMC()` (`MCMC()` refuses it). Moves: `metropolis`,
  `metropolis_hastings`, `independent_mh`, `nuts`, `exchange`, `gibbs` (not `averaged`: refused), moves on elements
  (`for (j in 1:n) move …`, coupled element by element: maximally by default, or `coupling = common` /
  `maximal_then_common` on the move, e.g. `gibbs(theta[j], coupling = maximal_then_common)`; `gibbs(beta)` on a whole
  vector with a normal conditional couples automatically; Dirichlet and normal-inverse-gamma blocks are refused;
  `coupling = reflection(accept = maximal)` (or `maximal(accept = maximal)`) also couples the accept decisions (modest
  gain; Metropolis rule only); `bps`/`boomerang` with `refresh > 0` couple at refreshments (give `time` a few times 1/refresh); zig_zag and
  local_bps are refused), `conditional_smc(x, …)` (coupled conditional
  particle filters, with any resampling scheme; `lang_unbiased_smoothing.ilike`; also on a model variable
  with bridges, on pf(…, path = x)'s kept run and on integrate u with smc(…, keep = true)'s), `conditional_is(u, points = N)`
  and sweeps of them, with `coupling = reflection |
  maximal | maximal(eta = e) | common` (default automatic: reflection for norm_rw/mvnorm_rw/langevin,
  maximal for other proposals with a density, one draw for independent proposals). For a norm_rw/mvnorm_rw
  on a target much longer in some directions than others in many dimensions, try `coupling = gcrefl` (or
  `gcrn`; `gcrefl(switch = d)`: coupled along the gradient until within d proposal standard deviations,
  then reflection-maximal; needs the target's gradient; in few dimensions reflection is better). `hop` couples
  maximally by default; use `coupling = gcrn` for it in many dimensions (gcrefl refused); also with metric = hessian
  and on padded vectors. pcn, pcn_mala and the
  gibbs blocks (normal, Dirichlet, normal-inverse-gamma) are coupled too. `metropolis_hastings(hmc(…))`
  and `nuts` couple by common random numbers, which never meet alone: add a small-step random walk
  (`weights = [0.9, 0.1]` or a sweep). `hmc(…, sampling = multinomial)` (a point of the trajectory
  chosen by its density, always accepted) couples its choice maximally and is far less sensitive to
  the integration time; prefer it unless the integration time is very short. `coupling = w2` on that move
  couples the point by optimal transport (Xu et al.'s W2) instead; it can help on targets that are not
  log-concave. `pimh(x)` (a new run of the factor pf(inner, …, path = x) accepted by the ratio of
  estimates, then x drawn from it; x read by no other factor) couples so the chains meet; with
  `unbiased_MCMC(…, write_factor_output = TRUE)`, `unbiased_estimate(folder, "x", t, rao_blackwell = TRUE)`
  averages each state's whole run (far smaller standard error) (`lang_unbiased_pimh.ilike`).
  Estimated likelihoods (pf(inner), integrate … with is, sbi) work:
  both chains' estimates get the same random numbers (`lang_unbiased_pseudo_marginal.ilike`). Refused: adapting,
  unadjusted moves, gibbs with free labels, locally_balanced, elements limited by an indicator,
  state-making steps (multiple_try, latent, jumps), other move kinds. Moves on a transformed scale
  (transform = log(x), ...) are coupled on that scale. Read with
  `load_unbiased_mcmc_output()` (signed weights), `unbiased_estimate(output, "mu", h = …)` (or, for a function
  of several variables, `unbiased_estimate(output, h = function(s) s$mu * s$tau)`, s a named list) and
  `meeting_times()`. `unbiased_estimate(..., method = "median_of_means")` is robust to heavy tails;
  `unbiased_estimate(output, h = function(s) c(s$a, s$b), g = function(m) m[1]/m[2])` is unbiased for a
  smooth g of expectations (if it says it needs more pairs, run that many; never change seed or groups after
  seeing results). With one initial value per chain, the X chains' values and the Y chains' must be the same
  values in some order (else refused, as the estimate would be biased).
  A variable no move changes must get one value for all chains (initial_values), or
  the chains never meet (unbiased_MCMC stops with "no move changes v"; a move whose proposal you wrote
  With one `independent_mh` or `pimh` move and lag 1, `unbiased_MCMC(…, tau_one = TRUE)` starts both chains from its
  proposal and lets X's first step propose Y_0, so pairs can meet at tau = 1 (`initial_values` give only the variables the move holds).
  yourself needs `changes = [theta]` on the move for this check, and the run says so if it is missing). Tuning: `t = tune_unbiased_MCMC(recipe, algorithm = …)` runs the pilot (lag 1,
  burn_in 0, length 0) and suggests `t$burn_in` (99% quantile of tau - 1), `t$lag = burn_in`,
  `t$length = 10 burn_in`. `coupling_bounds(folder)` bounds the TV, W1 and (loosely) W2 distance of the chain at each
  time k from the posterior (from meeting times; unreliable if every chain starts in one mode of a
  multimodal target), with standard errors, a sharper TV bound `TVCraiuMeng`, and `metric = "l1"` or a
  function(x, y) for W1 (`lang_unbiased_mcmc.ilike`). `smc_bias_bound(log_evidence)` bounds the TV bias of an SMC
  or IS sampler's weighted sample from independent runs' log evidence (e.g. `sapply(1:R, function(s) IS(r, …, seed = s))`).
  `path_sampling(recipe, algorithm = …, method = "unbiased" | "mcmc" | "smc")` estimates log Z by path sampling along the
  section's `sequence = annealing(power, [0, 1], factors = [y] [, from = [z]])` (exact factors only): "unbiased" (default)
  is unbiased for log Z, each pair of unbiased MCMC at its own power (section with `estimator = unbiased(…)`;
  `powers = "tuned"` pilots the density of the powers); "mcmc" is power posteriors on a grid (section with a
  termination); "smc" is SMC_with_MCMC(…, estimator = "path"). `bridge_sampling(recipe, algorithm = …)` (an MCMC
  section) estimates log Z by Meng and Wong's bridge sampling with a normal fitted to half the posterior draws:
  very precise when the posterior is near normal; real scalar or vector parameters only (bounded ones, by their prior,
  are mapped to the real line with the Jacobian; simplex/cov/corr refused). `bridge = "path"` instead bridges
  between neighbouring powers of the section's annealing path (no normal; for posteriors far from normal), with
  draws from one MCMC run per power of `grid` (`sampler = "mcmc"`) or one annealing SMC run (`sampler = "smc"`).
  `grid = "tuned"` places the points from a pilot run (equal thermodynamic length); `attr(, "path_sampling")` is path
  sampling's estimate from the same draws (compare the two: they disagree when the runs are too short).
  Along a model parameter the likelihood reads (`sequence = parameter(s, [...], factors = [...])`, e.g. `y[i] ~ norm(mu, s)`),
  both `bridge_sampling(bridge = "path")` and `path_sampling(method = "mcmc" | "smc")` give log z(s_K) - log z(s_1) and
  `attr(, "curve")` (the marginal likelihood curve); no move may change s; see `lang_parameter_path.ilike`. List in
  `factors = [...]` every factor that reads s (compile warns about one left out), or leave factors out. The unbiased
  method works along s too (a section with `estimator = unbiased(...)` and the sequence; each pair holds its own s);
  give burn_in and lag of a few meeting times, or the pairs' estimates have heavy tails. `method = "tempering"`:
  one chain over theta and the path's points (pseudo-prior from a pilot; check `attr(, "visits")`; `rounds = R` refines it).
  Along a parameter, `attr(, "cdf")` is the posterior cdf of s under a flat prior on its interval. Factors reading s must be
  exact (estimates refused); an integrated variable's prior may read s only with `integrate u with conjugate`. A prior may
  read s too (`mu ~ norm(0, s)`: p(y | s), the type-II likelihood): then every algorithm section needs that sequence, the
  prior joins the sequence's factors by itself, and SMC_with_MCMC's evidence at each target is log p(y | s) there.
- `accept = barker` on a move (`metropolis(q, accept = barker)`) accepts with probability
  r/(1 + r), Barker's rule, instead of min(1, r). It never beats the default when the target
  can be evaluated; it is for likelihoods that can only be simulated as coin flips. It is not
  the `barker(…)` proposal. Random-walk adaptors then target 0.158 by default. Not with
  `delayed_rejection`, `hmc(…, chances > 0)`, `hmc(…, sampling = multinomial)`, `bouncy`, or moves with no accept step.
  A likelihood known only as coin flips: `factor f = bernoulli_factory(flip = cpp::f,
  log_bound = cpp::b, bound = upper)`, with `bool f(RandomNumberGenerator &rng, const Parameters
  &parameters, const Data &data)` heads with probability L/b (`bound = lower`: b <= L, heads with
  probability b/L) and `double b(const Parameters&, const Data&)` the log bound. Its moves need
  `accept = barker` or `accept = portkey(beta = 0.99)` (portkey bounds the factory's loops),
  must be metropolis, metropolis_hastings, independent_mh, exchange, involution or averaged (not
  multiple_try) without gradients, and run with `MCMC()`
  only; `load_mcmc_diagnostics()` gives `factory_loops` (`lang_bernoulli_factory.ilike`).
  An ABC likelihood is such a coin: `factor f = bernoulli_factory(sbi(euclidean_uniform_abc(
  number_of_points = 1, tolerance_variable = epsilon, tolerance = 0.5), simulate = …, data = …,
  summaries = …))` (also `lp_uniform_abc`, `gaussian_abc`; fixed tolerance) gives the ABC
  posterior with no simulations kept in the state (`lang_abc_coin.ilike`).
  With `points = m` a flip/log_bound coin is instead an unbiased likelihood estimate from m draws
  (bound × fraction of heads; lower bound: bound × mean flips to the first heads), usable by IS,
  SMC and any MCMC move (pseudo-marginal); not on `bernoulli_factory(sbi(…))`.
- ABC on whole data sets, no summaries: `sbi(wasserstein_abc(number_of_points = 1, tolerance_variable =
  epsilon, tolerance = 0.3, method = exact | sort | hilbert | swapping), simulate = …, data = y)` or
  `mmd_abc(…, bandwidth = …)`; the simulator returns a data set of the observed size; for a time
  series `lags = [0, 1]` (delay embedding) or `curve = lambda` (`lang_wasserstein_abc.ilike`).
- Generalised (Gibbs) posteriors, exp(-w * loss) in place of the likelihood: a loss in
  statements wraps each term, `for (i in 1:n) factor g += loss(abs(y[i] - theta))`, with
  the learning rate on its own line, `rate g = 2` (default 1; every term of g must be `loss(…)`);
  a loss function: `factor g = loss(cpp::f, gradient = …, rate = 2)` (f returns the loss,
  smaller is better); a power posterior: `factor lik = density(log = cpp::ll, rate = 0.5)`.
  `rate` multiplies the loss summed over the observations. Not on priors. A `~` likelihood takes
  it on a line naming its data variable: `for (i in 1:n) y[i] ~ norm(mu, 1)` with `rate y = 0.5`
  (a power posterior; `gibbs` works on what it reads; no conjugate integration, no ABC/whittle). Scoring-rule posteriors for a simulator: `factor s = sbi(energy_score(200),
  simulate = cpp::sim, data = y, rate = 1)` (or `kernel_score(number_of_points, bandwidth)`,
  `mmd(number_of_points, bandwidth, statistic = u | v)`; bandwidth defaults to the median distance between
  observations); unlike `sl`/ABC, each simulation is ONE observation (a row of the data), and
  the observations are the data's rows. Pseudo-marginal runs target an approximation that
  improves as number_of_points grows (`lang_energy_score.ilike`, `lang_gibbs_loss.ilike`).
  Gradients of a scoring rule (Langevin, SGLD): write the simulator as a generator,
  `sbi(energy_score(200), generator = cpp::h, noise = cpp::draw_u, data = y)` with
  `template <class T> std::vector<T> h(const ParametersT<T> &parameters, const arma::colvec &u)`
  (one observation) and `arma::colvec draw_u(RandomNumberGenerator &rng)` (`lang_energy_score_gradient.ilike`);
  or give the Jacobian, `gradient = cpp::J` with `arma::mat J(const std::string &variable, const Parameters
  &parameters, const arma::colvec &u)` (dx/dvariable: one row per observation element), h then plain C++, or
  both in R/Python/Julia: `generator = r::h(parameters, u), noise = normal(d), gradient = r::J(variable, parameters, u)`;
  a generator also stands in for `simulate` in sl and the ABC likelihoods, takes `summaries = s`, and with
  `data = [y, z]` returns the variables by name (C++ std::map<std::string, std::vector<T>>, R named list,
  Python dict); gradients for scoring rules, sl, and ABC with a Gaussian kernel (gaussian_abc, or
  wasserstein_abc / mmd_abc with kernel = gaussian; not uniform kernels), through summaries when the summary function
  is a template `template <class T> std::vector<T> s(const std::vector<T> &x)` or `summaries_gradient = J_s`
  (`arma::mat J_s(const Data &data)`, or r::/py::) is given;
  `noise = normal(d)` lets ilike draw u (d standard normals), also for `sl(M)`, and then `random_numbers = rqmc`
  makes the estimate less variable (quasi-random noise; not with parallel = true);
  otherwise `gradient = zeroth_order(mu = 0.1, directions = coordinates)` on the move.
  Covariates (regression): `sbi(energy_score(20), simulate = cpp::f, data = y, covariates = x)` with
  `Data f(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)` drawing a WHOLE data
  set at the observed x; a scoring rule then scores row i's simulations against y_i (energy_score or
  kernel_score; mmd refused). Generator form: `h(parameters, u, data)`, `noise = normal(d)` is d normals PER
  ROW, Jacobian `J(variable, parameters, u, data)` (`lang_energy_score_covariates.ilike`). sl/ABC compare the
  simulated responses or summaries `Data s(const Data &data)` reading x and y; wasserstein_abc/mmd_abc compare
  (x, y) rows. Gradients for sl and Gaussian-kernel ABC too (summaries reading x: give
  `summaries_gradient = J_s`, columns = elements of y only). R/Python/Julia: `simulate = r::f(parameters, data)`,
  `generator = r::h(parameters, u, data)`, `gradient = r::J(variable, parameters, u, data)`. rqmc, debias,
  pro and continue_SMC work. tune_rate/calibrate_rate: give x WITH y in test/data/train
  (`test = list(y = ..., x = ...)`), else refused. No summaries for a scoring rule with covariates; no
  template summaries with covariates.
  The exact scoring-rule posterior (not its approximation for this number of simulations):
  `sbi(…, debias = block_poisson(blocks = 20, mean = 1, pilots = 1, correlated = true))`, an
  unbiased, possibly negative estimate of exp(-w * loss); MCMC records each iteration's `Sign`, so
  average with signs (`signed_mean`); raise blocks * mean when the loss's estimates are noisy.
  Prequential (time series): `sbi(energy_score(50), forecast = cpp::f, data = y, from = 2)` with
  `Data f(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t)` drawing
  row t (from 1) from the rows before it (`simulate = cpp::f` with that signature is the same). SMC over the
  data takes the terms in any order; continue_SMC needs `order = given`:
  `sequence = data(fraction, [0, 0.25, 0.5, 0.75, 1], factors = [s], order = given)` (`lang_prequential.ilike`).
  Episodes (reinforcement learning): `rows = r`, a data variable listing the rows scored (from 1, increasing), in place
  of `from`, e.g. every row but each episode's first state; continue_SMC needs the new rows of r too, numbered among all
  rows: `continue_SMC(res, list(s = s_new, a = a_new, r = 22:30), recipe, results_name = "next")` (`lang_prequential_mdp.ilike`).
  From R: `smc_draws(results, n)` (equal-weight draws of the final generation, a list of named lists);
  `simulate_forecast(recipe, parameters, t, data = ..., n)` (draws of row t from the forecast, e.g. the next state, with
  the action just chosen in the data); `thompson_sampling(results, q, n = 1, ...)` averages `q(parameters, ...)` (one
  value per action, your own policy evaluation) over n draws and returns `$action`: n = 1 Thompson sampling, n > 1
  expected Thompson sampling. The loop (play, append, continue_SMC) is the user's R code.
  A neural-network forecast: a template generator per row, `forecast = cpp::network, noise = normal(1),
  gradient = autodiff(reverse)`, weights in one vector (`for (j in 1:25) w[j] ~ norm(0, 1)`), moved by
  `unadjusted(adaptive_langevin(w, step = 0.1), smc_adapt = gaussian())` with many moves per step (`iterations(20)`)
  (`lang_prequential_network.ilike`). zeroth_order on a factor with an exact gradient needs `factors = all`, and is
  much worse there.
  Generator gradients: forward mode by default; `gradient = autodiff(reverse)` in sbi(...) for many parameters.
  Noise in R/Python/Julia: `noise = r::draw(seed)` (also `(seed, data)` with covariates, `(seed, data, t)` per row): the
  function MUST seed its own generator with `seed` (`set.seed(seed)`; `numpy.random.default_rng(seed)`).
  As a generator (gradients): `forecast = cpp::h, noise = normal(d)`, template
  `h(const ParametersT<T> &parameters, const arma::colvec &u, const Data &data, int t)` returning row t; given
  Jacobian `J(variable, parameters, u, data, t)`; R: `forecast = r::h(parameters, u, data, t)`. A simulator
  taking the data `f(rng, parameters, data)` needs no `covariates`; with `from = k` it is scored from row k.
  Under SMC over the data a one-row-at-a-time forecast draws each row only when it enters (automatic, exact).
  Predictively oriented (PrO) posteriors: `factor f = pro(y, copies = 4, rate = w)` wrapping a likelihood
  written as statements (log score) or an sbi scoring rule; every parameter needs a statement
  prior (nothing in a parameters section): a scalar `mu ~ norm(0, 3)` becomes `copies` elements; a
  vector (`for (k in 1:K) b[k] ~ norm(0, 2)` or `b ~ mvnorm(m, S)`) a matrix with one row per copy
  (initial values: a copies x K matrix); priors of copied parameters in loops of their own; the
  likelihood and their priors may read nodes of them (`m[i] <- b[1] + b[2] * x[i]`; `s <- 1 / sqrt(t)`
  then `mu ~ norm(0, s)`: scalar or by-element nodes, in loops apart from the priors); a matrix
  `A` (by elements `A[i, j] ~ …`, by rows `A[i, ] ~ mvnorm(…)`, or whole by wishart, invwishart, lkj)
  becomes parameters `A_1 … A_m`, one per copy (moves and initial values name those, not `A`); pool the copies for the PrO sample; gradient moves work (log score; a scoring rule
  needs `generator = …, noise = …`); SMC over the data works (`sequence = data(fraction, …)`, as for
  any scoring rule, whose observations it takes in in random or given order);
  choose its rate with `tune_rate(…, score = "factor")` on a pro scoring rule (an SMC section annealing
  `factors = [f]`); `score = "log"` needs statement likelihoods looping over `length(y)`; cross-validation:
  `tune_rate(recipe, f, rates, algorithm = "rates", folds = 5, data = list(y = y))` (time series: `split = "forward"` or `"contiguous"`, with lagged values as data columns); rate defaults to copies (Bayes scale when copies agree; paper's lambda_n is rate = copies * lambda_n / n);
  `calibrate_rate(recipe, "f", method = "reference" | "unit_information" | "information")` on a pro factor
  returns copies * the Gibbs rate (`gibbs_rate`); not coverage
  (`lang_pro.ilike`, `lang_pro_regression.ilike`).
  Choosing w: `calibrate_rate(recipe, "g", method = "reference", reference = "lik")` (match a
  likelihood's scale), `method = "unit_information", observations = n` (Bissiri et al.) or
  `method = "information"` (Lyddon et al.; a loss not written as statements needs
  `data = list(y = y)`, a scoring rule `step = 0.05`) or `method = "coverage", data = …,
  algorithm = "smc", rates = c(…)` (Syring & Martin: credible sets with frequentist coverage,
  one SMC run per bootstrap resample; the section anneals the loss alone); the
  factor is named as in the model; `current_rate` is the rate it was compiled with. By held-out
  predictions: `tune_rate(recipe, "g", rates = c(0.25, 1, 4), test = list(y = …), train = list(y = …),
  algorithm = "smc")` (the section anneals g alone: `annealing(power, [0, 1], factors = [g])`;
  `score = "log"` for a power posterior; `repeats = 2` gives score_sd: compare rates by more than it;
  its `khat` column flags a rate whose reweighted particles are unreliable).
- To reuse one posterior sample without a new run: `reweight(sample, recipe, list(rate = c(…)),
  factor = "g")` (or `list(prior_power = c(…))`, `list(add = list(y = …))`, or a function of the
  point giving the log ratio), and `leave_out(sample, recipe, "lik")` for leave-one-out (or
  `folds = K`) predictive accuracy; `sample` is an output folder or loaded output. Trust a case only
  if `reliable` (k-hat below about 0.7 and ESS at least 100); otherwise run the sampler for it.
  `smoothing = "pareto"` is optional and rarely changes the answer. Both refuse an estimated likelihood
  (filter, ABC, `sl`, `integrate … with is | smc`): make a new run instead.
- One algorithm section may hold the lines of several algorithms (`move`, `termination`, `sequence`,
  `resampling`, `proposal`, `shifter`, `bridges`, ...) and be run by each: an algorithm passes over the
  lines that are another's, with no message, so check that the function called is the one the lines
  are for (`IS` on an SMC section does not anneal). Run-time settings are passed over in the same way
  (`particles = N` in a section run by `MCMC`); only a name no algorithm has, such as a misspelling, stops.
- MCMC needs at least one `move` and a `termination` in its algorithm section;
  `MCMC` also needs `initial_values` unless the prior can be simulated from.
- To find a mode or a maximum likelihood, use an optimiser move, which is a
  move of its own (never inside `unadjusted(…)`): `move m = adam(theta, rate = 0.1)`,
  `sgd(theta, rate = a)` or `newton(theta, hessian = model)`, run with `MCMC`.
  For an exact model, `lbfgs(theta)` (gradients only) or `newton(theta, hessian =
  model, line_search = true)` converge in tens of steps (a line search sets the step).
  For a global maximum (several modes), an SMC section with `sequence = annealing(power,
  [0, 1, 1000], objective = posterior)` (or the default `likelihood`), `target = cess(0.9)`,
  run with `maximise()`; `refine = "local"` polishes with a local section. The cross-entropy method:
  `sequence = level_set(gamma)` with `target = cess(0.1)`, `termination = stable(1e-6, 3)` and random-walk moves.
  Minibatch SGLD with control variates centred where an optimiser ended: `maximise()` a
  minibatch sgd section, then `MCMC(…, initial_values = m$average)` with
  `adapt = control_variate(centre = start)`.
  `adapt = precondition(until = iterations(n))` learns a diagonal mass for langevin and
  adaptive_langevin (then give a step of about 0.5; `dense = true` for a full mass); `adapt = [a, b]` combines adaptors.
  With latent variables (a mixture's allocations, random effects), SAEM: moves on the latent
  variables plus `move t = saem([mu, p], iterations = 200, burnin = 40)` and `particles = 20`,
  run with `maximise(r, algorithm = …, initial_values = list(list(mu = …, p = …)))` (one start).
  Each variable's full conditional must be normal, gamma, inverse gamma or beta (as for
  `gibbs`), or Dirichlet for a probability vector (mixture weights `w ~ dirichlet(…)`, fitted whole);
  a mean and a variance with a normal-inverse-gamma conditional are fitted together when written as a
  pair inside the list, `saem([[mu, v], w], …)`; no `sequence` or `target` in that section; the moves must not change saem's variables.
  It is local, as EM is: try several starts. The default is the posterior mode (theta's prior included);
  `objective = likelihood` (saem or pgd) leaves theta's own prior out, for the maximum likelihood estimate.
  `move t = pgd(theta, iterations = K)` instead takes gradient steps (any continuous theta with
  gradients; preconditioned by the complete-data information by default, so rate = 1 is EM-sized;
  `precondition = none, rate = h` is particle gradient descent, `noise = true` IPLA); for a bounded
  parameter add `transform = [log(s)]` (or logit(p), …): the steps are then on that scale; or
  `mirror = log_barrier` (bounds from the prior) / `mirror = [log_barrier(s), entropic(w)]` (entropic for
  a Dirichlet probability vector), steps through a mirror map that keep theta inside (not with transform);
  `subsample = m` takes theta's score from minibatches of the likelihoods' terms (priors exact). Both give `standard_errors` (and `hessian`) from Louis' identity,
  over `information = 10` extra generations at the average (0 for none; `averaged`: from the steps themselves; `standard_errors_mc_error` is their Monte Carlo error), and take
  `stop = converged(score = 1, window = 20)` to end the steps early (iterations is then a cap).
  For several local maxima: `pgd(theta, iterations = 200, decay = 0.3, weights = ratio)` with
  `sequence = annealing(power, [0, 1])` and `target = cess(0.9)` in the same section reweights the
  particles as theta moves and anneals the likelihood alongside (see `lang_pgd_ratio.ilike`); not with `noise`.
  `saem(…, weights = ratio)` takes the same annealing (make burnin last until the power reaches 1).
  A zero of a (possibly noisy) C++ function h: `move m = robbins_monro(theta, h = cpp::h,
  rate = a, decay = 0.602)` run with `find_root()`; to minimise f, maximise -f written as a factor.
  `factors = [likelihood names]` leaves the prior out (maximum likelihood);
  `gradient = spsa(c = 0.1)` needs no gradient (estimated likelihoods, C++
  functions); `gradient = zeroth_order(mu = 0.1, directions = gaussian | sphere |
  rademacher | coordinates, difference = central | forward | one_point, repeats = b)`
  is the wider family (spsa = its rademacher case; `mu`, not `c`), with
  `sgd(…, sign = true)`, `adam(…, amsgrad = true)` (AMSGrad, steadier with rare
  large or noisy gradients) and newton's `hessian = stein()` (reuses a Gaussian central
  zeroth_order gradient's points; `stein(mu = …)` has its own). By default
  (`factors = estimated`) only factors without an exact gradient are differenced,
  and it is refused when all have one (`factors = all` differences everything).
  It also works under `metropolis_hastings(langevin | barker | hmc(…))` for exact
  factors with no gradient (an exact sampler; not nuts, not estimated likelihoods). Run them with `maximise(recipe, algorithm = …, initial_values = …)`,
  which returns the optimum, the objective and its Hessian
  (`termination = converged(gradient = 1e-8)` stops when converged).
- For a fast approximate posterior use `Laplace(recipe, initial_values = …)`:
  a Gaussian at the mode on the unconstrained scale, with the log evidence;
  `correct = TRUE` weights its draws to the exact posterior. It refuses
  estimated likelihoods and discrete parameters (`lang_optimisation.ilike`).
- A latent Gaussian field can be integrated out by the Laplace approximation:
  `integrate x with laplace()` in the model (deterministic; exact for Gaussian
  data); then run any algorithm on the other parameters (gradient moves
  too: the gradient through the mode is exact), and add
  `move p = sample_path(x)` to get x back; or `INLA(recipe, initial_values =
  list(s = 1), theta_derivatives = "differences")` for the hyperparameters' posterior and the latent marginals
  (simplified Laplace, skew-normal, by default; `latent = "gaussian"`, `elements =` for a subset, `simplified_cutoff = 0.01`
  to truncate its sums for a large field;
  `check = 1000` checks the inner approximation by importance sampling at each point; `check_joint = 2000` checks
  the whole approximation, the design in theta included, by joint importance sampling of (theta, x))
  (for a large field whose importance weights degenerate, `check_method = "annealed"`: tempered SMC per point,
  its pCN step tuned by esjd unless `check_rho = 0.5` (any number in [0, 1)) fixes it)
  without sampling (`lang_integrate_laplace.ilike`; `lang_inla.ilike` is a worked example with both
  routes: INLA on Poisson counts, and HMC with `sample_path(x)`; a chain started without x draws its first x from the approximation).
  Several variables together (an intercept with a field, as R-INLA): `integrate [beta, x] with laplace()`,
  `sample_path([beta, x])` (`lang_laplace_joint.ilike`); everything a single variable has works for a list.
- Latent fields' structured priors take a scale (an sd) and the length:
  `x ~ iid(s, n)`, `rw1(s, n)`, `rw2(s, n)`, `ar1(rho, s, n)`, `besag(E, s, n)`
  (E: data, one row per edge), `gmrf(Q, s)`; besag, and gmrf with a singular Q,
  cannot be drawn from: give initial values in MCMC, and not `prior(x)`, IS or
  SMC from the prior, or `integrate x with is(…)` (use laplace()); rw1/rw2 keep
  sum(x) near 0 unless `constraint = none`; `constraint = exact` (rw1, rw2, and
  besag: per connected part) imposes sum 0 exactly and needs `integrate x with
  laplace()` (`lang_smoother.ilike`). Areal data: `x ~ bym2(E, s, phi, n, constraint = exact)` (s the
  total effect's sd, phi in (0, 1) its structured share; adds `x_structured`, integrated with x by
  `integrate x with laplace()`; `lang_bym2.ilike`); `besag(E, s, n, scaled = true)` is the scaled field;
  the PC prior for phi is `phi ~ pc_bym2_phi(E, n)` (P(phi < 0.5) = 2/3; `pc_bym2_phi(E, n, u, alpha)`; an alpha too small for the graph stops, with the limit),
  for s `s ~ exp(-log(alpha)/U)` (P(s > U) = alpha).
- Spectral (Whittle) likelihood of a stationary series y, written whole:
  `y ~ whittle(ar_spectrum(phi, s2))` or `whittle(arma_spectrum(phi, theta, s2))`
  (phi, theta numbers or vectors, s2 the innovation variance; the mean of y
  is ignored). For any other spectral density, give the periodogram as data
  (`periodogram(y)` and `fourier_frequencies(n)` in R) and give the density
  f at those frequencies on (-pi, pi] (integral = variance): `S ~ whittle(f)`,
  or `whittle(f, w)` to multiply the log-likelihood by w. f is a vector
  expression (+, -, *, division by a number; has gradients), a node written
  element by element `for (k in 1:K) f[k] <- …` with K a number or constant
  (read whole; has gradients), or a C++ node `f <- cpp::spec(phi, s2, w)`
  returning the vector (no gradient).
  The series form has gradients; no form has second derivatives (`lang_whittle_ar.ilike`).
- A linear SDE dx = A x dt + Sigma dW observed every dt as y = H x + N(0, R):
  `y ~ whittle(sde_spectrum(linear = A, diffusion = Sigma, observe = H, noise = R,
  time_step = dt))` (exact sampled spectrum; zero likelihood if A is not stable;
  exact gradients). Several series: Y a matrix (one row per time, one column
  per series), observe = H with one row per series, noise a number, one
  variance per series or a covariance matrix, mean one per series; for a nonlinear SDE near a stable equilibrium, A is
  the drift's Jacobian there (`lang_whittle_sde.ilike`; with the equilibrium as a
  parameter: `lang_whittle_fitzhugh_nagumo.ilike`). The series forms ignore the
  mean unless given: `y ~ whittle(spectrum, mean = mu)` keeps the zero frequency. Check the
  approximation in R with `whittle_diagnostic(sde_spectrum(A, Sigma, H, R, dt), n)`
  (also `ar_spectrum`, `arma_spectrum`: R functions of the frequency).
- A time-varying spectrum, tracked by a particle filter: the state gives the
  spectrum, and the measurement is `factor obs = local_whittle(data = y,
  spectrum = ar_spectrum(…) | arma_spectrum(…) | lorentzian(a, mu, v, c) | cpp::f,
  estimate = recursive(forgetting = 0.97, lag_window = 0.97) | short_time(window = L),
  frequencies = 64, hop = 1, weight = 0.5)` with `time = ssm(…)`; y is the whole
  signal (not one row per time). Filter time i uses the estimate after sample
  (i + 1) hop (recursive, updated as the filter advances, so hop = 1 on a long
  signal is fine), so last_index is at most n/hop - 1; a C++ spectrum is
  `arma::colvec f(const arma::colvec &omega, const Parameters &parameters)`
  (`lang_local_whittle_chirp.ilike`). Several series: data = Y (one row per
  sample, one column per series), recursive or short_time estimate, spectrum =
  sde_spectrum(…) with observe of one row per series or a C++ function returning
  `arma::cx_cube` (p x p x M); time_frequency() with a spectrum function returning
  the p x p x K array (R's sde_spectrum with several rows of observe) gives Row,
  Column, Mean (real part) and Imaginary per time and frequency. The posterior time-frequency picture:
  `time_frequency(results_name, function(p) lorentzian(0.8, p$theta[1], 0.01, 0.04))`
  (R spectra `ar_spectrum`, `arma_spectrum`, `sde_spectrum`, `lorentzian`; store every
  time with `PF(…, smc_iterations_to_store = T)`). A parameter kept positive or in
  a range: `transition a = norm_rw(a, 0.05, lower = 0, upper = …)` (truncated
  random walk; bootstrap filter and PMMH/SMC², not predictive_mean() or twisting),
  or a Gaussian random walk on log a.
- Inference functions write their results to files (in `results_path`,
  folder `results_name`) and return nothing useful; load results with the
  `load_*_output()` functions.
