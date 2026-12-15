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

- The language, models and running inference, in one file (read this before
  writing a file): https://richardgeveritt.github.io/ilike_documentation/llms-core.txt
- The whole book (MCMC moves, SMC settings, state-space models, writing C++
  functions, output): https://richardgeveritt.github.io/ilike_documentation/llms-full.txt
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
   `MCMC("model.ilike", model_parameter_list = list(n_iter = 100), results_path = tempdir(), results_name = "check", seed = 1)`.
5. Only then hand the file to the user, with the R code that runs it and loads
   the output (`load_mcmc_output()`, `load_smc_output()`).

## Rules that are easy to get wrong

- Sections: `constants { }`, `data { }`, `parameters { }` (optional), `model { }`,
  `cpp { }` / `r { }` / `py { }` / `jl { }`, and `algorithm <name> { }`. No
  header line; an optional `// ilike-version: a.b.c.d` comment names the
  package version the file was written for.
- Distributions are named as in R without the `d`/`r` prefix and use R's
  parameterisation: `norm(mean, sd)` takes a **standard deviation** (not a
  precision as in BUGS), `gamma(shape, rate)`, `mvnorm(mean, covariance)`.
- Indices start at 1, as in R. Vectors are `[1, 2, 3]`, matrices are written
  row by row: `[[1, 0.5], [0.5, 2]]`. Names may not contain `.`.
- Functions in other languages need their prefix: `cpp::f`, `r::f`, `py::f`,
  `jl::f`. In C++ code, the density functions of ilike (`dnorm`, …) return the
  **log** density, and a log likelihood has the signature
  `double f(const Parameters &parameters, const Data &data)`.
- C++ has no `Inf`: in a `cpp { }` section write `arma::datum::inf`, so a
  log density of zero (outside the support) is `return -arma::datum::inf;`.
  `Inf` is right only outside C++ (model statements, settings); example
  `lang_cpp_prior.ilike`. A target of NaN there (a prior of -Inf plus a
  likelihood that is NaN) counts as zero density, with a warning from IS and
  SMC that is expected in that case.
- Settings are expressions known before the run: no arithmetic on parameters
  outside model statements.
- Values the user should be able to change (proposal scales, numbers of
  iterations, prior parameters) go in `constants { }` and are given with
  `model_parameter_list = list(...)` when running.
- Choosing an algorithm (the book's chapter "Choosing an algorithm" says why):
  few smooth parameters: `metropolis(mvnorm_rw(theta, S), adapt = scaled_am())`;
  many, with gradients (generated from model statements): `nuts([a, b], step = 0.1,
  adapt = dual_averaging(until = iterations(1000), mass = diagonal))`, or MALA with
  `adapt = precondition(…)` (`lang_nuts.ilike`); hierarchical: write it non-centred
  or integrate the lower level out, or give `nuts`/`hmc`/`langevin` `metric = hierarchical(upper = [v],
  lower = [x], features = [1, v])` with `adapt = score_fit()` (langevin: Riemannian MALA, or SGLD under unadjusted);
  a probability vector with gradients: `theta[k] ~ gamma(alpha[k], 1)`, `p = theta / sum(theta)`, and
  `langevin(theta, 1, s, metric = expanded_mean)` (SGRLD under unadjusted with subsample); several modes or the evidence: `SMC()`
  (`weighting = invariant`: MCMC moves, as `SMC_with_MCMC`; `weighting = backward` with `kernel = langevin(…)` or a random walk:
  Del Moral–Doucet–Jasra weights, unbiased for any kernel with a density, and MH moves beside the kernel rejuvenate
  after resampling, and `twisting = controlled(iterations = 3)` with a fixed schedule is controlled SMC (`lang_smc_controlled.ilike`);
  the same `weighting`, `kernel` and `twisting` go in `integrate u with smc(…)`;
  `weighting = marginal`, as `SMC_marginal`;
  `lang_smc_backward.ilike`), e.g. `SMC_with_MCMC` with
  `sequence = annealing(power, [0, 1])`, `target = cess(0.9)`, `smc_adapt = gaussian(2.38)`
  (or, for a spiked likelihood where annealing fails, nested sampling: `sequence = nested_sampling(l)`,
  `target = ess(0.37)`, `termination = remaining(1e-4)`, random-walk moves; `nested_sampling_weights()` gives
  the weighted posterior sample, `lang_nested_sampling.ilike`; `estimator = path` picks path sampling, the
  same names as IENKI's);
  parameters of a state-space model: PMMH, `pf(inner, correlated = crank_nicolson(sd = 0.2))`
  (`lang_algorithmic_pf.ilike`), states by `KF` (linear-Gaussian) or `PF`; a better filter:
  `transition_proposal = density(…)` and the auxiliary particle filter's `lookahead = predictive_mean()` (Gaussian transitions) or `lookahead = cpp::f`
  (log of an approximation to p(y_{t+1} | x_t), a measurement's arguments, given the *next* time's data;
  unbiased for any f; not with `correlated`, SMC² or particle Gibbs; `lang_ssm_apf.ilike`); much better still, for
  Gaussian transitions and a `norm`/`mvnorm` state prior: `twisting = controlled(iterations = 3)` (controlled SMC) or
  `twisting = iapf(k = 3, tau = 0.5)` (iterated APF), pilot runs fitting a log-quadratic policy, the last run's
  estimate returned (still unbiased; no transition_proposal or lookahead with it; `lang_ssm_csmc.ilike`); in PMMH
  (`pf(inner)`), `controlled(…, warm_start = "fixed")` fits once at the first value and keeps the policy (exact, cheap;
  "previous" refits from the last policy: not exact); the bootstrap filter is often as good unless it needs many particles;
  a state following an SDE: `x ~ sde(linear = A, nonlinear = cpp::gamma, diffusion = Sigma, flow = cpp::flow)` beside
  `x ~ norm(…)` (γ: `arma::colvec f(const arma::colvec &x, const Parameters&)`; flow and inverse_flow add `double h`),
  the step h = time_step/predictions_per_update, `scheme = lie_trotter()` (default; RK4 flow without `flow`),
  `euler_maruyama()` or `strang()` (needs `inverse_flow` and `log_jacobian`) in the algorithm section; `bridges = B` there
  makes each of B steps per observation interval a filter generation (measurements only at observation times), so
  `twisting = controlled(…)` fits a policy at every step (no lookahead with bridges; `lang_ssm_sde.ilike`); exact
  observations: `[y, u] ~ sde(…)` with y a data name (u latent; no prior on y, no measurement factor; `y ~ sde(…)` observes
  all; with `twisting = controlled(…)` (one latent variable), not with strang or lookahead; `lang_ssm_sde_exact.ilike`); a simulator:
  ABC-SMC, `sequence = parameter(epsilon, [Inf, e])` (`lang_abc_smc.ilike`); Ising/Potts:
  `exchange(…)`; discrete: `gibbs(…)`; many observations: SGLD with control variates
  (`lang_sgld.ilike`; with momentum: `unadjusted(adaptive_langevin(…, subsample = m))`, which learns the friction, or
  `unadjusted(sghmc(…, friction = C, noise = B))`, SGHMC, with `noise = estimate` to estimate B from half-minibatches;
  minibatches and zeroth-order gradients also work on a transformed scale, `unadjusted(langevin(s, 1, h, subsample = m),
  transform = [log(s)])`, with the built-in transforms); latent Gaussian field: `integrate x with laplace()` and `INLA`.
  ilike has no parallel tempering.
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
  `sequence = level_set(gamma)` with `target = ess(0.1)`, `termination = stable(1e-6, 3)` and random-walk moves.
  Minibatch SGLD with control variates centred where an optimiser ended: `maximise()` a
  minibatch sgd section, then `MCMC(…, initial_values = m$average)` with
  `adapt = control_variate(centre = start)`.
  `adapt = precondition(until = iterations(n))` learns a diagonal mass for langevin and
  adaptive_langevin (then give a step of about 0.5; `dense = true` for a full mass); `adapt = [a, b]` combines adaptors.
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
  estimated likelihoods (`lang_optimisation.ilike`).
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
  (E: data, one row per edge), `gmrf(Q, s)`; rw1/rw2 keep
  sum(x) near 0 unless `constraint = none`; `constraint = exact` (rw1, rw2, and
  besag: per connected part) imposes sum 0 exactly and needs `integrate x with
  laplace()` (`lang_smoother.ilike`). Areal data: `x ~ bym2(E, s, phi, n, constraint = exact)` (s the
  total effect's sd, phi in (0, 1) its structured share; adds `x_structured`, integrated with x by
  `integrate x with laplace()`; `lang_bym2.ilike`); `besag(E, s, n, scaled = true)` is the scaled field;
  the PC prior for phi is `phi ~ pc_bym2_phi(E, n)` (P(phi < 0.5) = 2/3; `pc_bym2_phi(E, n, u, alpha)`),
  for s `s ~ exp(-log(alpha)/U)` (P(s > U) = alpha).
- Spectral (Whittle) likelihood of a stationary series y, written whole:
  `y ~ whittle(ar_spectrum(phi, s2))` or `whittle(arma_spectrum(phi, theta, s2))`
  (phi, theta numbers or vectors, s2 the innovation variance; the mean of y
  is ignored). For any other spectral density, give the periodogram as data
  (`periodogram(y)` and `fourier_frequencies(n)` in R) and give the density
  f at those frequencies on (-pi, pi] (integral = variance): `S ~ whittle(f)`,
  or `whittle(f, w)` to multiply the log-likelihood by w. f is a vector
  expression (+, -, *, division by a number; has gradients) or a C++ node
  `f <- cpp::spec(phi, s2, w)` returning the vector (no gradient); a node
  written element by element in a loop cannot be read whole.
  The series form has gradients; no form has second derivatives (`lang_whittle_ar.ilike`).
- Inference functions write their results to files (in `results_path`,
  folder `results_name`) and return nothing useful; load results with the
  `load_*_output()` functions.
