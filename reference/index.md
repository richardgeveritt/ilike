# Package index

## All functions

- [`EnKF()`](https://richardgeveritt.github.io/ilike/reference/EnKF.md)
  : Ensemble Kalman filter

- [`IENKI()`](https://richardgeveritt.github.io/ilike/reference/IENKI.md)
  : Iterative ensemble Kalman inversion

- [`INLA()`](https://richardgeveritt.github.io/ilike/reference/INLA.md)
  : Integrated nested Laplace approximation (INLA).

- [`IS()`](https://richardgeveritt.github.io/ilike/reference/IS.md) :
  Importance sampler.

- [`KF()`](https://richardgeveritt.github.io/ilike/reference/KF.md) :
  Kalman filter

- [`Laplace()`](https://richardgeveritt.github.io/ilike/reference/Laplace.md)
  : The Laplace approximation of the posterior.

- [`MCMC()`](https://richardgeveritt.github.io/ilike/reference/MCMC.md)
  : MCMC

- [`MFDS()`](https://richardgeveritt.github.io/ilike/reference/MFDS.md)
  : Mean-field dynamical system ensemble Kalman inversion (MFDS)

- [`PF()`](https://richardgeveritt.github.io/ilike/reference/PF.md) :
  Particle filter

- [`SMC()`](https://richardgeveritt.github.io/ilike/reference/SMC.md) :
  SMC samplers

- [`SMC_marginal()`](https://richardgeveritt.github.io/ilike/reference/SMC_marginal.md)
  : Marginal SMC

- [`SMC_with_MCMC()`](https://richardgeveritt.github.io/ilike/reference/SMC_with_MCMC.md)
  : SMC with an MCMC move

- [`active_subspace()`](https://richardgeveritt.github.io/ilike/reference/active_subspace.md)
  : Estimate an active subspace.

- [`bridge_sampling()`](https://richardgeveritt.github.io/ilike/reference/bridge_sampling.md)
  : Bridge sampling for the log evidence

- [`calibrate_rate()`](https://richardgeveritt.github.io/ilike/reference/calibrate_rate.md)
  : Choose the learning rate of a generalised posterior.

- [`check_gradient()`](https://richardgeveritt.github.io/ilike/reference/check_gradient.md)
  : Check gradients against finite differences.

- [`check_hessian()`](https://richardgeveritt.github.io/ilike/reference/check_hessian.md)
  : Check second derivatives against differences of the gradient.

- [`check_ilike_model()`](https://richardgeveritt.github.io/ilike/reference/check_ilike_model.md)
  : Check that ilike files compile

- [`compile()`](https://richardgeveritt.github.io/ilike/reference/compile.md)
  : Parse .ilike file to give a compiled ilike "recipe".

- [`constant_velocity_x`](https://richardgeveritt.github.io/ilike/reference/constant_velocity_x.md)
  : 10000 points simulated from a constant velocity linear-Gaussian
  dynamic model (process noise standard deviation = 1).

- [`constant_velocity_y`](https://richardgeveritt.github.io/ilike/reference/constant_velocity_y.md)
  : 10000 noisy observations (Gaussian noise, standard deviation 1) of
  10000 points simulated from a constant velocity linear-Gaussian
  dynamic model (process noise standard deviation = 1).

- [`continue_SMC()`](https://richardgeveritt.github.io/ilike/reference/continue_SMC.md)
  : Continue an SMC run over the data when new observations arrive.

- [`convert_bugs_model()`](https://richardgeveritt.github.io/ilike/reference/convert_bugs_model.md)
  : Convert a BUGS, JAGS or NIMBLE model to the ilike language

- [`convert_ilike_file()`](https://richardgeveritt.github.io/ilike/reference/convert_ilike_file.md)
  : Convert a recipe from the old .ilike format to the ilike language

- [`convert_ilike_version()`](https://richardgeveritt.github.io/ilike/reference/convert_ilike_version.md)
  : Convert .ilike files between versions of the package

- [`convert_pymc_model()`](https://richardgeveritt.github.io/ilike/reference/convert_pymc_model.md)
  : Convert a PyMC model to the ilike language

- [`convert_stan_model()`](https://richardgeveritt.github.io/ilike/reference/convert_stan_model.md)
  : Convert a Stan program to the ilike language

- [`coupling_bounds()`](https://richardgeveritt.github.io/ilike/reference/coupling_bounds.md)
  : Convergence bounds from unbiased MCMC's meeting times

- [`dc_tree()`](https://richardgeveritt.github.io/ilike/reference/dc_tree.md)
  : The tree of divide-and-conquer SMC

- [`estimate_variability()`](https://richardgeveritt.github.io/ilike/reference/estimate_variability.md)
  : The variability of an estimated likelihood at one point

- [`evaluate_log()`](https://richardgeveritt.github.io/ilike/reference/evaluate_log.md)
  : Evaluate a model specified in a recipe.

- [`find_root()`](https://richardgeveritt.github.io/ilike/reference/find_root.md)
  : Find a root of a function by stochastic approximation.

- [`fit_proposal()`](https://richardgeveritt.github.io/ilike/reference/fit_proposal.md)
  : A proposal fitted to the output of another algorithm

- [`forward_backward()`](https://richardgeveritt.github.io/ilike/reference/forward_backward.md)
  : Smoothing and the most probable path of a hidden Markov model with a
  finite state.

- [`fourier_frequencies()`](https://richardgeveritt.github.io/ilike/reference/fourier_frequencies.md)
  : The Fourier frequencies of the periodogram

- [`gaussian`](https://richardgeveritt.github.io/ilike/reference/gaussian.md)
  : 100 points simulated from a Gaussian distribution.

- [`ilike_app()`](https://richardgeveritt.github.io/ilike/reference/ilike_app.md)
  : An app for writing, running and looking at ilike models

- [`ilike_assistant()`](https://richardgeveritt.github.io/ilike/reference/ilike_assistant.md)
  : Chat with an AI assistant that knows ilike

- [`ilike_pivot_longer()`](https://richardgeveritt.github.io/ilike/reference/ilike_pivot_longer.md)
  :

  Change ilike output from the wide format (one row per point, one
  column per scalar, as given by `wide = TRUE` in the load functions or
  by `ilike_pivot_wider`) to the long format (one row per scalar, with
  columns ParameterName, Dimension and Value), as used by ggsmc.

- [`ilike_pivot_wider()`](https://richardgeveritt.github.io/ilike/reference/ilike_pivot_wider.md)
  : Take output from the functions load_mcmc_output, load_smc_output or
  load_enk_output and convert it to a more standard format (non-tidy
  format with one column per dimension).

- [`ilike_versions()`](https://richardgeveritt.github.io/ilike/reference/ilike_versions.md)
  : Versions of the ilike package and their dates

- [`install_ilike_skill()`](https://richardgeveritt.github.io/ilike/reference/install_ilike_skill.md)
  : Install the ilike skill for AI coding agents

- [`leave_out()`](https://richardgeveritt.github.io/ilike/reference/leave_out.md)
  : Leave-one-out and K-fold predictive accuracy from one posterior
  sample

- [`load_enk_output()`](https://richardgeveritt.github.io/ilike/reference/load_enk_output.md)
  : Loading ensemble Kalman output into R memory.

- [`load_kf_output()`](https://richardgeveritt.github.io/ilike/reference/load_kf_output.md)
  : Loading Kalman filter output into R memory.

- [`load_mcmc_adaptation()`](https://richardgeveritt.github.io/ilike/reference/load_mcmc_adaptation.md)
  : Loading the adaptation of adaptive MCMC moves into R memory.

- [`load_mcmc_diagnostics()`](https://richardgeveritt.github.io/ilike/reference/load_mcmc_diagnostics.md)
  : Load the per-iteration diagnostics of an MCMC run with nuts.

- [`load_mcmc_output()`](https://richardgeveritt.github.io/ilike/reference/load_mcmc_output.md)
  : Loading MCMC output into R memory.

- [`load_mcmc_skeleton()`](https://richardgeveritt.github.io/ilike/reference/load_mcmc_skeleton.md)
  : Load the skeleton of the piecewise-deterministic moves of an MCMC
  run.

- [`load_smc_diagnostics()`](https://richardgeveritt.github.io/ilike/reference/load_smc_diagnostics.md)
  : Load the per-iteration diagnostics of the hmc and nuts moves of an
  SMC run.

- [`load_smc_inner_particles()`](https://richardgeveritt.github.io/ilike/reference/load_smc_inner_particles.md)
  : Load the number of particles of SMC^2's filters at each step.

- [`load_smc_output()`](https://richardgeveritt.github.io/ilike/reference/load_smc_output.md)
  : Loading SMC output into R memory.

- [`load_smc_skeleton()`](https://richardgeveritt.github.io/ilike/reference/load_smc_skeleton.md)
  : Load the skeleton of the piecewise-deterministic moves of an SMC
  run.

- [`load_smc_tuning()`](https://richardgeveritt.github.io/ilike/reference/load_smc_tuning.md)
  : Load the tuning values of an SMC run with esjd adaptation.

- [`load_unbiased_mcmc_output()`](https://richardgeveritt.github.io/ilike/reference/load_unbiased_mcmc_output.md)
  : Load the output of unbiased MCMC

- [`maximise()`](https://richardgeveritt.github.io/ilike/reference/maximise.md)
  : Find a mode or a maximum likelihood with optimiser moves.

- [`meeting_times()`](https://richardgeveritt.github.io/ilike/reference/meeting_times.md)
  : Meeting times of unbiased MCMC

- [`mixture_centres()`](https://richardgeveritt.github.io/ilike/reference/mixture_centres.md)
  : The states of MCMC chains, as the centres of a mixture of proposals.

- [`nested_sampling_weights()`](https://richardgeveritt.github.io/ilike/reference/nested_sampling_weights.md)
  : The weighted posterior sample of a nested-sampling run

- [`path_sampling()`](https://richardgeveritt.github.io/ilike/reference/path_sampling.md)
  : Path sampling for the log evidence

- [`periodogram()`](https://richardgeveritt.github.io/ilike/reference/periodogram.md)
  : The periodogram of a series at the Fourier frequencies

- [`rdtsc_seed()`](https://richardgeveritt.github.io/ilike/reference/rdtsc_seed.md)
  : Gets a seed for random number generation by using the processor time
  stamp (calling rdtsc in C).

- [`recommend_ilike_version()`](https://richardgeveritt.github.io/ilike/reference/recommend_ilike_version.md)
  : Suggest the package version an .ilike file was written for

- [`reweight()`](https://richardgeveritt.github.io/ilike/reference/reweight.md)
  : Reuse a posterior sample for a nearby posterior, and say whether
  that can be trusted

- [`signed_mean()`](https://richardgeveritt.github.io/ilike/reference/signed_mean.md)
  : Posterior expectations from a run with factor estimates that may be
  negative.

- [`simulate_forecast()`](https://richardgeveritt.github.io/ilike/reference/simulate_forecast.md)
  : Draw from a prequential model's one-step-ahead forecast.

- [`skeleton_average()`](https://richardgeveritt.github.io/ilike/reference/skeleton_average.md)
  : Time averages along the skeleton of a piecewise-deterministic move.

- [`smc_bias_bound()`](https://richardgeveritt.github.io/ilike/reference/smc_bias_bound.md)
  : A bound on the bias of an SMC sampler or importance sampler

- [`smc_draws()`](https://richardgeveritt.github.io/ilike/reference/smc_draws.md)
  : Equal-weight draws from the final generation of an SMC run.

- [`ar_spectrum()`](https://richardgeveritt.github.io/ilike/reference/spectra.md)
  [`arma_spectrum()`](https://richardgeveritt.github.io/ilike/reference/spectra.md)
  [`sde_spectrum()`](https://richardgeveritt.github.io/ilike/reference/spectra.md)
  [`lorentzian()`](https://richardgeveritt.github.io/ilike/reference/spectra.md)
  : Spectral densities as functions of the frequency

- [`thompson_sampling()`](https://richardgeveritt.github.io/ilike/reference/thompson_sampling.md)
  : Thompson sampling, and expected Thompson sampling, from an SMC
  posterior.

- [`time_frequency()`](https://richardgeveritt.github.io/ilike/reference/time_frequency.md)
  : A time-frequency picture from a filter's particles

- [`toy_model_rwm_ggmcmc`](https://richardgeveritt.github.io/ilike/reference/toy_model_rwm_ggmcmc.md)
  : 100000 points simulated from a two-dimensional posterior using MCMC,
  in the format required by the ggmcmc package.

- [`toy_model_rwm_ilike`](https://richardgeveritt.github.io/ilike/reference/toy_model_rwm_ilike.md)
  : 100000 points simulated from a two-dimensional posterior using MCMC,
  in the format required by the ilike.output and ggsmc packages.

- [`tune_rate()`](https://richardgeveritt.github.io/ilike/reference/tune_rate.md)
  : Tune the learning rate of a generalised posterior by its
  predictions.

- [`tune_unbiased_MCMC()`](https://richardgeveritt.github.io/ilike/reference/tune_unbiased_MCMC.md)
  : Choose the settings of unbiased MCMC from a pilot run

- [`unbiased_MCMC()`](https://richardgeveritt.github.io/ilike/reference/unbiased_MCMC.md)
  : Unbiased MCMC with coupled chains

- [`unbiased_estimate()`](https://richardgeveritt.github.io/ilike/reference/unbiased_estimate.md)
  : Unbiased estimates from unbiased MCMC

- [`whittle_diagnostic()`](https://richardgeveritt.github.io/ilike/reference/whittle_diagnostic.md)
  : Whether the Whittle approximation is accurate for a model

- [`write_algorithm()`](https://richardgeveritt.github.io/ilike/reference/write_algorithm.md)
  : Write an algorithm as mathematics

- [`write_model()`](https://richardgeveritt.github.io/ilike/reference/write_model.md)
  : Write a model as mathematics

- [`zero_variance()`](https://richardgeveritt.github.io/ilike/reference/zero_variance.md)
  : Zero-variance estimates of posterior expectations from an MCMC run.
