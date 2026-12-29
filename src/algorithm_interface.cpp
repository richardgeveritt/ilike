#include "factor_needs.h"
#include "hooks.h"
#include "esjd_adaptor.h"
#include "annealed_likelihood_estimator.h"
#include "transport_plan.h"
#include "pro_factors.h"
#include "discrepancy.h"
#include "plate_likelihood_estimator.h"
#include "density_likelihood_estimator.h"
#include "custom_independent_proposal_kernel.h"
#include "sde_kernel.h"
#include "data_transform.h"
#include "subspace_basis.h"
#include "importance_sampler.h"
#include "nan_weights.h"
#include <algorithm>
#include <sstream>
#include <set>
#include "vector_factor_variables.h"
#include "recipe_internal.h"
#include "forecast_simulator.h"
#include "dc_smc.h"
#include "quadratic_policy.h"
#include "recipe_from_r.h"
#include "smc_marginal.h"
#include "laplace_approximation.h"
#include "held_parameter_update.h"
#include "custom_distribution_factor.h"
#include "given_prior_proposal_kernel.h"
#include "custom_distribution_proposal_kernel.h"
#include "conjugate_fit.h"
#include "laplace_likelihood_estimator.h"
#include "transform.h"
#include "unnormalised_normaliser_estimator.h"
#include "ess_smc_criterion.h"
#include "mixture_proposal_kernel.h"
#include "iterated_importance_sampling.h"
#include "finite_state_filter_factor.h"
#include "complete_data_ssm_factor.h"

// R binding (dev/plan.md 3.14, I1): R lists of values for the state
// (initial values, algorithm parameters) become Parameters here; Parameters
// keeps every kind of value it supports, including "any" values.
// (L1, dev/algorithms/unnormalised.md) the simulators of the recipe's latent
// unnormalised fields, for MCMC chains' starting fields
static std::vector<SMC::FieldStart> read_field_starts(const RecipeValue &model) {
  std::vector<SMC::FieldStart> starts;
  if (!model.contains("unnormalised"))
    return starts;
  const RecipeValue &entries = model["unnormalised"];
  for (size_t i = 0; i < entries.size(); ++i) {
    const RecipeValue &entry = entries[i];
    SMC::FieldStart start;
    start.variable = entry["variable"].as_string();
    if (entry.contains("exact"))
      start.exact = entry["exact"].function_pointer<UnnormalisedExactFunctionPtr>();
    if (entry.contains("sweep"))
      start.sweep = entry["sweep"].function_pointer<UnnormalisedSweepFunctionPtr>();
    if (entry.contains("sweeps"))
      start.sweeps = size_t(entry["sweeps"].as_double());
    if ((start.exact != NULL) || (start.sweep != NULL))
      starts.push_back(start);
  }
  return starts;
}

std::vector<Parameters> make_initial_points(const Rcpp::List &initial_values) {
  std::vector<Parameters> output;
  output.reserve(initial_values.size());

  for (size_t i = 0; i < initial_values.size(); ++i) {
    Parameters current_parameters;
    if (Rf_isNewList(initial_values[i])) {
      Rcpp::List list_params = initial_values[i];
      if (list_params.size() > 0) {
        Rcpp::CharacterVector names = list_params.names();

        for (size_t i = 0; i < names.size(); ++i) {
          // (a matrix first: the vector test is also true for a matrix,
          // which then lost its shape)
          if (Rf_isMatrix(list_params[Rcpp::as<std::string>(names[i])])) {
            arma::mat param = list_params[Rcpp::as<std::string>(names[i])];
            current_parameters[Rcpp::as<std::string>(names[i])] = param;
          } else if (isDoubleInList(recipe_from_R(list_params), Rcpp::as<std::string>(names[i]))) {
            double param = list_params[Rcpp::as<std::string>(names[i])];
            current_parameters[Rcpp::as<std::string>(names[i])] = param;
          } else if (isNumericVectorInList(recipe_from_R(list_params),
                                           Rcpp::as<std::string>(names[i]))) {
            Rcpp::NumericVector param = list_params[Rcpp::as<std::string>(names[i])];
            current_parameters[Rcpp::as<std::string>(names[i])] =
                Rcpp::as<arma::colvec>(param);
          } else if (isNumericMatrixInList(recipe_from_R(list_params),
                                           Rcpp::as<std::string>(names[i]))) {
            arma::mat param = list_params[Rcpp::as<std::string>(names[i])];
            current_parameters[Rcpp::as<std::string>(names[i])] = param;
          } else {
            ilike::stop("Initial value must be a float/double, vector or matrix.");
          }
        }
      } else {
        ilike::stop("List of initial values has empty entries.");
      }

      output.push_back(current_parameters);
    } else {
      ilike::stop("List of initial values must be a list (over chains) of "
                 "lists, each of which contain the initial parameters.");
    }
  }

  return output;
}

Parameters make_algorithm_parameters(const Rcpp::List &algorithm_parameter_list) {

  return list_to_parameters(algorithm_parameter_list);
}


// (dev/plan.md 3.20, S3) an algorithm whose particles vary a parameter of an
// unnormalised distribution's normaliser would weight them without Z
static void refuse_unknown_normaliser(const RecipeValue &model, const std::string &algorithm)
{
  if (!model.contains("unnormalised_parameters"))
    return;
  std::vector<std::string> names = model["unnormalised_parameters"];
  std::string list;
  for (size_t i = 0; i < names.size(); ++i)
    list += (i ? ", " : "") + names[i];
  ilike::stop(algorithm + ": the parameter(s) " + list + " of an unnormalised distribution's normalising constant vary between "
       "particles, and the constant is not known, so the weights would be wrong. Fix them (as data or constants), "
       "or use MCMC with moves that do not change them; doubly intractable methods are planned.");
}

// (dev/algorithms/active-subspaces.md AS4) anneal = inside: the inner
// sampler's own factors are raised to the outer power. If one of them is
// itself an estimate (of 1/Z, a particle filter, a synthetic likelihood, …),
// the power would fall on that estimate, and a power of an unbiased estimate
// is not an unbiased estimate of the power: the intermediate targets would
// not be the tempered ones (only the last, at power 1, would be exact).
// Refused (an option for later: dev/future.md).
static void refuse_estimates_annealed_inside(const std::vector<LikelihoodEstimator *> &likelihood_estimators,
                                             const NestedSequence *nested, const std::string &method)
{
  if ((nested == NULL) || (nested->types.size() != 1) || !iequals(nested->types[0], "annealing"))
    return;
  for (LikelihoodEstimator *estimator : likelihood_estimators)
    if ((estimator != NULL) && estimator->value_is_estimated())
      ilike::stop("integrate … with " + method + "(…, anneal = inside): a term of the integrated variable is itself an estimate "
           "(for example of a normalising constant, 1/Z, or a particle filter or synthetic likelihood). With the power inside, "
           "that estimate would be raised to the power, and a power of an unbiased estimate is not an unbiased estimate of the "
           "power, so the intermediate targets would not be the tempered posteriors (only the final one would be exact). "
           "Use anneal = outside, the power on the whole estimate, which is exact in the same sense.");
}

ImportanceSampler *get_importance_sampler(
    RandomNumberGenerator *rng, Data *the_data, const RecipeValue &model,
    const RecipeValue &parameters, const Parameters &algorithm_parameters,
    size_t number_of_importance_points, bool parallel_in, size_t grain_size_in,
    const std::string &results_name_in, size_t *seed,
    std::deque<Data> &data_created_in_get_likelihood_estimators,
    std::deque<Data> &data_created_in_get_measurement_covariance_estimators,
    const NestedSequence *nested) {
  // (nested: an inner estimator of a factor, integrate u with is(…),
  // dev/plan.md 3.21 step (b): no message, no stored points, and the outer
  // sequences that change the factor in place of the inner model's own)
  refuse_unknown_normaliser(model, "Importance sampling");
  // (U9 R5: factors that may be negative are weighted by their absolute
  // values and the signs written with the points; evidence_result)
  // May need to alter for cases where the likelihood needs to be tuned
  // automatically (e.g. in ABC).

  // Check if the prior is the proposal: affects what llhd_estimators we
  // include.

  std::vector<LikelihoodEstimator *> likelihood_estimators;
  IndependentProposalKernel *proposal_in;
  bool proposal_is_evaluated_in;

  RecipeValue sequencer_info = get_smc_sequencer_info(model, parameters, RecipeValue::list());
  std::vector<std::string> sequencer_types = sequencer_info[0];
  std::vector<std::string> sequencer_variables = sequencer_info[1];
  std::vector<std::vector<double>> sequencer_schedules = sequencer_info[2];
  if (nested) {
    sequencer_types = nested->types;
    sequencer_variables = nested->variables;
    sequencer_schedules.assign(sequencer_types.size(), std::vector<double>());
  }

  std::vector<int> factors_affected_by_smc_sequence;
  if (sequencer_info.length() >= 5) {
    std::vector<int> factors_affected_by_smc_sequence_temp = sequencer_info[4];
    for (auto &k : factors_affected_by_smc_sequence_temp) k = k - 1;
    factors_affected_by_smc_sequence = factors_affected_by_smc_sequence_temp;
  }

  VectorIndex *without_cancelled_index = NULL;
  VectorIndex *without_priors_index = NULL;
  VectorIndex *full_index = NULL;
  CancellationPlan plan;

  if (model.contains("is_proposal")) {

    refuse_no_model(model, "Importance sampling"); // (C5170)
    refuse_prior_without_density(model, "Importance sampling from a proposal"); // (C4950)
    proposal_in = get_proposal(model, parameters, the_data);

    likelihood_estimators = get_likelihood_estimators(
        rng, seed, the_data, model, parameters, algorithm_parameters, KernelDeclaration(),
        sequencer_types, sequencer_variables, sequencer_schedules, proposal_in,
        without_cancelled_index, without_priors_index, full_index,
        plan, factors_affected_by_smc_sequence,
        data_created_in_get_likelihood_estimators,
        data_created_in_get_measurement_covariance_estimators);

    proposal_is_evaluated_in = plan.proposal_is_evaluated; // (dev/plan.md 3.20)
  } else {
    if (!nested)
      inform_once("No importance sampling proposal specified; using prior.");

    proposal_in = get_prior_as_simulate_only_proposal(model, parameters);
    refuse_intrinsic_prior_draws(model, proposal_in, "importance sampling", true);

    likelihood_estimators = get_likelihood_estimators(
        rng, seed, the_data, model, parameters, algorithm_parameters, prior_as_proposal(),
        sequencer_types, sequencer_variables, sequencer_schedules, proposal_in,
        without_cancelled_index, without_priors_index, full_index,
        plan, factors_affected_by_smc_sequence,
        data_created_in_get_likelihood_estimators,
        data_created_in_get_measurement_covariance_estimators);

    proposal_is_evaluated_in = plan.proposal_is_evaluated; // (dev/plan.md 3.20)
  }


  refuse_estimates_annealed_inside(likelihood_estimators, nested, "is");
  ImportanceSampler *sampler = new ImportanceSampler(
      rng, seed, the_data, algorithm_parameters, number_of_importance_points,
      "", likelihood_estimators, proposal_in, without_cancelled_index, proposal_is_evaluated_in, !nested,
      true, true, false, parallel_in, grain_size_in, "");
  if (nested && !nested->types.empty())
    sampler->set_follows_caller_target(true);
  if (!nested)
    apply_pareto_smoothing(sampler, model, false);
  return sampler;
}

// Output options set by the R wrappers as elements of the recipe.
static void apply_output_options(const RecipeValue &model, SMC *alg, const std::string &results_name) {
  if (model.contains("write_factor_output"))
    alg->set_write_factor_output((model["write_factor_output"]).as_bool());
  // (IF4, C421) the variables to write (store = c(...))
  if (model.contains("store_variables"))
    alg->set_stored_variables((model["store_variables"]).as_strings());
  // testing switch: never keep a generation in flat form (dev/plan.md 2.6a)
  if (model.contains("force_rich_generations"))
    alg->set_force_rich_generations((model["force_rich_generations"]).as_bool());
  // threads for parallel runs (set by the R wrappers from RcppParallel)
  if (model.contains("number_of_threads"))
    alg->set_number_of_threads(size_t((model["number_of_threads"]).as_double()));
  // progress bar for this run (not for inner estimators)
  if (model.contains("show_progress"))
    alg->set_show_progress((model["show_progress"]).as_bool(),
                           model.contains("progress_counts_iterations") &&
                           (model["progress_counts_iterations"]).as_bool());
  // waste-free SMC (SMC_with_MCMC only)
  if (model.contains("waste_free_chains"))
    alg->set_waste_free_chains(size_t((model["waste_free_chains"]).as_double()));
  // (C2320) set in R when grain_size is not given
  if (model.contains("waste_free_chunk_size"))
    alg->set_waste_free_chunk_size(size_t((model["waste_free_chunk_size"]).as_double()));
  // (DA4) the first generation from A points, each copied
  if (model.contains("initial_points"))
    alg->set_initial_points(size_t((model["initial_points"]).as_double()));
  // (dev/plan.md 3.21 (c5)) nothing is written without a results name: the
  // SMCs (this one and those inside its factors) then store only the final
  // states of their moves' chains
  alg->set_outputs_written(!results_name.empty());
  // (dev/plan.md 3.21 (c2')) SMC_with_MCMC(..., move_only_after_resampling = TRUE)
  if (model.contains("move_only_after_resampling") && (model["move_only_after_resampling"]).as_bool())
  {
    SMCMCMCMove* moves = dynamic_cast<SMCMCMCMove*>(alg);
    if (moves != NULL)
      moves->set_move_only_after_resampling(true);
  }
}

// (C570) Weights of points where the target was NaN are set to zero (log
// weight -inf) in the weight updates (nan_weights.h), which count them: once
// per run, say that it happened. (Not how often: a bisection for the next
// target reweights the same generation at every trial value, so the count is
// of weights computed, not of points.) Reset before each run, so that a count
// left by a run that stopped with an error is not reported by the next.
static void reset_nan_weight_count() {
  nan_weight_count() = 0;
}

static void warn_if_nan_weights() {
  if (nan_weight_count().exchange(0) > 0)
    ilike::warning("the target was NaN at some weighted points (in MCMC, a chain's starting point); they were given "
                  "weight zero, as if their density were zero. This is expected where a factor is NaN outside the "
                  "prior's support (a prior of -Inf plus NaN is NaN); anywhere else, a factor returning NaN is likely "
                  "an error in the model.");
}

// After a run with parallel = TRUE (dev/plan.md 2.6a, G4).
static void warn_if_parallel_refused(const SMC *alg) {
  if (alg->parallel_was_refused())
    ilike::warning("parallel = TRUE: part of this run was done sequentially, because "
                  "it was not on the chunked path or a factor estimates its likelihood "
                  "with an inner algorithm. The results are the same as a sequential run.");
}

// After an MCMC run: divergent nuts transitions after warm-up (3.18 item 9,
// C212), as Stan warns. A divergence means the leapfrog integrator broke down
// (the Hamiltonian error passed 1000), typically where the target curves
// sharply: the chain may not explore that region, so the estimates may be
// biased even though each transition is valid.
// (C415, C420) MCMC(…, thin, burn_in) beyond the number of iterations the run made
// stores nothing: write nothing, and say why (a termination need not know its
// number of iterations in advance, so this is found after the run)
static void write_mcmc_output(SMCOutput *output, const RecipeValue &model, const std::string &results_name)
{
  if (strcmp(results_name.c_str(), "") == 0)
    return;
  if (output->stored_nothing())
  {
    const size_t thin = model.contains("mcmc_thin") ? (model["mcmc_thin"]).as_size_t() : 1;
    const size_t burn_in = model.contains("mcmc_burn_in") ? (model["mcmc_burn_in"]).as_size_t() : 0;
    if (burn_in == 0)
      ilike::warning("MCMC: no iteration was stored, so no output was written: thin = " + std::to_string(thin) + " is larger than the number of "
                    "iterations the run made (every thin-th iteration is stored). Use a smaller thin, or run for longer.");
    else // (IF3, C420)
      ilike::warning("MCMC: no iteration was stored, so no output was written: burn_in + thin = " + std::to_string(burn_in) + " + " +
                    std::to_string(thin) + " is more than the number of iterations the run made (the first burn_in iterations are "
                    "not stored, then every thin-th). Use a smaller burn_in or thin, or run for longer.");
    return;
  }
  output->write(results_name.c_str());
}

// The chains whose last state has density zero under the target. A chain with
// an accept step never moves from positive density to zero, so such a chain
// has been nowhere else: it started there and every proposal was rejected, or
// it wandered over a flat region of zeros.
static size_t chains_at_zero(SMCOutput *output, const VectorIndex *index, size_t step, size_t &chains)
{
  size_t found = 0;
  chains = 0;
  if ((index == NULL) || output->stored_nothing())
    return 0;
  Particles &last = output->back();
  if (last.is_flat())
  {
    // (chains kept as numbers: the target at each one's last state)
    const arma::colvec &targets = last.adaptive_previous_targets;
    for (size_t i = 0; i < targets.n_elem; i = i + step)
    {
      chains = chains + 1;
      if (targets[i] == -arma::datum::inf)
        found = found + 1;
    }
    return found;
  }
  for (size_t i = 0; i < last.size(); i = i + step)
  {
    chains = chains + 1;
    // (the values the factors hold: evaluating here would run an inner
    // algorithm again on a finished run)
    VectorFactorVariables* held = dynamic_cast<VectorFactorVariables*>(last[i]->back().factor_variables.get());
    if (held == NULL)
      continue;
    for (auto f = index->begin(); f != index->end(); ++f)
    {
      const LikelihoodEstimatorOutput* factor = held->get_output(*f);
      if ((factor != NULL) && (factor->log_likelihood == -arma::datum::inf))
      {
        found = found + 1;
        break;
      }
    }
  }
  return found;
}

// (C212) MCMC: the transitions after warm-up. (C212 loose end) SMC with MCMC
// moves: the moves of the last generation, those that made the final sample
// (count_divergences reads the last generation only); divergences in earlier
// generations, while the tempered target and the tuning change, are common
// and not reported.
static void warn_if_divergent(const SMCOutput *output, bool smc = false) {
  // (C521, dev/algorithms/pdmp.md W1-4) zig_zag and bps: a proposed event
  // time where the rate passed its bound makes that thinning inexact
  size_t violations = 0;
  output->count_bound_violations(violations);
  if (violations > 0)
    ilike::warning("zig_zag, bps or boomerang: the event rate passed its bound at " + std::to_string(violations) + " proposed event time" +
                  std::string(violations == 1 ? "" : "s") + std::string(smc ? " in the moves of the last SMC generation" : " after warm-up") +
                  ", so the process there was not simulated exactly. Try a shorter t_max, a larger safety, or bound = user(…). "
                  "See column bound_violations of " + std::string(smc ? "load_smc_diagnostics()." : "load_mcmc_diagnostics()."));
  size_t divergent = 0, iterations = 0;
  output->count_divergences(divergent, iterations);
  if (divergent == 0)
    return;
  // (C1030) in SMC the count is of every transition of the last generation's
  // moves, as in MCMC every transition after warm-up (thinned ones included),
  // while the diagnostics hold the stored states only: since C1025 each
  // particle's final state, so its move's last transition
  std::string counted = smc ? " transitions in the moves of the last SMC generation were divergent (load_smc_diagnostics() has "
                              "the last transition of each particle's move). The particles"
                            : " transitions after warm-up were divergent. The chain";
  ilike::warning("hmc or nuts: " + std::to_string(divergent) + " of " + std::to_string(iterations) + counted +
                " may miss regions of high curvature: try a smaller step, a transform, or reparameterising "
                "the model. See " + std::string(smc ? "load_smc_diagnostics()." : "load_mcmc_diagnostics()."));
}

// (dev/plan.md 3.22 U9 R5) the value IS and SMC return: the log evidence, as
// before; for a run whose factor estimates may be negative, log |Zhat| with
// Zhat = exp(log_likelihood) * mean_sign the estimate of the true model's
// evidence (log_likelihood is that of the absolute-value target), with
// attributes sign and mean_sign
static Rcpp::NumericVector evidence_result(const SMCOutput* output)
{
  Rcpp::NumericVector result(1);
  double mean_sign = 1.0;
  if (!output->weighted_mean_sign(mean_sign))
  {
    result[0] = output->log_likelihood;
    return result;
  }
  result[0] = output->log_likelihood + std::log(std::abs(mean_sign));
  double sign = (mean_sign > 0.0) ? 1.0 : ((mean_sign < 0.0) ? -1.0 : 0.0);
  result.attr("sign") = sign;
  result.attr("mean_sign") = mean_sign;
  if (!(mean_sign > 0.0))
    ilike::warning("The signed estimate of the evidence is not positive (weighted mean sign " + std::to_string(mean_sign) +
                  "): its log absolute value is returned, with attribute sign. More particles or a more precise estimate of 1/Z keep the signs positive.");
  return result;
}

// (LW, dev/algorithms/smc.md) Lee & Whiteley's estimate of var(Zhat)/Z^2
// from the run (SMCOutput::terminate), as attributes: "relative_variance",
// "distinct_ancestors" (the distinct first-generation ancestors of the final
// particles) and, where it applies, a short "variance_note". The estimate is
// exact under multinomial resampling (Lee & Whiteley 2018, Thm 1; checked
// also with ESS-triggered resampling and waste-free chains), but far too
// small under the lower-variance schemes, which rarely give two particles
// one parent (LW "Checks on implementing"): after any resampling by another
// scheme it is NA, with a note (owner, LW-Q5 (a)). Signed runs are left out
// (their estimate would carry the signs).
static void add_variance_results(Rcpp::NumericVector &result, const SMC* alg, const SMCOutput* output)
{
  double value = arma::datum::nan;
  size_t distinct = 0;
  if (result.hasAttribute("sign") || !output->relative_variance(value, distinct))
    return;
  bool multinomial = (alg->get_resampling_scheme() == ResamplingScheme::multinomial);
  // (waste-free chains draw their starting points by the run's scheme too;
  // correlated filters resample systematically)
  if (alg->sorted_resampling())
    multinomial = false;
  std::vector<std::string> notes;
  if ((output->resamplings > 0) && !multinomial)
  {
    value = NA_REAL;
    notes.push_back("relative_variance is NA: it is valid only with multinomial resampling (resampling_scheme = multinomial), "
                    "and much too small with other schemes");
  }
  else
  {
    if ((output->resamplings > 0) && (output->resamplings < output->eves_of))
      notes.push_back("the particles were resampled at some steps only: the estimate's theory assumes resampling at every step "
                      "(it was accurate in checks with resampling = ess(...))");
    if (distinct == 1)
      notes.push_back("every final particle descends from one initial particle, so relative_variance is 1 whatever the run "
                      "(use more particles)");
  }
  result.attr("relative_variance") = value;
  result.attr("distinct_ancestors") = double(distinct);
  if (!notes.empty())
  {
    std::string note;
    for (size_t k = 0; k < notes.size(); ++k)
      note += ((k > 0) ? "; " : "") + notes[k];
    result.attr("variance_note") = note + ".";
  }
}

// (dev/algorithms/smc.md MIS-1) after a run whose importance proposal is a
// mixture: attributes "components" (each component's count in the last
// generation, its share of the normalised weight, and its contribution to
// the log evidence) and "relative_variance" (an estimate of var(Zhat)/Z^2
// from the run: with stratified labels the within-component form
// sum_j n_j var_j(W), else (N sum W^2 - 1)/(N - 1); the iid form also when a
// component has fewer than two points). Runs with any other proposal get
// nothing (and pay nothing). (MIS-2) After an SMC run, components only: the
// last generation's shares by the label each particle carries from its first
// draw (moves leave the label alone); relative_variance's formulas are those
// of importance sampling, so it is left out (a run's own estimate after
// resampling is the separate Lee-Whiteley item).
static void add_mixture_results(Rcpp::NumericVector &result, const SMC* alg, SMCOutput* output,
                                bool importance_sampling = true)
{
  const MixtureProposalKernel* mixture = dynamic_cast<const MixtureProposalKernel*>(alg->get_importance_proposal());
  if ((mixture == NULL) || (output->number_of_stored_generations() == 0))
    return;
  Particles &generation = output->back();
  arma::colvec labels;
  try
  {
    // (MIS-2) a generation made by MCMC moves in flat form keeps every
    // stored chain state; each particle's own point is its chain's final one
    if (generation.is_flat() && (generation.flat_final_points.size() > 0))
      labels = generation.flat_final_points.matrix_of({mixture->get_label_name()}).col(0);
    else
      labels = generation.get_most_recent_matrix_particles({mixture->get_label_name()}).col(0);
  }
  catch (...)
  {
    return; // (the label was not kept: store = … left it out)
  }
  const size_t N = labels.n_elem;
  const size_t J = mixture->number_of_components();
  if ((N == 0) || (generation.normalised_log_weights.n_elem != N))
    return;
  arma::colvec W = arma::exp(generation.normalised_log_weights);
  arma::colvec counts(J, arma::fill::zeros), shares(J, arma::fill::zeros);
  std::vector<std::vector<double>> by_component(J);
  for (size_t i = 0; i < N; ++i)
  {
    size_t j = size_t(labels[i]) - 1;
    if (j >= J)
      continue;
    counts[j] += 1.0;
    shares[j] += W[i];
    by_component[j].push_back(W[i]);
  }
  double relative_variance = (double(N)*arma::accu(arma::square(W)) - 1.0)/double(N - 1);
  bool all_estimable = true;
  for (size_t j = 0; j < J; ++j)
    if (counts[j] == 1.0)
      all_estimable = false;
  if (mixture->stratified_allocation() && all_estimable && (N > 1))
  {
    relative_variance = 0.0;
    for (size_t j = 0; j < J; ++j)
      if (counts[j] >= 2.0)
        relative_variance += counts[j]*arma::var(arma::colvec(by_component[j]));
  }
  arma::colvec log_contribution = result[0] + arma::log(shares);
  Rcpp::IntegerVector component(J);
  for (size_t j = 0; j < J; ++j)
    component[j] = int(j + 1);
  Rcpp::DataFrame components = Rcpp::DataFrame::create(Rcpp::Named("component") = component,
                                                        Rcpp::Named("count") = Rcpp::NumericVector(counts.begin(), counts.end()),
                                                        Rcpp::Named("share") = Rcpp::NumericVector(shares.begin(), shares.end()),
                                                        Rcpp::Named("log_contribution") = Rcpp::NumericVector(log_contribution.begin(), log_contribution.end()));
  result.attr("components") = components;
  if (importance_sampling)
    result.attr("relative_variance") = relative_variance;
}

// [[Rcpp::export]]
Rcpp::NumericVector do_importance_sampler(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                             const Rcpp::List &algorithm_parameter_list_R,
                             size_t number_of_importance_points,
                             bool parallel_in, size_t grain_size_in,
                             const std::string &results_name_in, size_t seed) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);

  RandomNumberGenerator rng;
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_measurement_covariance_estimators;

  ImportanceSampler *alg = get_importance_sampler(
      &rng, &the_data, model, parameters, algorithm_parameters,
      number_of_importance_points, parallel_in, grain_size_in, results_name_in,
      &seed, data_created_in_get_likelihood_estimators,
      data_created_in_measurement_covariance_estimators);

  apply_output_options(model, alg, results_name_in);
  // nothing will be written: the factor outputs need not be kept
  if (strcmp(results_name_in.c_str(), "") == 0)
    alg->set_write_factor_output(false);

  // owned here, so that an interrupt (or an error) frees them (dev/plan.md 3.11)
  std::unique_ptr<SMC> alg_owner(alg);
  reset_nan_weight_count();
  // (dev/algorithms/smc.md MIS-5) iterations = T with adapt = means | amis:
  // T runs, the proposal adapted between them
  if (model.contains("is_iterations") && (model["is_iterations"].as_double() > 1.0)) {
    const RecipeValue iterated = run_iterated_importance_sampling(alg, model, results_name_in);
    warn_if_nan_weights();
    warn_if_parallel_refused(alg);
    return result_to_R(iterated);
  }
  check_section_keys(model, "IS");
  SMCOutput *output = alg->run();
  std::unique_ptr<SMCOutput> output_owner(output);
  warn_if_nan_weights();

  warn_if_parallel_refused(alg);

  if (strcmp(results_name_in.c_str(), "") != 0)
    output->write(results_name_in.c_str());

  Rcpp::NumericVector result = evidence_result(output);
  add_variance_results(result, alg, output); // (LW)
  add_mixture_results(result, alg, output); // (MIS-1)
  return result;
}

// (NS, NS-E) the results of the estimator kept beside the run (nested sampling,
// path sampling), which replaces the product estimate as the value (C2520)
static void add_estimator_results(Rcpp::NumericVector &result, const SMCMCMCMove *alg, const SMCOutput *output, const RecipeValue &model)
{
  // (NS) nested sampling: the evidence is the record's (the run's normalising
  // constant is the prior mass above the last level), with the weighted
  // posterior sample
  if (const NestedSamplingRecord* record = dynamic_cast<const NestedSamplingRecord*>(alg->get_estimator_record())) {
    result[0] = record->log_evidence();
    Rcpp::List points;
    for (const auto &variable : record->points) {
      const size_t n = variable.second.size();
      const size_t width = (n > 0) ? variable.second[0].n_elem : 0;
      arma::mat values(n, width);
      for (size_t i = 0; i < n; ++i)
        if (variable.second[i].n_elem == width)
          values.row(i) = variable.second[i];
      points[variable.first] = values;
    }
    result.attr("nested_sample") = Rcpp::List::create(Rcpp::Named("points") = points,
                                                      Rcpp::Named("log_weight") = Rcpp::wrap(record->log_weights),
                                                      Rcpp::Named("log_likelihood") = Rcpp::wrap(record->log_likelihoods),
                                                      Rcpp::Named("step") = Rcpp::wrap(record->steps));
    result.attr("levels") = Rcpp::wrap(record->levels);
    result.attr("log_prior_mass") = output->log_likelihood;
  }
  // (NS-E) path sampling: its estimate, with the product estimate
  if (const PathSamplingRecord* record = dynamic_cast<const PathSamplingRecord*>(alg->get_estimator_record())) {
    result.attr("log_evidence_product") = result[0];
    result.attr("log_evidence_start") = record->log_evidence_start();
    result[0] = record->log_evidence();
  }
  if (model.contains("smc_estimator") && (model["smc_estimator"].as_string() != "product"))
    result.attr("estimator") = model["smc_estimator"].as_string();
}

// (C2520) Values held for a whole run of IS (recipe$held_values) join a particle after
// its first draw. If the draw makes a held variable too, the others were
// drawn given another value of it, so the run would not condition on the
// value given: refused.
static void refuse_drawn_held_variables(const SMC *alg, const Parameters &held, const std::string &who)
{
  const std::vector<std::string> drawn = alg->variables_drawn_by_proposal(held);
  for (const std::string &name : held.get_vector_variables())
    if (std::find(drawn.begin(), drawn.end(), name) != drawn.end())
      ilike::stop(who + ": a value is held for " + name + ", but " + name + " is drawn from its prior (or by the proposal) with the "
           "other variables, so they would not be conditioned on the value given. To hold " + name + " at a value, give it in the "
           "data section (its density then counts in the evidence), or make it a constant (in the constants section, "
           "without a distribution).");
}

// [[Rcpp::export]]
Rcpp::NumericVector do_importance_sampler_with_fixed_params(
    const Rcpp::List &model_R, const Rcpp::List &parameters_R,
    const Rcpp::List &algorithm_parameter_list_R, const Rcpp::List &fixed_parameter_list,
    size_t number_of_importance_points, bool parallel_in, size_t grain_size_in,
    const std::string &results_name_in, size_t seed) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);

  RandomNumberGenerator rng;
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_measurement_covariance_estimators;

  ImportanceSampler *alg = get_importance_sampler(
      &rng, &the_data, model, parameters, algorithm_parameters,
      number_of_importance_points, parallel_in, grain_size_in, results_name_in,
      &seed, data_created_in_get_likelihood_estimators,
      data_created_in_measurement_covariance_estimators);

  apply_output_options(model, alg, results_name_in);

  // owned here, so that an interrupt (or an error) frees them (dev/plan.md 3.11)
  std::unique_ptr<SMC> alg_owner(alg);
  reset_nan_weight_count();
  const Parameters held = list_to_parameters(fixed_parameter_list);
  refuse_drawn_held_variables(alg, held, "IS");
  check_section_keys(model, "IS");
  SMCOutput *output = alg->run(held);
  std::unique_ptr<SMCOutput> output_owner(output);
  warn_if_nan_weights();

  warn_if_parallel_refused(alg);

  if (strcmp(results_name_in.c_str(), "") != 0)
    output->write(results_name_in.c_str());

  Rcpp::NumericVector result = evidence_result(output);
  add_variance_results(result, alg, output); // (LW)
  add_mixture_results(result, alg, output); // (MIS-1)
  return result;
}

static std::map<std::string, std::shared_ptr<SubspaceBasis>> make_subspaces(const RecipeValue &model);

// (dev/algorithms/active-subspaces.md AS13) the subspaces of an MCMC algorithm
// section: fixed for the chain, estimated once from the likelihood's
// gradients at `draws` draws from the variable's prior (estimate = prior,
// draws = n) before the first move, as an SMC's prior subspace is
static std::map<std::string, std::shared_ptr<SubspaceBasis>> make_mcmc_subspaces(const RecipeValue &model)
{
  if (!model.contains("subspaces") || model["subspaces"].is_null())
    return std::map<std::string, std::shared_ptr<SubspaceBasis>>();
  const RecipeValue &list = model["subspaces"];
  for (size_t k = 0; k < list.size(); ++k) {
    const RecipeValue &entry = list[k];
    const std::string who = "subspace " + entry["name"].as_string() + " = active_subspace(" + entry["variable"].as_string() + ", …)";
    if (entry["estimate"].as_string() == "adaptive")
      ilike::stop(who + ": in MCMC a subspace is estimated once, before the chain: estimate = prior, draws = n (estimate = adaptive is for SMC).");
    if (entry.contains("k_ess"))
      ilike::stop(who + ": k = ess(…) chooses k from an SMC's particles; in MCMC give k (a whole number, or a fraction of the eigenvalues' sum).");
    std::vector<double> k_spec = entry["k"];
    if (k_spec.size() != 1)
      ilike::stop(who + ": a schedule of k is for the targets of an SMC; in MCMC give one k.");
    if (!(entry["draws"].as_double() >= 1.0))
      ilike::stop(who + ": in MCMC the subspace is estimated from prior draws: give draws = n (e.g. draws = 1000).");
    if (!entry.contains("prior_mean"))
      ilike::stop(who + ": the prior draws need " + entry["variable"].as_string() + "'s prior to be a Gaussian known when compiling.");
  }
  return make_subspaces(model);
}

// (C3480) a starting value where the scale of its moves is infinite (a scale
// parameter at 0, moved by its log): no move could leave it, and an adaptor
// would stop on it later with an error about variances. The variables are
// those that every move changes on a transformed scale (moved_on_scale, from
// the compiler).
static void check_starts_on_scale(const RecipeValue &model, const std::vector<Parameters> &points)
{
  if (!model.contains("moved_on_scale") || model["moved_on_scale"].is_null())
    return;
  const RecipeValue &specs = model["moved_on_scale"];
  auto number = [](double x) { std::ostringstream text; text << x; return text.str(); };
  for (size_t s = 0; s < specs.size(); ++s)
  {
    const std::string v = specs[s]["variable"].as_string(), kind = specs[s]["kind"].as_string();
    const double lower = specs[s]["lower"].as_double(), upper = specs[s]["upper"].as_double();
    RecipeValue one = RecipeValue::list();
    one.push_back(specs[s]);
    std::unique_ptr<Transform> transform(transform_from_recipe(one));
    for (size_t chain = 0; chain < points.size(); ++chain)
    {
      const arma::mat* found = points[chain].find_vector(v);
      if (found == NULL)
        continue;
      Parameters point;
      const bool moving = specs[s].contains("limits"); // (engine.md TL) limits that need the other parameters
      if (moving)
      {
        bool all = true;
        if (specs[s].contains("reads"))
          for (const std::string &read : specs[s]["reads"].as_strings())
            all = all && (points[chain].find_vector(read) != NULL);
        if (!all)
          continue;
        point = points[chain];
      }
      else
        point[v] = *found;
      const Parameters scaled = transform->transform(point);
      const arma::mat* z = scaled.find_vector(v);
      if ((z == NULL) || z->is_finite())
        continue;
      const bool each = (kind == "log") || (kind == "lower") || (kind == "upper") || (kind == "logit");
      std::string where = v, value;
      if (each)
      {
        arma::uword k = 0;
        while (std::isfinite((*z)[k]))
          k = k + 1;
        if (found->n_elem > 1)
          where += (found->n_cols > 1) ? "[" + std::to_string(k % found->n_rows + 1) + ", " + std::to_string(k / found->n_rows + 1) + "]"
                                       : "[" + std::to_string(k + 1) + "]";
        value = " = " + number((*found)[k]);
      }
      std::string here;
      if (moving)
      {
        arma::uword k = 0;
        while ((k + 1 < z->n_elem) && std::isfinite((*z)[k]))
          k = k + 1;
        if (!each)
          value = "[" + std::to_string(k + 1) + "] = " + number((*found)[k]);
        const std::pair<double, double> limits = transform->limits_at(v, point, k);
        here = !(limits.first < limits.second) ? "its lower limit " + number(limits.first) + " is not below its upper limit " + number(limits.second) + " at this start"
             : ((limits.second == arma::datum::inf) ? "above " + number(limits.first)
                : ((limits.first == -arma::datum::inf) ? "below " + number(limits.second)
                   : "between " + number(limits.first) + " and " + number(limits.second))) +
               (specs[s].contains("reads") ? ", its limits at this start" : "");
      }
      const std::string inside = moving ? here
                               : (kind == "log") ? "above 0"
                               : (kind == "lower") ? "above " + number(lower)
                               : (kind == "upper") ? "below " + number(upper)
                               : (kind == "logit") ? "between " + number(lower) + " and " + number(upper)
                               : (kind == "simplex") ? "positive numbers that sum to 1"
                               : (kind == "simplex_rows") ? "rows of positive numbers that sum to 1"
                               : (kind == "ordered") ? "increasing values, strictly within any limits"
                               : (kind == "corr") ? "a positive definite correlation matrix" : "a positive definite matrix";
      ilike::stop("initial_values (chain " + std::to_string(chain + 1) + "): " + where + value + ", but it has to start strictly inside its limits (" +
           inside + "). Its moves work on a transformed scale, which is infinite or undefined there, so the chain could never leave this point.");
    }
  }
}

// [[Rcpp::export]]
void do_mcmc(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
             const Rcpp::List &algorithm_parameter_list_R, const Rcpp::List &initial_values,
             const Rcpp::List &mcmc_termination_method_R,
             const Rcpp::List &mcmc_weights_method_R, size_t number_of_chains,
             bool parallel_in, size_t grain_size_in,
             const std::string &results_name_in, size_t seed) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);
  RecipeValue mcmc_termination_method = recipe_from_R(mcmc_termination_method_R);
  RecipeValue mcmc_weights_method = recipe_from_R(mcmc_weights_method_R);

  // could specify with mhproposalkernels
  // if more than one, need to specify type of sweep
  // for each need to specify if g, m or mh proposal, also which factors
  // involved

  // either use initial values list if supplied, else use prior

  // ilike:: includes any of the options we have made

  RandomNumberGenerator rng;
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;

  // May need to alter for cases where the likelihood needs to be tuned
  // automatically (e.g. in ABC).

  // Check if the prior is the proposal: affects what llhd_estimators we
  // include.

  // (path-sampling.md PS-2) path_sampling(method = "mcmc"): the section's
  // annealed factors held at one power for the whole run (set below)
  const RecipeValue held_annealing = model.contains("ilike_held_annealing") ? model["ilike_held_annealing"] : RecipeValue::list();
  RecipeValue sequencer_info = get_smc_sequencer_info(model, parameters, held_annealing);
  std::vector<std::string> sequencer_types = sequencer_info[0];
  std::vector<std::string> sequencer_variables = sequencer_info[1];
  std::vector<std::vector<double>> sequencer_schedules = sequencer_info[2];

  std::vector<int> factors_affected_by_smc_sequence;
  if (sequencer_info.length() >= 5) {
    std::vector<int> factors_affected_by_smc_sequence_temp = sequencer_info[4];
    for (auto &k : factors_affected_by_smc_sequence_temp) k = k - 1;
    factors_affected_by_smc_sequence = factors_affected_by_smc_sequence_temp;
  }

  VectorIndex *without_cancelled_index = NULL;
  VectorIndex *without_priors_index = NULL;
  VectorIndex *full_index = NULL;
  CancellationPlan plan;

  // (AS13) the algorithm's subspaces, read by its factors (the points' prior
  // correction) and its moves
  std::map<std::string, std::shared_ptr<SubspaceBasis>> subspaces = make_mcmc_subspaces(model);
  struct ClearBuildingSubspaces { ~ClearBuildingSubspaces() { set_building_subspaces(NULL); } } clear_building_subspaces;
  set_building_subspaces(subspaces.empty() ? NULL : &subspaces);
  // (mcmc-kernels.md BA-3) the coins of bernoulli_factory(sbi(…)) factors,
  // made with the factors and handed to the moves
  BuildingCoins building_coins;
  struct ClearBuildingCoins { ~ClearBuildingCoins() { set_building_coins(NULL); } } clear_building_coins;
  set_building_coins(&building_coins);
  // (C3410) (without the factors the path would start at an importance
  // proposal, which there is none of here: this crashed)
  if (model.contains("ilike_held_annealing") && !sequencer_types.empty() && factors_affected_by_smc_sequence.empty() &&
      (iequals(sequencer_types[0], "annealing") || iequals(sequencer_types[0], "tempering")))
    ilike::stop("sequence = annealing(…): with this algorithm, list the factors to anneal, factors = […] (the likelihood's, for a path from the prior to the posterior).");
  refuse_no_model(model, "MCMC()"); // (C5170)
  refuse_prior_without_density(model, "MCMC()"); // (C4950)
  std::vector<LikelihoodEstimator *> likelihood_estimators;
  likelihood_estimators = get_likelihood_estimators(
      &rng, &seed, &the_data, model, parameters, algorithm_parameters, KernelDeclaration(),
      sequencer_types, sequencer_variables, sequencer_schedules, NULL,
      without_cancelled_index, without_priors_index, full_index, plan,
      factors_affected_by_smc_sequence,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);
  if (model.contains("ilike_held_constant_power"))
  {
    const double held_power = model["ilike_held_constant_power"].as_double();
    for (LikelihoodEstimator* estimator : likelihood_estimators)
      if (AnnealedLikelihoodEstimator* annealed = dynamic_cast<AnnealedLikelihoodEstimator*>(estimator))
        annealed->hold_at(held_power);
  }
  else if (model.contains("ilike_held_annealing"))
  {
    // (path-sampling.md PS-12) the power held in each chain's particle (a move
    // may change it: simulated tempering); the SMC wrapper of plain MCMC must
    // then not weight from summaries, which read the power from its sequence
    for (LikelihoodEstimator* estimator : likelihood_estimators)
      if (AnnealedLikelihoodEstimator* annealed = dynamic_cast<AnnealedLikelihoodEstimator*>(estimator))
        annealed->hold_in_particles();
  }

  // (C3410) at one power, or at the particle's: a move's bridges too
  RecipeValue moves_model = with_held_sequence(model, plan, sequencer_types, sequencer_variables);
  if (model.contains("ilike_held_constant_power") && !sequencer_types.empty())
    moves_model.set("ilike_held_constant", model["ilike_held_constant_power"]);
  MCMC *the_mcmc =
      make_mcmc(with_appended_factors(moves_model, plan), parameters, &the_data, mcmc_termination_method,
                mcmc_weights_method, full_index, likelihood_estimators);
  set_building_subspaces(NULL);
  set_building_coins(NULL);

  SMCMCMCMove *alg;

  if (initial_values.size() == 0) {

    // no initial values: the chains start at independent draws from the
    // recipe's is_proposal if it has one, otherwise from the prior
    IndependentProposalKernel *proposal_in =
        model.contains("is_proposal")
            ? get_proposal(model, parameters, &the_data)
            : get_prior_as_proposal(model, parameters);

    alg = new SMCMCMCMove(
        &rng, &seed, &the_data, algorithm_parameters, number_of_chains, 2, 2,
        the_mcmc, likelihood_estimators, proposal_in, without_cancelled_index,
        full_index, true, parallel_in, grain_size_in, "");
  } else {
    std::vector<Parameters> initial_points =
        make_initial_points(initial_values);
    check_starts_on_scale(model, initial_points);

    arma::colvec log_probabilities_of_initial_values(initial_points.size());

    alg = new SMCMCMCMove(&rng, &seed, &the_data, algorithm_parameters, 2, 2,
                          the_mcmc, likelihood_estimators, initial_points,
                          log_probabilities_of_initial_values,
                          without_cancelled_index, full_index, true,
                          parallel_in, grain_size_in, "");
  }

  apply_output_options(model, alg, results_name_in);
  alg->set_chains_only(true); // (MCMC: chains, not particles to tune from; C224)
  alg->set_field_starts(read_field_starts(model)); // (L1)
  // (path-sampling.md PS-12) a power held in each chain's particle: rich
  // generations (the flat form restores factors from summaries, which read
  // the power from the sequence's values)
  if (model.contains("ilike_held_annealing") && !model.contains("ilike_held_constant_power"))
    alg->set_force_rich_generations(true);
  // (AS13) estimated once, before the first move (SMCMCMCMove::estimate_subspaces)
  if (!subspaces.empty()) {
    if (without_priors_index == NULL)
      ilike::stop("subspace: the model's likelihood factors are not known.");
    alg->set_subspaces(subspaces, without_priors_index->duplicate(), "");
    // (AS13) a subspace of the points T of integrate … with is(…, as = T):
    // its integrated factor gives the per-point gradients (as in SMC, AS11)
    for (auto &kv : subspaces)
      if (kv.second->points() > 0) {
        const std::string &T = kv.second->get_variable();
        ImportanceSampler* sampler = NULL;
        for (LikelihoodEstimator* estimator : likelihood_estimators)
          if (ImportanceSampler* candidate = dynamic_cast<ImportanceSampler*>(estimator))
            if (candidate->has_points_variable() && (candidate->get_points_variable() == T))
              sampler = candidate;
        if (sampler == NULL)
          ilike::stop("subspace " + kv.first + " = active_subspace(" + T + ", …): " + T + " is not the points of an integrate … with is(…, as = " + T + ").");
        alg->add_prior_points_subspace(kv.second, sampler);
      }
    // the other variables' values for the prior draws: a draw from the
    // chains' start (its own generator: the chains' draws are unchanged) or
    // the first initial value
    Parameters template_parameters;
    if (initial_values.size() == 0) {
      RandomNumberGenerator template_rng;
      template_rng.seed(seed);
      IndependentProposalKernel *start = model.contains("is_proposal") ? get_proposal(model, parameters, &the_data)
                                                                       : get_prior_as_proposal(model, parameters);
      std::unique_ptr<IndependentProposalKernel> start_owner(start);
      template_parameters = start->independent_simulate(template_rng);
    } else
      template_parameters = make_initial_points(initial_values)[0];
    alg->estimate_subspaces_before_run(template_parameters);
  }

  // owned here, so that an interrupt (or an error) frees them (dev/plan.md 3.11)
  std::unique_ptr<SMC> alg_owner(alg);
  reset_nan_weight_count();
  check_section_keys(model, "MCMC");
  SMCOutput *output = alg->run();
  std::unique_ptr<SMCOutput> output_owner(output);
  warn_if_nan_weights();

  warn_if_parallel_refused(alg);
  warn_if_divergent(output);

  write_mcmc_output(output, model, results_name_in);

  size_t chains = 0;
  const size_t stuck = chains_at_zero(output, full_index, 1, chains);
  if (stuck > 0)
    ilike::warning("MCMC: " + std::to_string(stuck) + " of " + std::to_string(chains) + (chains == 1 ? " chain" : " chains") + " ended at a point where the "
                  "target's density is zero, so it has not reached the posterior and its states are not draws from it. Start nearer the data "
                  "(initial_values), use larger steps, or, for ABC, a larger tolerance.");
  delete full_index; // MCMC moves keep their own copies of it
}

// (unbiased MCMC, dev/algorithms/unbiased-mcmc.md UM-1, UM-8.1) pairs of
// chains, each pair run as a lagged coupled pair to time length; the chains
// are written as MCMC's (pair i's X as chain 2i - 1 and its Y as chain 2i),
// with their starting states. Returns the meeting times, by pair (NA for a
// pair stopped at the cap, UM-12; cap 0: none).
// [[Rcpp::export]]
Rcpp::IntegerVector do_unbiased_mcmc(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                                     const Rcpp::List &algorithm_parameter_list_R, const Rcpp::List &initial_values,
                                     const Rcpp::List &mcmc_termination_method_R,
                                     const Rcpp::List &mcmc_weights_method_R, size_t number_of_pairs,
                                     size_t length, size_t lag,
                                     const std::vector<std::string> &unmoved_variables,
                                     size_t cap,
                                     bool parallel_in, size_t grain_size_in,
                                     const std::string &results_name_in, size_t seed) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);
  RecipeValue mcmc_termination_method = recipe_from_R(mcmc_termination_method_R);
  RecipeValue mcmc_weights_method = recipe_from_R(mcmc_weights_method_R);
  if (number_of_pairs < 1)
    ilike::stop("unbiased_MCMC: pairs is at least 1.");
  if (model.contains("subspaces") && !model["subspaces"].is_null() && (model["subspaces"].size() > 0))
    ilike::stop("unbiased_MCMC: subspaces are not available in unbiased MCMC yet.");

  RandomNumberGenerator rng;
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;

  // (UM-28) a section's annealing (sequence = annealing(power, …, factors =
  // […])), passed by unbiased_MCMC: its factors raised to the power each
  // chain holds in its parameters (its starting value of the sequence's
  // variable, which no move changes), as SMC's annealing raises them to the
  // power of its current target; none otherwise
  const RecipeValue annealing = model.contains("ilike_held_annealing") ? model["ilike_held_annealing"] : RecipeValue::list();
  RecipeValue sequencer_info = get_smc_sequencer_info(model, parameters, annealing);
  std::vector<std::string> sequencer_types = sequencer_info[0];
  std::vector<std::string> sequencer_variables = sequencer_info[1];
  std::vector<std::vector<double>> sequencer_schedules = sequencer_info[2];
  std::vector<int> factors_affected_by_smc_sequence;
  if (sequencer_info.length() >= 5) {
    std::vector<int> factors_affected_by_smc_sequence_temp = sequencer_info[4];
    for (auto &k : factors_affected_by_smc_sequence_temp) k = k - 1;
    factors_affected_by_smc_sequence = factors_affected_by_smc_sequence_temp;
  }

  VectorIndex *without_cancelled_index = NULL;
  VectorIndex *without_priors_index = NULL;
  VectorIndex *full_index = NULL;
  CancellationPlan plan;

  BuildingCoins building_coins;
  struct ClearBuildingCoins { ~ClearBuildingCoins() { set_building_coins(NULL); } } clear_building_coins;
  set_building_coins(&building_coins);
  // (C3410) (without the factors the path would start at an importance
  // proposal, which there is none of here: this crashed)
  if (model.contains("ilike_held_annealing") && !sequencer_types.empty() && factors_affected_by_smc_sequence.empty() &&
      (iequals(sequencer_types[0], "annealing") || iequals(sequencer_types[0], "tempering")))
    ilike::stop("sequence = annealing(…): with this algorithm, list the factors to anneal, factors = […] (the likelihood's, for a path from the prior to the posterior).");
  std::vector<LikelihoodEstimator *> likelihood_estimators;
  refuse_no_model(model, "unbiased_MCMC()"); // (C5170)
  refuse_prior_without_density(model, "unbiased_MCMC()"); // (C4950)
  likelihood_estimators = get_likelihood_estimators(
      &rng, &seed, &the_data, model, parameters, algorithm_parameters, KernelDeclaration(),
      sequencer_types, sequencer_variables, sequencer_schedules, NULL,
      without_cancelled_index, without_priors_index, full_index, plan,
      factors_affected_by_smc_sequence,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);

  MCMC *the_mcmc =
      make_mcmc(with_appended_factors(with_held_sequence(model, plan, sequencer_types, sequencer_variables), plan), parameters, &the_data, mcmc_termination_method,
                mcmc_weights_method, full_index, likelihood_estimators);
  set_building_coins(NULL);

  const size_t number_of_chains = 2*number_of_pairs;
  SMCMCMCMove *alg;
  if (initial_values.size() == 0) {
    // each chain of each pair starts at an independent draw from the
    // recipe's is_proposal if it has one, otherwise from the prior
    IndependentProposalKernel *proposal_in =
        model.contains("is_proposal")
            ? get_proposal(model, parameters, &the_data)
            : get_prior_as_proposal(model, parameters);
    alg = new SMCMCMCMove(
        &rng, &seed, &the_data, algorithm_parameters, number_of_chains, 2, 2,
        the_mcmc, likelihood_estimators, proposal_in, without_cancelled_index,
        full_index, true, parallel_in, grain_size_in, "");
  } else {
    std::vector<Parameters> initial_points = make_initial_points(initial_values);
    if (initial_points.size() != number_of_chains)
      ilike::stop("unbiased_MCMC: the initial values are one per chain (two per pair).");
    check_starts_on_scale(model, initial_points);
    arma::colvec log_probabilities_of_initial_values(initial_points.size());
    alg = new SMCMCMCMove(&rng, &seed, &the_data, algorithm_parameters, 2, 2,
                          the_mcmc, likelihood_estimators, initial_points,
                          log_probabilities_of_initial_values,
                          without_cancelled_index, full_index, true,
                          parallel_in, grain_size_in, "");
  }
  // owned here, so that an interrupt (or an error) frees them (dev/plan.md 3.11)
  std::unique_ptr<SMC> alg_owner(alg);

  apply_output_options(model, alg, results_name_in);
  alg->set_chains_only(true);
  alg->set_field_starts(read_field_starts(model));
  alg->set_coupled_pairs(length, lag, unmoved_variables, cap);
  // (UM-38) tau = 1 possible
  if (model.contains("ilike_tau_one") && model["ilike_tau_one"].as_bool())
    the_mcmc->set_tau_one(true);

  reset_nan_weight_count();
  check_section_keys(model, "unbiased_MCMC");
  SMCOutput *output = alg->run();
  std::unique_ptr<SMCOutput> output_owner(output);
  warn_if_nan_weights();
  warn_if_parallel_refused(alg);

  if (strcmp(results_name_in.c_str(), "") != 0)
    output->write(results_name_in.c_str());

  // (UM-12) a pair stopped at the cap has no meeting time: NA
  const std::vector<size_t> &meeting_times = alg->get_meeting_times();
  const std::vector<bool> &met = alg->get_pairs_met();
  Rcpp::IntegerVector result(meeting_times.size());
  for (size_t p = 0; p < meeting_times.size(); ++p)
    result[p] = ((p < met.size()) && !met[p]) ? NA_INTEGER : int(meeting_times[p]);
  size_t pairs = 0;
  const size_t stuck = chains_at_zero(output, full_index, 2, pairs);
  if (stuck > 0)
    ilike::warning("unbiased_MCMC: " + std::to_string(stuck) + " of " + std::to_string(pairs) + (pairs == 1 ? " pair" : " pairs") + " ended at a point where the "
                  "target's density is zero, so they have not reached the posterior. Two chains that start at the same such point and never move "
                  "count as having met, and the estimate is then the starting point, with a standard error of 0. Start nearer the data "
                  "(initial_values), use larger steps, or, for ABC, a larger tolerance.");
  delete full_index; // MCMC moves keep their own copies of it
  return result;
}

// (dev/algorithms/active-subspaces.md R2a) the subspaces declared in an
// algorithm section (subspace s = active_subspace(theta, …)), made before its
// factors and moves, which read them; shared by SMC and (AS13) MCMC
static std::map<std::string, std::shared_ptr<SubspaceBasis>> make_subspaces(const RecipeValue &model)
{
  std::map<std::string, std::shared_ptr<SubspaceBasis>> subspaces;
  if (!model.contains("subspaces") || model["subspaces"].is_null())
    return subspaces;
  const RecipeValue &list = model["subspaces"];
  for (size_t k = 0; k < list.size(); ++k) {
    const RecipeValue &entry = list[k];
    std::vector<double> k_spec = entry["k"];
    bool gaussian = entry.contains("prior_mean");
    arma::colvec prior_mean;
    arma::mat prior_covariance;
    if (gaussian) {
      std::vector<double> mean = entry["prior_mean"];
      std::vector<double> covariance = entry["prior_covariance"];
      prior_mean = arma::colvec(mean);
      prior_covariance = arma::reshape(arma::colvec(covariance), mean.size(), mean.size());
    }
    const std::string name = entry["name"].as_string();
    subspaces[name] = std::make_shared<SubspaceBasis>(name, entry["variable"].as_string(), k_spec,
                                                      entry["estimate"].as_string() == "adaptive",
                                                      size_t(entry["draws"].as_double()), prior_mean, prior_covariance, gaussian);
    // (AS9) k = ess(…)
    if (entry.contains("k_ess")) {
      const RecipeValue &ess = entry["k_ess"];
      SubspaceEssRule rule;
      rule.floor = ess["floor"].as_double();
      rule.particles = size_t(ess["particles"].as_double());
      rule.draws = size_t(ess["draws"].as_double());
      std::vector<double> grid = ess["grid"];
      for (double g : grid)
        rule.grid.push_back(size_t(g));
      rule.from_previous = (ess["from"].as_string() == "previous");
      subspaces[name]->set_ess_rule(rule);
    }
    // (AS7) a subspace of a points variable
    if (entry.contains("points"))
      subspaces[name]->set_points(size_t(entry["points"].as_double()));
  }
  return subspaces;
}

// adapt = ... on a move of an SMC section with an accept step: each particle's
// chain starts to adapt afresh at every step, from the few states it has
// visited, and while it adapts it does not leave the target unchanged: with
// am() and scaled_am() the evidence was wrong by up to 0.13 in its log on five
// Gaussian observations. Refused (owner, 2026-12-27); the same section runs
// with MCMC(). inside_a_move: the path of an MCMC move (annealed, a jump with
// bridges, conditional_smc) whose kernel adapts in the chain: a warning
static void refuse_chain_adaptation(const RecipeValue &model, bool inside_a_move)
{
  for (const std::string p : {"m", "mh", "imh"})
  {
    const std::string proposals = p + "_proposal";
    if (!model.contains(proposals) || !model[proposals].is_list())
      continue;
    for (size_t i = 0; i < model[proposals].size(); ++i)
    {
      const RecipeValue &entry = model[proposals][i];
      // (a move on elements holds its adaptor with them)
      const bool of_elements = entry.is_list() && entry.contains(p + "_elements") && entry[p + "_elements"].is_list() &&
                               entry[p + "_elements"].contains("adapt");
      if (!entry.is_list() || (!entry.contains(p + "_adaptor") && !entry.contains(p + "_adaptors") && !entry.contains("adapt_" + p + "_proposal") &&
                               !of_elements))
        continue;
      const std::string reason = "each particle's chain adapts from the beginning again at every step of the sequence, from the few states it "
        "visits there, and while it adapts it does not leave the target unchanged, so the estimate of the evidence is wrong, however many "
        "particles there are. ";
      if (!inside_a_move)
        ilike::stop("adapt = ... on a move of SMC is not available: " + reason + "Use smc_adapt = ... (such as gaussian()), which sets the move from all "
             "the particles before the step. adapt = ... is for MCMC(), which runs this section as it is.");
      ilike::warning("adapt = ... on a move used as the kernel of a path inside another move: " + reason + "Name a move without adapt as the kernel.");
      return;
    }
  }
}

SMCMCMCMove *get_smc_mcmc_move(
    RandomNumberGenerator *rng, Data *the_data, const RecipeValue &model,
    const RecipeValue &parameters, const Parameters &algorithm_parameters,
    size_t number_of_particles, const RecipeValue &mcmc_termination_method,
    const RecipeValue &mcmc_weights_method, const RecipeValue &smc_sequencer_method,
    const RecipeValue &adaptive_target_method, const RecipeValue &smc_termination_method,
    size_t smc_iterations_to_store, bool write_to_file_at_each_iteration,
    bool parallel_in, size_t grain_size_in, const std::string &results_name_in,
    size_t *seed, std::deque<Data> &data_created_in_get_likelihood_estimators,
    std::deque<Data> &data_created_in_get_measurement_covariance_estimators,
    const NestedSequence *nested) {
  // (nested: the inner SMC of integrate u with smc(…), dev/plan.md 3.21 (c1):
  // no message; with outer sequences, (c2): it follows the outer target, its
  // sequence variable the outer one, its factors changing with it)
  refuse_unknown_normaliser(model, "SMC");
  // (TW-S3) MCMC moves cannot be twisted (their rejection makes K(psi)
  // intractable), and this sampler's weight assumes they leave the target invariant
  if (model.contains("twisting"))
    ilike::stop("SMC with MCMC moves (weighting = invariant): twisting is not available (an MCMC kernel cannot be twisted); "
         "use SMC() with weighting = backward and kernel = langevin(…) (controlled SMC, Heng et al.).");
  std::vector<LikelihoodEstimator *> likelihood_estimators;
  IndependentProposalKernel *proposal_in;
  bool proposal_is_evaluated_in;
  const bool follows = (nested != NULL) && !nested->types.empty();
  const bool given_start = smc_sequencer_method.contains("ilike_path_given_start") &&
                           smc_sequencer_method["ilike_path_given_start"].as_bool();

  RecipeValue sequencer_info;
  if (follows) {
    // (AS4) or the outer annealing (anneal = inside): the inner likelihood at
    // the outer power, the SMC^2 of the active subspace paper
    const bool annealing = (nested->types.size() == 1) && iequals(nested->types[0], "annealing");
    if ((nested->types.size() != 1) || !(iequals(nested->types[0], "parameter") || annealing))
      ilike::stop("integrate ... with smc(...): the outer SMC's sequence must be one parameter sequence (e.g. "
           "parameter(epsilon, ...)), or an annealing with anneal = inside, for the inner SMC to follow it.");
    // the outer variable, with a placeholder schedule (each output's targets
    // are set as it follows the outer ones: SMCMCMCMove::follow_from_start)
    sequencer_info = RecipeValue::list({std::vector<std::string>{annealing ? "annealing" : "parameter"},
                                        std::vector<std::string>{nested->variables[0]},
                                        std::vector<std::vector<double>>{annealing ? std::vector<double>{0.0, 1.0}
                                                                                   : std::vector<double>{arma::datum::inf}},
                                        size_t(100)});
  } else if (smc_sequencer_method.contains("ilike_path_schedule")) {
    // (dev/plan.md 3.22 U4) the inner SMC of an annealed path (SMCPath): one
    // schedule variable, given directly (a path on t, or an annealing power)
    std::vector<double> schedule = smc_sequencer_method["ilike_path_schedule"];
    sequencer_info = RecipeValue::list({std::vector<std::string>{smc_sequencer_method["ilike_path_type"].as_string()},
                                        std::vector<std::string>{smc_sequencer_method["ilike_path_variable"].as_string()},
                                        std::vector<std::vector<double>>{schedule},
                                        size_t(100),
                                        // the factors the path changes
                                        static_cast<std::vector<double>>(smc_sequencer_method["ilike_path_factors"])});
  } else {
    sequencer_info = get_smc_sequencer_info(model, parameters, smc_sequencer_method);
  }
  // (dev/plan.md 3.20, S2) data tempering's options
  DataTemperingOptions data_tempering;
  if (sequencer_info.length() >= 6) {
    std::vector<double> options = sequencer_info[5];
    data_tempering.random_order = (options[0] != 0.0);
    data_tempering.anneal = (options[1] != 0.0);
  }
  std::vector<std::string> sequencer_types = sequencer_info[0];
  std::vector<std::string> sequencer_variables = sequencer_info[1];
  std::vector<std::vector<double>> sequencer_schedules = sequencer_info[2];

  std::vector<int> factors_affected_by_smc_sequence;
  if (sequencer_info.length() >= 5) {
    std::vector<int> factors_affected_by_smc_sequence_temp = sequencer_info[4];
    for (auto &k : factors_affected_by_smc_sequence_temp) k = k - 1;
    factors_affected_by_smc_sequence = factors_affected_by_smc_sequence_temp;
  }

  // (dev/algorithms/active-subspaces.md R2a) the algorithm's subspaces: made
  // before its factors and moves, which read them (AS7: the correction factor
  // of a points variable)
  std::map<std::string, std::shared_ptr<SubspaceBasis>> subspaces;
  if (model.contains("subspaces") && !model["subspaces"].is_null()) {
    if (follows || (nested != NULL))
      ilike::stop("subspace s = active_subspace(…) goes in the algorithm section of an SMC on the model, not inside integrate.");
    subspaces = make_subspaces(model);
    // (AS13 step 3) AS-MwPG's conditional sampler on a subspace is checked in
    // MCMC only (an SMC's basis may change between its steps): refused until tested
    if (model.contains("mh_proposal") && !model["mh_proposal"].is_null())
      for (size_t j = 0; j < model["mh_proposal"].size(); ++j)
        if (model["mh_proposal"][j].is_list() && model["mh_proposal"][j].contains("conditional_smc") &&
            model["mh_proposal"][j]["conditional_smc"].contains("subspace"))
          ilike::stop("conditional_smc(…, subspace = …) is for MCMC (AS-MwPG); in an SMC algorithm it is not yet checked.");
  }
  // (AS13 step 3) a nested SMC with no subspaces of its own (an annealed or
  // conditional path built while the outer algorithm's moves are) keeps the
  // outer algorithm's, and gives them back when it is built
  const std::map<std::string, std::shared_ptr<SubspaceBasis>> *outer_subspaces = get_building_subspaces();
  struct RestoreBuildingSubspaces {
    const std::map<std::string, std::shared_ptr<SubspaceBasis>> *outer;
    ~RestoreBuildingSubspaces() { set_building_subspaces(outer); }
  } restore_building_subspaces{outer_subspaces};
  set_building_subspaces(!subspaces.empty() ? &subspaces : ((nested != NULL) ? outer_subspaces : NULL));

  VectorIndex *without_cancelled_index = NULL;
  VectorIndex *without_priors_index = NULL;
  VectorIndex *full_index = NULL;

  CancellationPlan plan;

  if (model.contains("order_of_mcmc") || model.contains("is_proposal"))
  {
    refuse_no_model(model, "SMC"); // (C5170)
    refuse_prior_without_density(model, "SMC with moves"); // (C4950)
  }
  if (model.contains("is_proposal")) {
    if (model.contains("tsmc") && !model["tsmc"].is_null())
      ilike::stop("sequence = models(…): the first generation is drawn from the first model's prior; an importance proposal is not written yet.");
    proposal_in = get_proposal(model, parameters, the_data);

    likelihood_estimators = get_likelihood_estimators(
        rng, seed, the_data, model, parameters, algorithm_parameters, KernelDeclaration(),
        sequencer_types, sequencer_variables, sequencer_schedules, proposal_in,
        without_cancelled_index, without_priors_index, full_index,
        plan, factors_affected_by_smc_sequence,
        data_created_in_get_likelihood_estimators,
        data_created_in_get_measurement_covariance_estimators, data_tempering);

    proposal_is_evaluated_in = plan.proposal_is_evaluated; // (dev/plan.md 3.20)
  } else {
    const bool tsmc = model.contains("tsmc") && !model["tsmc"].is_null();
    if ((nested == NULL) && !tsmc)
      inform_once("No importance sampling proposal specified; using prior.");

    // (U7, C461) sequence = models(…): the prior with the model indicator at
    // the first model
    if (tsmc)
      proposal_in = new CustomDistributionProposalKernel(
          model["tsmc"]["simulate_prior"].function_pointer<SimulateDistributionPtr>());
    else {
      proposal_in = get_prior_as_simulate_only_proposal(model, parameters);
      refuse_intrinsic_prior_draws(model, proposal_in, "SMC", true);
    }

    likelihood_estimators = get_likelihood_estimators(
        rng, seed, the_data, model, parameters, algorithm_parameters,
        // (stage A) a path whose runs start from given particles: the prior
        // is not their proposal, so it does not cancel (the priors that read
        // the path's parameters change along it)
        given_start ? KernelDeclaration() : prior_as_proposal(),
        sequencer_types, sequencer_variables, sequencer_schedules, proposal_in,
        without_cancelled_index, without_priors_index, full_index,
        plan, factors_affected_by_smc_sequence,
        data_created_in_get_likelihood_estimators,
        data_created_in_get_measurement_covariance_estimators, data_tempering);

    proposal_is_evaluated_in = plan.proposal_is_evaluated; // (dev/plan.md 3.20)
  }

  // note that this will always result in the temperature being adapted in the
  // SMC algorithm (not smcfixed)


  // (AS4) anneal = inside with an estimate among the inner factors: refused
  refuse_estimates_annealed_inside(likelihood_estimators, nested, "smc");

  // (dev/plan.md 3.22 U3b) the data tempering variable, for moves that need
  // the number of replicates in the target (exchange)
  RecipeValue moves_model = model;
  for (size_t k = 0; k < sequencer_types.size(); ++k)
    if (sequencer_types[k] == "data")
      moves_model.push_back(RecipeValue(sequencer_variables[k]), "data_tempering_variable");
  MCMC *the_mcmc =
      make_mcmc(with_appended_factors(with_held_sequence(moves_model, plan, sequencer_types, sequencer_variables,
                                                         smc_sequencer_method.contains("ilike_path_schedule")), plan),
                parameters, the_data, mcmc_termination_method,
                mcmc_weights_method, full_index, likelihood_estimators);
  set_building_subspaces(outer_subspaces);
  refuse_chain_adaptation(model, smc_sequencer_method.contains("ilike_path_schedule"));

  SMCCriterion *resampling_criterion =
      get_resampling_method(model, parameters, number_of_particles);

  // (dev/plan.md 3.20, S2) with whole data points, the criterion is a step
  // function of the fraction, flat between data points: a bisection converges
  // onto a step from the side where no data point is added, and the sampler
  // makes ever smaller steps without progress. Annealing each data point in
  // makes it continuous.
  if ((sequencer_info.length() >= 6) && !data_tempering.anneal &&
      adaptive_target_method.contains("method") &&
      (adaptive_target_method["method"].as_string() != "positive"))
    ilike::stop("data(..., anneal = false) adds whole data points, between which an adaptive target (target = ...) "
         "cannot choose; use anneal = true (each data point annealed in), or a fixed schedule without target.");

  // (dev/plan.md 3.21 (c2''), F1) SMC^2 with each observation annealed in: a
  // step may take in a share of the next observation but not pass a whole
  // one (that would need the filter's propagation, which draws random
  // numbers, inside a reweighting). With an adaptive target each whole
  // observation j/n becomes a point of the schedule, so the search stops
  // there (the sequencer adapts between consecutive points); a fixed
  // schedule must contain them
  if (data_tempering.anneal && !plan.followed_observations.empty() && !sequencer_schedules.empty()) {
    std::vector<double> &schedule = sequencer_schedules.back();
    const bool adaptive = adaptive_target_method.contains("method") &&
                          (adaptive_target_method["method"].as_string() != "positive");
    if (schedule.size() >= 1) {
      const double lo = *std::min_element(schedule.begin(), schedule.end());
      const double hi = *std::max_element(schedule.begin(), schedule.end());
      std::vector<double> points;
      for (size_t n : plan.followed_observations)
        for (size_t j = 0; j <= n; ++j) {
          double point = double(j)/double(n);
          if ((point > lo + 1e-9) && (point < hi - 1e-9))
            points.push_back(point);
        }
      auto in_schedule = [&](double point) {
        for (double value : schedule)
          if (std::abs(value - point) <= 1e-9)
            return true;
        return false;
      };
      if (adaptive) {
        const bool increasing = (schedule.front() <= schedule.back());
        for (double point : points)
          if (!in_schedule(point))
            schedule.push_back(point);
        std::sort(schedule.begin(), schedule.end());
        if (!increasing)
          std::reverse(schedule.begin(), schedule.end());
      } else {
        for (double point : points)
          if (!in_schedule(point))
            ilike::stop("SMC^2: data(..., anneal = true) with a particle filter takes in at most one observation per step: a fixed "
                 "schedule must contain every whole observation j/n (missing: " + std::to_string(point) +
                 "); or give an adaptive target (target = ...), which stops at each of them.");
      }
    }
  }

  SMCCriterion *adaptive_target_criterion = get_adaptive_target_method(
      model, parameters, adaptive_target_method, number_of_particles);

  SMCTermination *smc_termination =
      get_smc_termination_method(model, parameters, smc_termination_method);

  SMCMCMCMove *alg;
  if (write_to_file_at_each_iteration) {
    alg = new SMCMCMCMove(
        rng, seed, the_data, algorithm_parameters, number_of_particles,
        smc_iterations_to_store, smc_iterations_to_store, the_mcmc,
        resampling_criterion, adaptive_target_criterion, sequencer_info[3],
        smc_termination, sequencer_variables, sequencer_schedules,
        likelihood_estimators, proposal_in, without_cancelled_index, full_index,
        proposal_is_evaluated_in, true, true, false, false, parallel_in,
        grain_size_in, results_name_in.c_str());
  } else {
    alg = new SMCMCMCMove(
        rng, seed, the_data, algorithm_parameters, number_of_particles,
        smc_iterations_to_store, smc_iterations_to_store, the_mcmc,
        resampling_criterion, adaptive_target_criterion, sequencer_info[3],
        smc_termination, sequencer_variables, sequencer_schedules,
        likelihood_estimators, proposal_in, without_cancelled_index, full_index,
        proposal_is_evaluated_in, true, true, false, false, parallel_in,
        grain_size_in, "");
  }
  alg->set_sequence_names(own_sequence_names(sequencer_types, sequencer_variables)); // (C5240)
  apply_resampling_scheme(alg, model, "SMC");
  apply_pareto_smoothing(alg, model);
  // (M4) factors set from the population (sav(…, at = adaptive, path = nodes(…)))
  alg->add_population_adaptation();
  // (NS, smc.md V4) sequence = nested_sampling(…): the nested-sampling record;
  // termination = remaining(eps) reads its score
  {
    std::string nested_variable;
    for (size_t k = 0; k < sequencer_types.size(); ++k)
      if (iequals(sequencer_types[k], "nested_sampling"))
        nested_variable = sequencer_variables[k];
    const bool remaining = (smc_termination_method.length() > 0) && smc_termination_method.contains("method") &&
      (bind_builtin(smc_termination_method, BuiltinRole::SMCTermination, parameters).builtin() == "remaining");
    if (remaining && nested_variable.empty())
      ilike::stop("termination = remaining(…) is the stopping rule of sequence = nested_sampling(…).");
    // an adaptive level-set run with no SMC termination never ends: its level
    // approaches the maximum but never reaches the schedule's end
    bool level_sets = !nested_variable.empty();
    for (size_t k = 0; k < sequencer_types.size(); ++k)
      if (iequals(sequencer_types[k], "level_set"))
        level_sets = true;
    const bool adaptive = level_sets && adaptive_target_method.contains("method") &&
      (bind_builtin(adaptive_target_method, BuiltinRole::AdaptiveTarget, parameters).builtin() != "positive");
    if (level_sets && adaptive && (smc_termination_method.length() == 0))
      ilike::stop("sequence = level_set(…) or nested_sampling(…) with an adaptive target needs a termination: remaining(epsilon) "
           "for nested sampling (e.g. remaining(1e-4)), stable(threshold, k) for level sets (e.g. stable(1e-6, 3)).");
    // (NS-E) estimator = product | path | corrected_path (the names shared
    // with EnKI; gaussian and unbiased_gaussian are EnKI's only)
    const std::string estimator = model.contains("smc_estimator") ? model["smc_estimator"].as_string() : std::string("product");
    if ((estimator == "gaussian") || (estimator == "unbiased_gaussian"))
      ilike::stop("SMC_with_MCMC: estimator = " + estimator + " is an estimator of IENKI (its ensemble's Gaussian quantities); "
           "SMC's are product, path and corrected_path.");
    if ((estimator != "product") && (estimator != "path") && (estimator != "corrected_path"))
      ilike::stop("SMC_with_MCMC: estimator = " + estimator + " is not known (product, path or corrected_path).");
    if (!nested_variable.empty()) {
      if (estimator != "product")
        ilike::stop("estimator = " + estimator + ": a nested-sampling section's evidence is nested sampling's.");
      NestedSamplingRecord* record = new NestedSamplingRecord();
      record->level_variable = nested_variable;
      alg->set_estimator_record(record, remaining);
    }
    else if (estimator != "product") {
      bool annealed = false;
      for (size_t k = 0; k < sequencer_types.size(); ++k)
        if (iequals(sequencer_types[k], "annealing") || iequals(sequencer_types[k], "tempering"))
          annealed = true;
      if (!annealed)
        ilike::stop("estimator = " + estimator + " (path sampling) needs sequence = annealing(…).");
      alg->set_estimator_record(new PathSamplingRecord(estimator == "corrected_path"), false);
    }
  }
  // (U7, C461) sequence = models(…): the jump between successive models
  if (model.contains("tsmc") && !model["tsmc"].is_null()) {
    const RecipeValue &spec = model["tsmc"];
    const RecipeValue &settings = spec["settings"];
    alg->add_model_jump(read_involution_functions(settings, spec["kind"].as_string(), the_data),
                        settings["indicator"].as_string(), settings["variables"], spec["models"],
                        settings.contains("check") ? size_t(settings["check"].as_double()) : 0,
                        spec.contains("routes") && (spec["routes"].as_string() == "marginal"));
  }
  // (R2a) the subspaces, estimated from the likelihood's gradients
  if (!subspaces.empty()) {
    std::string annealing_variable;
    for (size_t k = 0; k < sequencer_types.size(); ++k)
      if (iequals(sequencer_types[k], "annealing"))
        annealing_variable = sequencer_variables[k];
    if (without_priors_index == NULL)
      ilike::stop("subspace: the model's likelihood factors are not known.");
    alg->set_subspaces(subspaces, without_priors_index->duplicate(), annealing_variable);
    // the integrated factor whose points are T (NULL if none)
    auto points_sampler = [&likelihood_estimators](const std::string &T) -> ImportanceSampler* {
      ImportanceSampler* sampler = NULL;
      for (LikelihoodEstimator* estimator : likelihood_estimators)
        if (ImportanceSampler* candidate = dynamic_cast<ImportanceSampler*>(estimator))
          if (candidate->has_points_variable() && (candidate->get_points_variable() == T))
            sampler = candidate;
      return sampler;
    };
    std::set<std::string> reprojected;
    // (AS7) transformation = reproject(T, s): the points' integrated factor
    if (model.contains("transformations") && !model["transformations"].is_null()) {
      const RecipeValue &list = model["transformations"];
      for (size_t k = 0; k < list.size(); ++k) {
        const RecipeValue &entry = list[k];
        if (entry["type"].as_string() != "reproject")
          ilike::stop("transformation: only reproject(T, s) is available.");
        const std::string T = entry["variable"].as_string();
        auto found = subspaces.find(entry["subspace"].as_string());
        if (found == subspaces.end())
          ilike::stop("transformation = reproject(" + T + ", " + entry["subspace"].as_string() + "): no such subspace in the algorithm.");
        ImportanceSampler* sampler = points_sampler(T);
        if (sampler == NULL)
          ilike::stop("transformation = reproject(" + T + ", …): " + T + " is not the points of an integrate … with is(…, as = " + T + ").");
        alg->add_reprojection(found->second, sampler, annealing_variable,
                              !entry.contains("order") || (entry["order"].as_string() == "before_weighting"));
        reprojected.insert(found->first);
      }
    }
    // (AS11) a subspace of points T with no reprojection: fixed, estimated
    // once from prior draws (estimate = prior); an adaptive one would never
    // be estimated
    for (auto &kv : subspaces)
      if ((kv.second->points() > 0) && (reprojected.count(kv.first) == 0)) {
        const std::string &T = kv.second->get_variable();
        if (kv.second->is_adaptive())
          ilike::stop("subspace " + kv.first + " = active_subspace(" + T + ", …, estimate = adaptive) is estimated again at each target by "
               "transformation = reproject(" + T + ", " + kv.first + "): add it, or use estimate = prior (once, at the start).");
        ImportanceSampler* sampler = points_sampler(T);
        if (sampler == NULL)
          ilike::stop("subspace " + kv.first + " = active_subspace(" + T + ", …): " + T + " is not the points of an integrate … with is(…, as = " + T + ").");
        alg->add_prior_points_subspace(kv.second, sampler);
      }
  }
  delete full_index; // MCMC moves keep their own copies of it
  if (follows)
    alg->set_follows_caller_target(nested->variables[0]);
  return alg;
}

// (dev/algorithms/smc.md U7 stage 2) TSMC's table of models: k, log p(y | k)
// and k's posterior probability under its categorical prior (normalised over
// the models visited). The estimate at model m_i is p(y | m_i) p(m_i)/p(m_1)
// (the first model's prior cancels with the proposal; the bridges' factors
// contain k's prior), so log p(y | m_i) = estimate - log p(m_i) + log p(m_1).
static Rcpp::DataFrame tsmc_models_table(const RecipeValue &spec, const std::vector<double> &estimates)
{
  std::vector<double> models = spec["models"];
  // (U7 item 8) k without a prior (k set by the sequence, online inference):
  // the estimates are the evidences, and there are no model probabilities
  const bool has_prior = spec.contains("log_prior");
  std::vector<double> log_prior = has_prior ? std::vector<double>(spec["log_prior"]) : std::vector<double>(models.size(), 0.0);
  const size_t K = models.size();
  Rcpp::NumericVector k(K), log_evidence(K, NA_REAL), probability(K, NA_REAL);
  std::vector<double> log_joint(K, -arma::datum::inf);
  for (size_t i = 0; i < K; ++i) {
    k[i] = models[i];
    if ((i < estimates.size()) && !std::isnan(estimates[i])) {
      log_evidence[i] = estimates[i] - log_prior[i] + log_prior[0];
      log_joint[i] = estimates[i] + log_prior[0];
    }
  }
  if (has_prior && (estimates.size() >= K)) {
    const double largest = *std::max_element(log_joint.begin(), log_joint.end());
    double total = 0.0;
    for (size_t i = 0; i < K; ++i)
      total += std::exp(log_joint[i] - largest);
    for (size_t i = 0; i < K; ++i)
      probability[i] = std::exp(log_joint[i] - largest)/total;
  }
  return Rcpp::DataFrame::create(Rcpp::Named("k") = k, Rcpp::Named("log_evidence") = log_evidence,
                                 Rcpp::Named("probability") = probability);
}

// (ML, dev/algorithms/optimisation.md) SAEM (ML2) or the score step (ML1),
// from the section's entry saem or pgd (written by the language: variables,
// factors numbered from 1, and the kind's settings) and its start (written
// by maximise(): a named list): one element per entry of each variable's
// starting value
static void attach_held_update(SMCMCMCMove *alg, const Rcpp::List &entry, const std::string &kind, size_t number_of_factors,
                               bool parallel_in, const RecipeValue &recipe_entry)
{
  if (!entry.containsElementNamed("start"))
    ilike::stop(kind + ": no starting values: run the algorithm with maximise(…, initial_values = list(list(…))).");
  Parameters start = list_to_parameters(Rcpp::as<Rcpp::List>(entry["start"]));
  std::vector<std::string> variables = Rcpp::as<std::vector<std::string>>(entry["variables"]);
  std::vector<std::string> families = entry.containsElementNamed("families") ? Rcpp::as<std::vector<std::string>>(entry["families"])
                                                                             : std::vector<std::string>(variables.size(), "normal");
  if (families.size() != variables.size())
    ilike::stop(kind + ": one family per variable is needed.");
  std::vector<HeldParameterUpdate::Element> elements;
  for (size_t v = 0; v < variables.size(); ++v)
  {
    const arma::mat* value = start.find_vector(variables[v]);
    if (value == NULL)
      ilike::stop(kind + ": no starting value for " + variables[v] + " (give it in maximise(…, initial_values = list(list(" + variables[v] + " = …))).");
    ConjugateFamily family = ConjugateFamily::normal;
    if (families[v] == "gamma")
      family = ConjugateFamily::gamma;
    else if (families[v] == "invgamma")
      family = ConjugateFamily::invgamma;
    else if (families[v] == "beta")
      family = ConjugateFamily::beta;
    else if (families[v] == "dirichlet")
      family = ConjugateFamily::dirichlet;
    else if (families[v] == "nig_mean")
      family = ConjugateFamily::nig_mean;
    else if (families[v] == "nig_variance")
      family = ConjugateFamily::nig_variance;
    else if (families[v] != "normal")
      ilike::stop(kind + ": unknown family " + families[v] + ".");
    // (ML2b) the normal-inverse-gamma pair: two scalars, the mean then the
    // variance (the language writes them so)
    if (((family == ConjugateFamily::nig_mean) || (family == ConjugateFamily::nig_variance)) && (value->n_elem != 1))
      ilike::stop(kind + ": " + variables[v] + " is in a normal-inverse-gamma pair, so its starting value is one number.");
    if ((family == ConjugateFamily::nig_mean) && ((v + 1 >= variables.size()) || (families[v + 1] != "nig_variance")))
      ilike::stop(kind + ": the mean of a normal-inverse-gamma pair is followed by its variance.");
    for (arma::uword c = 0; c < value->n_cols; ++c)
      for (arma::uword r = 0; r < value->n_rows; ++r)
      {
        HeldParameterUpdate::Element e;
        e.variable = variables[v];
        e.row = r;
        e.column = c;
        e.family = family;
        if (value->n_elem == 1)
          e.label = variables[v];
        else if (value->n_cols == 1)
          e.label = variables[v] + "[" + std::to_string(r + 1) + "]";
        else
          e.label = variables[v] + "[" + std::to_string(r + 1) + ", " + std::to_string(c + 1) + "]";
        elements.push_back(e);
      }
  }
  // (C915) pgd(…, mirror = …): each element's map, from the variables' items
  // (log_barrier with its bounds, or entropic for a probability vector, whose
  // elements are then marked as a block, as SAEM's Dirichlet block: the
  // Fisher step and the standard errors keep the sum at 1)
  std::vector<HeldParameterUpdate::Mirror> mirror;
  if (entry.containsElementNamed("mirror"))
  {
    Rcpp::List items = Rcpp::as<Rcpp::List>(entry["mirror"]);
    mirror.assign(elements.size(), HeldParameterUpdate::Mirror());
    for (R_xlen_t k = 0; k < items.size(); ++k)
    {
      Rcpp::List item = Rcpp::as<Rcpp::List>(items[k]);
      const std::string variable = Rcpp::as<std::string>(item["variable"]);
      const std::string mirror_kind = Rcpp::as<std::string>(item["kind"]);
      bool found = false;
      for (size_t j = 0; j < elements.size(); ++j)
        if (elements[j].variable == variable)
        {
          found = true;
          if (mirror_kind == "log_barrier")
          {
            mirror[j].kind = 1;
            mirror[j].lower = Rcpp::as<double>(item["lower"]);
            mirror[j].upper = Rcpp::as<double>(item["upper"]);
          }
          else if (mirror_kind == "entropic")
          {
            mirror[j].kind = 2;
            elements[j].family = ConjugateFamily::dirichlet;
          }
          else
            ilike::stop(kind + ": unknown mirror map " + mirror_kind + ".");
        }
      if (!found)
        ilike::stop(kind + ": mirror = …: " + variable + " is not one of the variables it sets.");
    }
  }
  // (C916) a probability vector moved by pgd on transform = [simplex(w)]: its
  // elements marked as a block too, so that the standard errors keep its sum
  if (recipe_entry.contains("transform"))
  {
    const RecipeValue &items = recipe_entry["transform"];
    for (size_t k = 0; k < items.size(); ++k)
      if (items[k].contains("kind") && (items[k]["kind"].as_string() == "simplex"))
        for (HeldParameterUpdate::Element &e : elements)
          if (e.variable == items[k]["variable"].as_string())
            e.family = ConjugateFamily::dirichlet;
  }
  std::vector<double> numbers = Rcpp::as<std::vector<double>>(entry["factors"]);
  std::vector<size_t> positions;
  for (double number : numbers)
  {
    if ((number < 1) || (number != std::floor(number)) || (size_t(number) > number_of_factors))
      ilike::stop(kind + ": " + std::to_string(number) + " is not the number of a factor in the model.");
    positions.push_back(size_t(number) - 1);
  }
  if (positions.empty())
    ilike::stop(kind + ": no factor reads the variables it updates.");
  HeldParameterUpdate* update = NULL;
  if (kind == "saem")
    update = new SAEMUpdate(elements, new VectorIndex(positions), size_t(Rcpp::as<double>(entry["burnin"])),
                            Rcpp::as<double>(entry["decay"]));
  else
  {
    Gain gain;
    gain.a = Rcpp::as<double>(entry["rate"]);
    gain.offset = Rcpp::as<double>(entry["offset"]);
    gain.decay = Rcpp::as<double>(entry["decay"]);
    update = new ScoreUpdate(elements, new VectorIndex(positions), gain,
                             Rcpp::as<std::string>(entry["precondition"]) == "fisher", Rcpp::as<bool>(entry["noise"]));
    // (ML1d) minibatch scores
    if (entry.containsElementNamed("subsample"))
      static_cast<ScoreUpdate*>(update)->set_subsample(size_t(Rcpp::as<double>(entry["subsample"])));
  }
  if (!mirror.empty())
    update->set_mirror(mirror);
  // (C896) objective = likelihood: the held variables' own prior, generated
  // from their statements, left out of the joint
  if (recipe_entry.contains("removed_prior"))
  {
    const RecipeValue &prior = recipe_entry["removed_prior"];
    CustomDistributionFactor* factor = prior.contains("evaluate_gradient_log_prior") ?
      new CustomDistributionFactor(prior["evaluate_log_prior"].function_pointer<EvaluateLogDistributionPtr>(),
                                   prior["evaluate_gradient_log_prior"].function_pointer<EvaluateGradientLogDistributionPtr>()) :
      new CustomDistributionFactor(prior["evaluate_log_prior"].function_pointer<EvaluateLogDistributionPtr>());
    if (prior.contains("evaluate_second_gradient_log_prior"))
      factor->set_second_gradient(prior["evaluate_second_gradient_log_prior"].function_pointer<EvaluateSecondGradientLogDistributionPtr>());
    update->set_removed_prior(factor);
  }
  // (ML1b) the step on a transformed scale
  if (recipe_entry.contains("transform"))
    update->set_transform(transform_from_recipe(recipe_entry["transform"]));
  // (ML3) the steps' cap, the generations held at the average for the
  // observed information, and converged(score = z, window = m)
  update->set_maximum_steps(size_t(Rcpp::as<double>(entry["iterations"])));
  if (entry.containsElementNamed("information"))
    update->set_information_generations(size_t(Rcpp::as<double>(entry["information"])));
  if (entry.containsElementNamed("information_averaged") && Rcpp::as<bool>(entry["information_averaged"]))
    update->set_averaged_information();
  if (entry.containsElementNamed("stop_score"))
    update->set_score_stop(Rcpp::as<double>(entry["stop_score"]), size_t(Rcpp::as<double>(entry["stop_window"])));
  // (ML4) weights = ratio(cess = c), with the section's own sequence
  // (annealing) held at its end
  bool own_sequence = false;
  if (entry.containsElementNamed("weights") && (Rcpp::as<std::string>(entry["weights"]) == "ratio"))
  {
    if (entry.containsElementNamed("noise") && Rcpp::as<bool>(entry["noise"]))
    {
      delete update;
      ilike::stop(kind + ": noise = true is not available with weights = ratio (the step is shortened to keep the effective sample size, "
                  "which would change the noise's scale).");
    }
    update->set_ratio_weights(Rcpp::as<double>(entry["cess"]));
    own_sequence = entry.containsElementNamed("own_sequence") && Rcpp::as<bool>(entry["own_sequence"]);
    // (ML4b) the first particles drawn at theta_0: the prior with theta given
    // replaces the prior as the first proposal (only where the first
    // proposal is the model statements' prior alone), with that prior's
    // density; and log p(theta_0), the running estimate's constant
    const IndependentProposalKernel* first = alg->get_importance_proposal();
    if (recipe_entry.contains("start_simulate") && (dynamic_cast<const CustomDistributionProposalKernel*>(first) != NULL))
    {
      SimulateIndependentProposalPtr simulate = recipe_entry["start_simulate"].function_pointer<SimulateIndependentProposalPtr>();
      alg->replace_importance_proposal(new HeldStartProposalKernel(simulate, first, start));
      double log_prior = arma::datum::nan;
      if (recipe_entry.contains("start_log_prior"))
      {
        EvaluateLogDistributionPtr density = recipe_entry["start_log_prior"].function_pointer<EvaluateLogDistributionPtr>();
        try
        {
          log_prior = density(start);
        }
        catch (std::exception &)
        {
          log_prior = arma::datum::nan; // (theta's prior reads other parameters: no constant)
        }
      }
      // (C896) objective = likelihood: the weights' change with theta's prior
      // is taken off at each step, so the running estimate is log p(y | theta)
      // itself, with no constant to add
      update->set_start_log_prior(update->removes_prior() ? 0.0 : log_prior);
    }
  }
  alg->set_held_update(update, start, own_sequence);
}

// [[Rcpp::export]]
Rcpp::NumericVector do_smc_mcmc_move(
    const Rcpp::List &model_R, const Rcpp::List &parameters_R,
    const Rcpp::List &algorithm_parameter_list_R, size_t number_of_particles,
    const Rcpp::List &mcmc_termination_method_R, const Rcpp::List &mcmc_weights_method_R,
    const Rcpp::List &smc_sequencer_method_R, const Rcpp::List &adaptive_target_method_R,
    const Rcpp::List &smc_termination_method_R, size_t smc_iterations_to_store,
    bool write_to_file_at_each_iteration, bool parallel_in,
    size_t grain_size_in, const std::string &results_name_in, size_t seed) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);
  RecipeValue mcmc_termination_method = recipe_from_R(mcmc_termination_method_R);
  RecipeValue mcmc_weights_method = recipe_from_R(mcmc_weights_method_R);
  RecipeValue smc_sequencer_method = recipe_from_R(smc_sequencer_method_R);
  RecipeValue adaptive_target_method = recipe_from_R(adaptive_target_method_R);
  RecipeValue smc_termination_method = recipe_from_R(smc_termination_method_R);


  RandomNumberGenerator rng;

  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;

  SMCMCMCMove *alg = get_smc_mcmc_move(
      &rng, &the_data, model, parameters, algorithm_parameters,
      number_of_particles, mcmc_termination_method, mcmc_weights_method,
      smc_sequencer_method, adaptive_target_method, smc_termination_method,
      smc_iterations_to_store, write_to_file_at_each_iteration, parallel_in,
      grain_size_in, results_name_in, &seed,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);

  apply_output_options(model, alg, results_name_in);
  // (L4) maximise(): the best particle of all generations at powers >= 1
  if (model.contains("track_best_variable"))
    alg->set_track_best(model["track_best_variable"].as_string());
  // (ML) SAEM or the score step
  for (const char* kind : {"saem", "pgd"})
    if (model_R.containsElementNamed(kind))
    {
      std::unique_ptr<SMC> guard(alg);
      attach_held_update(alg, Rcpp::as<Rcpp::List>(model_R[kind]), kind, model.contains("factor") ? model["factor"].size() : 0,
                         parallel_in, model[kind]);
      guard.release();
    }

  // (OA1) every step's schedule value and conditional ESS, for the result,
  // when the recipe asks (record_schedule = TRUE: set by the R code that
  // runs rounds, OA2); not by default, since attributes on every result
  // would change what every run returns
  if (model.contains("record_schedule") && model["record_schedule"].as_bool())
    alg->record_schedule_history();
  // (OA2a, dev/algorithms/smc.md) the populations the SMC adaptors are given:
  // recorded (record_adaptation = TRUE), for the next round; and the previous
  // round's record (adaptation_source, an external pointer returned by that
  // round), given in place of this run's population, the k-th adaptation
  // taking population adaptation_map[k] (1-based). Both set by the R code
  // that runs rounds.
  if (model.contains("record_adaptation") && model["record_adaptation"].as_bool())
    alg->record_adaptation();
  if (model_R.containsElementNamed("adaptation_source")) {
    Rcpp::XPtr<AdaptationRecord> source(Rcpp::as<SEXP>(model_R["adaptation_source"]));
    if (source.get() == NULL)
      ilike::stop("SMC_with_MCMC with rounds: the previous round's populations are no longer available (an external pointer does not survive saving and reloading).");
    Rcpp::IntegerVector map_R = model_R.containsElementNamed("adaptation_map") ? Rcpp::IntegerVector(model_R["adaptation_map"]) : Rcpp::IntegerVector();
    std::vector<size_t> map;
    for (R_xlen_t k = 0; k < map_R.size(); ++k) {
      if ((map_R[k] == NA_INTEGER) || (map_R[k] < 1))
        ilike::stop("SMC_with_MCMC with rounds: the steps' matching to the previous round's populations must be positive integers.");
      map.push_back(size_t(map_R[k] - 1));
    }
    alg->replay_adaptation(source.get(), map);
  }

  // (RL2, continue_SMC) the run starts from given particles (the stored run's
  // final generation, resampled), at the first point of its sequence over
  // the data (where the stored run ended)
  if (model_R.containsElementNamed("continue_particles"))
    alg->set_initial_particles(make_initial_points(Rcpp::List(model_R["continue_particles"])), true);
  // (RL2) and the stored prequential terms of the old rows, per factor
  if (model_R.containsElementNamed("continue_terms"))
  {
    Rcpp::List terms = model_R["continue_terms"];
    for (R_xlen_t k = 0; k < terms.size(); ++k)
    {
      Rcpp::List item = terms[k];
      alg->set_initial_terms(size_t(Rcpp::as<int>(item["factor"]) - 1), Rcpp::as<arma::mat>(item["values"]));
      if (item.containsElementNamed("row_seeds")) // (GB4-R)
        alg->set_initial_row_seeds(size_t(Rcpp::as<int>(item["factor"]) - 1), Rcpp::as<arma::mat>(item["row_seeds"]));
      if (item.containsElementNamed("row_gradients")) // (GB4-R)
        alg->set_initial_row_gradients(size_t(Rcpp::as<int>(item["factor"]) - 1), Rcpp::as<arma::mat>(item["row_gradients"]));
    }
  }
  // (smc2.md CF) and the filters at the stored run's end, per filter factor
  if (model_R.containsElementNamed("continue_filters"))
  {
    Rcpp::List filters = model_R["continue_filters"];
    for (R_xlen_t k = 0; k < filters.size(); ++k)
    {
      Rcpp::List item = filters[k];
      SMC::StoredFilters stored;
      stored.points = Rcpp::as<arma::mat>(item["points"]);
      stored.log_weights = Rcpp::as<arma::colvec>(item["log_weights"]);
      stored.log_likelihoods = Rcpp::as<arma::colvec>(item["log_likelihoods"]);
      if (item.containsElementNamed("committed_log_likelihoods"))
        stored.committed_log_likelihoods = Rcpp::as<arma::colvec>(item["committed_log_likelihoods"]);
      stored.committed = size_t(Rcpp::as<int>(item["committed"]));
      alg->set_initial_filters(size_t(Rcpp::as<int>(item["factor"]) - 1), stored);
    }
  }
  // (generalised-bayes.md GB-16) and the simulation-based factors'
  // simulations at the stored run's end, per factor (store_output = TRUE)
  if (model_R.containsElementNamed("continue_simulations"))
  {
    Rcpp::List simulations = model_R["continue_simulations"];
    for (R_xlen_t k = 0; k < simulations.size(); ++k)
    {
      Rcpp::List item = simulations[k];
      SMC::StoredSimulations stored;
      stored.simulations = Rcpp::as<arma::mat>(item["simulations"]);
      if (item.containsElementNamed("noise"))
        stored.noise = Rcpp::as<arma::mat>(item["noise"]);
      stored.rows = size_t(Rcpp::as<int>(item["rows"]));
      if (item.containsElementNamed("variable_sizes"))
        for (double size : Rcpp::as<std::vector<double>>(item["variable_sizes"]))
          stored.variable_sizes.push_back(arma::uword(size));
      if (item.containsElementNamed("exchange"))
        stored.exchange = Rcpp::as<bool>(item["exchange"]);
      if (item.containsElementNamed("reference"))
        stored.reference = Rcpp::as<arma::colvec>(item["reference"]);
      alg->set_initial_simulations(size_t(Rcpp::as<int>(item["factor"]) - 1), stored);
    }
  }

  // owned here, so that an interrupt (or an error) frees them (dev/plan.md 3.11)
  std::unique_ptr<SMC> alg_owner(alg);
  reset_nan_weight_count();
  check_section_keys(model, "SMC_with_MCMC");
  SMCOutput *output = alg->run();
  std::unique_ptr<SMCOutput> output_owner(output);
  warn_if_nan_weights();

  warn_if_parallel_refused(alg);
  warn_if_divergent(output, true);

  if (!write_to_file_at_each_iteration) {
    if (strcmp(results_name_in.c_str(), "") != 0)
      output->write(results_name_in.c_str());
  }

  Rcpp::NumericVector result = evidence_result(output);
  // (LW) the estimate is of the product estimator's variance: not for a path or
  // nested-sampling estimate, which replace it as the value
  if (alg->get_estimator_record() == NULL)
    add_variance_results(result, alg, output);
  // (generalised-bayes.md GB-16) a continuation's restored simulation-based
  // factors: each one's common shift from its stored values (factor numbers from 1)
  if (!alg->get_restored_shifts().empty())
  {
    Rcpp::NumericVector shifts;
    Rcpp::CharacterVector names;
    for (const auto &item : alg->get_restored_shifts())
    {
      shifts.push_back(item.second);
      names.push_back(std::to_string(item.first + 1));
    }
    shifts.attr("names") = names;
    result.attr("restored_shifts") = shifts;
  }
  // (OA1, dev/algorithms/smc.md) the schedule (the start, then each target's
  // value of the sequence variable), each step's conditional ESS, and the
  // estimated global barrier: the sum over steps of sqrt(log N - log CESS)
  // (Syed et al., arXiv-2408.12057; NA if a step's CESS is not finite)
  if (const ScheduleHistory* history = alg->get_schedule_history()) {
    if (!history->cess.empty()) {
      double barrier = 0.0;
      for (size_t t = 0; t < history->cess.size(); ++t) {
        const double d = std::log(history->particles[t]) - std::log(history->cess[t]);
        barrier += std::isfinite(d) ? std::sqrt(std::max(d, 0.0)) : arma::datum::nan;
      }
      result.attr("schedule") = Rcpp::wrap(history->schedule);
      result.attr("cess") = Rcpp::wrap(history->cess);
      result.attr("barrier") = std::isnan(barrier) ? NA_REAL : barrier;
    }
  }
  // (OA2a) the populations this run's adaptors were given, for the next round:
  // an external pointer owning the record, and each population's schedule
  // value (for matching the next round's steps to them)
  if (AdaptationRecord* record = alg->release_adaptation_record()) {
    Rcpp::XPtr<AdaptationRecord> pointer(record, true);
    result.attr("adaptation_schedule") = Rcpp::wrap(record->schedule);
    result.attr("adaptation_record") = pointer;
  }
  add_estimator_results(result, alg, output, model);
  // (L4) maximise()'s best particle of all generations at powers >= 1
  if (model.contains("track_best_variable") && std::isfinite(alg->best_objective)) {
    Rcpp::List best;
    for (auto i = alg->best_parameters.vector_begin(); i != alg->best_parameters.vector_end(); ++i)
      best[i->first] = Rcpp::wrap(*i->second.first);
    result.attr("best") = best;
    result.attr("best_objective") = alg->best_objective;
  }
  // (U7 stage 2) sequence = models(…): each model's log evidence and
  // posterior probability
  if (model.contains("tsmc") && !model["tsmc"].is_null())
    result.attr("models") = tsmc_models_table(model["tsmc"], alg->model_log_evidences(output->log_likelihood));
  // (ML) SAEM or the score step: theta's path (one row per state: the start,
  // then after each generation's update) and the gains
  if (const HeldParameterUpdate* saem = alg->get_held_update()) {
    const std::vector<arma::rowvec> &rows = saem->path();
    arma::mat path(rows.size(), rows.empty() ? 0 : rows[0].n_elem);
    for (size_t i = 0; i < rows.size(); ++i)
      path.row(i) = rows[i];
    // (ML3) the average (theta's estimate), the Louis estimate of the
    // observed information at it (NULL if none), and how the steps ended
    Rcpp::RObject information = R_NilValue;
    if (saem->information_count() > 0)
      information = Rcpp::wrap(saem->information());
    result.attr("held_update") = Rcpp::List::create(Rcpp::Named("path") = path,
                                             Rcpp::Named("labels") = Rcpp::wrap(saem->labels()),
                                             Rcpp::Named("gain") = Rcpp::wrap(saem->gains()),
                                             Rcpp::Named("average") = Rcpp::wrap(arma::rowvec(saem->average())),
                                             Rcpp::Named("information") = information,
                                             Rcpp::Named("information_generations") = double(saem->information_count()),
                                             Rcpp::Named("information_problem") = saem->information_problem(),
                                             Rcpp::Named("stopped_by_score") = saem->stopped_by_score(),
                                             Rcpp::Named("log_evidence") = Rcpp::wrap(saem->log_evidences()),
                                             Rcpp::Named("schedule") = Rcpp::wrap(saem->schedule_points()),
                                             Rcpp::Named("start_log_prior") = saem->start_log_prior(),
                                             Rcpp::Named("fraction") = Rcpp::wrap(saem->fractions()),
                                             Rcpp::Named("information_averaged") = saem->information_is_averaged(),
                                             Rcpp::Named("constraint_basis") = Rcpp::wrap(saem->constraint_basis()),
                                             Rcpp::Named("information_mc_error") = (saem->information_monte_carlo_error().n_elem > 0) ?
                                               Rcpp::RObject(Rcpp::wrap(saem->information_monte_carlo_error())) : Rcpp::RObject(R_NilValue),
                                             Rcpp::Named("standard_errors_mc_error") = (saem->standard_errors_monte_carlo_error().n_elem > 0) ?
                                               Rcpp::RObject(Rcpp::wrap(arma::colvec(saem->standard_errors_monte_carlo_error()))) :
                                               Rcpp::RObject(R_NilValue));
  }
  add_mixture_results(result, alg, output, false); // (MIS-2)
  return result;
}

// (dev/algorithms/smc.md Q2, DC-a) divide-and-conquer SMC: the section's
// tree = …, each node an SMC with MCMC moves from its children's
// populations; the root's run is written as an SMC's, with the tree's evidence
// [[Rcpp::export]]
Rcpp::NumericVector do_dc_smc(
    const Rcpp::List &model_R, const Rcpp::List &parameters_R,
    const Rcpp::List &algorithm_parameter_list_R, size_t number_of_particles,
    const Rcpp::List &mcmc_termination_method_R, const Rcpp::List &mcmc_weights_method_R,
    const Rcpp::List &smc_sequencer_method_R, const Rcpp::List &adaptive_target_method_R,
    size_t smc_iterations_to_store, bool parallel_in, size_t grain_size_in,
    const std::string &results_name_in, size_t seed) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);
  RecipeValue mcmc_termination_method = recipe_from_R(mcmc_termination_method_R);
  RecipeValue mcmc_weights_method = recipe_from_R(mcmc_weights_method_R);
  RecipeValue smc_sequencer_method = recipe_from_R(smc_sequencer_method_R);
  RecipeValue adaptive_target_method = recipe_from_R(adaptive_target_method_R);
  refuse_unknown_normaliser(model, "SMC with tree = …");

  RandomNumberGenerator rng;
  rng.seed(seed);
  Data the_data = get_data(model);

  DCSMC tree(&rng, &seed, &the_data, model, parameters, algorithm_parameters, number_of_particles,
             mcmc_termination_method, mcmc_weights_method, smc_sequencer_method, adaptive_target_method);
  tree.prepare();
  // (DC-c) sibling nodes at the same time; the same results as one at a time
  tree.set_parallel(parallel_in, model.contains("number_of_threads") ? size_t(model["number_of_threads"].as_double()) : 0,
                    grain_size_in);
  tree.run_below_root();
  // (the root's generations written as it runs, each with the tree's evidence)
  SMC *root = tree.build_root(results_name_in, smc_iterations_to_store);
  std::unique_ptr<SMC> root_owner(root);
  DCSMC::set_starting_log_evidence(root, tree.root_starting_log_evidence());
  apply_output_options(model, root, results_name_in);
  reset_nan_weight_count();
  check_section_keys(model, "SMC with tree = ...");
  SMCOutput *output = root->run();
  std::unique_ptr<SMCOutput> output_owner(output);
  warn_if_nan_weights();
  Rcpp::NumericVector result = evidence_result(output);
  result.attr("nodes") = table_to_R(tree.nodes_table(output->log_likelihood));
  return result;
}

// (DC-b) the tree a section with tree = … would use (written or automatic),
// without running it: each node, its parent, its elements and its number of
// the model's terms
// [[Rcpp::export]]
Rcpp::DataFrame do_dc_tree(const Rcpp::List &model_R, const Rcpp::List &parameters_R, size_t seed) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  RandomNumberGenerator rng;
  rng.seed(seed);
  Data the_data = get_data(model);
  DCSMC tree(&rng, &seed, &the_data, model, parameters, Parameters(), 1, RecipeValue::list(), RecipeValue::list(),
             RecipeValue::list(), RecipeValue::list());
  tree.prepare();
  return table_to_R(tree.nodes_table(missing_number()));
}

// for write_algorithm(): the same table for a tree inside a factor (integrate
// u with smc(..., tree = ...)), whose terms read the outer parameters: given
// are values of them (the tree does not depend on which)
// [[Rcpp::export]]
Rcpp::DataFrame do_dc_tree_given(const Rcpp::List &model_R, const Rcpp::List &parameters_R, const Rcpp::List &given_R, size_t seed) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters given = list_to_parameters(given_R);
  RandomNumberGenerator rng;
  rng.seed(seed);
  Data the_data = get_data(model);
  DCSMC tree(&rng, &seed, &the_data, model, parameters, Parameters(), 1, RecipeValue::list(), RecipeValue::list(),
             RecipeValue::list(), RecipeValue::list());
  tree.set_fit_draws(2);
  tree.prepare(&given);
  return table_to_R(tree.nodes_table(missing_number()));
}

// (WS, dev/algorithms/state-space.md) controlled(warm_start = …)
static ControlledSettings::WarmStart controlled_warm_start(const BuiltinArguments &a)
{
  const std::string w = a.string("warm_start");
  if (w == "none")
    return ControlledSettings::WarmStart::none;
  if (w == "fixed")
    return ControlledSettings::WarmStart::fixed;
  if (w == "previous")
    return ControlledSettings::WarmStart::previous;
  ilike::stop("controlled(warm_start = \"" + w + "\"): warm_start is \"none\", \"fixed\" or \"previous\".");
}

// (M1, dev/algorithms/unnormalised.md) marginal SMC from a recipe: the
// targets' factors as for SMC with MCMC moves (the same sequence, factors,
// cancellation and criteria), with the algorithm section's kernel = … (the
// proposal of its one Metropolis–Hastings move, lowered from kernel = …) as K
// (C2240, C2260) whether the kernel is known to be able to draw points where
// the prior, or the likelihood, is zero: prior_supports lists the priors not
// on the whole real line, with the variables each support reads;
// likelihood_supports the variables that decide where a likelihood is zero.
// What the kernel does not move, or moves on the scale of the prior's
// automatic transform, stays inside. Anything not known here is found by
// the sampler when it meets a zero.
// the variables a kernel moves, from its recipe entry; false: not known
static bool variables_kernel_moves(const RecipeValue &kernel_info, std::set<std::string> &moved) {
  bool moved_known = false;
  for (const std::string &name : kernel_info.names())
    if (kernel_info[name].is_list() && kernel_info[name].contains("variables")) {
      moved_known = true;
      for (const std::string &joined : static_cast<std::vector<std::string>>(kernel_info[name]["variables"])) {
        std::stringstream parts(joined);
        for (std::string part; std::getline(parts, part, ';');)
          moved.insert(part);
      }
    }
  return moved_known;
}

static std::pair<bool, bool> kernel_known_to_leave(const RecipeValue &model, const RecipeValue &kernel_info) {
  std::set<std::string> moved;
  const bool moved_known = variables_kernel_moves(kernel_info, moved);
  auto moves_any = [&](const RecipeValue &names) {
    if (!moved_known)
      return true;
    for (const std::string &name : static_cast<std::vector<std::string>>(names))
      if (moved.count(name) > 0)
        return true;
    return false;
  };
  bool prior = false;
  if (model.contains("prior_supports")) {
    const RecipeValue &supports = model["prior_supports"];
    for (size_t i = 0; (i < supports.size()) && !prior; ++i) {
      const RecipeValue &item = supports[i];
      if (!moves_any(item["reads"]))
        continue;
      bool inside = false;
      if (item.contains("transform") && kernel_info.contains("transform") && kernel_info["transform"].is_list()) {
        const RecipeValue &wanted = item["transform"], &used = kernel_info["transform"];
        for (size_t j = 0; j < used.size(); ++j)
          inside = inside || ((used[j]["variable"].as_string() == item["variable"].as_string()) &&
                              (used[j]["kind"].as_string() == wanted["kind"].as_string()) &&
                              (used[j]["lower"].as_double() == wanted["lower"].as_double()) &&
                              (used[j]["upper"].as_double() == wanted["upper"].as_double()));
      }
      prior = !inside;
    }
  }
  return std::make_pair(prior, model.contains("likelihood_supports") && moves_any(model["likelihood_supports"]));
}

// (TW-S1) the move → reweight → resample sampler: weighting "marginal"
// (SMCMarginal, the mixture over the previous generation) or "backward"
// (SMCGeneric, the backward kernel L = reverse); the same factors, sequence
// and kernel = … either way
// smc_adapt = esjd(…) tunes a move's settings particle by particle, from the
// squared jumps of trial moves: SMC with MCMC moves does that work (it calls
// the adaptor's update and gives each particle its values). The samplers with
// weighting = backward or marginal never do, so there the adaptor was taken
// and then did nothing: the run was the run without it. Refused, on the
// kernel and on the moves that rejuvenate after resampling.
static void refuse_esjd_outside_mcmc_moves(const std::vector<const ProposalKernel *> &kernels, const std::string &who)
{
  for (const ProposalKernel *kernel : kernels)
  {
    if (kernel == NULL)
      continue;
    SMCAdaptor *adaptor = kernel->get_smc_adaptor();
    std::vector<SMCAdaptor *> adaptors;
    if (CompositeSMCAdaptor *composite = dynamic_cast<CompositeSMCAdaptor *>(adaptor))
      adaptors = composite->get_parts();
    else if (adaptor != NULL)
      adaptors.push_back(adaptor);
    for (SMCAdaptor *a : adaptors)
      if (dynamic_cast<ESJDAdaptor *>(a) != NULL)
        ilike::stop(who + ": smc_adapt = esjd(…) is for SMC with MCMC moves (weighting = invariant), which tunes each particle's move from trial "
             "moves; with weighting = backward or marginal it would have no effect. Use smc_adapt = gaussian(…), or leave it out.");
  }
}

SMCGeneric *get_smc_marginal(RandomNumberGenerator *rng, Data *the_data, const RecipeValue &model,
                                     const RecipeValue &parameters, const Parameters &algorithm_parameters,
                                     size_t number_of_particles, const RecipeValue &smc_sequencer_method,
                                     const RecipeValue &adaptive_target_method, const RecipeValue &smc_termination_method,
                                     size_t smc_iterations_to_store, const std::string &results_name_in, size_t *seed,
                                     std::deque<Data> &data_created_in_get_likelihood_estimators,
                                     std::deque<Data> &data_created_in_get_measurement_covariance_estimators,
                                     const std::string &weighting,
                                     const RecipeValue &mcmc_termination_method,
                                     const RecipeValue &mcmc_weights_method) {
  if ((weighting != "marginal") && (weighting != "backward"))
    ilike::stop("SMC: weighting " + weighting + " is not built by the kernel sampler (internal error).");
  const bool backward = (weighting == "backward");
  const std::string who = backward ? "SMC (weighting = backward)" : "SMC_marginal";
  refuse_unknown_normaliser(model, who);
  if (!model.contains("smc_kernel") || !model.contains("mh_proposal") || (model["mh_proposal"].size() < 1))
    ilike::stop(who + ": the algorithm section needs kernel = … (e.g. kernel = mvnorm_rw(theta, smc_adapt = gaussian())).");
  // (TW-S2) moves beside the kernel rejuvenate the particles; the kernel's
  // move is the last (the lowering puts it there)
  std::vector<double> order_of_moves;
  if (model.contains("order_of_mcmc") && !model["order_of_mcmc"].is_null())
    order_of_moves = std::vector<double>(model["order_of_mcmc"]);
  const bool rejuvenate = (order_of_moves.size() > 1);
  // (TW-S3) twisting = controlled(…): the backward sampler with a fixed schedule
  const bool twisting = model.contains("twisting");
  if (twisting && !backward)
    ilike::stop(who + ": twisting is for weighting = backward (marginal SMC's mixture weight is not a path model that a policy can twist).");
  if (rejuvenate && !backward)
    ilike::stop(who + ": moves beside the kernel (rejuvenation) are for weighting = backward; with marginal weighting the mixture would be over the "
               "rejuvenated particles, which is not written yet.");
  // (M1) not yet written or checked with marginal SMC. (MIS-5, P3) an
  // importance proposal is allowed with marginal weighting: nothing then
  // cancels in the weights, and the correction reads the target's factors
  if (model.contains("is_proposal") && backward)
    ilike::stop(who + ": the first generation is drawn from the prior; an importance proposal (proposal = …) is not written yet with weighting = backward.");
  if (model.contains("tsmc") && !model["tsmc"].is_null())
    ilike::stop(who + ": sequence = models(…) is for SMC_with_MCMC.");
  if (model.contains("subspaces") && !model["subspaces"].is_null())
    ilike::stop(who + ": subspaces are for SMC_with_MCMC.");

  RecipeValue sequencer_info = get_smc_sequencer_info(model, parameters, smc_sequencer_method);
  std::vector<std::string> sequencer_types = sequencer_info[0];
  std::vector<std::string> sequencer_variables = sequencer_info[1];
  std::vector<std::vector<double>> sequencer_schedules = sequencer_info[2];
  for (const std::string &type : sequencer_types)
    if (!iequals(type, "annealing"))
      ilike::stop(who + ": sequence = annealing(…) only, for now (" + type + " sequences are not yet checked with marginal SMC).");
  std::vector<int> factors_affected_by_smc_sequence;
  if (sequencer_info.length() >= 5) {
    std::vector<int> affected = sequencer_info[4];
    for (auto &k : affected) k = k - 1;
    factors_affected_by_smc_sequence = affected;
  }

  // the first generation from the prior, which cancels in the sequence's
  // weights (SMCMarginal adds it back in its correction), or (MIS-5, P3)
  // from an importance proposal, with nothing cancelled
  VectorIndex *without_cancelled_index = NULL;
  VectorIndex *without_priors_index = NULL;
  VectorIndex *full_index = NULL;
  CancellationPlan plan;
  refuse_no_model(model, "SMC"); // (C5170)
  refuse_prior_without_density(model, "SMC with this weighting"); // (C4950)
  const bool from_proposal = model.contains("is_proposal");
  IndependentProposalKernel *proposal_in = from_proposal ? get_proposal(model, parameters, the_data)
                                                         : get_prior_as_simulate_only_proposal(model, parameters);
  if (!from_proposal)
    refuse_intrinsic_prior_draws(model, proposal_in, "SMC", true);
  std::vector<LikelihoodEstimator *> likelihood_estimators = get_likelihood_estimators(
      rng, seed, the_data, model, parameters, algorithm_parameters,
      from_proposal ? KernelDeclaration() : prior_as_proposal(),
      sequencer_types, sequencer_variables, sequencer_schedules, proposal_in,
      without_cancelled_index, without_priors_index, full_index,
      plan, factors_affected_by_smc_sequence,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);

  // K: the kernel's proposal node, read as a move's is
  const RecipeValue &info = model["mh_proposal"][model["mh_proposal"].size() - 1];
  ProposalKernel *kernel = get_mh_proposal(info, parameters, the_data);
  attach_smc_adaptor(kernel, info, parameters);
  refuse_esjd_outside_mcmc_moves({kernel}, who);
  // (TW-S1) a gradient-based kernel (langevin) differentiates the whole
  // current target, as a move does by default: its factors' index (a move
  // sets it; here there is no move, and without it the gradient had none)
  kernel->set_index_if_null(full_index);

  SMCCriterion *resampling_criterion = get_resampling_method(model, parameters, number_of_particles);
  SMCCriterion *adaptive_target_criterion = get_adaptive_target_method(model, parameters, adaptive_target_method, number_of_particles);
  SMCTermination *smc_termination = get_smc_termination_method(model, parameters, smc_termination_method);

  // The mixture over the ancestors, sum_j w_j K(theta' | theta_j), is a density of
  // theta' only when K moves every variable: a variable it leaves at its
  // ancestor's value would be taken as independent of the others. Checked here
  // against a draw of the prior; an inner sampler, whose prior reads the outer
  // parameters, checks its particles at its first step; a node of a tree is
  // checked where its kernel is read, against its own variables
  std::set<std::string> moved;
  bool check_moved = !backward && !is_building_dc_node() && variables_kernel_moves(info, moved);
  if (check_moved)
  {
    Parameters point;
    try
    {
      RandomNumberGenerator other;
      other.seed(1);
      // (the prior's variables: a proposal may draw more, such as the label of
      // a mixture's component)
      std::unique_ptr<IndependentProposalKernel> prior(from_proposal ? get_prior_as_simulate_only_proposal(model, parameters) : NULL);
      point = (from_proposal ? prior.get() : proposal_in)->independent_simulate(other);
      check_moved = false; // (known now)
    }
    catch (...)
    {
      check_moved = !from_proposal;
    }
    std::string left;
    for (auto i = point.vector_begin(); i != point.vector_end(); ++i)
      if (!moved.count(i->first))
        left += (left.empty() ? "" : ", ") + i->first;
    if (!left.empty())
      ilike::stop(SMCMarginal::unmoved_message(who, left));
  }

  SMCGeneric *alg;
  if (backward)
  {
    // (TW-S1) the forward kernel needs a density for the backward-kernel
    // weight (as for the mixture); L = reverse
    alg = new SMCGeneric(rng, seed, the_data, algorithm_parameters, number_of_particles,
                         smc_iterations_to_store, kernel, NULL, resampling_criterion,
                         adaptive_target_criterion, sequencer_info[3], smc_termination,
                         sequencer_variables, sequencer_schedules, likelihood_estimators,
                         proposal_in, without_cancelled_index, full_index,
                         plan.proposal_is_evaluated, results_name_in);
    const std::pair<bool, bool> leaves = kernel_known_to_leave(model, info);
    alg->set_kernel_leaves(leaves.first, leaves.second);
  }
  else
    alg = new SMCMarginal(rng, seed, the_data, algorithm_parameters, number_of_particles,
                          smc_iterations_to_store, kernel, resampling_criterion,
                          adaptive_target_criterion, sequencer_info[3], smc_termination,
                          sequencer_variables, sequencer_schedules, likelihood_estimators,
                          proposal_in, without_cancelled_index, full_index,
                          plan.proposal_is_evaluated, results_name_in);
  if (check_moved)
    static_cast<SMCMarginal*>(alg)->set_moved_variables(moved);
  alg->set_sequence_names(own_sequence_names(sequencer_types, sequencer_variables)); // (C5240)
  apply_resampling_scheme(alg, model, who);
  apply_pareto_smoothing(alg, model);
  // (MIS-5, P2) a constant target with a fixed schedule: average the steps
  {
    bool constant = (sequencer_schedules.size() == 1) && (sequencer_schedules[0].size() >= 2) &&
                    (dynamic_cast<PositiveSMCCriterion*>(adaptive_target_criterion) != NULL);
    if (constant)
      for (double value : sequencer_schedules[0])
        if (value != sequencer_schedules[0][0])
          constant = false;
    alg->set_average_steps(constant);
  }
  if (rejuvenate)
  {
    // the moves without the kernel: the recipe without its last move
    RecipeValue moves_only = RecipeValue::list();
    std::vector<std::string> keys = model.names();
    for (size_t k = 0; k < model.size(); ++k)
    {
      const std::string &key = keys[k];
      if (key == "smc_kernel")
        continue;
      if (key == "order_of_mcmc")
      {
        (void)model.contains(key);
        std::vector<double> order(order_of_moves.begin(), order_of_moves.end() - 1);
        moves_only.push_back(RecipeValue(order), key);
      }
      else if (key == "mh_proposal")
      {
        if (model["mh_proposal"].size() > 1)
        {
          RecipeValue proposals = RecipeValue::list();
          for (size_t j = 0; j + 1 < model["mh_proposal"].size(); ++j)
            proposals.push_back(model["mh_proposal"][j]);
          moves_only.push_back(proposals, key);
        }
      }
      else
      {
        moves_only.push_back(model[k], key);
        // (the moves are read from this copy: note them as read in the recipe itself, for check_section_keys)
        if (key.find("proposal") != std::string::npos)
          (void)model.contains(key);
      }
    }
    {
      MCMC *rejuvenation = make_mcmc(with_held_sequence(moves_only, plan, sequencer_types, sequencer_variables), parameters, the_data, mcmc_termination_method, mcmc_weights_method, full_index, likelihood_estimators);
      refuse_esjd_outside_mcmc_moves(rejuvenation->get_proposals(), who);
      alg->set_rejuvenation(rejuvenation);
    }
  }
  if (twisting)
  {
    // one psi per move: a fixed schedule of one sequence (S + 1 values, S - 1 moves)
    if (dynamic_cast<PositiveSMCCriterion*>(adaptive_target_criterion) == NULL)
      ilike::stop(who + ": twisting needs a fixed schedule (one policy step per move): remove target = … (the paper's schedule is fixed too).");
    if (sequencer_schedules.size() != 1)
      ilike::stop(who + ": twisting with several sequences is not written yet.");
    RecipeValue entry = model["twisting"];
    if (!entry.contains("builtin"))
      ilike::stop(who + ": twisting is controlled(…).");
    BuiltinArguments a = bind_builtin(entry["builtin"], BuiltinRole::Twisting, parameters);
    if (a.builtin() != "controlled")
      ilike::stop(who + ": twisting = " + a.builtin() + "(…) is for particle filters; an SMC sampler takes controlled(…).");
    ControlledSettings settings;
    std::string refine = a.string("refine");
    if (refine != "incremental")
      ilike::stop(who + ": controlled(refine = " + refine + "): an SMC sampler refines incrementally.");
    settings.iterations = size_t(a.integer("iterations"));
    settings.diagonal = a.logical("diagonal");
    settings.warm_start = controlled_warm_start(a);
    if (a.string("start") != "none")
      ilike::stop(who + ": controlled(start = \"" + a.string("start") + "\"): the coarse start is for particle filters with bridges.");
    if (a.given("ess")) {
      settings.rule = ControlledSettings::Rule::ess;
      settings.ess = a.real("ess");
    }
    const size_t values = sequencer_schedules[0].size();
    alg->set_controlled(settings, (values >= 2) ? values - 2 : 0);
  }
  delete full_index;
  delete without_priors_index;
  return alg;
}

// [[Rcpp::export]]
Rcpp::NumericVector do_smc_marginal(
    const Rcpp::List &model_R, const Rcpp::List &parameters_R,
    const Rcpp::List &algorithm_parameter_list_R, size_t number_of_particles,
    const Rcpp::List &smc_sequencer_method_R, const Rcpp::List &adaptive_target_method_R,
    const Rcpp::List &smc_termination_method_R, size_t smc_iterations_to_store,
    bool write_to_file_at_each_iteration, const std::string &results_name_in, size_t seed,
    const std::string &weighting,
    const Rcpp::List &mcmc_termination_method_R, const Rcpp::List &mcmc_weights_method_R) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);
  RecipeValue smc_sequencer_method = recipe_from_R(smc_sequencer_method_R);
  RecipeValue adaptive_target_method = recipe_from_R(adaptive_target_method_R);
  RecipeValue smc_termination_method = recipe_from_R(smc_termination_method_R);

  RandomNumberGenerator rng;
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;

  SMCGeneric *alg = get_smc_marginal(
      &rng, &the_data, model, parameters, algorithm_parameters, number_of_particles,
      smc_sequencer_method, adaptive_target_method, smc_termination_method, smc_iterations_to_store,
      write_to_file_at_each_iteration ? results_name_in : std::string(""), &seed,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators, weighting,
      recipe_from_R(mcmc_termination_method_R), recipe_from_R(mcmc_weights_method_R));

  apply_output_options(model, alg, results_name_in);
  // parallel = TRUE (set by SMC_marginal as an element of the recipe): the
  // work at each particle that draws nothing, in parallel threads
  if (model.contains("marginal_parallel") && (model["marginal_parallel"]).as_bool())
    alg->set_parallel(true);
  // grain_size: the rejuvenation moves' particles per chunk
  if (model.contains("marginal_grain_size"))
    alg->set_chunk_size(size_t(model["marginal_grain_size"].as_double()));

  // owned here, so that an interrupt (or an error) frees them (dev/plan.md 3.11)
  std::unique_ptr<SMC> alg_owner(alg);
  reset_nan_weight_count();
  check_section_keys(model, "SMC");
  SMCOutput *output = alg->run();
  std::unique_ptr<SMCOutput> output_owner(output);
  warn_if_nan_weights();
  warn_if_parallel_refused(alg);

  if (!write_to_file_at_each_iteration) {
    if (strcmp(results_name_in.c_str(), "") != 0)
      output->write(results_name_in.c_str());
  }
  Rcpp::NumericVector result = evidence_result(output);
  // (dev/algorithms/smc.md MIS-5, P2) a constant target (population Monte
  // Carlo, sequence = repeat(T)): every step's estimate is of Z, and their
  // average, also unbiased, is returned, with each step's in "iterations"
  if (alg->averages_steps() && !alg->get_step_log_estimates().empty() && !result.hasAttribute("sign")) {
    const std::vector<double> &steps = alg->get_step_log_estimates();
    result[0] = log_sum_exp(arma::colvec(steps)) - std::log(double(steps.size()));
    result.attr("iterations") = Rcpp::wrap(steps);
  }
  add_mixture_results(result, alg, output, false); // (MIS-5, P3)
  return result;
}

static size_t enk_estimator_type(const RecipeValue &model)
{
  if (!model.contains("enk_estimator"))
    return 0;
  return enk_estimator_type_from_name(model["enk_estimator"].as_string(), "IENKI");
}

// shifter = sqrt() moves the members by I - K H, H the measurement's matrix
static void refuse_square_root_without_matrix(const EnsembleShifter *shifter, const std::vector<MeasurementCovarianceEstimator *> &estimators)
{
  if (dynamic_cast<const SquareRootEnsembleShifter *>(shifter) == NULL)
    return;
  for (const MeasurementCovarianceEstimator *estimator : estimators)
    if (!estimator->has_sqrt_adjustment())
      ilike::stop("shifter = sqrt(): the square-root update needs the matrix of a linear measurement, linear_gaussian(...); this model has a "
           "nonlinear_gaussian(...) measurement or a simulator. Use shifter = stochastic() or adjustment().");
}

// (NS-E, smc.md V4) IENKI(estimator = …): the names shared with SMC
// (product, path, corrected_path) and EnKI's own (gaussian,
// unbiased_gaussian), as EnsembleKalmanInversion's estimator types 0-4
EnsembleKalmanInversion *get_enki(
    RandomNumberGenerator *rng, Data *the_data, const RecipeValue &model,
    const RecipeValue &parameters, const Parameters &algorithm_parameters,
    size_t number_of_ensemble_members, const RecipeValue &mcmc_termination_method,
    const RecipeValue &mcmc_weights_method, const RecipeValue &enk_sequencer_method,
    const RecipeValue &adaptive_target_method, const RecipeValue &enk_termination_method,
    size_t enk_iterations_to_store, bool write_to_file_at_each_iteration,
    bool parallel_in, size_t grain_size_in, const std::string &results_name_in,
    size_t *seed, std::deque<Data> &data_created_in_get_likelihood_estimators,
    std::deque<Data> &data_created_in_get_measurement_covariance_estimators) {
  std::vector<LikelihoodEstimator *> likelihood_estimators;
  std::vector<MeasurementCovarianceEstimator *> estimators;
  IndependentProposalKernel *proposal_in;

  RecipeValue sequencer_info =
      get_smc_sequencer_info(model, parameters, enk_sequencer_method,
                             BuiltinRole::EnKSequence);
  std::vector<std::string> sequencer_types = sequencer_info[0];
  std::vector<std::string> sequencer_variables = sequencer_info[1];
  std::vector<std::vector<double>> sequencer_schedules = sequencer_info[2];

  std::vector<int> factors_affected_by_smc_sequence;
  if (sequencer_info.length() >= 5) {
    std::vector<int> factors_affected_by_smc_sequence_temp = sequencer_info[4];
    for (auto &k : factors_affected_by_smc_sequence_temp) k = k - 1;
    factors_affected_by_smc_sequence = factors_affected_by_smc_sequence_temp;
  }

  VectorIndex *without_cancelled_index = NULL;
  VectorIndex *without_priors_index = NULL;
  VectorIndex *full_index = NULL;

  CancellationPlan plan;

  proposal_in = get_prior_as_simulate_only_proposal(model, parameters);
  refuse_intrinsic_prior_draws(model, proposal_in, "an ensemble Kalman method", false);

  // the scale the ensemble moves on: transform = … in the algorithm section
  // (C209; the ensemble starts from the transformed prior sample, the
  // simulators get the model's scale, outputs are on the model's scale)
  std::shared_ptr<Transform> transform = NULL;
  if (model.contains("algorithm_transform"))
    transform.reset(transform_from_recipe(model["algorithm_transform"]));

  std::vector<size_t> enk_indices =
      get_enk_likelihood_indices(model, parameters);

  likelihood_estimators = get_likelihood_estimators(
      rng, seed, the_data, model, parameters, algorithm_parameters, KernelDeclaration(),
      sequencer_types, sequencer_variables, sequencer_schedules, proposal_in,
      without_cancelled_index, without_priors_index, full_index, plan,
      factors_affected_by_smc_sequence,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);

  estimators = get_measurement_covariance_estimators(
      rng, seed, the_data, model, parameters, enk_indices, transform,
      data_created_in_get_measurement_covariance_estimators);

  // note that this will always result in the temperature being adapted in the
  // SMC algorithm (not smcfixed)

  MCMC *the_mcmc =
      make_mcmc(with_appended_factors(model, plan), parameters, the_data, mcmc_termination_method,
                mcmc_weights_method, full_index, likelihood_estimators);

  SMCCriterion *adaptive_target_criterion = get_adaptive_target_method(
      model, parameters, adaptive_target_method, number_of_ensemble_members);

  SMCTermination *enk_termination =
      get_smc_termination_method(model, parameters, enk_termination_method);

  EnsembleShifter *shifter = get_enk_shifter_method(model, parameters);
  refuse_square_root_without_matrix(shifter, estimators);

  // an ABC factor gives its simulator only
  if (model.contains("factor"))
    for (size_t i = 0; i < model["factor"].size(); ++i) {
      const RecipeValue &factor = model["factor"][i];
      if (!factor.is_list() || !factor.contains("sbi_likelihood") || !factor["sbi_likelihood"].contains("type") ||
          (!enk_indices.empty() && (std::find(enk_indices.begin(), enk_indices.end(), i) == enk_indices.end())))
        continue;
      const std::string type = factor["sbi_likelihood"]["type"].as_string();
      if ((type.size() > 4) && (type.substr(type.size() - 4) == "_abc"))
        inform_once("IENKI: the tolerance of " + type + " is not used: the simulator alone is, with the covariance of its noise estimated from "
                    "the ensemble. To count the kernel as noise, add it to what the simulator draws.");
    }

  EnsembleKalmanInversion *alg;
  if (write_to_file_at_each_iteration) {
    alg = new EnsembleKalmanInversion(
        rng, seed, the_data, number_of_ensemble_members,
        enk_iterations_to_store, shifter, adaptive_target_criterion,
        sequencer_info[3], enk_termination,
        sequencer_variables[sequencer_variables.size() - 1],
        sequencer_schedules[sequencer_schedules.size() - 1], proposal_in,
        likelihood_estimators, estimators, transform, 1.0, enk_estimator_type(model), parallel_in,
        grain_size_in, results_name_in.c_str());
  } else {
    alg = new EnsembleKalmanInversion(
        rng, seed, the_data, number_of_ensemble_members,
        enk_iterations_to_store, shifter, adaptive_target_criterion,
        sequencer_info[3], enk_termination,
        sequencer_variables[sequencer_variables.size() - 1],
        sequencer_schedules[sequencer_schedules.size() - 1], proposal_in,
        likelihood_estimators, estimators, transform, 1.0, enk_estimator_type(model), parallel_in,
        grain_size_in, "");
  }
  delete full_index; // MCMC moves keep their own copies of it
  alg->set_sequence_names(own_sequence_names(sequencer_types, sequencer_variables)); // (C5240)
  // (C280) EnKI takes no MCMC (no constructor has one): the one made above
  // (whose making checks the moves) is not kept, and was leaked before
  delete the_mcmc;
  return alg;
}

// [[Rcpp::export]]
double
do_enki(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
        const Rcpp::List &algorithm_parameter_list_R, size_t number_of_ensemble_members,
        const Rcpp::List &mcmc_termination_method_R, const Rcpp::List &mcmc_weights_method_R,
        const Rcpp::List &enk_sequencer_method_R, const Rcpp::List &adaptive_target_method_R,
        const Rcpp::List &enk_termination_method_R, size_t enk_iterations_to_store,
        bool write_to_file_at_each_iteration, bool parallel_in,
        size_t grain_size_in, const std::string &results_name_in, size_t seed) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);
  RecipeValue mcmc_termination_method = recipe_from_R(mcmc_termination_method_R);
  RecipeValue mcmc_weights_method = recipe_from_R(mcmc_weights_method_R);
  RecipeValue enk_sequencer_method = recipe_from_R(enk_sequencer_method_R);
  RecipeValue adaptive_target_method = recipe_from_R(adaptive_target_method_R);
  RecipeValue enk_termination_method = recipe_from_R(enk_termination_method_R);

  RandomNumberGenerator rng;
  rng.seed(seed); // (C2510) for the noise of the perturbed observations

  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;

  EnsembleKalmanInversion *alg = get_enki(
      &rng, &the_data, model, parameters, algorithm_parameters,
      number_of_ensemble_members, mcmc_termination_method, mcmc_weights_method,
      enk_sequencer_method, adaptive_target_method, enk_termination_method,
      enk_iterations_to_store, write_to_file_at_each_iteration, parallel_in,
      grain_size_in, results_name_in, &seed,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);
  // (C2070) the number of threads for parallel = TRUE
  if (model.contains("number_of_threads"))
    alg->set_number_of_threads(size_t((model["number_of_threads"]).as_double()));

  // (C1761) the ensembles' weight updates count NaN weights (C570), but this
  // entry point never reset or reported the count
  reset_nan_weight_count();
  check_section_keys(model, "IENKI");
  EnsembleKalmanOutput *output = alg->run();
  warn_if_nan_weights();

  if (!write_to_file_at_each_iteration) {
    if (strcmp(results_name_in.c_str(), "") != 0)
      output->write(results_name_in.c_str());
  }

  double log_likelihood = output->log_likelihood;

  delete output;
  delete alg;

  return log_likelihood;
}

// MFDS's transform maps the ensemble's (Gaussian) scale to the model's; the
// other direction is not needed (the initial ensemble is given on the
// ensemble's scale)
static Parameters mfds_no_transform_to_ensemble_scale(const Parameters &parameters)
{
  ilike::stop("MFDS: internal: no map from the model's scale to the ensemble's.");
}

// (dev/algorithms/kalman.md MA) the covariance of the Gaussian ABC kernels of
// the data (in the order of data_variables), and in text what it is; empty
// when no factor has one. all: every data variable needs one.
static arma::mat mfds_kernel_noise(const RecipeValue &model, const RecipeValue &parameters, const Data &observed, bool summaries,
                                   const std::vector<std::string> &data_variables, bool all, std::string &text)
{
  if (!model.contains("factor"))
    return arma::mat();
  std::map<std::string, arma::colvec> variances;
  const RecipeValue &factors = model["factor"];
  for (size_t i = 0; i < factors.size(); ++i) {
    if (!factors[i].is_list() || !factors[i].contains("sbi_likelihood") || !factors[i].contains("data_variable"))
      continue;
    const RecipeValue &sbi = factors[i]["sbi_likelihood"];
    const std::string type = sbi.contains("type") ? sbi["type"].as_string() : std::string("");
    if ((type == "euclidean_uniform_abc") || (type == "lp_uniform_abc") || (type == "wasserstein_abc") || (type == "mmd_abc") || (type == "ienki_abc"))
      inform_once("MFDS: the tolerance of " + type + " is not used: the simulator alone is, with its noise estimated. With gaussian_abc the "
                  "kernel is part of the noise.");
    if (type != "gaussian_abc")
      continue;
    const RecipeValue info = get_abc_euclidean_uniform_parameter_info(parameters, sbi, type);
    const double tolerance = info[2];
    const std::string scale_variable = info[4];
    const arma::colvec scale = info[5];
    if (!(tolerance > 0.0) || !std::isfinite(tolerance))
      ilike::stop("MFDS: the tolerance of gaussian_abc must be positive and finite (noise = estimated uses the simulator alone).");
    if (scale.is_empty() && !scale_variable.empty())
      ilike::stop("MFDS: gaussian_abc has scale_variable = " + scale_variable + " but no scale, so the kernel's width is not known: give scale "
           "(noise = estimated uses the simulator alone).");
    const std::vector<std::string> names = split(factors[i]["data_variable"].function_pointer<StringPtr>()(), ';');
    size_t size = 0;
    for (const std::string &name : names)
      size = size + observed[name].n_elem;
    if (!scale.is_empty() && (scale.n_elem != size))
      ilike::stop("MFDS: the scale of gaussian_abc has " + std::to_string(scale.n_elem) + " values, but its data" +
           (summaries ? std::string("'s summaries") : std::string("")) + " have " + std::to_string(size) + ".");
    size_t offset = 0;
    for (const std::string &name : names) {
      arma::colvec sd(observed[name].n_elem, arma::fill::value(tolerance));
      if (!scale.is_empty())
        sd = tolerance*scale.subvec(offset, offset + sd.n_elem - 1);
      if (!sd.is_finite() || !(arma::abs(sd).min() > 0.0))
        ilike::stop("MFDS: the scale of gaussian_abc must be positive.");
      offset = offset + sd.n_elem;
      variances[name] = arma::square(sd);
    }
    char value[32];
    std::snprintf(value, sizeof(value), "%g", tolerance);
    text = "that of the ABC kernel (tolerance " + std::string(value) + (scale.is_empty() ? "" : ", times the scale") + ")";
  }
  if (variances.empty())
    return arma::mat();
  arma::colvec diagonal;
  for (const std::string &name : data_variables) {
    auto found = variances.find(name);
    if ((found == variances.end()) && all)
      ilike::stop("MFDS: noise = known needs a known noise for all the data, but " + name + " is simulated without a Gaussian ABC kernel "
           "(noise = auto adds the noise of the simulators, estimated from the ensemble).");
    diagonal = arma::join_cols(diagonal, (found == variances.end()) ? arma::colvec(observed[name].n_elem, arma::fill::zeros) : found->second);
  }
  return arma::diagmat(diagonal);
}

// MFDS: the ensemble Kalman method of Huang, Huang, Reich & Stuart
// (arXiv-2204.04386v2; dev/plan.md 3.16). The posterior is the fixed point of
// a filtering problem: each iteration inflates the ensemble about its mean
// (prediction) and updates it with the augmented observation [y; prior mean]
// of [simulated data; theta], whose noise is scaled by 1/delta_t (analysis).
// The prior must be built-in Gaussian; the likelihood is a simulator
// (simulate_data_model, data_variable, optional summary_statistics). The
// shifter (enk_shifter) is stochastic (EKI, default) or adjustment (EAKI).
// There is no evidence estimate.
// [[Rcpp::export]]
void do_enkmfds(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                size_t number_of_ensemble_members, size_t number_of_iterations,
                double delta_t, size_t iterations_to_store,
                const std::string &results_name_in, size_t seed,
                bool parallel_in, size_t grain_size_in,
                const std::string &noise, double tolerance, bool tolerance_given) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);

  if (!((delta_t > 0.0) && (delta_t < 1.0)))
    ilike::stop("MFDS: delta_t must be between 0 and 1.");
  if (number_of_iterations < 1)
    ilike::stop("MFDS: number_of_iterations must be at least 1.");
  if (number_of_ensemble_members < 2)
    ilike::stop("MFDS: at least two ensemble members are needed.");

  RandomNumberGenerator rng;
  rng.seed(seed); // (C2510) for the noise of the perturbed observations
  Data the_data = get_data(model);

  // what the lowering of a file in the ilike language prepared for MFDS
  // (dev/plan.md 3.16): a joint simulator of the likelihood, the Gaussian
  // prior's moments, the map to the model's scale, or why they are missing
  RecipeValue mfds;
  bool has_mfds = model.contains("mfds");
  if (has_mfds)
    mfds = model["mfds"];

  // the Gaussian prior (on the scale the ensemble moves on): its means are
  // the artificial observation of the parameters
  Parameters prior_means;
  Parameters prior_covariances;
  std::vector<std::string> log_variables;
  if (has_mfds && mfds.contains("prior")) {
    Data moments = mfds["prior"].function_pointer<DataPtr>()();
    std::vector<std::string> names = moments.get_vector_variables();
    for (const std::string &name : names) {
      if (name.find(':') != std::string::npos)
        continue;
      prior_means[name] = moments[name];
      prior_covariances[name] = moments[name + ":cov"];
      if (std::find(names.begin(), names.end(), name + ":log") != names.end())
        log_variables.push_back(name);
    }
  } else {
    if (has_mfds && mfds.contains("prior_reason"))
      ilike::stop("MFDS needs a Gaussian prior (or a log-normal one, or a transformation of a Gaussian), but " +
           mfds["prior_reason"].as_string() + ".");
    get_gaussian_prior_moments(model, parameters, prior_means, prior_covariances, log_variables);
  }

  // the simulator of the data: generated for the whole likelihood, or the
  // one factor with a simulator
  SimulateModelPtr simulate_data_model = NULL;
  std::vector<std::string> data_variables;
  std::shared_ptr<Transform> summary_statistics = NULL;
  if (has_mfds && mfds.contains("simulate")) {
    simulate_data_model = mfds["simulate"].function_pointer<SimulateModelPtr>();
    data_variables = split(mfds["data_variable"].function_pointer<StringPtr>()(), ';');
  } else {
    if (has_mfds && mfds.contains("simulate_reason"))
      ilike::stop("MFDS needs a likelihood it can simulate, but " + mfds["simulate_reason"].as_string() + ".");
    if (model.contains("factor")) {
      RecipeValue factors = model["factor"];
      for (size_t i = 0; i < factors.size(); ++i) {
        RecipeValue current_factor = factors[i];
        if (!current_factor.contains("simulate_data_model"))
          continue;
        if (simulate_data_model != NULL)
          ilike::stop("MFDS: only one simulate_data_model is allowed.");
        simulate_data_model =
            current_factor["simulate_data_model"].function_pointer<SimulateModelPtr>();
        if (!current_factor.contains("data_variable"))
          ilike::stop("MFDS: the factor with simulate_data_model must also have data_variable.");
        data_variables = split(current_factor["data_variable"].function_pointer<StringPtr>()(), ';');
        if (current_factor.contains("summary_statistics"))
          summary_statistics = std::make_shared<Transform>(
              current_factor["summary_statistics"].function_pointer<SummaryStatisticsPtr>());
      }
    }
  }
  if (simulate_data_model == NULL)
    ilike::stop("MFDS: the model needs a simulate_data_model (and data_variable) for the likelihood.");
  // (C2860) with summaries, the simulations' are compared with the data's
  // (before, with the data themselves)
  if (summary_statistics != NULL)
    the_data = summary_statistics->transform(the_data);

  // the map from the Gaussian scale to the model's parameters: exp for
  // log-normal priors, or the user's transform (with which the prior
  // statements give the Gaussian itself)
  TransformPtr to_model = NULL;
  if (model.contains("algorithm_transform"))
    ilike::stop("MFDS: transform = auto (or a list) is not available: the prior must be Gaussian on the scale the ensemble "
         "moves on, which log-normal priors already are on the log scale; for other cases give your own transformation "
         "(transform = cpp::f, from the Gaussian scale to the model's).");
  if (model.contains("mfds_transform")) {
    if (!log_variables.empty())
      ilike::stop("MFDS: with transform = …, the prior gives the Gaussian on the scale the ensemble moves on, so it must be "
           "norm or mvnorm (" + log_variables[0] + " has a log-normal prior).");
    to_model = model["mfds_transform"].function_pointer<TransformPtr>();
  } else if (!log_variables.empty()) {
    if (!has_mfds || !mfds.contains("log_transform"))
      ilike::stop("MFDS: log-normal priors need a recipe in the ilike language.");
    to_model = mfds["log_transform"].function_pointer<TransformPtr>();
  }
  std::shared_ptr<Transform> transform = NULL;
  if (to_model != NULL)
    transform = std::make_shared<Transform>(&mfds_no_transform_to_ensemble_scale, to_model);

  // the initial ensemble, drawn from the prior (with the streams' convention
  // of the ensemble workers: seed, then advance the seed by the ensemble size),
  // on the Gaussian scale (the log of log-normal variables)
  std::unique_ptr<IndependentProposalKernel> prior(get_prior_as_simulate_only_proposal(model, parameters));
  rng.seed(seed);
  std::vector<Parameters> initial_points;
  initial_points.reserve(number_of_ensemble_members);
  for (size_t i = 0; i < number_of_ensemble_members; ++i) {
    Parameters point = prior->independent_simulate(rng);
    for (const std::string &name : log_variables)
      point[name] = arma::log(point[name]);
    initial_points.push_back(point);
  }
  seed = seed + number_of_ensemble_members;

  // (dev/algorithms/kalman.md MK) the noise of the data: known (from the
  // model) wherever it can be, or estimated from the ensemble
  bool noise_available = has_mfds && mfds.contains("noise");
  std::string noise_reason = (has_mfds && mfds.contains("noise_reason")) ? mfds["noise_reason"].as_string()
                                                                         : std::string("the likelihood is a simulator");
  // (MA) an ABC likelihood with a Gaussian kernel: the data are the simulator's
  // output (or its summaries) plus noise of covariance tolerance^2 scale^2,
  // which the simulator does not include
  arma::mat kernel_noise;
  bool simulator_deterministic = false;
  std::string kernel_text;
  if (!noise_available && (noise != "estimated"))
    kernel_noise = mfds_kernel_noise(model, parameters, the_data, summary_statistics != NULL, data_variables, noise == "known", kernel_text);
  if ((noise == "known") && (kernel_noise.n_elem > 0)) {
    simulator_deterministic = true;
    Parameters point = prior_means.deep_copy();
    if (to_model != NULL)
      point = to_model(point);
    RandomNumberGenerator other;
    other.seed(seed + 1);
    const Data a = simulate_data_model(other, point), b = simulate_data_model(other, point);
    for (const std::string &name : data_variables)
      if (!arma::approx_equal(a[name], b[name], "absdiff", 0.0))
        ilike::stop("MFDS: with an ABC kernel, noise = known takes the kernel's noise as all there is, for a simulator with no randomness, but two simulations of " +
             name + " at the same parameters differ. Use noise = auto, which adds the simulator's noise, estimated from the ensemble.");
  }
  if ((noise == "known") && !noise_available && !simulator_deterministic)
    ilike::stop("MFDS: noise = known needs Gaussian data whose covariance depends on no parameter, but " + noise_reason +
         " (noise = estimated estimates it from the ensemble).");
  bool noise_known = noise_available && (noise != "estimated");
  std::shared_ptr<Transform> known_measurement = NULL;
  std::vector<arma::mat> known_noise;
  if (noise_known) {
    // (at any value of the parameters: the prior mean, on the model's scale)
    Parameters point = prior_means.deep_copy();
    if (to_model != NULL)
      point = to_model(point);
    Data covariances = mfds["noise"].function_pointer<TransformPtr>()(point);
    for (const std::string &name : data_variables) {
      arma::mat covariance = covariances[name], factor;
      if ((covariance.n_rows != the_data[name].n_elem) || (covariance.n_cols != covariance.n_rows))
        ilike::stop("MFDS: the noise covariance of " + name + " is " + std::to_string(covariance.n_rows) + " x " +
             std::to_string(covariance.n_cols) + ", but " + name + " has " + std::to_string(the_data[name].n_elem) + " values.");
      if (!covariance.is_finite() || !arma::chol(factor, arma::symmatu(covariance)))
        ilike::stop("MFDS: the noise covariance of " + name + " is not positive definite (every value of " + name +
             " needs a distribution with positive noise).");
      known_noise.push_back(covariance);
    }
    known_measurement = std::make_shared<Transform>(new AugmentedMeasurementTransformComponent(
        mfds["mean"].function_pointer<TransformPtr>(), to_model, prior_means.get_vector_variables()));
  } else if (kernel_noise.n_elem > 0)
    inform_once("MFDS: the noise covariance is " + kernel_text +
                (simulator_deterministic ? std::string(", and the simulator adds none.") : ", plus the simulator's, estimated from the ensemble."));
  else if (noise == "auto")
    inform_once("MFDS: the noise covariance is estimated from the ensemble, since " + noise_reason + ".");

  // without a shifter, the adjustment update when the noise is known (it
  // follows the method's Gaussian equations with no further random numbers),
  // else the stochastic one
  EnsembleShifter *shifter = NULL;
  // (a simulator with no randomness behind an ABC kernel: known too)
  const bool all_noise_known = noise_known || simulator_deterministic;
  if (all_noise_known && !has_enk_shifter_method(model)) {
    inform_once("MFDS: no shifter set: using adjustment(), as the noise covariance is known.");
    shifter = new AdjustmentEnsembleShifter();
  } else
    shifter = get_enk_shifter_method(model, parameters);
  if (dynamic_cast<SquareRootEnsembleShifter*>(shifter) != NULL) {
    delete shifter;
    ilike::stop("MFDS: enk_shifter ilike::sqrt is not available for MFDS; use ilike::stochastic or ilike::adjustment.");
  }

  // (MS) the stopping rule needs an ensemble that settles: no noise from
  // simulated data or perturbed observations
  if ((tolerance > 0.0) && (!all_noise_known || (dynamic_cast<AdjustmentEnsembleShifter*>(shifter) == NULL))) {
    const bool stochastic = all_noise_known;
    delete shifter;
    std::string why = stochastic ? std::string("the stochastic update perturbs the ensemble at every iteration (shifter = adjustment() does not)")
                                 : "the noise covariance is estimated from simulated data at every iteration" +
                                   ((noise == "estimated") ? std::string(" (noise = known does not)") : ", since " + noise_reason);
    if (tolerance_given)
      ilike::stop("MFDS: tolerance is not available here: " + why + ", so the ensemble never settles. Give number_of_iterations instead.");
    ilike::stop("MFDS: number_of_iterations is needed: without it, MFDS stops when the ensemble has settled, but here " + why + ", so it never does.");
  }

  std::unique_ptr<EnsembleKalmanMFDS> alg(new EnsembleKalmanMFDS(
      &rng, &seed, &the_data, iterations_to_store, initial_points, shifter, delta_t,
      number_of_iterations, prior_means, prior_covariances, simulate_data_model,
      noise_known ? 3 : 2, // the joint update of the augmented observation
      summary_statistics, transform, data_variables, parallel_in, grain_size_in, results_name_in,
      known_measurement, known_noise, kernel_noise, simulator_deterministic));
  // (C2070) the number of threads for parallel = TRUE
  if (model.contains("number_of_threads"))
    alg->set_number_of_threads(size_t((model["number_of_threads"]).as_double()));
  alg->set_tolerance(tolerance);

  check_section_keys(model, "MFDS");
  std::unique_ptr<EnsembleKalmanOutput> output(alg->run());
  if (tolerance > 0.0) {
    if (alg->has_settled())
      inform_once("MFDS: the ensemble settled after " + std::to_string(alg->get_iterations_made()) + " iterations.");
    else {
      char left[32];
      std::snprintf(left, sizeof(left), "%.2g", alg->get_distance_left());
      ilike::warning("MFDS: the ensemble had not settled after " + std::to_string(number_of_iterations) + " iterations: it is about " +
                    std::string(left) + " posterior standard deviations from where it is going (tolerance " +
                    [&]() { char t[32]; std::snprintf(t, sizeof(t), "%g", tolerance); return std::string(t); }() +
                    "). Use more iterations (number_of_iterations is the most made).");
    }
  }
}

// (dev/algorithms/kalman.md QM-12) a state-space model whose data read a
// latent Gaussian observation (the measurement factor's data, not data) is
// filtered by enkf only
static void refuse_latent_measurement(const RecipeValue &model, const std::string &filter)
{
  if (!model.contains("factor"))
    return;
  const RecipeValue &factors = model["factor"];
  for (size_t i = 0; i < factors.size(); ++i)
    if (factors[i].is_list() && factors[i].contains("latent_measurement"))
      ilike::stop(filter + ": the data's density reads " + factors[i]["latent_measurement"].as_string() + ", the data of a Gaussian measurement "
           "factor that are not data (a latent Gaussian observation); such a model is filtered by enkf(…) only.");
}

// an observation that is NaN: the filters' updates have no step without one, and
// the likelihood was NaN with no message
static void refuse_missing_observations(const Data &data, const std::string &variable, size_t first, size_t last, const std::string &who)
{
  const arma::mat *y = data.find_vector(variable);
  if (y == NULL)
    return;
  for (size_t t = first; (t <= last) && (t < y->n_rows); ++t)
    if (y->row(t).has_nan())
      ilike::stop(who + ": row " + std::to_string(t + 1) + " of the data " + variable + " is NaN, and missing observations are not available: "
           "remove that time (with ssm(...) giving the time step), or fill it in.");
}

KalmanFilter *get_kalman_filter(Data *the_data, const RecipeValue &model,
                                const RecipeValue &parameters,
                                const Parameters &algorithm_parameters,
                                size_t kf_iterations_to_store,
                                bool write_to_file_at_each_iteration,
                                const std::string &results_name_in) {
  refuse_latent_measurement(model, "The Kalman filter");
  RecipeValue prior_mean_and_covariance =
      get_prior_mean_and_covariance(model, parameters);

  arma::colvec prior_mean_in = prior_mean_and_covariance[0];
  arma::mat prior_covariance_in = prior_mean_and_covariance[1];

  KalmanPredictor *predictor_in = get_kalman_predictor(model, parameters);

  std::vector<KalmanUpdater *> updaters_in =
      get_kalman_updaters(model, parameters);

  // (dev/algorithms/state-space.md ST1) several transition statements: a stacked state
  std::vector<std::string> layout_names;
  std::vector<size_t> layout_sizes;
  if (model.contains("transition_model") && (model["transition_model"].size() > 1))
    make_stacked_kalman(model, parameters, prior_mean_in, prior_covariance_in, predictor_in, updaters_in,
                        layout_names, layout_sizes);

  RecipeValue filtering_info = get_ssm_info(model, parameters, the_data);

  std::string index_name_in = filtering_info[0];
  size_t first_index_in = filtering_info[1];
  size_t last_index_in = filtering_info[2];
  for (const KalmanUpdater *updater : updaters_in)
    refuse_missing_observations(*the_data, updater->get_measurement_variable(), first_index_in, last_index_in, "The Kalman filter");
  std::string time_name_in = filtering_info[3];
  double initial_time_in = filtering_info[4];
  std::string time_diff_name_in = filtering_info[5];
  double update_time_step_in = filtering_info[6];
  size_t predictions_per_update_in = filtering_info[7];

  if (first_index_in > last_index_in)
    ilike::stop("Cannot construct a filter where the first index is bigger than the "
         "last.");

  for (auto i = updaters_in.begin(); i != updaters_in.end(); ++i) {
    if (((*i)->get_measurement_variable() == "") &&
        (last_index_in >= the_data->min_n_rows()))
      ilike::stop("Last index goes past the end of the data.");

    if (((*i)->get_measurement_variable() != "") &&
        (last_index_in >= (*the_data)[(*i)->get_measurement_variable()].n_rows))
      ilike::stop("Last index goes past the end of the data.");
  }

  // KalmanPredictor* predictor_in = new
  // ExactKalmanPredictor(transition_model_A,
  //                                                          transition_model_Q);
  // KalmanUpdater* updater_in = new ExactKalmanUpdater(measurement_model_H,
  //                                                    measurement_model_R);


  KalmanFilter *filter = NULL;
  if (write_to_file_at_each_iteration) {
    filter = new KalmanFilter(the_data, kf_iterations_to_store,
                            // state_name_in,
                            prior_mean_in, prior_covariance_in, index_name_in,
                            time_name_in, time_diff_name_in,
                            // measurement_names_in,
                            first_index_in, last_index_in,
                            predictions_per_update_in, update_time_step_in,
                            initial_time_in, true, predictor_in, updaters_in,
                            true, results_name_in);
  } else {
    filter = new KalmanFilter(
        the_data, kf_iterations_to_store, prior_mean_in, prior_covariance_in,
        index_name_in, time_name_in, time_diff_name_in, first_index_in,
        last_index_in, predictions_per_update_in, update_time_step_in,
        initial_time_in, true, predictor_in, updaters_in, true, "");
  }
  if (!layout_names.empty())
    filter->set_state_layout(layout_names, layout_sizes); // (ST1)
  return filter;
}

// [[Rcpp::export]]
double do_kalman_filter(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                        const Rcpp::List &algorithm_parameter_list_R,
                        size_t kf_iterations_to_store,
                        bool write_to_file_at_each_iteration,
                        const std::string &results_name_in,
                        double steady_state) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);


  Data the_data = get_data(model);

  KalmanFilter *alg =
      get_kalman_filter(&the_data, model, parameters, algorithm_parameters,
                        kf_iterations_to_store, write_to_file_at_each_iteration,
                        results_name_in.c_str());
  if (steady_state > 0.0)
    alg->set_steady_state_tolerance(steady_state); // (C276)

  check_section_keys(model, "KF");
  KalmanFilterOutput *output = alg->run();

  if (!write_to_file_at_each_iteration) {
    if (strcmp(results_name_in.c_str(), "") != 0)
      output->write(results_name_in.c_str());
  }

  double log_likelihood = output->log_likelihood;

  delete output;
  delete alg;

  return log_likelihood;
}

EnsembleKalmanFilter *get_ensemble_kalman_filter(
    RandomNumberGenerator *rng, Data *the_data, const RecipeValue &model,
    const RecipeValue &parameters, const Parameters &algorithm_parameters,
    size_t number_of_ensemble_members, EnsembleShifter *shifter,
    // const RecipeValue &enk_likelihood_index_method,
    // const RecipeValue &enk_shifter_method,
    size_t enk_iterations_to_store, bool write_to_file_at_each_iteration,
    bool parallel_in, size_t grain_size_in, const std::string &results_name_in,
    size_t *seed,
    std::deque<Data> &data_created_in_get_measurement_covariance_estimators) {

  std::vector<MeasurementCovarianceEstimator *> estimators;

  IndependentProposalKernel *proposal_in;
  proposal_in = get_prior_as_simulate_only_proposal(model, parameters);
  refuse_intrinsic_prior_draws(model, proposal_in, "the ensemble Kalman filter", false);

  std::vector<size_t> enk_likelihood_indices =
      get_enk_likelihood_indices(model, parameters);

  bool smcfixed_flag = true;

  RecipeValue filtering_info = get_ssm_info(model, parameters, the_data);

  std::string index_name_in = filtering_info[0];
  size_t first_index_in = filtering_info[1];
  size_t last_index_in = filtering_info[2];
  std::string time_name_in = filtering_info[3];
  double initial_time_in = filtering_info[4];
  std::string time_diff_name_in = filtering_info[5];
  double update_time_step_in = filtering_info[6];
  size_t predictions_per_update_in = filtering_info[7];

  if (first_index_in > last_index_in)
    ilike::stop("Cannot construct a filter where the first index is bigger than the "
         "last.");

  ProposalKernel *transition = get_transition_model(model, parameters);

  std::vector<MeasurementCovarianceEstimator *>
      measurement_covariance_estimators_in;

  std::shared_ptr<Transform> transform = NULL;

  std::vector<size_t> enk_indices =
      get_enk_likelihood_indices(model, parameters);

  // (dev/algorithms/kalman.md QM-12) data z whose statement reads a latent
  // Gaussian observation w (the measurement factor's data, not data): w
  // gets a placeholder of z's shape (the filter's steps slice it; its values
  // are never read) and the filter z's density
  std::string latent_variable;
  EvaluateLogLikelihoodPtr latent_log_density = NULL;
  if (model.contains("factor"))
  {
    const RecipeValue &factors = model["factor"];
    for (size_t i = 0; i < factors.size(); ++i)
    {
      if (!factors[i].is_list() || !factors[i].contains("latent_measurement"))
        continue;
      if (latent_log_density != NULL)
        ilike::stop("enkf: the data's statements read latent Gaussian observations from more than one factor; one is available.");
      if (!factors[i].contains("evaluate_log_likelihood"))
        ilike::stop("enkf: the data's statement that reads " + factors[i]["latent_measurement"].as_string() + " has no log density.");
      latent_variable = factors[i]["latent_measurement"].as_string();
      latent_log_density = factors[i]["evaluate_log_likelihood"].function_pointer<EvaluateLogLikelihoodPtr>();
      const std::string data_name = factors[i]["latent_data"].as_string();
      if (the_data->find_vector(data_name) == NULL)
        ilike::stop("enkf: the data " + data_name + " are not given.");
      if (the_data->find_vector(latent_variable) == NULL)
        (*the_data)[latent_variable] = arma::mat(arma::size((*the_data)[data_name]), arma::fill::zeros);
    }
  }

  measurement_covariance_estimators_in = get_measurement_covariance_estimators(
      rng, seed, the_data, model, parameters, enk_indices, transform,
      data_created_in_get_measurement_covariance_estimators);

  refuse_square_root_without_matrix(shifter, measurement_covariance_estimators_in);

  for (auto i = measurement_covariance_estimators_in.begin();
       i != measurement_covariance_estimators_in.end(); ++i) {
    std::vector<std::string> measurement_variables =
        (*i)->get_measurement_variables();

    for (auto j = measurement_variables.begin();
         j != measurement_variables.end(); ++j) {
      if ((*j == "") && (last_index_in >= the_data->min_n_rows()))
        ilike::stop("Last index goes past the end of the data.");

      if ((*j != "") && (last_index_in >= (*the_data)[*j].n_rows))
        ilike::stop("Last index goes past the end of the data.");
      if (*j != "")
        refuse_missing_observations(*the_data, *j, first_index_in, last_index_in, "The ensemble Kalman filter");
    }
  }

  EnsembleKalmanFilter *filter = new EnsembleKalmanFilter(
        rng, seed, the_data, enk_iterations_to_store, index_name_in,
        time_name_in, time_diff_name_in, first_index_in, last_index_in,
        predictions_per_update_in, update_time_step_in, initial_time_in,
        number_of_ensemble_members, shifter, NULL, proposal_in, transition,
        measurement_covariance_estimators_in, smcfixed_flag, true, parallel_in,
        grain_size_in, write_to_file_at_each_iteration ? results_name_in.c_str() : "");
  // (QM-12) the hierarchical update, with the stochastic shifter only
  if (latent_log_density != NULL)
  {
    if (dynamic_cast<StochasticEnsembleShifter*>(shifter) == NULL)
    {
      delete filter;
      ilike::stop("enkf with data whose density reads the latent Gaussian observation " + latent_variable + ": the update draws a "
           "pseudo-observation for each member, which needs the stochastic shifter (shifter = stochastic).");
    }
    filter->set_latent_measurement(latent_variable, latent_log_density);
  }
  // (2026-12-19) a caller's variable named as an inner state is not passed in
  filter->set_inner_states(inner_state_names(model));
  return filter;
}

// [[Rcpp::export]]
Rcpp::NumericVector do_ensemble_kalman_filter(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                                 const Rcpp::List &algorithm_parameter_list_R,
                                 size_t number_of_ensemble_members,
                                 size_t enk_iterations_to_store,
                                 bool write_to_file_at_each_iteration,
                                 bool parallel_in, size_t grain_size_in,
                                 const std::string &results_name_in, size_t seed) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);


  RandomNumberGenerator rng;
  rng.seed(seed); // (C2510) for the noise of the perturbed observations

  Data the_data = get_data(model);

  std::deque<Data> data_created_in_get_measurement_covariance_estimators;

  EnsembleShifter *shifter = get_enk_shifter_method(model, parameters);

  EnsembleKalmanFilter *alg = get_ensemble_kalman_filter(
      &rng, &the_data, model, parameters, algorithm_parameters,
      number_of_ensemble_members, shifter, enk_iterations_to_store,
      write_to_file_at_each_iteration, parallel_in, grain_size_in,
      results_name_in, &seed,
      data_created_in_get_measurement_covariance_estimators);
  // (C2070) the number of threads for parallel = TRUE
  if (model.contains("number_of_threads"))
    alg->set_number_of_threads(size_t((model["number_of_threads"]).as_double()));
  // (dev/algorithms/kalman.md QM-5) EnKF(…, estimator = …)
  if (model.contains("enk_estimator"))
    alg->set_unbiased_density(enkf_unbiased_density(model["enk_estimator"].as_string()));
  // (dev/algorithms/kalman.md QM-4) EnKF(…, random_numbers = …, scramble = …)
  if (model.contains("enk_random_numbers"))
    alg->set_random_numbers(enkf_random_numbers(model["enk_random_numbers"].as_string(),
                                                model.contains("enk_scramble") ? model["enk_scramble"].as_string() : std::string("owen")));
  // (dev/algorithms/kalman.md QM-13) EnKF(…, smoother = TRUE, lag = L)
  if (model.contains("enk_smoother") && model["enk_smoother"].as_bool())
    alg->set_smoother(std::vector<std::string>{"ilike_enkf_smoother"},
                      model.contains("enk_smoother_lag") ? size_t(model["enk_smoother_lag"].as_double()) : 0);

  reset_nan_weight_count(); // (C1761)
  check_section_keys(model, "EnKF");
  EnsembleKalmanOutput *output = alg->run();
  warn_if_nan_weights();

  if (!write_to_file_at_each_iteration) {
    if (strcmp(results_name_in.c_str(), "") != 0)
      output->write(results_name_in.c_str());
  }

  Rcpp::NumericVector result = Rcpp::NumericVector::create(output->log_likelihood);
  // (QM-13) the smoothed members
  if (alg->keeps_smoother())
  {
    const std::vector<size_t> sizes = alg->smoothed_sizes(*output);
    Rcpp::NumericVector smoothed(sizes[0]*sizes[1]*sizes[2]);
    alg->write_smoothed(*output, smoothed.begin());
    smoothed.attr("dim") = Rcpp::IntegerVector::create(int(sizes[0]), int(sizes[1]), int(sizes[2]));
    smoothed.attr("dimnames") = Rcpp::List::create(R_NilValue, R_NilValue, Rcpp::wrap(alg->smoothed_columns(*output)));
    result.attr("smoothed") = smoothed;
  }

  delete output;
  delete alg;

  return result;
}

// (SD3) the initial draw of a state observed exactly in full: nothing
static Parameters nothing_to_simulate(RandomNumberGenerator &rng, const Parameters &proposal_parameters) { return Parameters(); }
static double nothing_to_evaluate(const Parameters &proposed_parameters, const Parameters &proposal_parameters) { return 0.0; }

ParticleFilter *get_particle_filter(
    RandomNumberGenerator *rng, Data *the_data, const RecipeValue &model,
    const RecipeValue &parameters, const Parameters &algorithm_parameters,
    size_t number_of_particles, size_t smc_iterations_to_store,
    bool write_to_file_at_each_iteration, bool parallel_in,
    size_t grain_size_in, const std::string &results_name_in, size_t *seed,
    std::deque<Data> &data_created_in_get_likelihood_estimators,
    std::deque<Data> &data_created_in_get_measurement_covariance_estimators) {
  refuse_latent_measurement(model, "The particle filter");
  std::vector<LikelihoodEstimator *> likelihood_estimators;
  IndependentProposalKernel *proposal_in;
  bool proposal_is_evaluated_in;

  VectorIndex *evaluated_in_initial_weight_update = NULL;
  VectorIndex *evaluated_in_pf_weight_update = NULL;
  VectorIndex *full_index = NULL;

  std::vector<std::string> sequencer_types;
  std::vector<std::string> sequencer_variables;
  std::vector<std::vector<double>> sequencer_schedules;

  std::vector<int> factors_affected_by_smc_sequence;

  CancellationPlan plan;

  // (TW3, dev/algorithms/state-space.md) a filter built for twisting: its
  // initial proposal (the state's prior, re-centred from psi_0 before each
  // run) and its transition proposal (the twisted transition) are evaluated
  // in the weights
  const bool twisting = model.contains("twisting");
  if (twisting) {
    if (model.contains("is_proposal"))
      ilike::stop("twisting: the initial proposal is the state's prior twisted by the policy; a proposal of its own is not available with it.");
    if (model.contains("transition_proposal"))
      ilike::stop("twisting: the transition proposal is the transition model twisted by the policy; a transition proposal of its own is not available with it.");
    if (model.contains("lookahead"))
      ilike::stop("twisting: the policy gives the look-ahead; lookahead is not available with it.");
  }

  if (model.contains("is_proposal") || twisting) {

    if (!twisting)
      refuse_prior_without_density(model, "A particle filter from a proposal"); // (C4950)
    proposal_in = twisting ? get_prior_as_simulate_only_proposal(model, parameters)
                           : get_proposal(model, parameters, the_data);

    likelihood_estimators = get_likelihood_estimators(
        rng, seed, the_data, model, parameters, algorithm_parameters, KernelDeclaration(),
        sequencer_types, sequencer_variables, sequencer_schedules, proposal_in,
        evaluated_in_initial_weight_update, evaluated_in_pf_weight_update,
        full_index, plan, factors_affected_by_smc_sequence,
        data_created_in_get_likelihood_estimators,
        data_created_in_get_measurement_covariance_estimators);

    proposal_is_evaluated_in = plan.proposal_is_evaluated; // (dev/plan.md 3.20)
  } else {

    // (SD3) y ~ sde(…) observing the whole state: nothing to draw at the
    // first time (the filter sets y to the first data)
    bool all_observed = false;
    if (model.contains("transition_model") && (model["transition_model"].size() == 1) &&
        model["transition_model"][0].contains("sde")) {
      RecipeValue sde = model["transition_model"][0]["sde"];
      all_observed = sde.contains("observed") && sde.contains("variables") &&
                     (sde["observed"].as_strings().size() == sde["variables"].as_strings().size());
    }
    if (all_observed)
      proposal_in = new CustomIndependentProposalKernel(&nothing_to_simulate, &nothing_to_evaluate);
    else {
      inform_once("No importance sampling proposal specified; using prior.");
      proposal_in = get_prior_as_simulate_only_proposal(model, parameters);
      refuse_intrinsic_prior_draws(model, proposal_in, "the particle filter", true);
    }

    likelihood_estimators = get_likelihood_estimators(
        rng, seed, the_data, model, parameters, algorithm_parameters, prior_as_proposal(),
        sequencer_types, sequencer_variables, sequencer_schedules, proposal_in,
        evaluated_in_initial_weight_update, evaluated_in_pf_weight_update,
        full_index, plan, factors_affected_by_smc_sequence,
        data_created_in_get_likelihood_estimators,
        data_created_in_get_measurement_covariance_estimators);

    proposal_is_evaluated_in = plan.proposal_is_evaluated; // (dev/plan.md 3.20)
  }

  bool smcfixed_flag = true;

  SMCCriterion *resampling_criterion =
      get_resampling_method(model, parameters, number_of_particles);

  RecipeValue filtering_info = get_ssm_info(model, parameters, the_data);

  std::string index_name_in = filtering_info[0];
  size_t first_index_in = filtering_info[1];
  size_t last_index_in = filtering_info[2];
  std::string time_name_in = filtering_info[3];
  double initial_time_in = filtering_info[4];
  std::string time_diff_name_in = filtering_info[5];
  double update_time_step_in = filtering_info[6];
  size_t predictions_per_update_in = filtering_info[7];

  if (first_index_in > last_index_in)
    ilike::stop("Cannot construct a filter where the first index is bigger than the "
         "last.");

  // Commented out with the intention to replace - issue is that we no longer
  // store the measurement name.

  ProposalKernel *transition_model = get_transition_model(model, parameters);

  ProposalKernel *transition_proposal =
      get_transition_proposal(model, parameters);

  // the bootstrap filter: a transition proposal that is the transition model
  // simulates exactly from it, so both cancel in the weights (dev/plan.md
  // 3.20, rule ii)
  bool transition_proposal_is_evaluated_in;
  if (transition_proposal == NULL) {
    if (!twisting) // (TW3: the twisted transition replaces it below)
      inform_once("No transition proposal specified; using transition model.");

    transition_proposal_is_evaluated_in = kernel_density_is_evaluated(transition_model_as_proposal());

    transition_proposal = transition_model->proposal_kernel_duplicate();
  } else {
    transition_proposal_is_evaluated_in = kernel_density_is_evaluated(KernelDeclaration());

    if (!transition_model->can_be_evaluated()) {
      ilike::stop("No method supplied for the evaluation of the transition model.");
    }
    // (C3810) the particles went through the proposal once for each
    // transition, but were weighted as if by one: the likelihood was wrong
    if (predictions_per_update_in > 1)
      ilike::stop("transition_proposal: a proposal for the state needs one transition between two observations (predictions_per_update = 1), not " +
           std::to_string(predictions_per_update_in) + ": the weights would have to follow every transition, which is not written. Leave the "
           "proposal out (the particles are then drawn from the transition).");
  }

  ParticleFilter *filter = NULL;
  if (write_to_file_at_each_iteration) {
    filter = new ParticleFilter(
        rng, seed, the_data, Parameters(), number_of_particles,
        smc_iterations_to_store, smc_iterations_to_store, index_name_in,
        time_name_in, time_diff_name_in, first_index_in, last_index_in,
        predictions_per_update_in, update_time_step_in, initial_time_in,
        resampling_criterion, likelihood_estimators, proposal_in,
        transition_model, transition_proposal,
        evaluated_in_initial_weight_update, evaluated_in_pf_weight_update,
        proposal_is_evaluated_in, transition_proposal_is_evaluated_in,
        smcfixed_flag, true, false, parallel_in, grain_size_in,
        results_name_in.c_str());
  } else {
    filter = new ParticleFilter(
        rng, seed, the_data, Parameters(), number_of_particles,
        smc_iterations_to_store, smc_iterations_to_store, index_name_in,
        time_name_in, time_diff_name_in, first_index_in, last_index_in,
        predictions_per_update_in, update_time_step_in, initial_time_in,
        resampling_criterion, likelihood_estimators, proposal_in,
        transition_model, transition_proposal,
        evaluated_in_initial_weight_update, evaluated_in_pf_weight_update,
        proposal_is_evaluated_in, transition_proposal_is_evaluated_in,
        smcfixed_flag, true, false, parallel_in, grain_size_in, "");
  }
  apply_resampling_scheme(filter, model, "particle filter");
  apply_pareto_smoothing(filter, model);
  // (WH stage 2, dev/algorithms/state-space.md Q13) data a measurement reads
  // whole at every time (a local Whittle factor's signal)
  if (model.contains("whole_data"))
    filter->set_whole(model["whole_data"].as_strings());
  // (WH6) a local Whittle measurement's recursive spectral estimate, carried
  // by the filter from time to time
  if (model.contains("data_transforms"))
  {
    const RecipeValue &transforms = model["data_transforms"];
    for (size_t i = 0; i < transforms.size(); ++i)
    {
      const RecipeValue &t = transforms[i];
      if (t["kind"].as_string() != "recursive_spectrum")
        ilike::stop("internal: unknown data transform " + t["kind"].as_string() + ".");
      filter->add_transform(new RecursiveSpectrumTransform(t["name"].as_string(), t["factor"].as_string(), t["signal"].as_string(),
                                                           t["forgetting"].as_double(), t["lag_window"].as_double(),
                                                           t["frequencies"].as_size_t(), t["hop"].as_size_t()));
    }
  }
  // (SD2) bridges = B: B filter steps per observation interval (before the
  // look-ahead and twisting, which check it)
  if (model.contains("bridges"))
    filter->set_bridges(size_t(model["bridges"].as_double()));
  // (SD3) an sde observing variables exactly ([y, u] ~ sde(…))
  if (SDEKernel* sde = dynamic_cast<SDEKernel*>(transition_model))
    filter->set_exact_observations(sde->get_observed());
  // (TW1, dev/algorithms/state-space.md) lookahead = cpp::f in the algorithm
  // section: the auxiliary particle filter's look-ahead, log H_t(x_t), a
  // function with a measurement's arguments, evaluated on the data of time t + 1
  if (model.contains("lookahead")) {
    RecipeValue entry = model["lookahead"];
    // (TW2) lookahead = predictive_mean(): the measurements at the
    // transition's mean, read at the next time's data
    if (entry.contains("builtin")) {
      BuiltinArguments a = bind_builtin(entry["builtin"], BuiltinRole::Lookahead, parameters);
      if (a.builtin() == "predictive_mean")
        filter->set_predictive_mean_lookahead();
      else
        ilike::stop("lookahead: the built-in " + a.builtin() + " is not built here (internal error).");
    }
    else if (!entry.contains("evaluate_log_lookahead"))
      ilike::stop("lookahead: a function is needed (lookahead = cpp::f).");
    else {
    LikelihoodFactor *lookahead_factor = new CustomLikelihoodFactor(
        entry["evaluate_log_lookahead"].function_pointer<EvaluateLogLikelihoodPtr>(), the_data);
    filter->set_lookahead(new ExactLikelihoodEstimator(rng, seed, the_data, lookahead_factor, false));
    }
  }
  if (twisting) {
    filter->set_policy(filter->zero_policy());
    // (TW5) twisting = controlled(…) | iapf(…): the iterations
    RecipeValue entry = model["twisting"];
    if (entry.contains("builtin")) {
      BuiltinArguments a = bind_builtin(entry["builtin"], BuiltinRole::Twisting, parameters);
      ControlledSettings settings;
      std::string refine = a.string("refine");
      if ((refine != "incremental") && (refine != "direct"))
        ilike::stop(a.builtin() + "(refine = " + refine + "): refine is incremental or direct.");
      settings.direct = (refine == "direct");
      if (a.builtin() == "controlled") {
        settings.iterations = size_t(a.integer("iterations"));
        settings.diagonal = a.logical("diagonal");
        settings.warm_start = controlled_warm_start(a);
        {
          const std::string start = a.string("start");
          if (start == "coarse")
            settings.start = ControlledSettings::Start::coarse;
          else if (start != "none")
            ilike::stop("controlled(start = \"" + start + "\"): start is \"none\" or \"coarse\".");
        }
        settings.rule = ControlledSettings::Rule::iterations;
        if (a.given("ess")) {
          settings.rule = ControlledSettings::Rule::ess;
          settings.ess = a.real("ess");
        }
      } else if (a.builtin() == "iapf") {
        settings.rule = ControlledSettings::Rule::iapf;
        settings.k = size_t(a.integer("k"));
        settings.tau = a.real("tau");
        settings.iterations = size_t(a.integer("max_iterations"));
      } else
        ilike::stop("twisting: the built-in " + a.builtin() + " is not built here (internal error).");
      filter->set_controlled(settings, number_of_particles);
    }
  }
  // (dev/algorithms/conditional-smc.md CS2) the factors evaluated only at
  // the first time: the state's prior (every factor but the measurements)
  std::vector<size_t> prior_factors;
  if ((full_index != NULL) && (evaluated_in_pf_weight_update != NULL)) {
    std::vector<size_t> measurements = evaluated_in_pf_weight_update->get_indices();
    for (size_t f : full_index->get_indices())
      if (std::find(measurements.begin(), measurements.end(), f) == measurements.end())
        prior_factors.push_back(f);
  }
  filter->set_prior_factors(prior_factors);
  // (FS19, dev/algorithms/state-space.md) measurements written as
  // density(…, previous = [x]): read the previous state as previous_x
  if (model.contains("factor")) {
    std::vector<size_t> lagged;
    std::vector<std::string> states;
    for (size_t i = 0; i < model["factor"].size(); ++i) {
      const RecipeValue &factor = model["factor"][i];
      if (!factor.is_list() || !factor.contains("previous_states"))
        continue;
      lagged.push_back(i);
      for (const std::string &v : factor["previous_states"].as_strings())
        if (std::find(states.begin(), states.end(), v) == states.end())
          states.push_back(v);
    }
    if (!lagged.empty())
      filter->set_lagged(lagged, states, "previous_");
  }
  // (2026-12-19) a caller's variable named as an inner state is not passed in
  filter->set_inner_states(inner_state_names(model));
  return filter;
}

// (TW3) internal, for tests: a particle filter twisted by a given
// log-quadratic policy, -log psi_k(x) = x' A_k x + b_k' x + c_k for the
// k-th time (k = 0, ..., T); returns the log-likelihood estimate
// [[Rcpp::export]]
double do_particle_filter_with_policy(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                                      const Rcpp::List &algorithm_parameter_list_R,
                                      size_t number_of_particles,
                                      const Rcpp::List &A_R, const Rcpp::List &b_R,
                                      const Rcpp::NumericVector &c_R,
                                      size_t seed) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  if (!model.contains("twisting"))
    ilike::stop("do_particle_filter_with_policy: the recipe must ask for twisting.");
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);
  RandomNumberGenerator rng;
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;
  ParticleFilter *alg = get_particle_filter(
      &rng, &the_data, model, parameters, algorithm_parameters,
      number_of_particles, 2, false, false, 64, "", &seed,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);
  std::unique_ptr<SMC> alg_owner(alg);
  std::shared_ptr<QuadraticPolicy> policy = alg->get_policy();
  if ((size_t(A_R.size()) != policy->number_of_steps()) || (size_t(b_R.size()) != policy->number_of_steps()) ||
      (size_t(c_R.size()) != policy->number_of_steps()))
    ilike::stop("do_particle_filter_with_policy: one A, b and c for each of the " + std::to_string(policy->number_of_steps()) + " times.");
  for (size_t k = 0; k < policy->number_of_steps(); ++k)
    policy->set_step(k, Rcpp::as<arma::mat>(A_R[k]), Rcpp::as<arma::colvec>(b_R[k]), c_R[k]);
  check_section_keys(model, "PF");
  SMCOutput *output = alg->run();
  std::unique_ptr<SMCOutput> output_owner(output);
  return output->log_likelihood;
}

// (dev/algorithms/state-space.md QM-S) PF(…, random_numbers = …, scramble = …)
static void set_pf_random_numbers(const RecipeValue &model, ParticleFilter* alg, bool parallel)
{
  if (!model.contains("pf_random_numbers"))
    return;
  int random_numbers = enkf_random_numbers(model["pf_random_numbers"].as_string(),
                                           model.contains("pf_scramble") ? model["pf_scramble"].as_string() : std::string("owen"),
                                           "The particle filter");
  if ((random_numbers != 0) && parallel)
    ilike::stop("PF(…, random_numbers = \"rqmc\") runs its particles in turn: parallel = TRUE is not available with it yet.");
  alg->set_random_numbers(random_numbers);
}

// [[Rcpp::export]]
Rcpp::NumericVector do_particle_filter(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                          const Rcpp::List &algorithm_parameter_list_R,
                          size_t number_of_particles,
                          size_t smc_iterations_to_store,
                          bool write_to_file_at_each_iteration,
                          bool parallel_in, size_t grain_size_in,
                          const std::string &results_name_in, size_t seed) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);


  RandomNumberGenerator rng;

  Data the_data = get_data(model);

  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;

  ParticleFilter *alg = get_particle_filter(
      &rng, &the_data, model, parameters, algorithm_parameters,
      number_of_particles, smc_iterations_to_store,
      write_to_file_at_each_iteration, parallel_in, grain_size_in,
      results_name_in, &seed, data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);

  apply_output_options(model, alg, results_name_in);

  // owned here, so that an interrupt (or an error) frees them (dev/plan.md 3.11)
  std::unique_ptr<SMC> alg_owner(alg);
  set_pf_random_numbers(model, alg, parallel_in); // (QM-S)
  reset_nan_weight_count();
  check_section_keys(model, "PF");
  SMCOutput *output = alg->run();
  std::unique_ptr<SMCOutput> output_owner(output);
  warn_if_nan_weights();

  warn_if_parallel_refused(alg);

  if (!write_to_file_at_each_iteration) {
    if (strcmp(results_name_in.c_str(), "") != 0)
      output->write(results_name_in.c_str());
  }

  Rcpp::NumericVector result(1);
  result[0] = output->log_likelihood;
  add_variance_results(result, alg, output); // (LW)
  return result;
}

// Factor numbers given by the user in evaluate_log are 1-based (as in .ilike
// files); C++ indexes the factors from 0.
VectorIndex* user_factor_index(const Rcpp::IntegerVector &index_in,
                               size_t number_of_factors)
{
  std::vector<size_t> indices_in;
  for (R_xlen_t k = 0; k < index_in.size(); ++k) {
    if ((index_in[k] == NA_INTEGER) || (index_in[k] < 1) ||
        (size_t(index_in[k]) > number_of_factors))
      ilike::stop("evaluate_log: index must contain factor numbers between 1 and " +
                 std::to_string(number_of_factors) + ".");
    indices_in.push_back(size_t(index_in[k] - 1));
  }
  return new VectorIndex(indices_in);
}

// The gradient of the log target restricted to the factors in index (the sum
// of their gradients) with respect to one variable, at the particle's point.
// Several variables ("a;b;c") give the stacked gradient, as proposals ask for
// it (each factor asked once for all of them, C204).
static arma::mat gradient_of_log_at(Particle &particle, const std::string &variable, Index *index,
                                    const std::string &caller)
{
  // (as the check of the moves against the factors: an estimate without a
  // gradient is named here, not met in the middle of the evaluation)
  if (const VectorFactorVariables *checked = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get()))
    for (auto i = index->begin(); i != index->end(); ++i)
    {
      const LikelihoodEstimatorOutput *output = checked->get_output(*i);
      const LikelihoodEstimator *factor = (output != NULL) ? output->get_likelihood_estimator() : NULL;
      if ((factor != NULL) && !factor->gives_gradient())
      {
        const std::string kind = describe(*factor).kind;
        ilike::stop(caller + ": the gradient of the factors is needed, but factor " + std::to_string(*i + 1) + " has none" +
                   (kind.empty() ? std::string("") : " (" + kind + ")") + ".");
      }
    }
  particle.evaluate_smcfixed_part_of_likelihoods(index);
  particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(index);
  VectorFactorVariables *factor_variables = dynamic_cast<VectorFactorVariables*>(particle.factor_variables.get());
  if (factor_variables == NULL)
    ilike::stop(caller + ": not available for this model.");
  if (is_stacked_name(variable))
    return particle.direct_get_gradient_of_log(variable, index);
  arma::mat gradient;
  gradient.zeros(arma::size(static_cast<const Parameters&>(particle.parameters)[variable]));
  for (auto i = index->begin(); i != index->end(); ++i)
  {
    LikelihoodEstimatorOutput *output = factor_variables->get_output(*i);
    if (output != NULL)
      gradient = gradient + output->get_gradient_of_log(variable, particle.parameters);
  }
  return gradient;
}

// The gradient of the log target (the sum of the factors' gradients) with
// respect to one variable at a point: for checking gradients, e.g. those
// generated from model statements (dev/plan.md I4e), against finite differences.
// [[Rcpp::export]]
arma::mat do_evaluate_gradient_log(const Rcpp::List &model_R,
                                   const Rcpp::List &model_parameters_R,
                                   const Rcpp::List &parameters_in,
                                   const std::string &variable,
                                   const Rcpp::IntegerVector &index_in,
                                   size_t seed)
{
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue model_parameters = recipe_from_R(model_parameters_R);
  Parameters algorithm_parameters;
  Parameters parameters = list_to_parameters(parameters_in);
  // (C287) seeded, for factors whose gradient is estimated by simulation
  RandomNumberGenerator rng;
  rng.seed(seed);
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;
  std::vector<std::string> sequencer_types, sequencer_variables;
  std::vector<std::vector<double>> sequencer_schedules;
  std::vector<int> factors_affected_by_smc_sequence;
  VectorIndex *without_cancelled_index = NULL, *without_priors_index = NULL, *full_index = NULL;
  CancellationPlan plan;
  std::vector<LikelihoodEstimator *> likelihood_estimators = get_likelihood_estimators(
      &rng, &seed, &the_data, model, model_parameters, algorithm_parameters, KernelDeclaration(),
      sequencer_types, sequencer_variables, sequencer_schedules, NULL,
      without_cancelled_index, without_priors_index, full_index, plan,
      factors_affected_by_smc_sequence,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);
  std::unique_ptr<Factors> factors(new VectorFactors(likelihood_estimators));
  std::unique_ptr<Index> index((index_in.size() == 0) ? full_index->duplicate()
                                                      : user_factor_index(index_in, likelihood_estimators.size()));
  factors->setup(parameters);
  Particle particle(parameters, factors.get(), NULL, NULL);
  arma::mat gradient = gradient_of_log_at(particle, variable, index.get(), "evaluate_gradient_log");
  delete without_cancelled_index;
  delete without_priors_index;
  delete full_index;
  return gradient;
}

// (C534, dev/algorithms/mcmc-kernels.md Q4 T4) The gradient of the log
// target at many points, for zero-variance post-processing: one row per point,
// the gradients of the variables stacked (each column-major, in the order
// given). The factors are made once and each point evaluated with them.
// [[Rcpp::export]]
arma::mat do_gradients_at_stored_points(const Rcpp::List &model_R,
                                          const Rcpp::List &model_parameters_R,
                                          const Rcpp::List &points,
                                          const std::vector<std::string> &variables,
                                          size_t seed)
{
  if (points.size() == 0)
    return arma::mat();
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue model_parameters = recipe_from_R(model_parameters_R);
  Parameters algorithm_parameters;
  RandomNumberGenerator rng;
  rng.seed(seed);
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;
  std::vector<std::string> sequencer_types, sequencer_variables;
  std::vector<std::vector<double>> sequencer_schedules;
  std::vector<int> factors_affected_by_smc_sequence;
  VectorIndex *without_cancelled_index = NULL, *without_priors_index = NULL, *full_index = NULL;
  CancellationPlan plan;
  std::vector<LikelihoodEstimator *> likelihood_estimators = get_likelihood_estimators(
      &rng, &seed, &the_data, model, model_parameters, algorithm_parameters, KernelDeclaration(),
      sequencer_types, sequencer_variables, sequencer_schedules, NULL,
      without_cancelled_index, without_priors_index, full_index, plan,
      factors_affected_by_smc_sequence,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);
  std::unique_ptr<Factors> factors(new VectorFactors(likelihood_estimators));
  std::unique_ptr<Index> index(full_index->duplicate());
  arma::mat result;
  for (R_xlen_t i = 0; i < points.size(); ++i)
  {
    Parameters parameters = list_to_parameters(Rcpp::as<Rcpp::List>(points[i]));
    if (i == 0)
      factors->setup(parameters);
    Particle particle(parameters, factors.get(), NULL, NULL);
    std::vector<double> row;
    for (const std::string &variable : variables)
    {
      arma::mat gradient = gradient_of_log_at(particle, variable, index.get(), "zero_variance");
      row.insert(row.end(), gradient.begin(), gradient.end());
    }
    if (i == 0)
      result.set_size(points.size(), row.size());
    if (row.size() != result.n_cols)
      ilike::stop("zero_variance: the points' variables do not all have the same size.");
    for (size_t k = 0; k < row.size(); ++k)
      result(i, k) = row[k];
    if ((i % 256) == 0)
      ilike::check_user_interrupt();
  }
  delete without_cancelled_index;
  delete without_priors_index;
  delete full_index;
  return result;
}

// (engine.md 3.10b, C501) The Hessian of the log target (the sum of the
// factors' second derivatives) with respect to the variables stacked (each
// column-major, in the order given) at a point: for checking second
// derivatives against differences of the gradient (check_hessian).
// [[Rcpp::export]]
arma::mat do_evaluate_hessian_log(const Rcpp::List &model_R,
                                  const Rcpp::List &model_parameters_R,
                                  const Rcpp::List &parameters_in,
                                  const std::vector<std::string> &variables,
                                  const Rcpp::IntegerVector &index_in,
                                  size_t seed)
{
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue model_parameters = recipe_from_R(model_parameters_R);
  Parameters algorithm_parameters;
  Parameters parameters = list_to_parameters(parameters_in);
  RandomNumberGenerator rng;
  rng.seed(seed);
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;
  std::vector<std::string> sequencer_types, sequencer_variables;
  std::vector<std::vector<double>> sequencer_schedules;
  std::vector<int> factors_affected_by_smc_sequence;
  VectorIndex *without_cancelled_index = NULL, *without_priors_index = NULL, *full_index = NULL;
  CancellationPlan plan;
  std::vector<LikelihoodEstimator *> likelihood_estimators = get_likelihood_estimators(
      &rng, &seed, &the_data, model, model_parameters, algorithm_parameters, KernelDeclaration(),
      sequencer_types, sequencer_variables, sequencer_schedules, NULL,
      without_cancelled_index, without_priors_index, full_index, plan,
      factors_affected_by_smc_sequence,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);
  std::unique_ptr<Factors> factors(new VectorFactors(likelihood_estimators));
  std::unique_ptr<Index> index((index_in.size() == 0) ? full_index->duplicate()
                                                      : user_factor_index(index_in, likelihood_estimators.size()));
  factors->setup(parameters);
  Particle particle(parameters, factors.get(), NULL, NULL);
  arma::mat hessian = particle.factor_variables->direct_get_hessian_of_log_at(index.get(), variables, particle.parameters);
  delete without_cancelled_index;
  delete without_priors_index;
  delete full_index;
  return hessian;
}

// The gradients of the log likelihood (all factors except the priors, or the
// factors in index) with respect to one variable at many points, for
// estimating an active subspace (dev/algorithms/active-subspaces.md, AS1).
// The factors are built once. points: one row per point, the variable's
// elements in R's (column-major) order, the other variables from
// parameters_in; with no rows, draws points are simulated from the prior
// (all variables) with the given seed. Returns the points and the gradients,
// one row each.
// [[Rcpp::export]]
Rcpp::List do_evaluate_gradients_at_points(const Rcpp::List &model_R,
                                           const Rcpp::List &model_parameters_R,
                                           const Rcpp::List &parameters_in,
                                           const arma::mat &points,
                                           const std::string &variable,
                                           const Rcpp::IntegerVector &index_in,
                                           size_t draws,
                                           size_t seed)
{
  if (is_stacked_name(variable))
    ilike::stop("active_subspace: give one variable (a vector), not several.");
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue model_parameters = recipe_from_R(model_parameters_R);
  Parameters algorithm_parameters;
  Parameters base = list_to_parameters(parameters_in);
  RandomNumberGenerator rng;
  rng.seed(seed);
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;
  std::vector<std::string> sequencer_types, sequencer_variables;
  std::vector<std::vector<double>> sequencer_schedules;
  std::vector<int> factors_affected_by_smc_sequence;
  VectorIndex *without_cancelled_index = NULL, *without_priors_index = NULL, *full_index = NULL;
  CancellationPlan plan;
  std::vector<LikelihoodEstimator *> likelihood_estimators = get_likelihood_estimators(
      &rng, &seed, &the_data, model, model_parameters, algorithm_parameters, KernelDeclaration(),
      sequencer_types, sequencer_variables, sequencer_schedules, NULL,
      without_cancelled_index, without_priors_index, full_index, plan,
      factors_affected_by_smc_sequence,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);
  std::unique_ptr<VectorIndex> without_cancelled_owner(without_cancelled_index), without_priors_owner(without_priors_index),
    full_owner(full_index);
  std::unique_ptr<Factors> factors(new VectorFactors(likelihood_estimators));
  std::unique_ptr<Index> index((index_in.size() == 0) ? without_priors_index->duplicate()
                                                      : user_factor_index(index_in, likelihood_estimators.size()));
  if (index->size() == 0)
    ilike::stop("active_subspace: the model has no likelihood factors (only priors).");

  // the points: given, or drawn from the prior
  std::vector<Parameters> at;
  if (points.n_rows > 0)
  {
    // the variable's shape: from parameters, or else from a draw from the
    // prior (so that points of the wrong length are refused, not read out of bounds)
    if (base.find_vector(variable) == NULL)
    {
      std::unique_ptr<IndependentProposalKernel> prior(get_prior_as_simulate_only_proposal(model, model_parameters));
      Parameters draw = prior->independent_simulate(rng);
      if (const arma::mat *drawn = draw.find_vector(variable))
      {
        if (drawn->n_elem != points.n_cols)
          ilike::stop("active_subspace: points have " + std::to_string(points.n_cols) + " columns, but " + variable +
                     " has " + std::to_string(drawn->n_elem) + " elements.");
        base[variable] = *drawn;
      }
      rng.seed(seed);
    }
    at.reserve(points.n_rows);
    for (size_t m = 0; m < points.n_rows; ++m)
    {
      // (a deep copy: copies of Parameters share their matrices)
      Parameters point = base.deep_copy();
      arma::mat value = points.row(m).t();
      if (const arma::mat *shape_pointer = base.find_vector(variable))
      {
        const arma::mat &shape = *shape_pointer;
        if (shape.n_elem != value.n_elem)
          ilike::stop("active_subspace: points have " + std::to_string(value.n_elem) + " columns, but " + variable +
                     " has " + std::to_string(shape.n_elem) + " elements.");
        value.reshape(shape.n_rows, shape.n_cols);
      }
      point[variable] = value;
      at.push_back(point);
    }
  }
  else
  {
    if (draws == 0)
      ilike::stop("active_subspace: draws must be at least 1.");
    std::unique_ptr<IndependentProposalKernel> prior(get_prior_as_simulate_only_proposal(model, model_parameters));
    rng.seed(seed);
    at.reserve(draws);
    for (size_t m = 0; m < draws; ++m)
    {
      Parameters point = prior->independent_simulate(rng);
      point.merge_with_fixed(base);
      if (point.find_vector(variable) == NULL)
        ilike::stop("active_subspace: " + variable + " is not a variable of the prior.");
      at.push_back(point);
    }
  }

  factors->setup(at[0]);
  size_t d = static_cast<const Parameters&>(at[0])[variable].n_elem;
  arma::mat points_out(at.size(), d), gradients(at.size(), d);
  for (size_t m = 0; m < at.size(); ++m)
  {
    Particle particle(at[m], factors.get(), NULL, NULL);
    const arma::mat &value = static_cast<const Parameters&>(particle.parameters)[variable];
    if (value.n_elem != d)
      ilike::stop("active_subspace: " + variable + " has a different size at different points.");
    arma::mat gradient = gradient_of_log_at(particle, variable, index.get(), "active_subspace");
    points_out.row(m) = arma::vectorise(value).t();
    gradients.row(m) = arma::vectorise(gradient).t();
  }
  return Rcpp::List::create(Rcpp::Named("points") = points_out, Rcpp::Named("gradients") = gradients);
}

// (FS3, dev/algorithms/state-space.md FS) forward_backward(): at each point
// (a list of parameter lists), the filtering and smoothing distributions,
// the pairwise distributions (if asked), the Viterbi path and the
// log-likelihood of the model's finite-state factor (forward(inner, …) or
// ssm(inner, path = x) on a state with the values 1..K): factor_in, 1-based,
// or 0 for the only such factor. The model's factors are made once.
// [[Rcpp::export]]
Rcpp::List do_forward_backward(const Rcpp::List &model_R,
                               const Rcpp::List &model_parameters_R,
                               const Rcpp::List &algorithm_parameter_list_R,
                               const Rcpp::List &points,
                               int factor_in,
                               bool pairwise,
                               size_t seed)
{
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue model_parameters = recipe_from_R(model_parameters_R);
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);
  RandomNumberGenerator rng;
  rng.seed(seed);
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;
  std::vector<std::string> sequencer_types;
  std::vector<std::string> sequencer_variables;
  std::vector<std::vector<double>> sequencer_schedules;
  std::vector<int> factors_affected_by_smc_sequence;
  VectorIndex *without_cancelled_index = NULL;
  VectorIndex *without_priors_index = NULL;
  VectorIndex *full_index = NULL;
  CancellationPlan plan;
  std::vector<LikelihoodEstimator *> likelihood_estimators = get_likelihood_estimators(
      &rng, &seed, &the_data, model, model_parameters, algorithm_parameters, KernelDeclaration(),
      sequencer_types, sequencer_variables, sequencer_schedules, NULL,
      without_cancelled_index, without_priors_index, full_index, plan,
      factors_affected_by_smc_sequence,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);
  std::unique_ptr<VectorFactors> factors(new VectorFactors(likelihood_estimators));
  delete without_cancelled_index;
  delete without_priors_index;
  delete full_index;
  // the finite-state factor
  const FiniteStateFilterFactor* forward = NULL;
  const CompleteDataSSMFactor* ssm = NULL;
  std::vector<size_t> found;
  for (size_t f = 0; f < likelihood_estimators.size(); ++f)
  {
    const ExactLikelihoodEstimator* exact = dynamic_cast<const ExactLikelihoodEstimator*>(likelihood_estimators[f]);
    if (exact == NULL)
      continue;
    for (size_t i = 0; i < exact->number_of_likelihood_factors(); ++i)
      if ((dynamic_cast<const FiniteStateFilterFactor*>(exact->get_likelihood_factor(i)) != NULL) ||
          (dynamic_cast<const CompleteDataSSMFactor*>(exact->get_likelihood_factor(i)) != NULL))
        found.push_back(f);
  }
  size_t chosen = 0;
  if (factor_in > 0)
  {
    if (std::find(found.begin(), found.end(), size_t(factor_in - 1)) == found.end())
      ilike::stop("forward_backward: factor " + std::to_string(factor_in) + " is not forward(inner, …) or ssm(inner, path = …).");
    chosen = size_t(factor_in - 1);
  }
  else
  {
    if (found.empty())
      ilike::stop("forward_backward: the model has no factor forward(inner, …) or ssm(inner, path = …).");
    if (found.size() > 1)
      ilike::stop("forward_backward: the model has several factors forward(inner, …) or ssm(inner, path = …); choose one with factor = k.");
    chosen = found[0];
  }
  const ExactLikelihoodEstimator* exact = dynamic_cast<const ExactLikelihoodEstimator*>(likelihood_estimators[chosen]);
  for (size_t i = 0; i < exact->number_of_likelihood_factors(); ++i)
  {
    if (forward == NULL)
      forward = dynamic_cast<const FiniteStateFilterFactor*>(exact->get_likelihood_factor(i));
    if (ssm == NULL)
      ssm = dynamic_cast<const CompleteDataSSMFactor*>(exact->get_likelihood_factor(i));
  }
  Rcpp::List results(points.size());
  for (R_xlen_t m = 0; m < points.size(); ++m)
  {
    Parameters at = list_to_parameters(Rcpp::as<Rcpp::List>(points[m]));
    if (m == 0)
      factors->setup(at);
    FiniteStateSmoothing out;
    if (forward != NULL)
      forward->smooth(at, pairwise, out);
    else
      ssm->smooth_finite_state(at, pairwise, out);
    Rcpp::List one = Rcpp::List::create(Rcpp::Named("log_likelihood") = out.log_likelihood,
                                        Rcpp::Named("filtering") = out.filtering,
                                        Rcpp::Named("smoothing") = out.smoothing,
                                        Rcpp::Named("viterbi") = Rcpp::NumericVector(out.viterbi.begin(), out.viterbi.end()));
    if (pairwise)
      one["pairwise"] = out.pairwise;
    // (FS11) several state variables: the Viterbi path in each one's values
    if (out.variables.size() > 1)
    {
      Rcpp::NumericMatrix values = Rcpp::wrap(out.viterbi_values);
      Rcpp::colnames(values) = Rcpp::wrap(out.variables);
      one["viterbi"] = values;
      one["variables"] = Rcpp::wrap(out.variables);
    }
    results[m] = one;
  }
  return results;
}

// (with attribute sign, 1 or -1, when a factor's estimate may be negative: the
// value is then the log of the absolute value)
// [[Rcpp::export]]
Rcpp::NumericVector do_evaluate_log(const Rcpp::List &model_R,
                       const Rcpp::List &model_parameters_R,
                       const Rcpp::List &algorithm_parameter_list_R,
                       const Rcpp::List &parameters_in,
                       const Rcpp::IntegerVector &index_in,
                       const std::string &results_name_in,
                       size_t seed)
{
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue model_parameters = recipe_from_R(model_parameters_R);
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);


  Parameters parameters = list_to_parameters(parameters_in);

  RandomNumberGenerator rng;
  // (C283) the seed argument seeds the shared generator: estimators that
  // draw from it (e.g. normaliser = sav(...)) gave the same value for every seed
  rng.seed(seed);
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;

  std::vector<std::string> sequencer_types;
  std::vector<std::string> sequencer_variables;
  std::vector<std::vector<double>> sequencer_schedules;

  std::vector<int> factors_affected_by_smc_sequence;

  VectorIndex *without_cancelled_index = NULL;
  VectorIndex *without_priors_index = NULL;
  VectorIndex *full_index = NULL;
  CancellationPlan plan;

  std::vector<LikelihoodEstimator *> likelihood_estimators;
  likelihood_estimators = get_likelihood_estimators(
      &rng, &seed, &the_data, model, model_parameters, algorithm_parameters, KernelDeclaration(),
      sequencer_types, sequencer_variables, sequencer_schedules, NULL,
      without_cancelled_index, without_priors_index, full_index, plan,
      factors_affected_by_smc_sequence,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);

  Factors* factors = new VectorFactors(likelihood_estimators);

  Index* index;
  if (index_in.size() == 0) {
    index = full_index;
  }
  else
  {
    index = user_factor_index(index_in, likelihood_estimators.size());
  }

  factors->setup(parameters);

  // augment with conditioned on...
  //parameters.merge_with_fixed(conditioned_on_parameters);

  std::chrono::high_resolution_clock::time_point start_time = std::chrono::high_resolution_clock::now();

  const std::vector<const ProposalKernel*>* proposals_to_transform_for_in = NULL;
  const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in = NULL;
  Particle particle(parameters,
                    factors,
                    proposals_to_transform_for_in,
                    proposals_to_find_gradient_for_in);

  particle.evaluate_smcfixed_part_of_likelihoods(index);
  double output = particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(index);

  std::chrono::high_resolution_clock::time_point end_time = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> elapsed_time = end_time - start_time;

  if (strcmp(results_name_in.c_str(), "") != 0)
  {
    std::string directory_name_in = results_name_in.c_str();
    std::string directory_name = directory_name_in + "_evaluate";

    if (!directory_exists(directory_name))
    {
      make_directory(directory_name);
    }

    auto h5f = h5_open_or_create(directory_name + "/output.h5");
    h5_append_double(*h5f, "log_likelihood", output);
    h5_append_double(*h5f, "time", elapsed_time.count());

    // the factors' own outputs, as the point 0 of a generation of one point
    // (the index is text: the number 0 was taken for a null pointer to it).
    // Some keep their values until close_ofstreams().
    std::string smc_iteration_directory = directory_name + "/iteration" + std::to_string(1);
    if (!directory_exists(smc_iteration_directory))
      make_directory(smc_iteration_directory);
    particle.factor_variables->write_to_file(smc_iteration_directory, std::to_string(0));
    particle.factor_variables->close_ofstreams();

  }

  Rcpp::NumericVector result(1);
  result[0] = output;
  if ((particle.factor_variables != NULL) && particle.factor_variables->may_be_negative())
    result.attr("sign") = (particle.factor_variables->sign() < 0.0) ? -1.0 : 1.0;
  return result;
}

// (GB2b, dev/algorithms/generalised-bayes.md) the loss of a scoring-rule
// factor (number factor_in, from 1) for the posterior predictive of weighted
// particles, at the test observations: the score of the mixture
// sum_k W_k P_{theta_k}, from points_per_particle simulations at each
// particle. The factor is built from the model (its bandwidth from the
// model's data); the test data are scored. Smaller is better.
// [[Rcpp::export]]
double do_predictive_score(const Rcpp::List &model_R,
                           const Rcpp::List &model_parameters_R,
                           const Rcpp::List &particles_in,
                           const Rcpp::NumericVector &log_weights_in,
                           int factor_in,
                           size_t points_per_particle,
                           const Rcpp::List &test_in,
                           size_t seed)
{
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue model_parameters = recipe_from_R(model_parameters_R);
  Parameters algorithm_parameters;
  RandomNumberGenerator rng;
  rng.seed(seed);
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;
  std::vector<std::string> sequencer_types;
  std::vector<std::string> sequencer_variables;
  std::vector<std::vector<double>> sequencer_schedules;
  std::vector<int> factors_affected_by_smc_sequence;
  VectorIndex *without_cancelled_index = NULL;
  VectorIndex *without_priors_index = NULL;
  VectorIndex *full_index = NULL;
  CancellationPlan plan;
  std::vector<LikelihoodEstimator *> likelihood_estimators = get_likelihood_estimators(
      &rng, &seed, &the_data, model, model_parameters, algorithm_parameters, KernelDeclaration(),
      sequencer_types, sequencer_variables, sequencer_schedules, NULL,
      without_cancelled_index, without_priors_index, full_index, plan,
      factors_affected_by_smc_sequence,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);
  if ((factor_in < 1) || (size_t(factor_in) > likelihood_estimators.size()))
    ilike::stop("predictive score: the factor is numbered from 1 to " + std::to_string(likelihood_estimators.size()) + ".");
  const DensityLikelihoodEstimator* estimator =
      dynamic_cast<const DensityLikelihoodEstimator*>(likelihood_estimators[size_t(factor_in) - 1]);
  if (estimator == NULL)
    ilike::stop("predictive score: factor " + std::to_string(factor_in) + " is not a scoring rule (sbi(energy_score(…), …), "
               "kernel_score or mmd).");
  std::vector<Parameters> particles;
  particles.reserve(particles_in.size());
  for (R_xlen_t k = 0; k < particles_in.size(); ++k)
    particles.push_back(list_to_parameters(Rcpp::as<Rcpp::List>(particles_in[k])));
  arma::colvec log_weights = Rcpp::as<arma::colvec>(log_weights_in);
  Data test = list_to_parameters(test_in);
  return estimator->predictive_loss(particles, log_weights, points_per_particle, rng, test);
}

// (GB2c, dev/algorithms/generalised-bayes.md) the terms of a factor written
// as model statements (number factor_in, from 1), each at parameters_in; an
// empty vector for a factor that is not made of terms
// [[Rcpp::export]]
Rcpp::NumericVector do_evaluate_terms(const Rcpp::List &model_R,
                                const Rcpp::List &model_parameters_R,
                                const Rcpp::List &parameters_in,
                                int factor_in,
                                size_t seed)
{
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue model_parameters = recipe_from_R(model_parameters_R);
  Parameters algorithm_parameters;
  RandomNumberGenerator rng;
  rng.seed(seed);
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;
  std::vector<std::string> sequencer_types;
  std::vector<std::string> sequencer_variables;
  std::vector<std::vector<double>> sequencer_schedules;
  std::vector<int> factors_affected_by_smc_sequence;
  VectorIndex *without_cancelled_index = NULL;
  VectorIndex *without_priors_index = NULL;
  VectorIndex *full_index = NULL;
  CancellationPlan plan;
  std::vector<LikelihoodEstimator *> likelihood_estimators = get_likelihood_estimators(
      &rng, &seed, &the_data, model, model_parameters, algorithm_parameters, KernelDeclaration(),
      sequencer_types, sequencer_variables, sequencer_schedules, NULL,
      without_cancelled_index, without_priors_index, full_index, plan,
      factors_affected_by_smc_sequence,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);
  if ((factor_in < 1) || (size_t(factor_in) > likelihood_estimators.size()))
    ilike::stop("terms: the factor is numbered from 1 to " + std::to_string(likelihood_estimators.size()) + ".");
  LikelihoodEstimator* estimator = likelihood_estimators[size_t(factor_in) - 1];
  // (an annealed wrapper, as factors are when there is no sequence too: the plate inside)
  if (AnnealedLikelihoodEstimator* annealed = dynamic_cast<AnnealedLikelihoodEstimator*>(estimator))
    estimator = annealed->get_inner_estimator();
  PlateLikelihoodEstimator* plate = dynamic_cast<PlateLikelihoodEstimator*>(estimator);
  // (GB13) a pro(…) factor of a likelihood written as statements: each
  // observation's rated log mixture over the copies
  if (plate == NULL)
    if (ExactLikelihoodEstimator* exact = dynamic_cast<ExactLikelihoodEstimator*>(estimator))
      if (const ProLogScoreFactor* pro = (exact->number_of_likelihood_factors() == 1) ? dynamic_cast<const ProLogScoreFactor*>(exact->get_likelihood_factor(0)) : NULL)
      {
        Parameters parameters = list_to_parameters(parameters_in);
        std::vector<double> values = pro->term_values(parameters);
        return Rcpp::NumericVector(values.begin(), values.end());
      }
  if (plate == NULL)
    return Rcpp::NumericVector(0);
  Parameters parameters = list_to_parameters(parameters_in);
  plate->setup(parameters);
  delete plate->initialise(); // (the plate's terms are built with its first output)
  std::vector<double> values = plate->term_values(parameters);
  return Rcpp::NumericVector(values.begin(), values.end());
}

// (RL2) the model's data (with any data_override applied), as a named list of
// matrices: continue_SMC appends the new rows to it
// [[Rcpp::export]]
Rcpp::List do_get_data(const Rcpp::List &model_R)
{
  RecipeValue model = recipe_from_R(model_R);
  Data data = get_data(model);
  Rcpp::List out;
  for (const std::string &name : data.get_vector_variables())
    out[name] = Rcpp::wrap(arma::mat(data[name]));
  return out;
}

// (generalised-bayes.md RL3) n draws of row t (from 1) from a prequential
// factor's forecast (factor_in, from 1), at each of the points in
// parameters_in, given the model's data (with any data_override applied):
// one n x d matrix per point. simulate_forecast() in R.
// [[Rcpp::export]]
Rcpp::List do_simulate_forecast(const Rcpp::List &model_R, int factor_in, const Rcpp::List &parameters_in, int t, int n, size_t seed)
{
  RecipeValue model = recipe_from_R(model_R);
  const RecipeValue &factors = model["factor"];
  RecipeValue factor = factors[factor_in - 1];
  if (!factor.contains("forecast_simulate"))
    ilike::stop("simulate_forecast: factor " + std::to_string(factor_in) + " is not a scoring rule of forecasts drawn one row at a time.");
  ForecastPtr forecast = factor["forecast_simulate"].function_pointer<ForecastPtr>();
  const std::string variable = factor["data_variable"].function_pointer<StringPtr>()();
  Data data = get_data(model);
  RandomNumberGenerator rng;
  rng.seed(seed);
  Rcpp::List out(parameters_in.size());
  for (R_xlen_t p = 0; p < parameters_in.size(); ++p)
  {
    Parameters parameters = list_to_parameters(Rcpp::as<Rcpp::List>(parameters_in[p]));
    arma::mat draws;
    for (int i = 0; i < n; ++i)
    {
      Data drawn = forecast(rng, parameters, data, t);
      const arma::rowvec row = arma::vectorise(drawn[variable]).t();
      if (i == 0)
        draws.set_size(n, row.n_elem);
      if (row.n_elem != draws.n_cols)
        ilike::stop("simulate_forecast: the forecasts of row " + std::to_string(t) + " differ in size.");
      draws.row(i) = row;
    }
    out[p] = Rcpp::wrap(draws);
  }
  return out;
}

// (C960) the generated functions held by factor factor_in (from 1, a plate
// of model statements) and by a duplicate of it: for the test that a copy
// keeps them all
// [[Rcpp::export]]
Rcpp::List do_plate_functions(const Rcpp::List &model_R, const Rcpp::List &model_parameters_R, int factor_in)
{
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue model_parameters = recipe_from_R(model_parameters_R);
  Parameters algorithm_parameters;
  RandomNumberGenerator rng;
  size_t seed = 1;
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;
  std::vector<std::string> sequencer_types, sequencer_variables;
  std::vector<std::vector<double>> sequencer_schedules;
  std::vector<int> factors_affected_by_smc_sequence;
  VectorIndex *without_cancelled_index = NULL, *without_priors_index = NULL, *full_index = NULL;
  CancellationPlan plan;
  std::vector<LikelihoodEstimator *> likelihood_estimators = get_likelihood_estimators(
      &rng, &seed, &the_data, model, model_parameters, algorithm_parameters, KernelDeclaration(),
      sequencer_types, sequencer_variables, sequencer_schedules, NULL,
      without_cancelled_index, without_priors_index, full_index, plan,
      factors_affected_by_smc_sequence,
      data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);
  if ((factor_in < 1) || (size_t(factor_in) > likelihood_estimators.size()))
    ilike::stop("plate functions: the factor is numbered from 1 to " + std::to_string(likelihood_estimators.size()) + ".");
  LikelihoodEstimator* estimator = likelihood_estimators[size_t(factor_in) - 1];
  if (AnnealedLikelihoodEstimator* annealed = dynamic_cast<AnnealedLikelihoodEstimator*>(estimator))
    estimator = annealed->get_inner_estimator();
  PlateLikelihoodEstimator* plate = dynamic_cast<PlateLikelihoodEstimator*>(estimator);
  if (plate == NULL)
    ilike::stop("plate functions: the factor is not made of model statements.");
  std::unique_ptr<LikelihoodEstimator> copy(plate->duplicate());
  PlateLikelihoodEstimator* copied = dynamic_cast<PlateLikelihoodEstimator*>(copy.get());
  Rcpp::List out = Rcpp::List::create(Rcpp::Named("original") = plate->functions_set(),
                                      Rcpp::Named("copy") = copied->functions_set());
  for (LikelihoodEstimator* e : likelihood_estimators)
    delete e;
  return out;
}

// (GB7) a discrepancy between two data sets given as rows (for the tests,
// and for checking a choice of method): kind wasserstein or mmd
// [[Rcpp::export]]
double do_discrepancy(const arma::mat &x, const arma::mat &y, const std::string &kind, double p, const std::string &method,
                      const std::vector<int> &lags, double curve, double bandwidth)
{
  DiscrepancySpec spec;
  spec.kind = kind;
  spec.p = p;
  spec.method = method;
  for (int l : lags)
    spec.lags.push_back(unsigned(l));
  spec.curve = curve;
  spec.bandwidth = bandwidth;
  return discrepancy(embed_rows(x, spec), embed_rows(y, spec), spec);
}

// Copy audit (dev/plan.md 3.5, CH1). Builds the likelihood estimators of a
// recipe as MCMC() does and, for each, evaluates it at a point simulated
// from the prior (the SMC sequence variables at the last value of their
// schedules), duplicates it, evaluates the copy, deletes the copy and
// evaluates the original again, all with the same seed: the three values
// must be identical. Then, if an MCMC move can be built, one move from the
// same state with the same seed by the move and by its copy (the copy then
// deleted, and the move run again). Returns a list of results; a step that
// stops is reported with its message. For tests (with AddressSanitizer).
static double audit_evaluate(LikelihoodEstimator *estimator,
                             const Parameters &parameters,
                             RandomNumberGenerator &rng, size_t *seed,
                             size_t seed_value) {
  *seed = seed_value;
  rng.seed(seed_value);
  LikelihoodEstimatorOutput *output = estimator->initialise(parameters);
  output->simulate(parameters);
  output->evaluate_smcfixed_part(parameters);
  output->evaluate_smcadaptive_part_given_smcfixed(parameters);
  double value = output->log_likelihood;
  delete output;
  return value;
}

// Internal check of shared_point_weights (used by the parameter estimators'
// fit from MoveOutputs, which R cannot reach): particle i's points are the
// rows of points_per_particle[[i]] (variable "x"). Returns the points (one
// per row) and their normalised log weights.
// [[Rcpp::export]]
Rcpp::List shared_point_weights_check(const Rcpp::List &points_per_particle,
                                const arma::colvec &normalised_log_weights) {

  std::vector< std::vector<Parameters> > points(points_per_particle.size());
  for (size_t i = 0; i < points.size(); ++i) {
    arma::mat m = Rcpp::as<arma::mat>(points_per_particle[i]);
    for (size_t r = 0; r < m.n_rows; ++r) {
      Parameters p;
      p["x"] = arma::colvec(m.row(r).t());
      points[i].push_back(p);
    }
  }
  std::vector<Parameters> all_points;
  arma::colvec all_normalised_log_weights;
  shared_point_weights(points, normalised_log_weights, all_points,
                       all_normalised_log_weights);
  return Rcpp::List::create(Rcpp::Named("points") = vector_of_parameters_to_mat("x", all_points),
                      Rcpp::Named("log_weights") = all_normalised_log_weights);
}

// (C2300) copy_audit's subsample: all of the data
namespace {
class WholeDataSubsampler : public DataSubsampler {
public:
  explicit WholeDataSubsampler(const Data &data) {
    this->small_data.reset(data.duplicate());
    this->ratio = 1.0;
  }
  DataSubsampler *duplicate() const { return new WholeDataSubsampler(*this->small_data); }
};
}

// [[Rcpp::export]]
Rcpp::List copy_audit(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                const Rcpp::List &algorithm_parameter_list_R,
                const Rcpp::List &mcmc_termination_method_R,
                const Rcpp::List &mcmc_weights_method_R, size_t seed_value) {
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue parameters = recipe_from_R(parameters_R);
  Parameters algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);
  RecipeValue mcmc_termination_method = recipe_from_R(mcmc_termination_method_R);
  RecipeValue mcmc_weights_method = recipe_from_R(mcmc_weights_method_R);

  RandomNumberGenerator rng;
  size_t seed = seed_value;
  Data the_data = get_data(model);
  std::deque<Data> data_created_in_get_likelihood_estimators;
  std::deque<Data> data_created_in_get_measurement_covariance_estimators;

  RecipeValue sequencer_info = get_smc_sequencer_info(model, parameters, RecipeValue::list());
  std::vector<std::string> sequencer_types = sequencer_info[0];
  std::vector<std::string> sequencer_variables = sequencer_info[1];
  std::vector<std::vector<double>> sequencer_schedules = sequencer_info[2];
  std::vector<int> factors_affected_by_smc_sequence;
  if (sequencer_info.length() >= 5) {
    std::vector<int> temp = sequencer_info[4];
    for (auto &k : temp) k = k - 1;
    factors_affected_by_smc_sequence = temp;
  }

  VectorIndex *without_cancelled_index = NULL;
  VectorIndex *without_priors_index = NULL;
  VectorIndex *full_index = NULL;
  CancellationPlan plan;
  std::vector<LikelihoodEstimator *> likelihood_estimators = get_likelihood_estimators(
      &rng, &seed, &the_data, model, parameters, algorithm_parameters, KernelDeclaration(),
      sequencer_types, sequencer_variables, sequencer_schedules, NULL,
      without_cancelled_index, without_priors_index, full_index, plan,
      factors_affected_by_smc_sequence, data_created_in_get_likelihood_estimators,
      data_created_in_get_measurement_covariance_estimators);

  // a point from the prior, with the sequence variables at their final values
  IndependentProposalKernel *prior = get_prior_as_simulate_only_proposal(model, parameters);
  rng.seed(seed_value);
  Parameters point = prior->independent_simulate(rng);
  delete prior;
  for (size_t i = 0; i < sequencer_variables.size(); ++i) {
    if (sequencer_schedules[i].size() > 0)
      point[sequencer_variables[i]] = sequencer_schedules[i].back();
  }

  std::vector<std::string> messages;
  Rcpp::NumericVector original(likelihood_estimators.size(), NA_REAL);
  Rcpp::NumericVector copy(likelihood_estimators.size(), NA_REAL);
  Rcpp::NumericVector original_again(likelihood_estimators.size(), NA_REAL);
  for (size_t i = 0; i < likelihood_estimators.size(); ++i) {
    std::string message = "";
    try {
      // a first evaluation may set the estimator up (and use random numbers
      // doing so): compare from the second on
      audit_evaluate(likelihood_estimators[i], point, rng, &seed, seed_value);
      original[i] = audit_evaluate(likelihood_estimators[i], point, rng, &seed, seed_value);
      LikelihoodEstimator *duplicate = likelihood_estimators[i]->duplicate();
      copy[i] = audit_evaluate(duplicate, point, rng, &seed, seed_value);
      delete duplicate;
      original_again[i] = audit_evaluate(likelihood_estimators[i], point, rng, &seed, seed_value);
    } catch (std::exception &e) {
      message = e.what();
    }
    messages.push_back(message);
  }

  // one MCMC move by the move and by its copy
  std::string mcmc_message = "";
  Rcpp::NumericVector mcmc_values(3, NA_REAL);
  arma::mat subsample_chains;
  std::string subsample_message = "";
  VectorFactors *factors = new VectorFactors(likelihood_estimators);
  if (mcmc_termination_method.size() > 0) {
    try {
      MCMC *the_mcmc = make_mcmc(with_appended_factors(model, plan), parameters, &the_data, mcmc_termination_method,
                                 mcmc_weights_method, full_index, likelihood_estimators);
      // the kernels that need transforms or gradients of the particle (as
      // the algorithms pass them)
      std::vector<const ProposalKernel *> proposals = the_mcmc->get_proposals();
      Particle start(point.deep_copy(), factors, &proposals, &proposals);
      start.evaluate_likelihoods(full_index);
      auto one_move = [&](MCMC *mcmc) {
        Particle moved = start;
        Particle scratch;
        rng.seed(seed_value);
        seed = seed_value;
        mcmc->move_in_place(rng, moved, scratch);
        return moved.get_cached_likelihoods(full_index) + arma::accu(moved.parameters.get_colvec(moved.parameters.get_vector_variables()));
      };
      mcmc_values[0] = one_move(the_mcmc);
      MCMC *duplicate = the_mcmc->mcmc_duplicate();
      mcmc_values[1] = one_move(duplicate);
      delete duplicate;
      mcmc_values[2] = one_move(the_mcmc);
      // (C2300) the moves on subsamples (not reachable from R) with the whole
      // data as the subsample: the same chain as the moves', to the bit
      WholeDataSubsampler whole(the_data);
      bool exact = true;
      for (LikelihoodEstimator *estimator : likelihood_estimators) {
        exact = exact && (dynamic_cast<ExactLikelihoodEstimator *>(estimator) != NULL);
        estimator->set_subsampler(&whole);
      }
      if (exact) {
        try {
          const size_t moves = 200;
          subsample_chains = arma::mat(moves, 2, arma::fill::value(arma::datum::nan));
          Particle by_moves = start;
          rng.seed(seed_value);
          for (size_t i = 0; i < moves; ++i) {
            by_moves = the_mcmc->move(rng, by_moves);
            subsample_chains(i, 0) = by_moves.get_cached_likelihoods(full_index);
          }
          Particle on_subsamples = start;
          on_subsamples.subsample_evaluate_likelihoods(full_index);
          rng.seed(seed_value);
          for (size_t i = 0; i < moves; ++i) {
            on_subsamples = the_mcmc->subsample_move(rng, on_subsamples);
            subsample_chains(i, 1) = on_subsamples.subsample_get_cached_likelihoods(full_index);
          }
        } catch (std::exception &e) {
          subsample_message = e.what();
        }
      }
      for (LikelihoodEstimator *estimator : likelihood_estimators)
        estimator->set_subsampler(NULL);
      delete the_mcmc;
    } catch (std::exception &e) {
      mcmc_message = e.what();
    }
  }
  delete factors;
  if (full_index != NULL)
    delete full_index;

  return Rcpp::List::create(Rcpp::Named("original") = original, Rcpp::Named("copy") = copy,
                      Rcpp::Named("original_again") = original_again,
                      Rcpp::Named("messages") = messages,
                      Rcpp::Named("mcmc") = mcmc_values,
                      Rcpp::Named("mcmc_message") = mcmc_message,
                      Rcpp::Named("subsample_chains") = subsample_chains,
                      Rcpp::Named("subsample_message") = subsample_message);
}

// Draws from the simulator of an unnormalised distribution (dev/plan.md
// 3.20, S3): method "exact" (coupling from the past) or "sweeps" (that many
// heat-bath sweeps from the value of the variable in parameters, or from the
// base measure if it is not there). Internal: for tests and later methods.
typedef void (*UnnormalisedSweepPtr)(RandomNumberGenerator &rng, Parameters &parameters, const Data &data);
typedef Parameters (*UnnormalisedExactPtr)(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data);

// (M2, dev/algorithms/unnormalised.md) for the tests of the path estimate:
// the normaliser = sav(…) factor of variable, its cache filled with one new
// draw at each row of points (the constant's parameters), its tree to root
// with the score's matrix V and k neighbours; then, at parameters, reps
// estimates of log Z(root)/Z(theta) with fresh draws at the points (fresh)
// or with the cache's, and the path's score and number of hops.
// [[Rcpp::export]]
Rcpp::List do_path_estimate_check(const Rcpp::List &model_R, const std::string &variable, const Rcpp::List &parameters_in,
                                  const arma::mat &points, const arma::rowvec &root, const arma::mat &V, size_t neighbours,
                                  size_t reps, bool fresh, size_t seed)
{
  RecipeValue model = recipe_from_R(model_R);
  RecipeValue factors = model["factor"];
  int found = -1;
  for (size_t i = 0; i < factors.size(); ++i)
    if (factors[i].contains("unnormalised_normaliser") && (factors[i]["unnormalised_normaliser"]["variable"].as_string() == variable))
      found = int(i);
  if (found < 0)
    ilike::stop("The recipe has no normaliser = sav(…) for " + variable + ".");
  RecipeValue entry = factors[size_t(found)]["unnormalised_normaliser"];
  Data the_data = get_data(model);
  RandomNumberGenerator rng;
  rng.seed(seed);
  size_t seed_counter = seed;
  std::vector<std::string> normaliser = entry["normaliser"];
  std::vector<double> at = entry["at"];
  UnnormalisedNormaliserEstimator estimator(&rng, &seed_counter, &the_data, entry["variable"].as_string(),
                                            entry.contains("potential") ? entry["potential"].function_pointer<UnnormalisedPotentialPtr>() : NULL,
                                            entry.contains("exact") ? entry["exact"].function_pointer<UnnormalisedExactFunctionPtr>() : NULL,
                                            entry.contains("sweep") ? entry["sweep"].function_pointer<UnnormalisedSweepFunctionPtr>() : NULL,
                                            size_t(entry["sweeps"].as_double()), 1, normaliser, at, false);
  estimator.set_path(neighbours, 1);
  Parameters base = list_to_parameters(parameters_in);
  estimator.set_path_cache(points, root, V, base);
  estimator.set_path_fresh(fresh);
  size_t hops = 0;
  double score = estimator.path_score(base, hops);
  Rcpp::NumericVector estimates(reps);
  for (size_t r = 0; r < reps; ++r)
  {
    if (fresh)
      estimator.set_path_fresh(true); // (new draws at the points for each estimate)
    estimates[r] = estimator.path_estimate_for_test(base);
  }
  return Rcpp::List::create(Rcpp::Named("log_estimates") = estimates, Rcpp::Named("score") = score,
                            Rcpp::Named("hops") = int(hops));
}

// [[Rcpp::export]]
arma::mat do_simulate_unnormalised(const Rcpp::List &model_R,
                                   const std::string &variable,
                                   const Rcpp::List &parameters_in,
                                   size_t draws,
                                   const std::string &method,
                                   size_t sweeps,
                                   size_t seed)
{
  RecipeValue model = recipe_from_R(model_R);
  if (!model.contains("unnormalised"))
    ilike::stop("The recipe has no unnormalised distribution.");
  const RecipeValue &entries = model["unnormalised"];
  int found = -1;
  for (size_t i = 0; i < entries.size(); ++i)
    if (entries[i]["variable"].as_string() == variable)
      found = int(i);
  if (found < 0)
    ilike::stop("The recipe has no unnormalised distribution for " + variable + ".");
  const RecipeValue &entry = entries[size_t(found)];
  Data the_data = get_data(model);
  Parameters start = list_to_parameters(parameters_in);
  RandomNumberGenerator rng;
  rng.seed(seed);
  arma::mat output;
  for (size_t d = 0; d < draws; ++d)
  {
    arma::mat x;
    if (method == "exact")
    {
      if (!entry.contains("exact"))
        ilike::stop("No exact simulator for " + variable + " (" + entry["kind"].as_string() + ").");
      Parameters draw = entry["exact"].function_pointer<UnnormalisedExactPtr>()(rng, start, the_data);
      x = draw[variable];
    }
    else
    {
      Parameters state = start.deep_copy();
      UnnormalisedSweepPtr sweep = entry["sweep"].function_pointer<UnnormalisedSweepPtr>();
      for (size_t k = 0; k < std::max(sweeps, size_t(1)); ++k)
        sweep(rng, state, the_data);
      x = state[variable];
    }
    if (output.n_rows == 0)
      output.set_size(draws, x.n_elem);
    output.row(d) = arma::vectorise(x).t();
  }
  return output;
}

// (O4, C551) the factors a move uses, numbered from 1, from the function its
// recipe entry holds (*_factor_index): for maximise(), which reports the
// objective and the Hessian of the moves' factors
// [[Rcpp::export]]
Rcpp::NumericVector do_recipe_factor_index(const Rcpp::List &holder)
{
  RecipeValue value = recipe_from_R(holder);
  return (value["index"]).function_pointer<NumericVectorPtr>()();
}

// (C552) the factor that is 0 everywhere: Laplace() draws with equal weights
static double laplace_zero_log(const Parameters &parameters) { return 0.0; }

// (C552, C554) a Laplace problem over the outer parameters `variables`: the
// model's factors, the transform (auto: the recipe's; section: the section's;
// none), the map from z (stacked, on the transformed scale) to the point on
// the model's scale, and the log target on z with log|dx/dz| and its
// derivatives. Shared by Laplace() and INLA()'s design points.
struct LaplaceProblem
{
  RecipeValue model, model_parameters;
  Parameters algorithm_parameters, initial;
  RandomNumberGenerator rng;
  size_t seed;
  Data the_data;
  std::deque<Data> data_created_in_get_likelihood_estimators, data_created_in_get_measurement_covariance_estimators;
  std::vector<std::string> sequencer_types, sequencer_variables;
  std::vector<std::vector<double>> sequencer_schedules;
  std::vector<int> factors_affected_by_smc_sequence;
  std::unique_ptr<Factors> factors;
  std::unique_ptr<Index> index;
  std::unique_ptr<Transform> transform;
  std::vector<std::string> variables;
  std::string stacked;
  LaplaceTarget target;
  bool allow_differences = false; // (C557)
  std::string who_name;

  LaplaceProblem(const Rcpp::List &model_R, const Rcpp::List &model_parameters_R, const Rcpp::List &algorithm_parameter_list_R,
                 const Rcpp::List &initial_R, const std::vector<std::string> &variables_in, const std::string &transform_source,
                 size_t seed_in, const std::string &who, bool allow_differences_in = false)
  : variables(variables_in), allow_differences(allow_differences_in), who_name(who)
  {
    this->model = recipe_from_R(model_R);
    this->model_parameters = recipe_from_R(model_parameters_R);
    this->algorithm_parameters = make_algorithm_parameters(algorithm_parameter_list_R);
    this->initial = list_to_parameters(initial_R);
    this->seed = seed_in;
    this->rng.seed(seed_in);
    this->the_data = get_data(this->model);
    VectorIndex *without_cancelled_index = NULL, *without_priors_index = NULL, *full_index = NULL;
    CancellationPlan plan;
    std::vector<LikelihoodEstimator *> likelihood_estimators = get_likelihood_estimators(
        &this->rng, &this->seed, &this->the_data, this->model, this->model_parameters, this->algorithm_parameters, KernelDeclaration(),
        this->sequencer_types, this->sequencer_variables, this->sequencer_schedules, NULL,
        without_cancelled_index, without_priors_index, full_index, plan,
        this->factors_affected_by_smc_sequence,
        this->data_created_in_get_likelihood_estimators,
        this->data_created_in_get_measurement_covariance_estimators);
    this->factors.reset(new VectorFactors(likelihood_estimators));
    this->index.reset(full_index->duplicate());
    delete without_cancelled_index;
    delete without_priors_index;
    delete full_index;
    for (LikelihoodEstimator* estimator : likelihood_estimators)
      if ((estimator != NULL) && estimator->value_is_estimated())
        ilike::stop(who + ": a factor of the model is estimated (by simulation, a particle filter, ABC, …); the mode and the Hessian of a "
                   "noisy objective are not a Laplace approximation. Use MCMC or SMC, or integrate the latent part with integrate x with laplace(…).");
    for (const std::string &variable : this->variables)
      if (this->initial.find_vector(variable) == NULL)
        ilike::stop(who + ": no starting value for " + variable + ".");
    this->factors->setup(this->initial);
    if ((transform_source == "auto") && this->model.contains("laplace") && this->model["laplace"].contains("transform"))
      this->transform.reset(transform_from_recipe(this->model["laplace"]["transform"]));
    else if ((transform_source == "section") && this->model.contains("algorithm_transform"))
      this->transform.reset(transform_from_recipe(this->model["algorithm_transform"]));
    for (const std::string &variable : this->variables)
      this->stacked = this->stacked + (this->stacked.empty() ? "" : ";") + variable;

    this->target.log = [this](const arma::colvec &z) -> double {
      Parameters zp = this->z_parameters(z);
      Parameters xp = this->x_parameters(zp);
      Particle particle(xp, this->factors.get(), NULL, NULL);
      double value = particle.evaluate_likelihoods(this->index.get());
      if ((this->transform != NULL) && std::isfinite(value))
        value = value + this->transform->log_abs_inverse_jacobian_determinant(zp); // log|dx/dz|
      return value;
    };
    this->target.gradient = [this](const arma::colvec &z) -> arma::colvec {
      Parameters zp = this->z_parameters(z);
      arma::colvec g = this->stack_gradients(this->x_parameters(zp));
      if (this->transform == NULL)
        return g;
      arma::mat gz = g;
      if (!this->transform->gradient_to_transformed(this->stacked, zp, gz))
        ilike::stop("Laplace: the gradient on the transformed scale is available for the transforms log, logit, lower and upper "
                   "(not simplex, cov, corr or one written by the user): use transform = none.");
      return arma::vectorise(gz);
    };
    this->target.hessian = [this](const arma::colvec &z, arma::mat &H) -> bool {
      Parameters zp = this->z_parameters(z);
      Parameters xp = this->x_parameters(zp);
      try
      {
        Particle particle(xp, this->factors.get(), NULL, NULL);
        H = particle.factor_variables->direct_get_hessian_of_log_at(this->index.get(), this->variables, xp);
      }
      catch (std::exception &e)
      {
        // (C557) differences of the gradient only when asked for
        if (!this->allow_differences)
          ilike::stop(this->who_name + ": a factor has no second derivatives (" + std::string(e.what()) +
                     "). Write them, or ask for differences with derivatives = \"differences\".");
        return false;
      }
      if (this->transform == NULL)
        return true;
      if (!this->transform->hessian_to_transformed(this->stacked, zp, this->stack_gradients(xp), H))
        ilike::stop("Laplace: the Hessian on the transformed scale is available for the transforms log, logit, lower and upper: "
                   "use transform = none.");
      return true;
    };
  }

  // z (stacked) to the point on the transformed scale, and to the model's scale
  Parameters z_parameters(const arma::colvec &z) const
  {
    Parameters zp = this->initial.deep_copy();
    arma::uword offset = 0;
    for (const std::string &variable : this->variables)
    {
      const arma::mat &shape = this->initial[variable];
      zp[variable] = arma::reshape(z.subvec(offset, offset + shape.n_elem - 1), shape.n_rows, shape.n_cols);
      offset = offset + shape.n_elem;
    }
    return zp;
  }
  Parameters x_parameters(const Parameters &zp) const
  {
    return (this->transform != NULL) ? this->transform->inverse_transform(zp) : zp;
  }
  arma::colvec stack_gradients(const Parameters &xp) const
  {
    Particle particle(xp, this->factors.get(), NULL, NULL);
    std::vector<arma::mat> gradients = particle.factor_variables->direct_get_gradients_of_log_at(this->index.get(), this->variables, xp);
    arma::colvec g;
    for (const arma::mat &gradient : gradients)
      g = arma::join_cols(g, arma::vectorise(gradient));
    return g;
  }
  arma::colvec start() const
  {
    Parameters z0p = (this->transform != NULL) ? this->transform->transform(this->initial) : this->initial;
    return z0p.get_colvec(this->variables);
  }
  // whether the target's gradient is available (a factor integrating by
  // Laplace has none: derivatives then by differences of the log target)
  bool has_gradient(const arma::colvec &z) const
  {
    try
    {
      this->target.gradient(z);
    }
    catch (std::exception &)
    {
      return false;
    }
    return true;
  }
};

// (L, C552, dev/algorithms/optimisation.md) Laplace(): the Laplace
// approximation of the posterior over `variables`, on the scale of the
// recipe's automatic transform (use_transform; the mode then includes
// log|dx/dz|), from the point initial_R; then draws from it through the
// importance sampler (correct: weights pi/q; otherwise equal weights), written
// to results_name. Random factors are refused.
// [[Rcpp::export]]
Rcpp::List do_laplace(const Rcpp::List &model_R, const Rcpp::List &model_parameters_R,
                      const Rcpp::List &algorithm_parameter_list_R, const Rcpp::List &initial_R,
                      const std::vector<std::string> &variables, const std::string &transform_source,
                      double tolerance, size_t max_iterations, size_t draws, bool correct,
                      bool parallel_in, size_t grain_size_in, const std::string &results_name_in, size_t seed,
                      const std::string &derivatives)
{
  if ((derivatives != "exact") && (derivatives != "differences"))
    ilike::stop("Laplace: derivatives is \"exact\" or \"differences\".");
  LaplaceProblem problem(model_R, model_parameters_R, algorithm_parameter_list_R, initial_R, variables, transform_source, seed, "Laplace",
                         derivatives == "differences");
  RandomNumberGenerator &rng = problem.rng;
  const RecipeValue &model = problem.model;
  const RecipeValue &model_parameters = problem.model_parameters;
  Parameters &algorithm_parameters = problem.algorithm_parameters;
  Parameters &initial = problem.initial;
  refuse_prior_without_density(model, "Laplace()"); // (C4950)
  Data &the_data = problem.the_data;
  std::vector<std::string> &sequencer_types = problem.sequencer_types, &sequencer_variables = problem.sequencer_variables;
  std::vector<std::vector<double>> &sequencer_schedules = problem.sequencer_schedules;
  std::vector<int> &factors_affected_by_smc_sequence = problem.factors_affected_by_smc_sequence;
  std::unique_ptr<Transform> &transform = problem.transform;
  LaplaceTarget &target = problem.target;
  auto z_parameters = [&](const arma::colvec &z) { return problem.z_parameters(z); };
  auto x_parameters = [&](const Parameters &zp) { return problem.x_parameters(zp); };
  const arma::colvec z0 = problem.start();
  LaplaceApproximation laplace;
  // (C554) a factor without a gradient (integrate x with laplace(…)):
  // derivatives by differences of the log target
  if (!problem.has_gradient(z0))
  {
    // (C557) no automatic differences: a factor integrating by Laplace has no
    // gradient in the outer parameters (until I4)
    if (derivatives != "differences")
      ilike::stop("Laplace: the log target has no gradient (a variable integrated out by Laplace has none in the other parameters yet). "
                 "Ask for derivatives by differences with derivatives = \"differences\" (INLA: theta_derivatives = \"differences\").");
    laplace.numeric_gradient = true;
  }
  laplace.fit(target, z0, tolerance, max_iterations);

  // the mode on the model's scale, as a list
  Parameters mode_x = x_parameters(z_parameters(laplace.mode));
  Rcpp::List mode;
  for (const std::string &variable : variables)
    mode[variable] = Rcpp::wrap(mode_x[variable]);

  // the covariance on the model's scale by the delta method: J Sigma J', J = dx/dz
  // at the mode (by central differences of x(z))
  arma::mat covariance_x = laplace.covariance;
  if (transform != NULL)
  {
    const arma::uword d = laplace.mode.n_elem;
    arma::mat J(d, d);
    for (arma::uword j = 0; j < d; ++j)
    {
      const double h = 1e-6*std::max(1.0, std::fabs(laplace.mode(j)));
      arma::colvec plus = laplace.mode, minus = laplace.mode;
      plus(j) += h;
      minus(j) -= h;
      J.col(j) = (x_parameters(z_parameters(plus)).get_colvec(variables) - x_parameters(z_parameters(minus)).get_colvec(variables))/(2.0*h);
    }
    covariance_x = J*laplace.covariance*J.t();
  }
  Rcpp::List result = Rcpp::List::create(Rcpp::Named("mode") = mode,
                                         Rcpp::Named("mode_transformed") = Rcpp::wrap(arma::vec(laplace.mode)),
                                         Rcpp::Named("covariance_transformed") = Rcpp::wrap(laplace.covariance),
                                         Rcpp::Named("covariance") = Rcpp::wrap(covariance_x),
                                         Rcpp::Named("log_evidence") = laplace.log_evidence,
                                         Rcpp::Named("log_target") = laplace.log_target,
                                         Rcpp::Named("iterations") = double(laplace.iterations),
                                         Rcpp::Named("gradient_norm") = laplace.gradient_norm,
                                         Rcpp::Named("converged") = laplace.converged,
                                         Rcpp::Named("hessian_by_differences") = laplace.hessian_by_differences,
                                         Rcpp::Named("search") = std::string(laplace.search_by_lbfgs ? "lbfgs" : "newton"),
                                         Rcpp::Named("transformed") = (transform != NULL));
  if (draws == 0)
    return result;

  // draws from N(m, Sigma) on z, mapped to x, through the importance sampler
  LaplaceProposalKernel* proposal = new LaplaceProposalKernel(variables, initial, laplace.mode, laplace.covariance, transform.get());
  std::vector<LikelihoodEstimator *> weighting;
  VectorIndex *is_without_cancelled = NULL, *is_without_priors = NULL, *is_full = NULL;
  CancellationPlan is_plan;
  std::deque<Data> data_created_in_is, data_created_in_is_covariances;
  if (correct)
    weighting = get_likelihood_estimators(
        &rng, &problem.seed, &the_data, model, model_parameters, algorithm_parameters, KernelDeclaration(),
        sequencer_types, sequencer_variables, sequencer_schedules, proposal,
        is_without_cancelled, is_without_priors, is_full, is_plan,
        factors_affected_by_smc_sequence, data_created_in_is, data_created_in_is_covariances);
  else
  {
    // equal weights: one factor that is 0 everywhere (the output writer
    // needs a factor), and the proposal not evaluated
    weighting.push_back(new ExactLikelihoodEstimator(&rng, &problem.seed, &the_data, &laplace_zero_log, true));
    is_without_cancelled = new VectorIndex(std::vector<size_t>(1, 0));
  }
  delete is_without_priors;
  delete is_full;
  ImportanceSampler *alg = new ImportanceSampler(
      &rng, &problem.seed, &the_data, algorithm_parameters, draws, "", weighting, proposal, is_without_cancelled,
      correct, true, true, true, false, parallel_in, grain_size_in, "");
  apply_output_options(model, alg, results_name_in);
  if (strcmp(results_name_in.c_str(), "") == 0)
    alg->set_write_factor_output(false);
  std::unique_ptr<SMC> alg_owner(alg);
  reset_nan_weight_count();
  SMCOutput *output = alg->run();
  std::unique_ptr<SMCOutput> output_owner(output);
  warn_if_nan_weights();
  if (strcmp(results_name_in.c_str(), "") != 0)
    output->write(results_name_in.c_str());
  result["importance_log_evidence"] = Rcpp::wrap(evidence_result(output));
  return result;
}

// (I2, C554, dev/algorithms/optimisation.md) INLA(): at each design point (a
// row of points_z, on the transformed scale of the outer parameters), the log
// target on that scale (with log|dx/dz|), the point on the model's scale, and
// from the factor that integrates by Laplace (integrate x with laplace(…)) the
// latent field's mode and the Gaussian's covariance there.
// [[Rcpp::export]]
Rcpp::List do_inla_points(const Rcpp::List &model_R, const Rcpp::List &model_parameters_R,
                          const Rcpp::List &algorithm_parameter_list_R, const Rcpp::List &initial_R,
                          const std::vector<std::string> &variables, const std::string &transform_source,
                          const arma::mat &points_z, size_t seed, const std::vector<int> &draws_per_point,
                          const std::vector<int> &simplified_elements, bool simplified_required, int check_draws,
                          const std::string &check_method, int check_moves, double check_rho, double simplified_cutoff)
{
  if (!(simplified_cutoff >= 0.0) || !(simplified_cutoff < 1.0))
    ilike::stop("INLA: simplified_cutoff is a correlation in [0, 1).");
  size_t simplified_passes = 0;
  LaplaceProblem problem(model_R, model_parameters_R, algorithm_parameter_list_R, initial_R, variables, transform_source, seed, "INLA");
  // (A) check_method = "importance" (C563) or "annealed" (tempered SMC with pCN moves)
  if ((check_method != "importance") && (check_method != "annealed"))
    ilike::stop("INLA: check_method is \"importance\" or \"annealed\".");
  const bool annealed_check = (check_method == "annealed");
  // (C556) the latent variances at every point; (C561) the joint draws of x at
  // each point (draws_per_point, empty for none) from its Gaussian: dense, by
  // its eigenvalues when conditioned on an exact constraint, or from the
  // sparse factor above 3000 elements (no covariance is returned)
  std::vector<arma::colvec> variances(points_z.n_rows);
  const arma::uword K = points_z.n_rows;
  arma::colvec log_target(K);
  arma::mat theta;
  std::vector<arma::colvec> modes(K);
  Rcpp::List latent_draws(K);
  std::string latent;
  std::vector<std::string> latent_labels_variables; // (B2)
  std::vector<int> latent_labels_elements;
  // (I4 (b)) the simplified Laplace terms of the elements asked for (1-based),
  // per point: the mean's shift and the skewness; when not required, a model
  // without third derivatives gives none, and a note why
  arma::uvec wanted(simplified_elements.size());
  for (size_t e = 0; e < simplified_elements.size(); ++e)
  {
    if (simplified_elements[e] < 1)
      ilike::stop("INLA: elements are numbered from 1.");
    wanted(e) = arma::uword(simplified_elements[e] - 1);
  }
  // (I4 (c)) the importance check: per point, the log weights of check_draws
  // draws, the Laplace value, and each element's weighted mean and second moment
  arma::mat check_log_weights, check_means, check_seconds;
  arma::colvec check_laplace, check_steps, check_ess;
  if (check_draws > 0)
  {
    // (A) annealed: one column, the SMC's log evidence; its steps and final ESS
    check_log_weights.set_size(K, annealed_check ? 1 : check_draws);
    check_steps.zeros(K);
    check_ess.zeros(K);
    check_log_weights.fill(arma::datum::nan);
    check_laplace.set_size(K);
    check_laplace.fill(arma::datum::nan);
  }
  arma::mat shifts, skewnesses;
  std::string simplified_note;
  bool simplified = (wanted.n_elem > 0);
  if (simplified)
  {
    shifts.zeros(K, wanted.n_elem);
    skewnesses.zeros(K, wanted.n_elem);
  }
  for (arma::uword k = 0; k < K; ++k)
  {
    const arma::colvec z = arma::vectorise(points_z.row(k));
    Parameters zp = problem.z_parameters(z);
    Parameters xp = problem.x_parameters(zp);
    Particle particle(xp, problem.factors.get(), NULL, NULL);
    double value = particle.evaluate_likelihoods(problem.index.get());
    if ((problem.transform != NULL) && std::isfinite(value))
      value = value + problem.transform->log_abs_inverse_jacobian_determinant(zp);
    log_target(k) = value;
    const arma::colvec x = xp.get_colvec(variables);
    if (k == 0)
      theta.set_size(K, x.n_elem);
    theta.row(k) = x.t();
    // the factor that integrates by Laplace
    const VectorFactorVariables* factor_variables = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
    const LaplaceLikelihoodEstimatorOutput* found = NULL;
    if (factor_variables != NULL)
      for (auto i = problem.index->begin(); i != problem.index->end(); ++i)
        if (const LaplaceLikelihoodEstimatorOutput* output = dynamic_cast<const LaplaceLikelihoodEstimatorOutput*>(factor_variables->get_output(*i)))
          found = output;
    if (found == NULL)
      ilike::stop("INLA: the model has no variable integrated out by the Laplace approximation (integrate x with laplace(…)).");
    const LaplaceLikelihoodEstimator* estimator = dynamic_cast<const LaplaceLikelihoodEstimator*>(found->get_likelihood_estimator());
    latent = estimator->get_variable();
    // (B2) each element's variable and element number
    if (latent_labels_variables.empty())
      estimator->latent_labels(latent_labels_variables, latent_labels_elements);
    if (std::isfinite(value))
    {
      modes[k] = arma::vectorise(found->get_mode());
      // (C559) the variances by selected inversion above the dense limit
      variances[k] = found->get_variances();
      if (simplified)
      {
        try
        {
          LaplaceLikelihoodEstimatorOutput* writable = const_cast<LaplaceLikelihoodEstimatorOutput*>(found);
          // (T, C585) the truncation of the simplified marginals' sums
          estimator->set_simplified_cutoff(simplified_cutoff);
          const arma::mat terms = writable->simplified_terms(xp, wanted);
          simplified_passes = std::max(simplified_passes, estimator->get_simplified_passes());
          shifts.row(k) = terms.col(0).t();
          skewnesses.row(k) = terms.col(1).t();
        }
        catch (std::exception &e)
        {
          if (simplified_required)
            throw;
          simplified = false;
          simplified_note = e.what();
          shifts.reset();
          skewnesses.reset();
        }
      }
      if (check_draws > 0)
      {
        LaplaceCheck check;
        check.draws = size_t(check_draws);
        check.rng = &problem.rng;
        check.annealed = annealed_check;
        check.moves = size_t(std::max(check_moves, 1));
        // (L1) rho tuned per particle by esjd (NaN), or fixed
        check.adapt = std::isnan(check_rho);
        if (!check.adapt)
          check.rho = check_rho;
        const_cast<LaplaceLikelihoodEstimatorOutput*>(found)->check(xp, check);
        check_log_weights.row(k) = check.log_weights.t();
        check_laplace(k) = check.laplace;
        check_steps(k) = double(check.steps);
        check_ess(k) = check.ess;
        if (check_means.n_elem == 0)
        {
          check_means.zeros(K, check.mean.n_elem);
          check_seconds.zeros(K, check.mean.n_elem);
        }
        check_means.row(k) = check.mean.t();
        check_seconds.row(k) = check.second.t();
      }
      const int count = (k < draws_per_point.size()) ? draws_per_point[k] : 0;
      if (count > 0)
      {
        arma::mat drawn(count, modes[k].n_elem);
        for (int d = 0; d < count; ++d)
          drawn.row(d) = arma::vectorise(found->draw(problem.rng)).t();
        latent_draws[k] = Rcpp::wrap(drawn);
      }
    }
  }
  arma::mat latent_modes;
  for (arma::uword k = 0; k < K; ++k)
    if (modes[k].n_elem > 0)
    {
      if (latent_modes.n_elem == 0)
        latent_modes.zeros(K, modes[k].n_elem);
      latent_modes.row(k) = modes[k].t();
    }
  arma::mat latent_variances;
  for (arma::uword k = 0; k < K; ++k)
    if (variances[k].n_elem > 0)
    {
      if (latent_variances.n_elem == 0)
        latent_variances.zeros(K, variances[k].n_elem);
      latent_variances.row(k) = variances[k].t();
    }
  return Rcpp::List::create(Rcpp::Named("log_target") = Rcpp::wrap(arma::vec(log_target)),
                            Rcpp::Named("latent_variances") = Rcpp::wrap(latent_variances),
                            Rcpp::Named("theta") = Rcpp::wrap(theta),
                            Rcpp::Named("latent") = latent,
                            Rcpp::Named("latent_variables") = Rcpp::wrap(latent_labels_variables),
                            Rcpp::Named("latent_elements") = Rcpp::wrap(latent_labels_elements),
                            Rcpp::Named("latent_modes") = Rcpp::wrap(latent_modes),
                            Rcpp::Named("latent_draws") = latent_draws,
                            Rcpp::Named("latent_shifts") = Rcpp::wrap(shifts),
                            Rcpp::Named("latent_skewnesses") = Rcpp::wrap(skewnesses),
                            Rcpp::Named("simplified_note") = simplified_note,
                            Rcpp::Named("simplified_passes") = double(simplified_passes),
                            Rcpp::Named("check_log_weights") = Rcpp::wrap(check_log_weights),
                            Rcpp::Named("check_laplace") = Rcpp::wrap(check_laplace),
                            Rcpp::Named("check_means") = Rcpp::wrap(check_means),
                            Rcpp::Named("check_seconds") = Rcpp::wrap(check_seconds),
                            Rcpp::Named("check_steps") = Rcpp::wrap(check_steps),
                            Rcpp::Named("check_ess") = Rcpp::wrap(check_ess));
}


// (C559) for the tests: the diagonal of (P + U U')^-1 conditioned on A z = 0
// by selected inversion, P given dense (internal, not exported)
// [[Rcpp::export]]
arma::colvec do_selected_variances(const arma::mat &P, const arma::mat &U, const arma::mat &A)
{
  Eigen::SparseMatrix<double> sparse(P.n_rows, P.n_cols);
  std::vector<Eigen::Triplet<double>> triplets;
  for (arma::uword j = 0; j < P.n_cols; ++j)
    for (arma::uword i = 0; i < P.n_rows; ++i)
      if (P(i, j) != 0.0)
        triplets.push_back(Eigen::Triplet<double>(int(i), int(j), P(i, j)));
  sparse.setFromTriplets(triplets.begin(), triplets.end());
  Eigen::SimplicialLLT<Eigen::SparseMatrix<double>> llt(sparse);
  if (llt.info() != Eigen::Success)
    ilike::stop("do_selected_variances: P is not positive definite.");
  return selected_variances(llt, U, A);
}

// (unbiased-mcmc.md UM-26) the optimal transport plan, for the tests (not
// exported: ilike:::ilike_transport_plan)
// [[Rcpp::export]]
arma::mat ilike_transport_plan(const arma::colvec &mu, const arma::colvec &nu, const arma::mat &D)
{
  return ilike::transport_plan(mu, nu, D);
}
