#include "pro_factors.h"
#include "hooks.h"
#include "forecast_simulator.h"
#include "data_simulator.h"
#include "density_likelihood_estimator.h"
#include "laplace_likelihood_estimator.h"
#include "engine_model_simulator.h"
#include "element_importance_estimator.h"
#include "rqmc_transform.h"
#include "smc.h"
#include "multifidelity_likelihood_estimator.h"
#include "fitted_surrogate_estimator.h"
#include "bridge_likelihood_estimator.h"
#include "custom_independent_proposal_kernel.h"
#include "mixture_proposal_kernel.h"
#include "balance_heuristic_factor.h"
#include "subspace_points_prior_factor.h"
#include "subspace_basis.h"
#include "complete_data_ssm_factor.h"
#include "finite_state_filter_factor.h"
#include "categorical_transition_kernel.h"
#include "sde_kernel.h"
#include "recipe_internal.h"
#include "smc_generic.h"
#include "estimate_replay.h"
#include "resampling_scheme.h"
#include <map>
#include "composite_proposal_kernel.h"
#include "stacked_kalman_predictor.h"
#include "exact_kalman_updater.h"
#include <set>
#include "estimator_coin.h"
#include "coin_estimate.h"
#include <algorithm>
#include "plate_likelihood_estimator.h"
#include "level_set_likelihood_estimator.h"
#include "dc_node_target.h"
#include "dc_likelihood_estimator.h"
#include <set>

// u is kept by its factor (integrate u with is(..., keep = true) or smc(...)),
// but no move of the algorithm draws it (the lowering lists such variables)
static bool kept_undrawn(const RecipeValue &model, const std::string &u)
{
  if (!model.contains("ilike_kept_undrawn") || model["ilike_kept_undrawn"].is_null())
    return false;
  const std::vector<std::string> names = model["ilike_kept_undrawn"].as_strings();
  return std::find(names.begin(), names.end(), u) != names.end();
}

// The target of an algorithm, from the recipe's factors and its SMC sequence
// (dev/plan.md 3.20, S1): each factor's kind, whether the sequence names it,
// and whether the sequence is annealing. plan_cancellations
// (cancellation_plan.cpp) then decides what cancels.
TargetSpecification target_specification(
    const RecipeValue &model, const std::vector<std::string> &sequencer_types,
    const std::vector<std::string> &sequencer_variables,
    const std::vector<int> &factors_affected_by_smc_sequence) {
  TargetSpecification target;
  for (size_t i = 0; i < sequencer_types.size(); ++i) {
    if ((iequals(sequencer_types[i], "annealing")) ||
        (iequals(sequencer_types[i], "tempering"))) {
      // (the first annealing sequence)
      target.annealing = true;
      target.annealing_variable = sequencer_variables[i];
      break;
    }
  }
  target.sequence = !sequencer_types.empty();
  // (X) level sets
  for (size_t i = 0; i < sequencer_types.size(); ++i)
    if (iequals(sequencer_types[i], "level_set") || iequals(sequencer_types[i], "nested_sampling")) {
      target.level_set = true;
      target.level_set_variable = sequencer_variables[i];
    }
  if (model.contains("level_set_objective"))
    target.level_set_objective = model["level_set_objective"].as_string();
  target.number_of_sequences = sequencer_types.size();
  for (size_t i = 0; i < sequencer_types.size(); ++i)
    if (iequals(sequencer_types[i], "data")) {
      target.data_tempering = true;
      target.data_variable = sequencer_variables[i];
    }
  target.factors_listed = !factors_affected_by_smc_sequence.empty();
  // (G) annealing(…, objective = …), written by the language as a section entry
  if (model.contains("annealing_objective"))
    target.annealing_objective = model["annealing_objective"].as_string();
  // (kalman.md QM-7) annealing(…, from = [...]): the factors (from 1) raised to 1 - power
  std::vector<double> from_numbers;
  if (model.contains("annealing_from"))
    from_numbers = model["annealing_from"].as_doubles();
  if (model.contains("factor")) {
    RecipeValue factors = model["factor"];
    // (PS-7) a prior drawn given the sequence's values
    for (size_t i = 0; i < factors.size(); ++i)
      if (factors[i].is_list() && factors[i].contains("prior_reads_sequence"))
        target.prior_reads_sequence = true;
    for (size_t j = 0; j < factors_affected_by_smc_sequence.size(); ++j) {
      if ((factors_affected_by_smc_sequence[j] < 0) ||
          (size_t(factors_affected_by_smc_sequence[j]) >= factors.size()))
        ilike::stop("smc_sequence: the factors affected must be between 1 and " +
             std::to_string(factors.size()) + ".");
    }
    for (size_t i = 0; i < factors.size(); ++i) {
      bool listed = false;
      for (size_t j = 0; j < factors_affected_by_smc_sequence.size(); ++j)
        if (int(i) == factors_affected_by_smc_sequence[j])
          listed = true;
      target.listed.push_back(listed);
      target.from_listed.push_back(std::find(from_numbers.begin(), from_numbers.end(), double(i + 1)) != from_numbers.end());
      // (in the order get_likelihood_estimators reads the entry; a malformed
      // entry is reported there)
      FactorKind kind = FactorKind::likelihood;
      int approximates = -1;
      if ((factors[i]).is_list()) {
        RecipeValue current_factor = factors[i];
        if (current_factor.contains("surrogate"))
          kind = FactorKind::surrogate; // (DA2)
        if (current_factor.contains("surrogate") && current_factor.contains("surrogate_for"))
          approximates = int(current_factor["surrogate_for"].as_double()) - 1;
        else if (current_factor.contains("prior") ||
            current_factor.contains("evaluate_log_prior"))
          kind = FactorKind::prior;
        else if (current_factor.contains("simulate_prior"))
          kind = FactorKind::none;
      }
      target.kinds.push_back(kind);
      target.approximates.push_back(approximates);
      // (as get_prior_as_simulate_only_proposal, which draws from these)
      target.drawn.push_back((kind == FactorKind::prior) &&
                             (factors[i].contains("prior") || factors[i].contains("simulate_prior") ||
                              factors[i].contains("simulate_prior_given") || factors[i].contains("drawn_by_model_prior")));
    }
  }
  return target;
}

// (G, dev/algorithms/optimisation.md) the powers of annealing's optimisation
// objectives: q's path factor clamped at 0 above power 1, and the excess power
// of the priors (which cancel with the importance proposal, so are appended
// as a factor of their own): above 1 only (posterior), or along the whole
// path (whole_posterior: p^phi = p p^(phi - 1) for phi > 0; at phi = 0 the
// target is the prior itself)
static double annealing_one_minus_power_clamped(const Parameters &inputs, const std::string &power_variable)
{
  return std::max(1.0 - inputs[power_variable][0], 0.0);
}
static double annealing_excess_power_above_one(const Parameters &inputs, const std::string &power_variable)
{
  return std::max(inputs[power_variable][0] - 1.0, 0.0);
}
static double annealing_excess_power_whole(const Parameters &inputs, const std::string &power_variable)
{
  const double power = inputs[power_variable][0];
  return (power > 0.0) ? power - 1.0 : 0.0;
}

// A factor written as model statements (I4b): a plate of terms, when its
// entry has "plate"; otherwise the exact estimator of its whole function.
// (C375, dev/algorithms/conditional-smc.md E (b)) the vector-Jacobian
// products of a Gaussian transition's or data model's functions written as
// templates (<prefix>matrix_vjp, <prefix>covariance_vjp, <prefix>function_vjp),
// given to the kernel built from them: its gradient in a parameter the
// functions read is then exact
static void attach_gaussian_vjps(ProposalKernel *kernel, const RecipeValue &factor) {
  for (const std::string prefix : {"linear_gaussian_transition_", "nonlinear_gaussian_transition_",
                                   "linear_gaussian_data_", "nonlinear_gaussian_data_"}) {
    MatrixVJPPtr matrix_vjp = factor.contains(prefix + "matrix_vjp") ? factor[prefix + "matrix_vjp"].function_pointer<MatrixVJPPtr>() : NULL;
    MatrixVJPPtr covariance_vjp = factor.contains(prefix + "covariance_vjp") ? factor[prefix + "covariance_vjp"].function_pointer<MatrixVJPPtr>() : NULL;
    FunctionVJPPtr function_vjp = factor.contains(prefix + "function_vjp") ? factor[prefix + "function_vjp"].function_pointer<FunctionVJPPtr>() : NULL;
    // (numbers: that part reads no parameter)
    const bool matrix_numeric = factor.contains(prefix + "matrix_numeric");
    const bool covariance_numeric = factor.contains(prefix + "covariance_numeric");
    if ((matrix_vjp == NULL) && (covariance_vjp == NULL) && (function_vjp == NULL) && !matrix_numeric && !covariance_numeric)
      continue;
    if (LinearGaussianNoiseFunctionProposalKernel *k = dynamic_cast<LinearGaussianNoiseFunctionProposalKernel *>(kernel)) {
      k->set_vjps(matrix_vjp, covariance_vjp);
      k->set_numeric(matrix_numeric, covariance_numeric);
    } else if (NonLinearGaussianNoiseFunctionProposalKernel *k = dynamic_cast<NonLinearGaussianNoiseFunctionProposalKernel *>(kernel)) {
      k->set_function_vjp(function_vjp);
      k->set_covariance_vjp(covariance_vjp);
      k->set_covariance_numeric(covariance_numeric);
    } else if (NonLinearGaussianNoiseProposalKernel *k = dynamic_cast<NonLinearGaussianNoiseProposalKernel *>(kernel))
      k->set_function_vjp(function_vjp);
  }
}

LikelihoodEstimator *make_model_statement_estimator(
    const RecipeValue &factor, const RecipeValue &model,
    RandomNumberGenerator *rng_in, size_t *seed_in, Data *data_in,
    bool smcfixed) {
  const RecipeValue &plate = factor["plate"];
  std::vector<std::string> variables;
  const RecipeValue &names = plate["variables"];
  for (size_t k = 0; k < names.size(); ++k)
    variables.push_back(names[k].as_string());
  bool check = model.contains("check_factor_index") &&
               model["check_factor_index"].as_bool();
  PlateLikelihoodEstimator *estimator = new PlateLikelihoodEstimator(
      rng_in, seed_in, data_in,
      plate["structure"].function_pointer<PlateStructurePtr>(),
      plate["term"].function_pointer<PlateTermPtr>(), variables,
      plate["name"].as_string(), check, smcfixed);
  // (GB9) rate y = w on a likelihood written with ~
  if (factor.contains("likelihood_scale"))
    estimator->set_scale(factor["likelihood_scale"].as_double());
  // (C391) a grouped plate: a closed form over groups
  if (plate.contains("item"))
    estimator->set_grouped(plate["item"].function_pointer<PlateItemPtr>(),
                           plate["group"].function_pointer<PlateGroupPtr>());
  // its gradient, generated from its terms (I4e)
  if (plate.contains("gradient"))
    estimator->set_gradient(plate["gradient"].function_pointer<PlateGradientPtr>());
  // (C503) its second derivatives
  if (plate.contains("hessian"))
    estimator->set_hessian(plate["hessian"].function_pointer<PlateHessianPtr>());
  if (plate.contains("gradients"))
    estimator->set_gradients(plate["gradients"].function_pointer<PlateGradientsPtr>());
  if (plate.contains("value_gradients"))
    estimator->set_value_gradients(plate["value_gradients"].function_pointer<PlateValueGradientsPtr>());
  // (C532) the gradients of chosen terms (likelihood plates), for minibatches
  if (plate.contains("rows_gradients"))
    estimator->set_rows_gradients(plate["rows_gradients"].function_pointer<PlateRowsGradientsPtr>());
  if (plate.contains("terms")) // (C2740)
    estimator->set_terms(plate["terms"].function_pointer<PlateTermsPtr>());
  if (plate.contains("term_gradients")) // (C541)
    estimator->set_term_gradients(plate["term_gradients"].function_pointer<PlateRowsGradientsPtr>());
  return estimator;
}

static BuildingCoins *building_coins = NULL;
void set_building_coins(BuildingCoins *coins) { building_coins = coins; }
BuildingCoins *get_building_coins() { return building_coins; }

// (C3600) stops when a move of the model is an exchange step for x's constant,
// whose estimate the sequence raises to a power
static void refuse_exchange_with_annealed_constant(const RecipeValue &model, const std::string &x)
{
  for (const char *kind : {"m_proposal", "mh_proposal"})
  {
    if (!model.contains(kind))
      continue;
    const RecipeValue &moves = model[kind];
    for (size_t j = 0; j < moves.size(); ++j)
    {
      if (!moves[j].is_list() || !moves[j].contains("exchange"))
        continue;
      const RecipeValue &fields = moves[j]["exchange"];
      for (size_t f = 0; f < fields.size(); ++f)
        if (fields[f]["variable"].as_string() == x)
          ilike::stop("sequence = annealing(…) raises " + x + "_normaliser, the estimate of the normalising constant of " + x +
               "'s distribution, to a power, and an exchange move changes the constant's parameters: the exchange step is for the "
               "constant itself, not for a power of it, so the moves would not leave the targets before the last invariant. Leave the "
               "distribution of " + x + " out of the annealing (factors = [...] without " + x + ", " + x + "_potential and " + x +
               "_normaliser), or move the parameters with metropolis(…) or metropolis_hastings(…) in place of exchange(…).");
    }
  }
}

// (DA4, abc.md DA4a) a tolerance chosen by pass(eps, A) before each step's
// moves: its factor is built with a varying tolerance, as for a sequence's
static bool passes_tolerance(const RecipeValue &model, const std::string &tolerance_variable)
{
  if (tolerance_variable.empty() || !model.contains("ilike_pass_variables"))
    return false;
  for (const std::string &name : model["ilike_pass_variables"].as_strings())
    if (name == tolerance_variable)
      return true;
  return false;
}

std::vector<LikelihoodEstimator *> get_likelihood_estimators(
    RandomNumberGenerator *rng_in, size_t *seed_in, Data *data_in,
    const RecipeValue &model, const RecipeValue &model_parameters,
    const Parameters &algorithm_parameters,
    const KernelDeclaration &importance_proposal,
    const std::vector<std::string> &sequencer_types,
    const std::vector<std::string> &sequencer_variables,
    const std::vector<std::vector<double>> &sequencer_schedules,
    IndependentProposalKernel *proposal_in,
    VectorIndex *&without_cancelled_index, VectorIndex *&without_priors_index,
    VectorIndex *&full_index, CancellationPlan &plan,
    const std::vector<int> &factors_affected_by_smc_sequence,
    std::deque<Data> &data_created_in_get_likelihood_estimators,
    std::deque<Data> &data_created_in_get_measurement_covariance_estimators,
    const DataTemperingOptions &data_tempering) {

  std::vector<size_t> without_cancelled_index_vector;
  std::vector<size_t> without_priors_index_vector;
  std::vector<size_t> full_index_vector;

  // (DC-a) a divide-and-conquer node's SMC: the annealing changes none of the
  // model's factors (its own annealed factors are appended below)
  const DCNodeTarget *dc_node = take_building_dc_node();
  TargetSpecification target = target_specification(model, sequencer_types, sequencer_variables,
                                                     factors_affected_by_smc_sequence);
  if (dc_node != NULL) {
    if (target.data_tempering || target.level_set || !target.annealing)
      ilike::stop("SMC with tree = …: each node's sequence is an annealing from its children to its target (no data tempering or level sets).");
    target.factors_listed = true;
    for (size_t i = 0; i < target.listed.size(); ++i)
      target.listed[i] = false;
  }

  // what cancels (dev/plan.md 3.20, S1); (DC-d) a node's first generation is
  // its children's, not the prior's, so nothing cancels with a proposal
  plan = plan_cancellations(target, (dc_node != NULL) ? KernelDeclaration() : importance_proposal);
  const std::string &annealing_variable = plan.annealing_variable;

  // (stage B) an annealed jump's path run from the larger model's side when
  // the jump is to the smaller model: its own factors go from power 1 to 0
  // (and the other side's, mapped, from 0 to 1) as t goes from 0 to 1
  const bool reversed_path = model.contains("ilike_path_reversed") && model["ilike_path_reversed"].as_bool();
  PowerFunctionPtr path_power = reversed_path ? annealing_one_minus_power : annealing_power;
  // (U7, C461) TSMC: the model's annealed factors reach power 1 at the end of
  // the first model's annealing (s = 1) and stay there
  const bool tsmc = model.contains("tsmc") && !model["tsmc"].is_null();
  if (tsmc)
    path_power = tsmc_likelihood_power;
  PowerFunctionPtr second_power = plan.clamp_proposal_path ? annealing_one_minus_power_clamped : annealing_one_minus_power;

  std::vector<LikelihoodEstimator *> likelihood_estimators;
  // (G) the positions of the priors' estimators, for their excess-power factors
  std::vector<size_t> prior_positions;

  if (model.contains("factor")) {

    RecipeValue factors = model["factor"];

    for (size_t i = 0; i < factors.size(); ++i) {

      // (the plan: annealed, fixed along the sequence, in the weights)
      const FactorPlan &factor_plan = plan.factors[i];
      const bool factor_is_annealed = factor_plan.annealed;
      const bool factor_is_fixed_in_smc = factor_plan.fixed_in_smc;
      // (kalman.md QM-7) a factor in annealing(…, from = [...]) is raised to 1 - power
      const PowerFunctionPtr power = factor_plan.annealed_down ? annealing_one_minus_power : path_power;

      // (S2) data tempering takes the terms of a factor written as model
      // statements one at a time; another factor cannot be tempered this way
      // (dev/plan.md 3.21 (c2')) a nested particle filter takes its
      // observations in one at a time (SMC^2)
      // (3.21 (c2''')) and a Kalman or ensemble Kalman filter
      const bool tempered_filter = factor_plan.data_tempered && (factors[i]).is_list() &&
        factors[i].contains("algorithmic_likelihood") && factors[i]["algorithmic_likelihood"].contains("type") &&
        (iequals(factors[i]["algorithmic_likelihood"]["type"].as_string(), "pf") ||
         iequals(factors[i]["algorithmic_likelihood"]["type"].as_string(), "kf") ||
         iequals(factors[i]["algorithmic_likelihood"]["type"].as_string(), "forward") ||
         iequals(factors[i]["algorithmic_likelihood"]["type"].as_string(), "enkf"));
      // (dev/plan.md 3.22 U3b) and the estimate of 1/Z for replicated fields,
      // whose replicates enter one at a time as random weights
      const bool tempered_normaliser = factor_plan.data_tempered && (factors[i]).is_list() &&
        factors[i].contains("unnormalised_normaliser");
      if (tempered_normaliser) {
        if (data_tempering.anneal || data_tempering.random_order)
          ilike::stop("smc_sequence data tempering with normaliser = sav(…): the replicates are added whole and in the given order "
               "(data(…, order = given, anneal = false)), since the estimate of a fraction of a normalising constant is not available.");
        if (!factors[i]["unnormalised_normaliser"].contains("replicates"))
          ilike::stop("smc_sequence data tempering with normaliser = sav(…): the field has no replicates (x ~ ising(…, replicates = R)), "
               "so there is nothing to add one at a time.");
      }
      // (C3600) the exchange step estimates Z(b)/Z(b') to the power 1, so it is
      // not for a target in which the estimated constant has another power
      if (factor_is_annealed && (factors[i]).is_list() && factors[i].contains("unnormalised_normaliser"))
        refuse_exchange_with_annealed_constant(model, factors[i]["unnormalised_normaliser"]["variable"].as_string());
      if (factor_plan.data_tempered && (factors[i]).is_list() && factors[i].contains("unnormalised_gradient"))
        ilike::stop("smc_sequence data tempering with gradient = estimate(…): not written yet.");
      // (GB4) and a prequential scoring rule's terms
      const bool tempered_forecast = factor_plan.data_tempered && (factors[i]).is_list() &&
        factors[i].contains("forecast_simulate");
      // (GB11) and a scoring rule's observations (with or without pro's copies)
      const bool tempered_rule = factor_plan.data_tempered && (factors[i]).is_list() && factors[i].contains("sbi_likelihood") &&
        factors[i]["sbi_likelihood"].contains("type") &&
        (iequals(factors[i]["sbi_likelihood"]["type"].as_string(), "energy_score") ||
         iequals(factors[i]["sbi_likelihood"]["type"].as_string(), "kernel_score") ||
         iequals(factors[i]["sbi_likelihood"]["type"].as_string(), "mmd"));
      if (factor_plan.data_tempered && !tempered_filter && !tempered_normaliser && !tempered_forecast && !tempered_rule &&
          !((factors[i]).is_list() && factors[i].contains("evaluate_log_likelihood") &&
            factors[i].contains("plate")))
        ilike::stop("smc_sequence data tempering: factor " + std::to_string(i + 1) +
             " is not written as model statements, so its data points cannot be taken in one at a time. "
             "List the factors to temper (data(..., factors = [...])), or read the sequence variable in the "
             "factor's own function with parameter(...).");

      if ((factors[i]).is_list()) {

        RecipeValue current_factor = factors[i];
        // (mcmc-kernels.md BA-2) a bernoulli_factory factor's value is only a
        // bound: its likelihood is known only through coin flips, which only
        // the moves of MCMC() with accept = barker or portkey use (MCMC() sets
        // ilike_bernoulli_factory_allowed in the recipe)
        // (BA-4) with points = m it is an estimate instead, for every algorithm
        const bool coin_estimate = current_factor.contains("bernoulli_factory") &&
                                   current_factor["bernoulli_factory"].contains("points");
        if (current_factor.contains("bernoulli_factory") && !coin_estimate && !model.contains("ilike_bernoulli_factory_allowed"))
          ilike::stop("factor " + std::to_string(i + 1) + " is a bernoulli_factory: its likelihood cannot be evaluated, only "
               "flipped as a coin, so it can be used only by MCMC() with moves that have accept = barker or accept = portkey(…).");
        if (current_factor.contains("prior")) {
          DistributionFactor *new_factor;

          if ((current_factor["prior"]).is_list()) {

            RecipeValue current_prior = current_factor["prior"];
            if (current_prior.contains("type") &&
                current_prior.contains("variables")) {
              new_factor = make_builtin_prior(current_prior, model_parameters);

              LikelihoodEstimator *new_likelihood_estimator =
                  new ExactLikelihoodEstimator(rng_in, seed_in, data_in,
                                               new_factor, true);

              full_index_vector.push_back(likelihood_estimators.size());
              prior_positions.push_back(likelihood_estimators.size());
              if (factor_plan.in_weight)
                without_cancelled_index_vector.push_back(
                    likelihood_estimators.size());
              if (factor_is_annealed) {
                likelihood_estimators.push_back(
                    new AnnealedLikelihoodEstimator(
                        rng_in, seed_in, data_in, new_likelihood_estimator,
                        power, annealing_variable, false));
              } else {
                likelihood_estimators.push_back(new_likelihood_estimator);
              }
            } else {
              ilike::stop("Missing information for prior in model file.");
            }
          } else {
            ilike::stop("Error in factors section of model file.");
          }
        } else if (current_factor.contains("evaluate_log_prior")) {
          RecipeValue evaluate_log_prior_value = current_factor["evaluate_log_prior"];
          // The gradient is optional: it is only needed by gradient-based
          // proposals (e.g. Langevin, Barker, HMC).
          DistributionFactor *new_factor;
          if (current_factor.contains(
                  "evaluate_gradient_log_prior")) {
            RecipeValue evaluate_gradient_log_prior_value =
                current_factor["evaluate_gradient_log_prior"];
            new_factor = new CustomDistributionFactor(
                (evaluate_log_prior_value).function_pointer<EvaluateLogDistributionPtr>(),
                (evaluate_gradient_log_prior_value).function_pointer<EvaluateGradientLogDistributionPtr>());
          } else {
            new_factor = new CustomDistributionFactor(
                (evaluate_log_prior_value).function_pointer<EvaluateLogDistributionPtr>());
          }
          // (C501) density(…, second_gradient = cpp::h)
          if (current_factor.contains("evaluate_second_gradient_log_prior"))
          {
            static_cast<CustomDistributionFactor*>(new_factor)->set_second_gradient(
                current_factor["evaluate_second_gradient_log_prior"].function_pointer<EvaluateSecondGradientLogDistributionPtr>());
            static_cast<CustomDistributionFactor*>(new_factor)->set_directional_second_gradient(current_factor.contains("second_gradient_directional"));
            static_cast<CustomDistributionFactor*>(new_factor)->set_third_gradient(current_factor.contains("third_gradient_directional"));
          }
          LikelihoodEstimator *new_likelihood_estimator;
          if (current_factor.contains("plate")) {
            delete new_factor;
            new_likelihood_estimator = make_model_statement_estimator(
                current_factor, model, rng_in, seed_in, data_in,
                factor_is_fixed_in_smc);
          } else {
            new_likelihood_estimator =
                new ExactLikelihoodEstimator(rng_in, seed_in, data_in, new_factor,
                                             factor_is_fixed_in_smc);
          }
          full_index_vector.push_back(likelihood_estimators.size());
          prior_positions.push_back(likelihood_estimators.size());
          if (factor_plan.in_weight)
            without_cancelled_index_vector.push_back(
                likelihood_estimators.size());
          if (factor_is_annealed) {
            likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(
                rng_in, seed_in, data_in, new_likelihood_estimator, power,
                annealing_variable, false));
          } else {
            likelihood_estimators.push_back(new_likelihood_estimator);
          }
        } else if (current_factor.contains("simulate_prior")) {
        } else if (current_factor.contains(
                       "evaluate_log_likelihood")) {

          RecipeValue evaluate_log_likelihood_value =
              current_factor["evaluate_log_likelihood"];
          // The gradient is optional: it is only needed by gradient-based
          // proposals (e.g. Langevin, Barker, HMC).
          LikelihoodFactor *new_factor;
          if (current_factor.contains(
                  "evaluate_gradient_log_likelihood")) {
            RecipeValue evaluate_gradient_log_likelihood_value =
                current_factor["evaluate_gradient_log_likelihood"];
            new_factor = new CustomLikelihoodFactor(
                (evaluate_log_likelihood_value).function_pointer<EvaluateLogLikelihoodPtr>(),
                (evaluate_gradient_log_likelihood_value).function_pointer<EvaluateGradientLogLikelihoodPtr>(),
                data_in);
          } else {
            new_factor = new CustomLikelihoodFactor(
                (evaluate_log_likelihood_value).function_pointer<EvaluateLogLikelihoodPtr>(),
                data_in);
          }
          // (C501) density(…, second_gradient = cpp::h)
          if (current_factor.contains("evaluate_second_gradient_log_likelihood"))
          {
            static_cast<CustomLikelihoodFactor*>(new_factor)->set_second_gradient(
                current_factor["evaluate_second_gradient_log_likelihood"].function_pointer<EvaluateSecondGradientLogLikelihoodPtr>());
            static_cast<CustomLikelihoodFactor*>(new_factor)->set_directional_second_gradient(current_factor.contains("second_gradient_directional"));
            static_cast<CustomLikelihoodFactor*>(new_factor)->set_third_gradient(current_factor.contains("third_gradient_directional"));
          }
          // (dev/plan.md 3.21) density(…, maximum = cpp::f): its largest value
          // over the state, for early stopping in particle filters
          if (current_factor.contains("maximum_log_likelihood"))
            static_cast<CustomLikelihoodFactor*>(new_factor)->set_maximum(
                current_factor["maximum_log_likelihood"].function_pointer<EvaluateLogLikelihoodPtr>());
          // (GB1) density(…, rate = w): scale w; loss(f, rate = w): scale -w
          if (current_factor.contains("likelihood_scale"))
            static_cast<CustomLikelihoodFactor*>(new_factor)->set_scale(current_factor["likelihood_scale"].as_double());
          LikelihoodEstimator *new_likelihood_estimator;
          if (current_factor.contains("plate")) {
            delete new_factor;
            new_likelihood_estimator = make_model_statement_estimator(
                current_factor, model, rng_in, seed_in, data_in,
                factor_is_fixed_in_smc);
            // (dev/plan.md 3.21 (c5)) an ABC kernel's summaries
            if (current_factor.contains("abc_summary") && current_factor.contains("abc_from_summary"))
              static_cast<PlateLikelihoodEstimator *>(new_likelihood_estimator)->set_kernel_summary(
                  current_factor["abc_summary"].function_pointer<AbcSummaryPtr>(),
                  current_factor["abc_from_summary"].function_pointer<AbcFromSummaryPtr>());
            // (dev/plan.md 3.21 (c4)) its maximum, generated from its terms
            if (current_factor.contains("maximum_log_likelihood"))
              static_cast<PlateLikelihoodEstimator *>(new_likelihood_estimator)->set_maximum(
                  current_factor["maximum_log_likelihood"].function_pointer<EvaluateLogLikelihoodPtr>());
            // (S2) its data points taken in along the sequence
            if (factor_plan.data_tempered)
              static_cast<PlateLikelihoodEstimator *>(new_likelihood_estimator)
                  ->set_data_tempering(plan.data_variable, data_tempering.anneal,
                                       data_tempering.random_order,
                                       (seed_in != NULL) ? *seed_in : 0);
            // (GB5) pro(lik, copies = m, rate = w): the log score of the
            // mixture over the copies, from the plate's terms at each copy
            if (current_factor.contains("pro_copies")) {
              new_likelihood_estimator = new ExactLikelihoodEstimator(
                  rng_in, seed_in, data_in,
                  new ProLogScoreFactor(static_cast<PlateLikelihoodEstimator *>(new_likelihood_estimator),
                                        size_t(current_factor["pro_copies"].as_double()),
                                        current_factor["pro_variables"].as_strings(),
                                        current_factor["pro_rate"].as_double(), data_in),
                  factor_is_fixed_in_smc);
            }
          } else {
            new_likelihood_estimator =
                new ExactLikelihoodEstimator(rng_in, seed_in, data_in, new_factor,
                                             factor_is_fixed_in_smc);
          }

          // (mcmc-kernels.md BA-4) bernoulli_factory(…, points = m): not the
          // bound but an unbiased estimate of the likelihood from m draws of
          // the coin (coin_estimate.h); the bound's function is its weight's
          if (coin_estimate) {
            const RecipeValue &coin = current_factor["bernoulli_factory"];
            delete new_likelihood_estimator;
            new_likelihood_estimator = make_coin_likelihood_estimator(
                rng_in, seed_in, data_in, coin["flip"].function_pointer<BernoulliFactoryFlipPtr>(),
                evaluate_log_likelihood_value.function_pointer<EvaluateLogLikelihoodPtr>(),
                coin["bound"].as_string() == "lower", size_t(coin["points"].as_double()));
          }

          full_index_vector.push_back(likelihood_estimators.size());
          if (factor_plan.in_weight)
            without_cancelled_index_vector.push_back(
                likelihood_estimators.size());
          if (factor_plan.in_without_priors)
            without_priors_index_vector.push_back(likelihood_estimators.size());

          if (factor_is_annealed) {
            likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(
                rng_in, seed_in, data_in, new_likelihood_estimator, power,
                annealing_variable, false));
          } else {
            likelihood_estimators.push_back(new_likelihood_estimator);
          }
        } else if (current_factor.contains("fitted_surrogate")) {
          // (DA5) surrogate s = fitted(lik, variables = [...]): a quadratic
          // fitted by the sampler to the values of lik (its "surrogate_for")
          if (!current_factor.contains("surrogate_for"))
            ilike::stop("fitted(…): the factor it is fitted to was not given (internal error).");
          LikelihoodEstimator *new_likelihood_estimator = new FittedSurrogateEstimator(
              rng_in, seed_in, data_in, size_t(current_factor["surrogate_for"].as_double()) - 1,
              current_factor["fitted_surrogate"]["variables"].as_strings());
          full_index_vector.push_back(likelihood_estimators.size());
          if (factor_plan.in_weight)
            without_cancelled_index_vector.push_back(likelihood_estimators.size());
          if (factor_plan.in_without_priors)
            without_priors_index_vector.push_back(likelihood_estimators.size());
          if (factor_is_annealed) {
            likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(
                rng_in, seed_in, data_in, new_likelihood_estimator, power,
                annealing_variable, false));
          } else {
            likelihood_estimators.push_back(new_likelihood_estimator);
          }
        } else if (current_factor.contains("multifidelity")) {
          // (DA4, abc.md MF) multifidelity(low = …, high = …): the two
          // levels built as the model's factors would be (this function on a
          // copy of the model whose factors are the two, with no sequence),
          // then combined
          RecipeValue mf = current_factor["multifidelity"];
          RecipeValue parts = RecipeValue::list();
          parts.push_back(mf["low"], "");
          parts.push_back(mf["high"], "");
          RecipeValue part_model = RecipeValue::list();
          std::vector<std::string> keys = model.names();
          for (size_t k = 0; k < model.size(); ++k) {
            const std::string key = (k < keys.size()) ? keys[k] : "";
            if ((key == "factor") || (key == "smc_sequence") || (key == "ilike_pass_variables"))
              continue;
            part_model.push_back(model[k], key);
          }
          part_model.push_back(parts, "factor");
          VectorIndex *part_without_cancelled = NULL, *part_without_priors = NULL, *part_full = NULL;
          CancellationPlan part_plan;
          std::vector<LikelihoodEstimator*> levels = get_likelihood_estimators(
              rng_in, seed_in, data_in, part_model, model_parameters, algorithm_parameters, KernelDeclaration(),
              std::vector<std::string>(), std::vector<std::string>(), std::vector<std::vector<double>>(), NULL,
              part_without_cancelled, part_without_priors, part_full, part_plan, std::vector<int>(),
              data_created_in_get_likelihood_estimators, data_created_in_get_measurement_covariance_estimators);
          delete part_without_cancelled;
          delete part_without_priors;
          delete part_full;
          if (levels.size() != 2) {
            for (LikelihoodEstimator* level : levels)
              delete level;
            ilike::stop("multifidelity(low = …, high = …): each level is one factor.");
          }
          MultifidelityLikelihoodEstimator *mf_estimator = new MultifidelityLikelihoodEstimator(
              rng_in, seed_in, data_in, levels[0], levels[1], mf["eta1"].as_double(), mf["eta2"].as_double(),
              mf.contains("scale") ? mf["scale"].as_double() : 1.0);
          // (common_seeds) the high level continues the low one: both runs
          // with a stream per point, the high from the low's seeds
          if (mf.contains("common_seeds") && mf["common_seeds"].as_bool()) {
            SMC* low_run = dynamic_cast<SMC*>(levels[0]);
            SMC* high_run = dynamic_cast<SMC*>(levels[1]);
            if ((low_run == NULL) || (high_run == NULL))
              ilike::stop("multifidelity(…, common_seeds = true): both levels must be estimated by simulation (sbi with an ABC method).");
            if (low_run->runs_in_parallel() || high_run->runs_in_parallel())
              ilike::stop("multifidelity(…, common_seeds = true): not available with parallel simulations of the points.");
            if (low_run->get_number_of_particles() != high_run->get_number_of_particles())
              ilike::stop("multifidelity(…, common_seeds = true): the two levels must simulate the same number of points.");
            low_run->use_per_point_streams();
            high_run->use_per_point_streams();
            mf_estimator->set_common_seeds(true);
          }
          if (mf.contains("optimal")) {
            const RecipeValue &o = mf["optimal"];
            mf_estimator->set_optimal(size_t(o["pilot"].as_double()), o["cost_low"].as_double(), o["cost_high"].as_double(),
                                      o["floor1"].as_double(), o["floor2"].as_double(), o["adapt"].as_bool(),
                                      o.contains("adapt_steps") && o["adapt_steps"].as_bool());
          }
          LikelihoodEstimator *new_likelihood_estimator = mf_estimator;

          full_index_vector.push_back(likelihood_estimators.size());
          if (factor_plan.in_weight)
            without_cancelled_index_vector.push_back(likelihood_estimators.size());
          if (factor_plan.in_without_priors)
            without_priors_index_vector.push_back(likelihood_estimators.size());
          if (factor_is_annealed) {
            likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(
                rng_in, seed_in, data_in, new_likelihood_estimator, power,
                annealing_variable, false));
          } else {
            likelihood_estimators.push_back(new_likelihood_estimator);
          }
        } else if (current_factor.contains("sbi_likelihood")) {
          SimulateModelPtr simulate_data_model_in = NULL;
          if (current_factor.contains("simulate_data_model")) {
            RecipeValue simulate_data_model_value =
                current_factor["simulate_data_model"];
            simulate_data_model_in =
                (simulate_data_model_value).function_pointer<SimulateModelPtr>();
          } else if (!current_factor.contains("sbi_engine") && !current_factor.contains("forecast_simulate") &&
                     !current_factor.contains("simulate_given_data")) {
            ilike::stop(
                "sbi_likelihood factor must also contain simulate_data_model.");
          }
          // (L6) the estimator's model simulator, a new one for each estimator
          // made (it owns it): the function's, or (a distribution written as a
          // block) the general engine's draws
          // (GB4) a prequential scoring rule's forecasts of each row from `from`
          size_t prequential_from = 0;
          if (current_factor.contains("forecast_simulate"))
            prequential_from = size_t(current_factor["forecast_from"].as_double());
          else if (current_factor.contains("rows_from")) // (GB4-M) a whole data set given the data, scored from row k
            prequential_from = size_t(current_factor["rows_from"].as_double());
          // (generalised-bayes.md RL1) sbi(…, rows = r): the rows forecast, listed in the data variable r
          const std::string forecast_rows = current_factor.contains("forecast_rows") ? current_factor["forecast_rows"].as_string() : std::string();
          // (GB5) pro(…): the simulations of the mixture over the copies
          const size_t pro_copies = current_factor.contains("pro_copies") ? size_t(current_factor["pro_copies"].as_double()) : 0;
          // (generalised-bayes.md GB-19 S3) sbi(…, covariates = x): the
          // simulator reads the data, a whole data set at its covariates
          const bool with_covariates = current_factor.contains("simulate_given_data");
          auto make_model_simulator = [&]() -> IndependentProposalKernel* {
            if (with_covariates)
            {
              // (GB-19 S3b2) a whole data set at the covariates, its noise
              // quasi-random (d normals per row), and for pro(…) at each copy
              // (GB4-M: covariates are optional; the rows are counted on the variable the lowering names)
              const std::vector<std::string> covariates =
                current_factor.contains("sbi_covariates") ? split(current_factor["sbi_covariates"].as_string(), ';') : std::vector<std::string>();
              IndependentProposalKernel* simulator =
                new DataSimulator(current_factor["simulate_given_data"].function_pointer<SimulateModelGivenDataPtr>(), data_in, covariates);
              if (current_factor.contains("sbi_random_numbers"))
                simulator = new RQMCNoiseSimulator(simulator,
                                                   size_t(current_factor["generator_noise_dimension"].as_double())*(*data_in)[current_factor["sbi_rows"].as_string()].n_rows,
                                                   int(current_factor["sbi_random_numbers"].as_double()));
              if (pro_copies > 0)
                simulator = new CopiesSimulator(simulator, pro_copies, current_factor["pro_variables"].as_strings());
              return simulator;
            }
            if (pro_copies > 0)
            {
              IndependentProposalKernel* inner = current_factor.contains("sbi_engine")
                ? static_cast<IndependentProposalKernel*>(new EngineModelSimulator(
                    make_smc_path(rng_in, seed_in, data_in, model, model_parameters, current_factor["sbi_engine"].as_string(), "draw", 1, 1,
                                  size_t(current_factor["sbi_engine_sweeps"].as_double()), 1.0, 0),
                    current_factor["sbi_engine"].as_string(), size_t(current_factor["sbi_engine_sweeps"].as_double())))
                : static_cast<IndependentProposalKernel*>(new CustomIndependentProposalKernel(simulate_data_model_in));
              return new CopiesSimulator(inner, pro_copies, current_factor["pro_variables"].as_strings());
            }
            if (current_factor.contains("forecast_simulate"))
            {
              ForecastSimulator* forecast = new ForecastSimulator(current_factor["forecast_simulate"].function_pointer<ForecastPtr>(), data_in,
                                                                  current_factor["data_variable"].function_pointer<StringPtr>()(), prequential_from);
              forecast->set_rows_variable(forecast_rows); // (RL1)
              return forecast;
            }
            if (current_factor.contains("sbi_engine"))
              return new EngineModelSimulator(
                make_smc_path(rng_in, seed_in, data_in, model, model_parameters, current_factor["sbi_engine"].as_string(), "draw", 1, 1,
                              size_t(current_factor["sbi_engine_sweeps"].as_double()), 1.0, 0),
                current_factor["sbi_engine"].as_string(), size_t(current_factor["sbi_engine_sweeps"].as_double()));
            // (abc.md QM-A recommendation 2) the noise from quasi-random points
            if (current_factor.contains("sbi_random_numbers"))
              return new RQMCNoiseSimulator(simulate_data_model_in, size_t(current_factor["generator_noise_dimension"].as_double()),
                                            int(current_factor["sbi_random_numbers"].as_double()));
            return new CustomIndependentProposalKernel(simulate_data_model_in);
          };

          std::vector<std::string> data_variables_in;
          if (current_factor.contains("data_variable")) {
            RecipeValue data_variable_value = current_factor["data_variable"];
            std::string augmented_data_variable_names =
                (data_variable_value).function_pointer<StringPtr>()();
            data_variables_in = split(augmented_data_variable_names, ';');
          } else {
            ilike::stop("sbi_likelihood factor must also contain data_variable.");
          }

          LikelihoodEstimator *new_likelihood_estimator;

          RecipeValue current_sbi = current_factor["sbi_likelihood"];
          if (current_sbi.contains("type") &&
              current_sbi.contains("parameters")) {
            // the registry's name (an error listing the alternatives if unknown)
            std::string type = find_builtin(current_sbi["type"], BuiltinRole::SBILikelihood).name;

            if ((iequals(type, "euclidean_uniform_abc")) ||
                (iequals(type, "lp_uniform_abc"))) {
              size_t number_of_points;
              std::string tolerance_variable;
              double tolerance;
              double p;
              bool store_output;
              bool parallel;
              size_t grain_size;
              std::string scale_variable_in;
              arma::colvec scale_in;

              if (iequals(type, "euclidean_uniform_abc")) {
                RecipeValue info = get_abc_euclidean_uniform_parameter_info(
                    model_parameters, current_sbi, type);

                number_of_points = info[0];
                std::string temp_tolerance_variable = info[1];
                tolerance_variable = temp_tolerance_variable;
                tolerance = info[2];
                p = 2.0;
                store_output = info[3];
                std::string temp_scale_variable_in = info[4];
                scale_variable_in = temp_scale_variable_in;

                arma::colvec temp_scale_in = info[5];
                scale_in = temp_scale_in;
                // a scale given without a variable's name: kept under a name of its own
                // (it used to be ignored: the kernel then used a scale of 1; dev/plan.md C253)
                if (scale_variable_in.empty() && (scale_in.n_elem > 0))
                  scale_variable_in = "ilike_abc_scale";

                parallel = info[6];
                grain_size = info[7];
              } else {
                RecipeValue info = get_abc_lp_uniform_parameter_info(
                    model_parameters, current_sbi, type);

                number_of_points = info[0];
                std::string temp_tolerance_variable = info[1];
                tolerance_variable = temp_tolerance_variable;
                tolerance = info[2];
                p = info[3];
                store_output = info[4];
                std::string temp_scale_variable_in = info[5];
                scale_variable_in = temp_scale_variable_in;
                arma::colvec temp_scale_in = info[6];
                scale_in = temp_scale_in;
                // a scale given without a variable's name: kept under a name of its own
                // (it used to be ignored: the kernel then used a scale of 1; dev/plan.md C253)
                if (scale_variable_in.empty() && (scale_in.n_elem > 0))
                  scale_variable_in = "ilike_abc_scale";

                parallel = info[7];
                grain_size = info[8];
              }

              bool adaptive = false;
              for (auto k = sequencer_variables.begin();
                   k != sequencer_variables.end(); ++k) {
                if (*k == tolerance_variable) {
                  adaptive = true;
                }
              }
              if (passes_tolerance(model, tolerance_variable))
                adaptive = true; // (DA4)

              if (current_factor.contains("summary_statistics")) {
                RecipeValue summary_statistics_value =
                    current_factor["summary_statistics"];
                SummaryStatisticsPtr summary_stats =
                    (summary_statistics_value).function_pointer<SummaryStatisticsPtr>();

                data_created_in_get_likelihood_estimators.push_back(
                    summary_stats(*data_in));

                if (adaptive == false) {
                  new_likelihood_estimator =
                      make_fixed_epsilon_lp_uniform_abc_likelihood(
                          rng_in, seed_in,
                          &data_created_in_get_likelihood_estimators.back(), p,
                          scale_in, data_variables_in, scale_variable_in,
                          tolerance_variable, tolerance, make_model_simulator(),
                          std::make_shared<Transform>(summary_stats),
                          number_of_points, store_output, parallel, grain_size);
                } else {
                  new_likelihood_estimator =
                      make_varying_epsilon_lp_uniform_abc_likelihood(
                          rng_in, seed_in,
                          &data_created_in_get_likelihood_estimators.back(), p,
                          scale_in, data_variables_in, scale_variable_in,
                          tolerance_variable, make_model_simulator(),
                          std::make_shared<Transform>(summary_stats),
                          number_of_points, store_output, parallel, grain_size);
                }
              } else {
                if (adaptive == false) {
                  new_likelihood_estimator =
                      make_fixed_epsilon_lp_uniform_abc_likelihood(
                          rng_in, seed_in, data_in, p, scale_in,
                          data_variables_in, scale_variable_in,
                          tolerance_variable, tolerance, make_model_simulator(),
                          number_of_points, store_output, parallel, grain_size);
                } else {
                  new_likelihood_estimator =
                      make_varying_epsilon_lp_uniform_abc_likelihood(
                          rng_in, seed_in, data_in, p, scale_in,
                          data_variables_in, scale_variable_in,
                          tolerance_variable, make_model_simulator(),
                          number_of_points, store_output, parallel, grain_size);
                }
              }
            } else if (iequals(type, "gaussian_abc")) {
              size_t number_of_points;
              std::string tolerance_variable;
              double tolerance;
              bool store_output;
              std::string scale_variable_in;
              arma::colvec scale_in;
              bool parallel;
              size_t grain_size;

              // same function as getting a Gaussian
              RecipeValue info = get_abc_euclidean_uniform_parameter_info(
                  model_parameters, current_sbi, type);

              number_of_points = info[0];
              std::string temp_tolerance_variable = info[1];
              tolerance_variable = temp_tolerance_variable;
              tolerance = info[2];
              store_output = info[3];
              std::string temp_scale_variable_in = info[4];
              scale_variable_in = temp_scale_variable_in;
              arma::colvec temp_scale_in = info[5];
              scale_in = temp_scale_in;
              // a scale given without a variable's name: kept under a name of its own
              // (it used to be ignored: the kernel then used a scale of 1; dev/plan.md C253)
              if (scale_variable_in.empty() && (scale_in.n_elem > 0))
                scale_variable_in = "ilike_abc_scale";

              parallel = info[6];
              grain_size = info[7];

              bool adaptive = false;
              for (auto k = sequencer_variables.begin();
                   k != sequencer_variables.end(); ++k) {
                if (*k == tolerance_variable) {
                  adaptive = true;
                }
              }
              if (passes_tolerance(model, tolerance_variable))
                adaptive = true; // (DA4)

              if (current_factor.contains("summary_statistics")) {
                RecipeValue summary_statistics_value =
                    current_factor["summary_statistics"];
                SummaryStatisticsPtr summary_stats =
                    (summary_statistics_value).function_pointer<SummaryStatisticsPtr>();

                data_created_in_get_likelihood_estimators.push_back(
                    summary_stats(*data_in));

                if (adaptive == false) {
                  new_likelihood_estimator =
                      make_fixed_epsilon_gaussian_abc_likelihood(
                          rng_in, seed_in,
                          &data_created_in_get_likelihood_estimators.back(),
                          scale_in, data_variables_in, scale_variable_in,
                          tolerance_variable, tolerance, make_model_simulator(),
                          std::make_shared<Transform>(summary_stats),
                          number_of_points, store_output, parallel, grain_size);
                } else {
                  new_likelihood_estimator =
                      make_varying_epsilon_gaussian_abc_likelihood(
                          rng_in, seed_in,
                          &data_created_in_get_likelihood_estimators.back(),
                          scale_in, data_variables_in, scale_variable_in,
                          tolerance_variable, make_model_simulator(),
                          std::make_shared<Transform>(summary_stats),
                          number_of_points, store_output, parallel, grain_size);
                }
              } else {
                if (adaptive == false) {
                  new_likelihood_estimator =
                      make_fixed_epsilon_gaussian_abc_likelihood(
                          rng_in, seed_in, data_in, scale_in, data_variables_in,
                          scale_variable_in, tolerance_variable, tolerance,
                          make_model_simulator(), number_of_points,
                          store_output, parallel, grain_size);
                } else {
                  new_likelihood_estimator =
                      make_varying_epsilon_gaussian_abc_likelihood(
                          rng_in, seed_in, data_in, scale_in, data_variables_in,
                          scale_variable_in, tolerance_variable,
                          make_model_simulator(), number_of_points,
                          store_output, parallel, grain_size);
                }
              }
            } else if (iequals(type, "ienki_abc")) {
              size_t number_of_points;
              size_t estimator_type_in;
              std::string tolerance_variable;
              double epsilon;
              size_t enki_lag;
              std::string shifter_name;
              size_t number_of_targets_in;
              bool enki_on_summary;
              double significance_level;
              bool parallel;
              size_t grain_size;

              RecipeValue info = get_abc_enki_parameter_info(model_parameters,
                                                      current_sbi, type);

              number_of_points = info[0];
              estimator_type_in = info[1];
              std::string temp_tolerance_variable = info[2];
              tolerance_variable = temp_tolerance_variable;
              epsilon = info[3];
              std::string temp_shifter_name = info[4];
              shifter_name = temp_shifter_name;
              number_of_targets_in = info[5];
              significance_level = info[6];
              enki_lag = info[7];
              std::string scale_variable_in = info[8];
              arma::colvec scale_in = info[9];
              // a scale given without a variable's name: kept under a name of its
              // own, as for the other ABC kernels above (here it was still
              // ignored: the summaries were then compared unscaled)
              if (scale_variable_in.empty() && (scale_in.n_elem > 0))
                scale_variable_in = "ilike_abc_scale";
              enki_on_summary = info[10];
              parallel = info[11];
              grain_size = info[12];

              if ((epsilon < 0.0) ||
                  ((epsilon == 0.0) && (estimator_type_in > 2))) {
                ilike::stop("Negative epsilon, or zero epsilon with estimator_type "
                     "not equal to 1 or 2, not allowed in IEnKI-ABC.");
              }

              EnsembleShifter *shifter = make_builtin_enk_shifter(shifter_name);

              bool adaptive = false;
              for (auto k = sequencer_variables.begin();
                   k != sequencer_variables.end(); ++k) {
                if (*k == tolerance_variable) {
                  adaptive = true;
                }
              }
              if (passes_tolerance(model, tolerance_variable))
                adaptive = true; // (DA4)

              if (current_factor.contains("summary_statistics")) {
                RecipeValue summary_statistics_value =
                    current_factor["summary_statistics"];
                SummaryStatisticsPtr summary_stats =
                    (summary_statistics_value).function_pointer<SummaryStatisticsPtr>();

                data_created_in_get_likelihood_estimators.push_back(
                    summary_stats(*data_in));

                if (adaptive == false) {
                  // If epsilon is equal to 0, then use the synthetic
                  // likelihood.

                  if ((epsilon == 0.0) && (estimator_type_in == 0)) {
                    new_likelihood_estimator = make_sl_likelihood(
                                                                  rng_in, seed_in,
                                                                  &data_created_in_get_likelihood_estimators.back(),
                                                                  data_variables_in, make_model_simulator(),
                                                                  std::make_shared<Transform>(summary_stats),
                                                                  number_of_points, false, false, parallel, grain_size);
                  }
                  else if ((epsilon == 0.0) && (estimator_type_in == 1)) {
                    new_likelihood_estimator = make_sl_likelihood(
                        rng_in, seed_in,
                        &data_created_in_get_likelihood_estimators.back(),
                        data_variables_in, make_model_simulator(),
                        std::make_shared<Transform>(summary_stats),
                        number_of_points, false, false, parallel, grain_size);
                  } else if ((epsilon == 0.0) && (estimator_type_in == 2)) {
                    new_likelihood_estimator = make_sl_likelihood(
                        rng_in, seed_in,
                        &data_created_in_get_likelihood_estimators.back(),
                        data_variables_in, make_model_simulator(),
                        std::make_shared<Transform>(summary_stats),
                        number_of_points, true, false, parallel, grain_size);
                  } else {
                    new_likelihood_estimator =
                        make_fixed_epsilon_enki_abc_likelihood(
                            rng_in, seed_in,
                            &data_created_in_get_likelihood_estimators.back(),
                            enki_lag, shifter, scale_variable_in,
                            tolerance_variable, epsilon, number_of_targets_in,
                            scale_in, data_variables_in, make_model_simulator(),
                            std::make_shared<Transform>(summary_stats),
                            enki_on_summary, number_of_points,
                            significance_level, estimator_type_in, parallel,
                            grain_size);
                  }
                } else {
                  ilike::stop("Adaptive approach to choosing epsilon not yet "
                       "implemented in EnKI-ABC.");
                }
              } else {
                if (adaptive == false) {
                  if ((epsilon == 0.0) && (estimator_type_in == 0)) {
                    new_likelihood_estimator = make_sl_likelihood(
                                                                  rng_in, seed_in, data_in, data_variables_in,
                                                                  make_model_simulator(), number_of_points, false, false,
                                                                  parallel, grain_size);
                  }
                  else if ((epsilon == 0.0) && (estimator_type_in == 1)) {
                    new_likelihood_estimator = make_sl_likelihood(
                        rng_in, seed_in, data_in, data_variables_in,
                        make_model_simulator(), number_of_points, false, false,
                        parallel, grain_size);
                  } else if ((epsilon == 0.0) && (estimator_type_in == 2)) {
                    new_likelihood_estimator = make_sl_likelihood(
                        rng_in, seed_in, data_in, data_variables_in,
                        make_model_simulator(), number_of_points, true, false,
                        parallel, grain_size);
                  } else {
                    new_likelihood_estimator =
                        make_fixed_epsilon_enki_abc_likelihood(
                            rng_in, seed_in, data_in, enki_lag, shifter,
                            scale_variable_in, tolerance_variable, epsilon,
                            number_of_targets_in, scale_in, data_variables_in,
                            make_model_simulator(), number_of_points,
                            significance_level, estimator_type_in, parallel,
                            grain_size);
                  }
                } else {
                  ilike::stop("Adaptive approach to choosing epsilon not yet "
                       "implemented in EnKI-ABC.");
                }
              }
              // (C2070) threads for an inner EnKI with parallel = TRUE
              if (model.contains("number_of_threads"))
                if (EnsembleKalman* enk = dynamic_cast<EnsembleKalman*>(new_likelihood_estimator))
                  enk->set_number_of_threads(size_t((model["number_of_threads"]).as_double()));
            } else if (iequals(type, "sl")) {
              size_t number_of_points;
              bool unbiased;
              bool store_output;
              bool parallel;
              size_t grain_size;

              // same function as getting a Gaussian
              RecipeValue info =
                  get_sl_parameter_info(model_parameters, current_sbi, type);

              number_of_points = info[0];
              unbiased = info[1];
              store_output = info[2];
              parallel = info[3];
              grain_size = info[4];

              if (current_factor.contains("summary_statistics")) {
                RecipeValue summary_statistics_value =
                    current_factor["summary_statistics"];
                SummaryStatisticsPtr summary_stats =
                    (summary_statistics_value).function_pointer<SummaryStatisticsPtr>();

                data_created_in_get_likelihood_estimators.push_back(
                    summary_stats(*data_in));

                new_likelihood_estimator = make_sl_likelihood(
                    rng_in, seed_in,
                    &data_created_in_get_likelihood_estimators.back(),
                    data_variables_in, make_model_simulator(),
                    std::make_shared<Transform>(summary_stats),
                    number_of_points, unbiased, store_output, parallel,
                    grain_size);
              } else {
                new_likelihood_estimator = make_sl_likelihood(
                    rng_in, seed_in, data_in, data_variables_in,
                    make_model_simulator(), number_of_points, unbiased,
                    store_output, parallel, grain_size);
              }
            } else if (iequals(type, "wasserstein_abc") || iequals(type, "mmd_abc")) {
              // (GB7) ABC on a discrepancy between whole data sets
              if (current_factor.contains("summary_statistics"))
                ilike::stop(type + ": the discrepancy compares whole data sets, so it takes no summaries.");
              DiscrepancySpec spec;
              RecipeValue info = get_discrepancy_abc_info(model_parameters, current_sbi, type, spec);
              size_t number_of_points = info[0];
              std::string tolerance_variable = info[1];
              double tolerance = info[2];
              bool gaussian = info[3];
              bool store_output = info[4];
              bool parallel = info[5];
              size_t grain_size = info[6];
              bool adaptive = false;
              for (auto k = sequencer_variables.begin(); k != sequencer_variables.end(); ++k)
                if (*k == tolerance_variable)
                  adaptive = true;
              if (passes_tolerance(model, tolerance_variable))
                adaptive = true; // (DA4)
              new_likelihood_estimator = make_discrepancy_abc_likelihood(
                  rng_in, seed_in, data_in, spec, gaussian, data_variables_in, tolerance_variable, tolerance, adaptive,
                  make_model_simulator(), number_of_points, store_output, parallel, grain_size);
            } else if (iequals(type, "energy_score") || iequals(type, "kernel_score") ||
                       iequals(type, "mmd")) {
              // (GB1) a scoring rule: the factor exp(-rate * loss)
              RecipeValue info = get_scoring_rule_parameter_info(model_parameters, current_sbi, type);
              size_t number_of_points = info[0];
              int kind = info[1];
              double beta = info[2];
              double bandwidth = info[3];
              bool v_statistic = info[4];
              double rate = info[5];
              bool store_output = info[6];
              bool parallel = info[7];
              size_t grain_size = info[8];
              // (GB5) pro(…): m simulations at each copy, the rate pro's times the rule's
              if (pro_copies > 0) {
                if (parallel)
                  ilike::stop("pro(…): a scoring rule's simulations of the mixture are not drawn in parallel yet.");
                number_of_points *= pro_copies;
                rate *= current_factor["pro_rate"].as_double();
              }
              // (GB3) a generator's Jacobian (sbi(…, generator = cpp::h, noise = …))
              GeneratorJacobianPtr generator_jacobian = NULL;
              if (current_factor.contains("generator_jacobian"))
                generator_jacobian = current_factor["generator_jacobian"].function_pointer<GeneratorJacobianPtr>();
              if (current_factor.contains("summary_statistics")) {
                SummaryStatisticsPtr summary_stats =
                    current_factor["summary_statistics"].function_pointer<SummaryStatisticsPtr>();
                data_created_in_get_likelihood_estimators.push_back(summary_stats(*data_in));
                new_likelihood_estimator = make_scoring_rule_likelihood(
                    rng_in, seed_in, &data_created_in_get_likelihood_estimators.back(),
                    data_variables_in, make_model_simulator(),
                    std::make_shared<Transform>(summary_stats), number_of_points, kind,
                    beta, bandwidth, v_statistic, rate, store_output, parallel, grain_size, generator_jacobian,
                    prequential_from, (pro_copies > 0) ? pro_copies : 1,
                    (pro_copies > 0) ? current_factor["pro_variables"].as_strings() : std::vector<std::string>(),
                    with_covariates);
              } else {
                new_likelihood_estimator = make_scoring_rule_likelihood(
                    rng_in, seed_in, data_in, data_variables_in, make_model_simulator(),
                    std::shared_ptr<Transform>(), number_of_points, kind, beta, bandwidth,
                    v_statistic, rate, store_output, parallel, grain_size, generator_jacobian, prequential_from,
                    (pro_copies > 0) ? pro_copies : 1,
                    (pro_copies > 0) ? current_factor["pro_variables"].as_strings() : std::vector<std::string>(),
                    with_covariates, forecast_rows);
              }
              // (GB6) debias = block_poisson(…)
              if (current_factor.contains("sbi_debias")) {
                const RecipeValue &bp = current_factor["sbi_debias"];
                static_cast<DensityLikelihoodEstimator *>(new_likelihood_estimator)
                    ->set_block_poisson(size_t(bp["blocks"].as_double()), bp["mean"].as_double(),
                                        size_t(bp["pilots"].as_double()), bp["correlated"].as_bool());
              }
              // (GB4) data tempering takes in a prequential rule's terms in
              // order; (GB11) another rule's observations as the sequence says
              if (factor_plan.data_tempered)
                static_cast<DensityLikelihoodEstimator *>(new_likelihood_estimator)
                    ->set_data_tempering(plan.data_variable, data_tempering.anneal, data_tempering.random_order,
                                         (seed_in != NULL) ? *seed_in : 0);
            } else {
              Rcout << "SBI type " << type;
              ilike::stop("SBI type unknown.");
            }
          } else {
            ilike::stop("Missing information for SBI in model file.");
          }

          // (mcmc-kernels.md BA-3) bernoulli_factory(sbi(…)): the estimator
          // becomes a coin for the moves, and the factor's value in the
          // target is the estimator's bound
          // (generalised-bayes.md GB-16) an ABC likelihood writes a flat
          // record per point: its estimate, and with store_output = TRUE its
          // simulations for the caller's final generation (continue_SMC)
          // (GB-19 S2) a generator's simulator and Jacobian, and the
          // summaries' Jacobian, for the gradient through the simulations
          // (S3b1: with covariates, given the data, the factor's own)
          const SummaryJacobianPtr summary_jacobian =
              current_factor.contains("summary_jacobian") ? current_factor["summary_jacobian"].function_pointer<SummaryJacobianPtr>() : NULL;
          std::shared_ptr<SimulationGivenData> given_data;
          if (current_factor.contains("generator_jacobian_given_data") || current_factor.contains("generator_vjp_given_data")) {
            given_data = std::make_shared<SimulationGivenData>();
            if (current_factor.contains("generator_jacobian_given_data"))
              given_data->jacobian = current_factor["generator_jacobian_given_data"].function_pointer<GeneratorJacobianGivenDataPtr>();
            if (current_factor.contains("generator_vjp_given_data")) // (GB-21: reverse mode)
              given_data->vjp = current_factor["generator_vjp_given_data"].function_pointer<GeneratorVJPGivenDataPtr>();
            given_data->simulate = current_factor["simulate_given_data"].function_pointer<SimulateModelGivenDataPtr>();
            if (current_factor.contains("sbi_covariates"))
              given_data->covariates = split(current_factor["sbi_covariates"].as_string(), ';');
            given_data->data = data_in;
          }
          // (generalised-bayes.md GB4-G) a forecast generator's per-row Jacobian
          if (current_factor.contains("forecast_jacobian") || current_factor.contains("forecast_vjp")) {
            given_data = std::make_shared<SimulationGivenData>();
            if (current_factor.contains("forecast_jacobian"))
              given_data->forecast_jacobian = current_factor["forecast_jacobian"].function_pointer<ForecastJacobianPtr>();
            if (current_factor.contains("forecast_vjp")) // (GB-21: reverse mode)
              given_data->forecast_vjp = current_factor["forecast_vjp"].function_pointer<ForecastVJPPtr>();
            given_data->forecast_variable = current_factor["data_variable"].function_pointer<StringPtr>()();
            given_data->forecast_from = size_t(current_factor["forecast_from"].as_double());
            given_data->forecast_rows_variable = forecast_rows; // (RL1)
            given_data->data = data_in;
          }
          if (DensityLikelihoodEstimator* density = dynamic_cast<DensityLikelihoodEstimator*>(new_likelihood_estimator)) {
            if (given_data) // (GB-19 S3)
              density->set_simulation_given_data(given_data, summary_jacobian);
            if (current_factor.contains("generator_jacobian"))
              density->set_simulation_functions(
                  current_factor["generator_jacobian"].function_pointer<GeneratorJacobianPtr>(),
                  current_factor.contains("summary_jacobian") ? current_factor["summary_jacobian"].function_pointer<SummaryJacobianPtr>() : NULL,
                  simulate_data_model_in);
            // (generalised-bayes.md GB-21) gradient = autodiff(reverse): the generator's vector-Jacobian product
            if (current_factor.contains("generator_vjp")) {
              density->set_simulation_functions(NULL, summary_jacobian, simulate_data_model_in);
              density->set_generator_vjp(current_factor["generator_vjp"].function_pointer<GeneratorVJPPtr>());
            }
          }
          if (ImportanceSampler* abc = dynamic_cast<ImportanceSampler*>(new_likelihood_estimator)) {
            const RecipeValue &sbi_parameters = current_factor["sbi_likelihood"]["parameters"];
            abc->set_abc_records(sbi_parameters.is_list() && sbi_parameters.contains("store_output") &&
                                 sbi_parameters["store_output"].as_bool());
            if (given_data) // (GB-19 S3b1) with covariates
              abc->set_simulation_given_data(given_data, summary_jacobian);
            // (GB-19 S2) a Gaussian-kernel ABC likelihood's gradient through its generator
            if (current_factor.contains("generator_jacobian"))
              abc->set_simulation_functions(
                  current_factor["generator_jacobian"].function_pointer<GeneratorJacobianPtr>(),
                  current_factor.contains("summary_jacobian") ? current_factor["summary_jacobian"].function_pointer<SummaryJacobianPtr>() : NULL,
                  simulate_data_model_in);
            if (current_factor.contains("generator_vjp")) { // (GB-21)
              abc->set_simulation_functions(NULL, summary_jacobian, simulate_data_model_in);
              abc->set_generator_vjp(current_factor["generator_vjp"].function_pointer<GeneratorVJPPtr>());
            }
          }
          if (current_factor.contains("bernoulli_factory")) {
            const std::string label = "factor " + std::to_string(i + 1);
            if (factor_is_annealed)
              ilike::stop(label + ": a bernoulli_factory factor cannot be annealed.");
            if (get_building_coins() == NULL)
              ilike::stop(label + ": a bernoulli_factory factor can be used only by MCMC().");
            std::shared_ptr<LikelihoodEstimator> inner(new_likelihood_estimator);
            (*get_building_coins())[i] = std::make_shared<EstimatorCoin>(inner, label);
            new_likelihood_estimator = new ExactLikelihoodEstimator(rng_in, seed_in, data_in,
                                                                    new EstimatorBoundFactor(inner, label, data_in),
                                                                    factor_is_fixed_in_smc);
          }

          full_index_vector.push_back(likelihood_estimators.size());
          if (factor_plan.in_weight)
            without_cancelled_index_vector.push_back(
                likelihood_estimators.size());
          if (factor_plan.in_without_priors)
            without_priors_index_vector.push_back(likelihood_estimators.size());

          if (factor_is_annealed) {
            likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(
                rng_in, seed_in, data_in, new_likelihood_estimator, power,
                annealing_variable, false));
          } else {
            likelihood_estimators.push_back(new_likelihood_estimator);
          }
        } else if (is_linear_gaussian_data_model(current_factor)) {
          LinearGaussianSpec lg = get_linear_gaussian_data_model(current_factor, model_parameters);
          std::vector<std::string> state_variable_names = lg.state_variables;
          size_t type = lg.is_function ? 2 : 1;
          ProposalKernel *proposal;
          if (type == 1) {
            proposal = new LinearGaussianNoiseProposalKernel(
                lg.variable,
                state_variable_names, // lg.state_variable_string,
                lg.matrix,
                lg.covariance);
          } else if (type == 2) {
            proposal = new LinearGaussianNoiseFunctionProposalKernel(
                lg.variable,
                state_variable_names, // lg.state_variable_string,
                lg.matrix_function,
                lg.covariance_function);
          } else {
            ilike::stop("linear_gaussian_data specificiation is invalid.");
          }

          attach_gaussian_vjps(proposal, current_factor); // (C375)
          LikelihoodEstimator *new_likelihood_estimator =
              new ExactLikelihoodEstimator(rng_in, seed_in, data_in, proposal,
                                           factor_is_fixed_in_smc);

          full_index_vector.push_back(likelihood_estimators.size());
          if (factor_plan.in_weight)
            without_cancelled_index_vector.push_back(
                likelihood_estimators.size());
          if (factor_plan.in_without_priors)
            without_priors_index_vector.push_back(likelihood_estimators.size());

          if (factor_is_annealed) {
            likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(
                rng_in, seed_in, data_in, new_likelihood_estimator, power,
                annealing_variable, false));
          } else {
            likelihood_estimators.push_back(new_likelihood_estimator);
          }
        } else if (current_factor.contains(
                       "nonlinear_gaussian_data_covariance")) {
          if (!current_factor.contains(
                  "nonlinear_gaussian_data_function")) {
            ilike::stop("nonlinear_gaussian_data must contain both function and "
                 "covariance.");
          }

          if (!current_factor.contains("type")) {
            ilike::stop("nonlinear_gaussian_data must contain a type.");
          }

          if (!current_factor.contains(
                  "nonlinear_gaussian_data_variable")) {
            ilike::stop("nonlinear_gaussian_data must contain "
                 "nonlinear_gaussian_data_variable.");
          }

          // std::vector<std::string> variables =
          // data_in->get_vector_variables(); if (variables.size()!=1)
          //   stop("For this linear-Gaussian likelihood we can only have one
          //   variable present in the data.");

          RecipeValue nonlinear_gaussian_data_function_value =
              current_factor["nonlinear_gaussian_data_function"];
          RecipeValue nonlinear_gaussian_data_covariance_value =
              current_factor["nonlinear_gaussian_data_covariance"];

          RecipeValue nonlinear_gaussian_data_variable_value =
              current_factor["nonlinear_gaussian_data_variable"];

          size_t type = current_factor["type"];
          ProposalKernel *proposal;
          if (type == 1) {
            proposal = new NonLinearGaussianNoiseProposalKernel(
                (nonlinear_gaussian_data_variable_value).function_pointer<StringPtr>()(),
                std::make_shared<Transform>(
                    (nonlinear_gaussian_data_function_value).function_pointer<TransformPtr>()),
                (nonlinear_gaussian_data_covariance_value).function_pointer<GetNoParamsMatrixPtr>()());
          } else if (type == 2) {
            proposal = new NonLinearGaussianNoiseFunctionProposalKernel(
                (nonlinear_gaussian_data_variable_value).function_pointer<StringPtr>()(),
                std::make_shared<Transform>(
                    (nonlinear_gaussian_data_function_value).function_pointer<TransformPtr>()),
                (nonlinear_gaussian_data_covariance_value).function_pointer<GetMatrixPtr>());
          } else {
            ilike::stop("nonlinear_gaussian_data specificiation is invalid.");
          }

          attach_gaussian_vjps(proposal, current_factor); // (C375)
          LikelihoodEstimator *new_likelihood_estimator =
              new ExactLikelihoodEstimator(rng_in, seed_in, data_in, proposal,
                                           factor_is_fixed_in_smc);

          full_index_vector.push_back(likelihood_estimators.size());
          if (factor_plan.in_weight)
            without_cancelled_index_vector.push_back(
                likelihood_estimators.size());
          if (factor_plan.in_without_priors)
            without_priors_index_vector.push_back(likelihood_estimators.size());

          if (factor_is_annealed) {
            likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(
                rng_in, seed_in, data_in, new_likelihood_estimator, power,
                annealing_variable, false));
          } else {
            likelihood_estimators.push_back(new_likelihood_estimator);
          }
        } else if (current_factor.contains(
                       "algorithmic_likelihood")) {
          if ((current_factor["algorithmic_likelihood"]).is_list()) {
            RecipeValue llhd_details = current_factor["algorithmic_likelihood"];

            if (!llhd_details.contains("type")) {
              ilike::stop("algorithmic_likelihood must contain a type.");
            }

            if (!llhd_details.contains("model")) {
              ilike::stop("algorithmic_likelihood must contain a model.");
            }

            if (!llhd_details.contains("parameters")) {
              ilike::stop("algorithmic_likelihood must contain parameters.");
            }

            // (AS4) the power is on the inner likelihood, not on this estimate
            bool annealed_inside = false;
            std::string llhd_type =
                find_builtin(llhd_details["type"], BuiltinRole::AlgorithmicLikelihood).name;
            RecipeValue llhd_model = llhd_details["model"];
            // (IF2, C419) an imported file has its own constants (its defaults,
            // overridden from the outer run by the import's name), prepared by
            // the R binding; the call's arguments (particles = n, ...) are the
            // outer file's, read with the outer constants
            const RecipeValue &inner_constants =
                llhd_details.contains("constants") ? llhd_details["constants"] : model_parameters;

            LikelihoodEstimator *new_likelihood_estimator;
            if (iequals(llhd_type, "kf")) {
              RecipeValue kf_params =
                  get_kf_info(model_parameters, llhd_details, llhd_type);

              size_t iterations_to_store = kf_params[0];
              double steady_state = kf_params[1];

              if (llhd_model.contains("bridges"))
                ilike::stop("kf(...): bridges, in the algorithm section of the imported file, is a setting of the particle filter only.");
              KalmanFilter *inner_kf = get_kalman_filter(
                  data_in, llhd_model, inner_constants,
                  algorithm_parameters, iterations_to_store, false, "");
              inner_kf->set_nested_output(); // (C2290) written as a particle filter's runs
              // (C276) the steady-state option: not with SMC^2, whose outputs
              // take their steps in turn (the frozen state is the filter's)
              if (steady_state > 0.0)
              {
                if (factor_plan.data_tempered)
                {
                  delete inner_kf;
                  ilike::stop("kf: steady_state is not available when the caller's sequence takes in the filter's observations one at a time (SMC^2).");
                }
                inner_kf->set_steady_state_tolerance(steady_state);
              }
              // (dev/plan.md 3.21 (c2''')) SMC^2 with a Kalman filter: the
              // caller's data tempering takes in its observations one at a time
              if (factor_plan.data_tempered)
              {
                inner_kf->set_follows_caller_target(plan.data_variable, data_tempering.anneal);
                plan.followed_observations.push_back(inner_kf->observations());
              }
              new_likelihood_estimator = inner_kf;
            } else if (iequals(llhd_type, "enkf")) {
              RecipeValue enkf_params =
                  get_enkf_info(model_parameters, llhd_details, llhd_type);

              size_t number_of_ensemble_members = enkf_params[0];
              std::string shifter_name = enkf_params[1];
              size_t iterations_to_store = enkf_params[2];
              bool parallel = enkf_params[3];
              size_t grain_size = enkf_params[4];

              // (the square-root shifter needs an "A" (H) matrix built from the
              // state variables in EnsembleKalman's packing instructions and
              // those stored in the measurement covariance estimator, in the
              // setup functions called before running the method)
              EnsembleShifter *shifter = make_builtin_enk_shifter(shifter_name);

              if (llhd_model.contains("bridges"))
                ilike::stop("enkf(...): bridges, in the algorithm section of the imported file, is a setting of the particle filter only.");
              EnsembleKalmanFilter *inner_enkf = get_ensemble_kalman_filter(
                  rng_in, data_in, llhd_model, inner_constants,
                  algorithm_parameters, number_of_ensemble_members, shifter,
                  iterations_to_store, false, parallel, grain_size, "", seed_in,
                  data_created_in_get_measurement_covariance_estimators);
              inner_enkf->set_nested_output(); // (C2270) written as a particle filter's runs
              // (C2070) threads for an inner filter with parallel = TRUE
              if (model.contains("number_of_threads"))
                inner_enkf->set_number_of_threads(size_t((model["number_of_threads"]).as_double()));
              // (dev/plan.md 3.21 (c2''')) SMC^2 with an ensemble Kalman filter
              if (factor_plan.data_tempered)
              {
                inner_enkf->set_follows_caller_target(plan.data_variable, data_tempering.anneal);
                plan.followed_observations.push_back(inner_enkf->observations());
              }
              // (C267) the exchange step: SMC^2 only, as for a particle filter
              double exchange_below = enkf_params[5];
              if (exchange_below >= 0.0)
              {
                if (!factor_plan.data_tempered)
                  ilike::stop("enkf(..., increase = exchange(...)) is for SMC^2: an outer SMC whose sequence = data(...) takes in the "
                       "filter's observations (in MCMC it would change the target of a running chain).");
                double exchange_multiply = enkf_params[6];
                size_t exchange_max = enkf_params[7];
                if (exchange_multiply <= 1.0)
                  ilike::stop("exchange(..., multiply = m): m must be more than 1.");
                inner_enkf->set_exchange(exchange_below, exchange_multiply, exchange_max);
              }
              // (dev/plan.md 3.22 U9 R3b) correlated estimates
              if (bool(enkf_params[8]))
              {
                if (factor_plan.data_tempered)
                {
                  delete inner_enkf;
                  ilike::stop("enkf(..., correlated = true) is for MCMC moves on the parameters: not available when the caller's sequence takes in the filter's observations one at a time (SMC^2).");
                }
                double crank_nicolson_sd = enkf_params[10];
                if (crank_nicolson_sd >= 1.0)
                {
                  delete inner_enkf;
                  ilike::stop("enkf(..., correlated = crank_nicolson(sd = s)): s is between 0 and 1 (each normal becomes sqrt(1 - s^2) times itself plus s times a new one).");
                }
                inner_enkf->set_correlated(true, size_t(enkf_params[9]), crank_nicolson_sd);
              }
              // (dev/algorithms/kalman.md QM-5) each step's density
              inner_enkf->set_unbiased_density(enkf_unbiased_density(enkf_params[11].as_string()));
              // (dev/algorithms/kalman.md QM-13) path = x: the smoother
              if (llhd_details["parameters"].contains("path") && !llhd_details["parameters"]["path"].is_null())
              {
                const std::string path = llhd_details["parameters"]["path"].as_string();
                std::string refused;
                if (factor_plan.data_tempered)
                  refused = "a filter taking its observations in one at a time (SMC^2), which keeps no whole run";
                if (!refused.empty())
                {
                  delete inner_enkf;
                  ilike::stop("enkf(…, path = " + path + "): not available with " + refused + " yet.");
                }
                size_t lag = llhd_details["parameters"].contains("lag") ? size_t(llhd_details["parameters"]["lag"].as_double()) : 0;
                inner_enkf->set_smoother(split_path_names(path), lag);
              }
              // (dev/algorithms/kalman.md QM-12) data through a latent Gaussian
              // observation: the settings
              if (inner_enkf->has_latent_measurement())
              {
                // (every combination is available since 2026-12-19: Crank-Nicolson
                // and member seeds, the unbiased Gaussian estimate, quasi-random
                // members, SMC^2)
                inner_enkf->set_latent_settings(size_t(enkf_params[14]), size_t(enkf_params[15]), int(enkf_params[16].as_double()));
              }
              // (dev/algorithms/kalman.md QM-4) quasi-random numbers
              int random_numbers = enkf_random_numbers(enkf_params[12].as_string(), enkf_params[13].as_string());
              if ((random_numbers != 0) && factor_plan.data_tempered)
              {
                delete inner_enkf;
                ilike::stop("enkf(..., random_numbers = rqmc) is for MCMC or importance sampling on the parameters: not available yet when the "
                     "caller's sequence takes in the filter's observations one at a time (SMC^2).");
              }
              try
              {
                inner_enkf->set_random_numbers(random_numbers);
              }
              catch (...)
              {
                delete inner_enkf;
                throw;
              }
              new_likelihood_estimator = inner_enkf;
            } else if (iequals(llhd_type, "pf")) {
              RecipeValue pf_params =
                  get_pf_info(model_parameters, llhd_details, llhd_type);

              size_t number_of_particles = pf_params[0];
              size_t iterations_to_store = pf_params[1];
              bool parallel = pf_params[2];
              size_t grain_size = pf_params[3];
              // an inner model that calls R cannot run in parallel threads
              if (parallel && llhd_model.contains("uses_r_functions") &&
                  (llhd_model["uses_r_functions"]).as_bool())
                ilike::stop("A particle filter with parallel = TRUE needs a model written in C++ (or with ilike:: built-in functions): its model has functions written in R, Python or Julia, or R expressions, which cannot be called from parallel threads.");

              ParticleFilter *inner_pf = get_particle_filter(
                  rng_in, data_in, llhd_model, inner_constants,
                  algorithm_parameters, number_of_particles,
                  iterations_to_store, false, parallel, grain_size, "", seed_in,
                  data_created_in_get_likelihood_estimators,
                  data_created_in_get_measurement_covariance_estimators);
              // nested: keep its stored generations compactly and write them
              // concatenated over the outer points
              inner_pf->set_compact_stored_output(true);
              // (dev/plan.md 3.21 (c2')) SMC^2: the caller's data tempering
              // takes in the filter's observations one at a time
              if (factor_plan.data_tempered) {
                // (a filter takes its observations in time order, whatever
                // data(..., order = ...) says: that is for factors whose
                // terms may enter in any order)
                // (3.21 (c2''), F1) with anneal = true the caller may take in
                // a share of an observation; the SMC builder makes each whole
                // observation a point of the schedule (followed_observations)
                inner_pf->set_follows_caller_target(plan.data_variable, data_tempering.anneal);
                plan.followed_observations.push_back(inner_pf->observations());
                // (C434; owner: "As under PMMH", "weighted record") never
                // terminated while it follows, so never compacted: written one
                // run per stored outer state, its most recent generation
                // weighted by an observation, without clearing it
                inner_pf->set_written_while_following(true);
              }
              // (3.21 (c2''), F2) the exchange step: SMC^2 only (an outer SMC
              // whose data tempering takes in the filter's observations)
              double exchange_below = pf_params[4];
              if (exchange_below >= 0.0)
              {
                if (!factor_plan.data_tempered)
                  ilike::stop("pf(..., increase = exchange(...)) is for SMC^2: an outer SMC whose sequence = data(...) takes in the "
                       "filter's observations (in MCMC it would change the target of a running chain).");
                double exchange_multiply = pf_params[5];
                size_t exchange_max = pf_params[6];
                if (exchange_multiply <= 1.0)
                  ilike::stop("exchange(..., multiply = m): m must be more than 1.");
                inner_pf->set_exchange(exchange_below, exchange_multiply, exchange_max);
              }
              // (dev/plan.md 3.22 U9 R3c, C307) the correlated particle filter
              if (bool(pf_params[7]))
              {
                double crank_nicolson_sd = pf_params[8];
                if (!(crank_nicolson_sd > 0.0))
                {
                  delete inner_pf;
                  ilike::stop("pf(..., correlated = true) is not available (resampling would undo the correlation of members' own random numbers): use correlated = crank_nicolson(sd = s), the correlated particle filter of Deligiannidis, Doucet & Pitt, with sorted resampling.");
                }
                if (crank_nicolson_sd >= 1.0)
                {
                  delete inner_pf;
                  ilike::stop("pf(..., correlated = crank_nicolson(sd = s)): s is between 0 and 1.");
                }
                if (parallel)
                {
                  delete inner_pf;
                  ilike::stop("pf(..., correlated = crank_nicolson(...)) runs its particles in turn: parallel = TRUE is not available with it.");
                }
                inner_pf->set_crank_nicolson(crank_nicolson_sd);
              }
              // (dev/algorithms/state-space.md QM-S) random_numbers = rqmc:
              // sequential quasi-Monte Carlo
              {
                int random_numbers = enkf_random_numbers(pf_params[9].as_string(), pf_params[10].as_string(), "The particle filter");
                if (random_numbers != 0)
                {
                  std::string refused;
                  if (factor_plan.data_tempered)
                    refused = "pf(..., random_numbers = rqmc): not available when the caller's sequence takes in the filter's observations one at a time (SMC^2).";
                  else if (parallel)
                    refused = "pf(..., random_numbers = rqmc) runs its particles in turn: parallel = TRUE is not available with it yet.";
                  if (!refused.empty())
                  {
                    delete inner_pf;
                    ilike::stop(refused);
                  }
                  try
                  {
                    inner_pf->set_random_numbers(random_numbers);
                  }
                  catch (...)
                  {
                    delete inner_pf;
                    throw;
                  }
                }
              }
              // threads for an inner particle filter with parallel = TRUE
              if (model.contains("number_of_threads"))
                inner_pf->set_number_of_threads(size_t((model["number_of_threads"]).as_double()));
              // (dev/algorithms/conditional-smc.md CS4) path = x: every
              // generation of each run kept (compacted), for sample_path(x)
              if (llhd_details["parameters"].contains("path"))
              {
                const std::string path = llhd_details["parameters"]["path"].as_string();
                if (factor_plan.data_tempered)
                {
                  delete inner_pf;
                  ilike::stop("pf(…, path = " + path + "): a filter taking its observations in one at a time (SMC^2) keeps no whole run to draw a path from.");
                }
                inner_pf->check_conditional_run("pf(…, path = " + path + ")");
                // (kept compacted, as numbers: points, weights, ancestors)
                inner_pf->set_lag(inner_pf->number_of_times() + 1);
                inner_pf->set_hidden_variables(split_path_names(path)); // ((B3) one or several state variables)
              }
              new_likelihood_estimator = inner_pf;
            } else if (iequals(llhd_type, "forward")) {
              // (FS1, dev/algorithms/state-space.md FS) the forward algorithm
              // on the inner model: an exact likelihood, like kf(inner); its
              // filter (built here, from the inner file's blocks, one
              // particle) is only the model
              // ((FS5) a path written as model statements (Route B): the
              // lowering's own settings, the data read whole, as for ssm)
              const RecipeValue &forward_parameters = llhd_details["parameters"];
              const bool from_statements = forward_parameters.contains("series");
              const size_t states = from_statements ? size_t(forward_parameters["states"].as_double())
                                                    : get_forward_states(model_parameters, llhd_details);
              ParticleFilter *inner_pf = NULL;
              {
                QuietNotes quiet; // (its notes are about running it as a particle filter, which forward(inner) never does)
                inner_pf = get_particle_filter(
                    rng_in, data_in, llhd_model, inner_constants,
                    algorithm_parameters, 1, 1, false, false, 1, "", seed_in,
                    data_created_in_get_likelihood_estimators,
                    data_created_in_get_measurement_covariance_estimators);
              }
              std::unique_ptr<ParticleFilter> owned(inner_pf); // (freed if the checks stop)
              if (from_statements)
                inner_pf->set_series((forward_parameters["series"].is_null() || forward_parameters["series"].is_list())
                                     ? std::vector<std::string>() : forward_parameters["series"].as_strings());
              // (FS8) measurements reading the previous state (C406), as for ssm
              if (from_statements && forward_parameters.contains("lagged") && !forward_parameters["lagged"].is_null())
              {
                std::vector<size_t> lagged;
                for (double f : forward_parameters["lagged"].as_doubles())
                  lagged.push_back(size_t(f) - 1);
                inner_pf->set_lagged(lagged, forward_parameters["lagged_states"].as_strings());
              }
              // (FS16) the finite state declared by the lowering (several variables, rows)
              if (from_statements && forward_parameters.contains("finite_names"))
              {
                std::vector<size_t> lengths, sizes;
                for (double d : forward_parameters["finite_lengths"].as_doubles()) lengths.push_back(size_t(d));
                for (double d : forward_parameters["finite_sizes"].as_doubles()) sizes.push_back(size_t(d));
                inner_pf->set_finite_state_declared(forward_parameters["finite_names"].as_strings(), lengths, sizes);
              }
              // (FS-E1) integrate z with enumeration: the transition does not read the previous value
              if (from_statements && forward_parameters.contains("independent") && forward_parameters["independent"].as_bool())
                inner_pf->set_finite_state_independent(true);
              inner_pf->check_finite_state("forward(inner)");
              FiniteStateFilterFactor *forward_factor = new FiniteStateFilterFactor(owned.release(), states);
              // (FS2) path = x: the variable sample_path(x) draws
              if (llhd_details["parameters"].contains("path") && !llhd_details["parameters"]["path"].is_null())
                forward_factor->set_path_variable(llhd_details["parameters"]["path"].as_string());
              // (C3060) integrate z with enumeration: its sum as one function
              if (forward_parameters.contains("sum"))
              {
                forward_factor->set_data(data_in);
                forward_factor->set_sum(forward_parameters["sum"].function_pointer<EvaluateLogLikelihoodPtr>(),
                                        forward_parameters.contains("sum_gradients") ? forward_parameters["sum_gradients"].function_pointer<PlateGradientsPtr>() : NULL,
                                        forward_parameters.contains("sum_value_gradients") ? forward_parameters["sum_value_gradients"].function_pointer<PlateValueGradientsPtr>() : NULL);
              }
              // (FS10) SMC^2: the caller's data tempering takes in its observations one at a time
              if (factor_plan.data_tempered)
              {
                forward_factor->set_follows_caller(plan.data_variable, data_tempering.anneal);
                plan.followed_observations.push_back(forward_factor->observations());
              }
              new_likelihood_estimator = new ExactLikelihoodEstimator(
                  rng_in, seed_in, data_in, forward_factor, factor_is_fixed_in_smc);
            } else if (iequals(llhd_type, "ssm")) {
              // (dev/algorithms/conditional-smc.md CS2) the complete-data
              // density of the inner state-space model, its latent path a
              // variable of this model; its filter (built here, from the same
              // blocks) is what conditional_smc(x, …) runs conditionally
              RecipeValue ssm_parameters = llhd_details["parameters"];
              if (!ssm_parameters.contains("path"))
                ilike::stop("ssm(inner, path = x): the variable holding the path is missing.");
              const std::string path = ssm_parameters["path"].as_string();
              ParticleFilter *inner_pf = NULL;
              {
                // (FS follow-up) its notes are about running a particle filter with
                // the inner file's settings, which this one-particle model is not
                QuietNotes quiet;
                inner_pf = get_particle_filter(
                    rng_in, data_in, llhd_model, inner_constants,
                    algorithm_parameters, 1, 1, false, false, 1, "", seed_in,
                    data_created_in_get_likelihood_estimators,
                    data_created_in_get_measurement_covariance_estimators);
              }
              // ((B3) several state variables: their names joined by commas)
              CompleteDataSSMFactor *ssm_factor = new CompleteDataSSMFactor(inner_pf, split_path_names(path));
              // (B2) the filter that draws a first path for a chain started without one
              if (ssm_parameters.contains("particles") && !ssm_parameters["particles"].is_null())
                ssm_factor->set_start_particles(size_t(ssm_parameters["particles"].as_double()));
              // (C401) Route B: the data read by the time's row, and no
              // finite differences for a block without a generated gradient
              if (ssm_parameters.contains("series"))
                inner_pf->set_series((ssm_parameters["series"].is_null() || ssm_parameters["series"].is_list()) ? std::vector<std::string>() : ssm_parameters["series"].as_strings());
              // (C406) measurements reading the previous state: their
              // factors of the inner model (1-based) and the state variables
              if (ssm_parameters.contains("lagged") && !ssm_parameters["lagged"].is_null())
              {
                std::vector<size_t> lagged;
                for (double f : ssm_parameters["lagged"].as_doubles())
                  lagged.push_back(size_t(f) - 1);
                inner_pf->set_lagged(lagged, ssm_parameters["lagged_states"].as_strings());
              }
              if (ssm_parameters.contains("block_differences"))
                ssm_factor->set_block_differences(ssm_parameters["block_differences"].as_bool());
              // (FS5) ffbs(x) on a path written as statements: K, the number of values
              if (ssm_parameters.contains("states"))
                ssm_factor->set_finite_states(size_t(ssm_parameters["states"].as_double()));
              // (FS16) and its declared layout (several variables, rows)
              if (ssm_parameters.contains("finite_names"))
              {
                std::vector<size_t> lengths, sizes;
                for (double d : ssm_parameters["finite_lengths"].as_doubles()) lengths.push_back(size_t(d));
                for (double d : ssm_parameters["finite_sizes"].as_doubles()) sizes.push_back(size_t(d));
                inner_pf->set_finite_state_declared(ssm_parameters["finite_names"].as_strings(), lengths, sizes);
              }
              new_likelihood_estimator = new ExactLikelihoodEstimator(
                  rng_in, seed_in, data_in, ssm_factor, factor_is_fixed_in_smc);
            } else if (iequals(llhd_type, "laplace")) {
              // (I1, C553) integrate x with laplace(…): the inner model's
              // factors (x's prior and the terms reading x), integrated over
              // x by the Laplace approximation at each value of the outer
              // parameters
              RecipeValue laplace_settings = get_laplace_info(model_parameters, llhd_details);
              VectorIndex *without_cancelled = NULL, *without_priors = NULL, *full = NULL;
              CancellationPlan inner_plan;
              std::vector<std::string> no_types, no_variables;
              std::vector<std::vector<double>> no_schedules;
              std::vector<int> no_factors;
              std::vector<LikelihoodEstimator *> inner_estimators = get_likelihood_estimators(
                  rng_in, seed_in, data_in, llhd_model, inner_constants, algorithm_parameters, KernelDeclaration(),
                  no_types, no_variables, no_schedules, NULL, without_cancelled, without_priors, full, inner_plan, no_factors,
                  data_created_in_get_likelihood_estimators, data_created_in_get_measurement_covariance_estimators);
              delete without_cancelled;
              delete without_priors;
              delete full;
              for (LikelihoodEstimator* inner : inner_estimators)
                if ((inner != NULL) && inner->value_is_estimated())
                  ilike::stop("integrate " + llhd_details["model_file"].as_string() + " with laplace(…): a term reading " +
                       llhd_details["model_file"].as_string() + " is an estimate; the Laplace approximation needs exact terms.");
              LaplaceLikelihoodEstimator* laplace_estimator = new LaplaceLikelihoodEstimator(
                  rng_in, seed_in, data_in, new VectorFactors(inner_estimators), llhd_details["model_file"].as_string(),
                  laplace_settings[0].as_double(), size_t(laplace_settings[1].as_double()),
                  llhd_details.contains("simulate") ? llhd_details["simulate"].function_pointer<SimulateIndependentProposalPtr>() : NULL,
                  factor_is_fixed_in_smc, laplace_settings[2].as_string(), int(laplace_settings[4].as_double()));
              laplace_estimator->set_hessian_kind(laplace_settings[3].as_string());
              laplace_estimator->set_constraint(laplace_settings[5].as_string());
              // (B2) integrate [x, u] with laplace(…): each variable's exact
              // constraint, and the variable of the soft sum-to-zero term
              if (llhd_details.contains("constraints"))
                laplace_estimator->set_constraints(llhd_details["constraints"].as_strings());
              if (llhd_details.contains("rank_one_variable"))
                laplace_estimator->set_rank_one_variable(llhd_details["rank_one_variable"].as_string());
              // (C587) the other variables' soft sum-to-zero terms
              if (llhd_details.contains("extra_soft_factors")) {
                std::vector<int> places;
                for (double d : llhd_details["extra_soft_factors"].as_doubles())
                  places.push_back(int(d));
                laplace_estimator->set_extra_soft_terms(places, llhd_details["extra_soft_variables"].as_strings());
              }
              // (C565) a sample_path move drawing x: chains started without x get it drawn
              if (model.contains("mh_proposal"))
                for (size_t m = 0; m < model["mh_proposal"].size(); ++m)
                  if (model["mh_proposal"][m].is_list() && model["mh_proposal"][m].contains("sample_path") &&
                      (model["mh_proposal"][m]["sample_path"]["variable"].as_string() == llhd_details["model_file"].as_string()))
                    laplace_estimator->set_draws_at_start(true);
              new_likelihood_estimator = laplace_estimator;
            } else if (iequals(llhd_type, "is")) {
              // integrate u with is(points = N) (dev/plan.md 3.21, step
              // (b)): an importance sampler over u, given the outer
              // parameters, on the inner model the lowering made (u's prior,
              // the proposal, and the factors of the data that depend on u)
              RecipeValue is_params = get_is_info(model_parameters, llhd_details);
              // (dev/algorithms/abc.md QM-A1, owner: a message once)
              if (int(is_params[7].as_double()) != 0)
              {
                const size_t n_points = size_t(is_params[0]);
                if ((n_points & (n_points - 1)) != 0)
                {
                  size_t next = 1;
                  while (next < n_points)
                    next = 2*next;
                  inform_once("integrate " + llhd_details["model_file"].as_string() + " with is(…, random_numbers = rqmc): " + std::to_string(n_points) +
                              " points; quasi-random points are most even when their number is a power of 2 (" + std::to_string(next / 2) + " or " +
                              std::to_string(next) + ").");
                }
              }
              // (L10, dev/algorithms/unnormalised.md) by = element: the
              // product of per-element importance sampling estimates (block
              // pseudo-marginal with correlated = blocks(K))
              if (llhd_details.contains("element")) {
                if (!factor_is_fixed_in_smc || factor_is_annealed)
                  ilike::stop("integrate " + llhd_details["model_file"].as_string() + " with is(…, by = element): an outer SMC sequence that "
                       "changes this factor (annealing, an ABC tolerance) is not available with it yet.");
                // (P7) the per-element estimators are not smoothed: refuse
                // rather than ignore smoothing = pareto
                if (is_params[6].as_string() == "pareto")
                  ilike::stop("integrate " + llhd_details["model_file"].as_string() + " with is(…, by = element): smoothing = pareto is not "
                       "available with it; integrate the variable whole (without by = element) to smooth the weights.");
                const RecipeValue &element = llhd_details["element"];
                VectorIndex *without_cancelled = NULL, *without_priors = NULL, *full = NULL;
                CancellationPlan inner_plan;
                std::vector<std::string> no_types, no_variables;
                std::vector<std::vector<double>> no_schedules;
                std::vector<int> no_factors;
                std::vector<LikelihoodEstimator *> inner_estimators = get_likelihood_estimators(
                    rng_in, seed_in, data_in, llhd_model, inner_constants, algorithm_parameters, KernelDeclaration(),
                    no_types, no_variables, no_schedules, NULL, without_cancelled, without_priors, full, inner_plan, no_factors,
                    data_created_in_get_likelihood_estimators, data_created_in_get_measurement_covariance_estimators);
                delete without_cancelled;
                delete without_priors;
                delete full;
                std::vector<size_t> data_factors;
                for (size_t f = 1; f < inner_estimators.size(); ++f)
                  data_factors.push_back(f);
                new_likelihood_estimator = new ElementImportanceEstimator(
                    rng_in, seed_in, data_in, new VectorFactors(inner_estimators), data_factors,
                    llhd_details["model_file"].as_string(), size_t(is_params[0]), size_t(element["blocks"].as_double()),
                    element["correlated"].as_bool(), element["simulate"].function_pointer<SimulateIndependentProposalPtr>(),
                    element["own_log"].function_pointer<GetMatrixPtr>(), factor_is_fixed_in_smc);
                // (dev/algorithms/abc.md QM-A1) random_numbers = rqmc
                if (int(is_params[7].as_double()) != 0)
                  static_cast<ElementImportanceEstimator*>(new_likelihood_estimator)->set_random_numbers(
                      int(is_params[7].as_double()), llhd_details["rqmc_transform"].function_pointer<SimulateIndependentProposalPtr>());
              } else {
              // (dev/plan.md 3.21, step (b)) when the outer sequence changes
              // this factor (an ABC tolerance read by the data's kernel), the
              // inner points are kept and weighted again under each new outer
              // target, as in the ABC-SMC of arXiv:2211.02172 (alg. 3)
              NestedSequence nested;
              if (!factor_is_fixed_in_smc) {
                nested.types = sequencer_types;
                nested.variables = sequencer_variables;
              }
              // (dev/algorithms/active-subspaces.md AS4) anneal = inside: the
              // inner likelihood raised to the outer power, the points kept
              // and weighted again at each outer target (the factor is the
              // mean of l^power, not the mean of l raised to it)
              if (factor_is_annealed && (is_params[4].as_string() == "inside")) {
                if (!nested.types.empty())
                  ilike::stop("integrate … with is(…, anneal = inside): the outer SMC also has another sequence that changes this factor; "
                       "anneal = inside needs the annealing alone.");
                nested.types = {"annealing"};
                nested.variables = {annealing_variable};
                annealed_inside = true;
              }
              size_t number_of_points = is_params[0];
              bool parallel = is_params[1];
              size_t grain_size = is_params[2];
              ImportanceSampler *inner_is = get_importance_sampler(
                  rng_in, data_in, llhd_model, inner_constants, algorithm_parameters,
                  number_of_points, parallel, grain_size, "", seed_in,
                  data_created_in_get_likelihood_estimators,
                  data_created_in_get_measurement_covariance_estimators, &nested);
              // (P7 stage 3) is(…, smoothing = pareto)
              if (is_params[6].as_string() == "pareto")
                inner_is->set_pareto_smoothing(true);
              // (generalised-bayes.md GB-16c) each caller's point writes the
              // estimate (one number, as an ABC likelihood with store_output
              // = FALSE), so that continue_SMC can weigh new estimates against
              // it; with keep = true the sampler writes its points instead (as before)
              if (!bool(is_params[3]))
                inner_is->set_abc_records(false);
              // (dev/algorithms/abc.md QM-A1) random_numbers = rqmc: the points
              // from u's transform of randomised Sobol' points, set up as
              // given points (so kept whole)
              if (int(is_params[7].as_double()) != 0)
              {
                inner_is->set_random_numbers(int(is_params[7].as_double()), llhd_details["rqmc_transform"].function_pointer<SimulateIndependentProposalPtr>(),
                                             llhd_details["model_file"].as_string());
                inner_is->set_force_rich_generations(true);
              }
              // (dev/algorithms/active-subspaces.md R2c) as = P: the points
              // are P's rows (u = row n), kept whole for the gradient
              {
                const std::string points_variable = is_params[5].as_string();
                if (!points_variable.empty())
                {
                  inner_is->set_points_variable(points_variable, llhd_details["model_file"].as_string());
                  inner_is->set_force_rich_generations(true);
                }
              }
              // (C3) a factor a conditional sampler weights again along a
              // parameter sequence: its points kept whole (drawn one by one),
              // in the chain as in the sampler, so that a replay from its seed
              // gives the same points on either side
              if (model.contains("ilike_rich_factors") && !model["ilike_rich_factors"].is_null())
              {
                const std::vector<double> rich = model["ilike_rich_factors"];
                if (std::find(rich.begin(), rich.end(), double(i + 1)) != rich.end())
                  inner_is->set_force_rich_generations(true);
              }
              // (dev/algorithms/conditional-smc.md CS4) keep = true: the
              // points kept whole, for sample_path(u)
              if (bool(is_params[3]))
              {
                // (dev/algorithms/active-subspaces.md AS6, C433; C435) under an
                // outer SMC sequence that changes the factor (anneal = inside:
                // AS-SMC; a decreasing ABC tolerance: ABC-SMC) the points are
                // kept and written at every stored outer target, weighted at
                // its target (sample_path refuses such a factor)
                inner_is->set_lag(1);
                inner_is->set_force_rich_generations(true);
                if (!nested.types.empty())
                  inner_is->set_written_while_following(true);
                else
                {
                  // (with no move that draws u, the caller's u, if given, is still
                  // removed from what the sampler reads, but none is drawn for the state)
                  if (kept_undrawn(model, llhd_details["model_file"].as_string()))
                    inner_is->set_inner_states({llhd_details["model_file"].as_string()});
                  else
                    inner_is->set_hidden_variable(llhd_details["model_file"].as_string());
                  // (dev/algorithms/active-subspaces.md AS3) nested: the kept
                  // generation stored compactly and written concatenated over the
                  // outer points, as a nested filter's (C100) and an inner SMC's:
                  // every stored iteration of an outer chain then has its inner
                  // points and weights (the rich writer put every outer point's
                  // into the same group, so only one survived)
                  inner_is->set_compact_stored_output(true);
                }
              }
              new_likelihood_estimator = inner_is;
              }
            } else if (iequals(llhd_type, "smc")) {
              // integrate u with smc(particles = N, move = …, sequence = …)
              // (dev/plan.md 3.21, (c1)): an SMC sampler with MCMC moves over
              // u, given the outer parameters, through its own sequence (e.g.
              // decreasing ABC tolerances: Prangle et al.'s rare-event ABC);
              // its evidence estimate is the factor's likelihood. The methods
              // were prepared by the R binding (resolve_integrations).
              if (!llhd_details.contains("methods"))
                ilike::stop("integrate ... with smc(...): the inner algorithm was not prepared (compile the file with ilike::compile).");
              RecipeValue smc_params = get_integrate_smc_info(model_parameters, llhd_details);
              size_t number_of_particles = smc_params[0];
              bool parallel = smc_params[1];
              size_t grain_size = smc_params[2];
              RecipeValue methods = llhd_details["methods"];
              // (dev/plan.md 3.21 (c2)) an outer sequence that changes this
              // factor (a decreasing tolerance): the inner SMC follows it,
              // one step per outer step (rare-event ABC-SMC^2,
              // arXiv:2211.02172); otherwise it runs its own sequence
              // (rare-event ABC-MCMC, Prangle et al.)
              std::string u_name = llhd_details["model_file"].as_string();
              bool own_sequence = methods["smc_sequence"].contains("sequences");
              NestedSequence nested;
              if (!factor_is_fixed_in_smc) {
                if (own_sequence)
                  ilike::stop("integrate " + u_name + " with smc(...): the outer SMC's sequence changes this factor, so the "
                       "inner SMC follows the outer targets: remove sequence (and target) from smc(...).");
                nested.types = sequencer_types;
                nested.variables = sequencer_variables;
              }
              // (AS4) anneal = inside: the inner SMC follows the outer annealing,
              // one step per outer step (SMC^2), its likelihood at the outer power
              if (factor_is_annealed && (smc_params[4].as_string() == "inside")) {
                if (!nested.types.empty())
                  ilike::stop("integrate … with smc(…, anneal = inside): the outer SMC also has another sequence that changes this factor; "
                       "anneal = inside needs the annealing alone.");
                if (own_sequence)
                  ilike::stop("integrate " + u_name + " with smc(…, anneal = inside): the inner SMC follows the outer annealing, "
                       "so it has no sequence of its own: remove sequence (and target) from smc(…).");
                nested.types = {"annealing"};
                nested.variables = {annealing_variable};
                annealed_inside = true;
              } else if (factor_is_fixed_in_smc && !own_sequence) {
                ilike::stop("integrate " + u_name + " with smc(...): the SMC's sequence is needed (e.g. sequence = "
                     "parameter(epsilon, [Inf, 2, 1, 0.5])), unless an outer SMC sequence changes this factor.");
              }
              // (TW-S4) weighting = backward | marginal in smc(…): the kernel
              // sampler (SMCGeneric / SMCMarginal), with its own sequence;
              // the features of SMC with MCMC moves inside a factor are refused
              const std::string weighting = methods.contains("weighting") ? methods["weighting"].as_string() : std::string("invariant");
              // (dev/algorithms/smc.md DC-d) tree = … in smc(…): divide-and-conquer
              // SMC over u's elements given the outer parameters
              if (llhd_model.contains("dc_tree") && !llhd_model["dc_tree"].is_null()) {
                const std::string who = "integrate " + u_name + " with smc(…, tree = …)";
                if (!nested.types.empty())
                  ilike::stop(who + ": following an outer SMC's sequence (or anneal = inside) is not available with a tree; "
                       "the tree runs its own annealing at each node.");
                if (bool(smc_params[3]))
                  ilike::stop(who + ": keep = true (u's points kept for moves on u) is not available with a tree.");
                if (weighting != "invariant")
                  ilike::stop(who + ": each node is SMC with MCMC moves (weighting = invariant).");
                new_likelihood_estimator = new DCLikelihoodEstimator(
                    rng_in, seed_in, data_in, llhd_model, inner_constants, algorithm_parameters, number_of_particles,
                    methods["mcmc_termination"], methods["mcmc_weights"], methods["smc_sequence"], methods["adaptive_target"],
                    parallel, model.contains("number_of_threads") ? size_t(model["number_of_threads"].as_double()) : 0, grain_size);
              } else
              if ((weighting == "backward") || (weighting == "marginal")) {
                const std::string who = "integrate " + u_name + " with smc(…, weighting = " + weighting + ")";
                if (!nested.types.empty())
                  ilike::stop(who + ": following an outer SMC's sequence (or anneal = inside) is for SMC with MCMC moves (weighting = invariant).");
                if (bool(smc_params[3]))
                  ilike::stop(who + ": keep = true (sample_path, conditional_smc) is for SMC with MCMC moves (weighting = invariant).");
                if (parallel)
                  ilike::stop(who + ": parallel = TRUE is not available with the kernel sampler yet.");
                SMCGeneric *sampler = get_smc_marginal(
                    rng_in, data_in, llhd_model, inner_constants, algorithm_parameters, number_of_particles,
                    methods["smc_sequence"], methods["adaptive_target"], methods["smc_termination"], 2, "", seed_in,
                    data_created_in_get_likelihood_estimators, data_created_in_get_measurement_covariance_estimators,
                    weighting, methods["mcmc_termination"], methods["mcmc_weights"]);
                // (as an inner SMC with its own sequence: the stored generations kept compactly)
                sampler->set_compact_stored_output(true);
                new_likelihood_estimator = sampler;
              } else {
              // (the inner particles are moved in turn: a parallel region at
              // every inner step would cost more than it gives)
              if (parallel)
                inform_once("integrate " + u_name + " with smc(..., parallel = TRUE): the inner particles are moved in turn, whatever "
                            "parallel is there. To use several threads, give parallel = TRUE to the outer algorithm (MCMC with "
                            "several chains, IS or SMC), whose points then run their inner SMCs in parallel.");
              new_likelihood_estimator = get_smc_mcmc_move(
                  rng_in, data_in, llhd_model, inner_constants, algorithm_parameters,
                  number_of_particles, methods["mcmc_termination"], methods["mcmc_weights"],
                  methods["smc_sequence"], methods["adaptive_target"], methods["smc_termination"],
                  2, false, false, grain_size, "", seed_in,
                  data_created_in_get_likelihood_estimators,
                  data_created_in_get_measurement_covariance_estimators, &nested);
              // (dev/plan.md 3.21 (c4)) early stopping in an outer MCMC
              // move: ABC kernels (the lowering's flag), tolerances not increasing
              if (nested.types.empty())
              {
                static_cast<SMCMCMCMove*>(new_likelihood_estimator)->set_stops_early(
                    llhd_details.contains("kernels_only") && llhd_details["kernels_only"].as_bool());
                // (dev/plan.md 3.21 (c6), step 1) its own sequence (rare-event
                // ABC-MCMC): the stored generations kept compactly, as a nested
                // filter's (C100), so an outer chain's stored iterations do not
                // each hold a rich copy of the inner run. (An inner SMC that
                // follows the outer sequence keeps rich states between steps.)
                static_cast<SMCMCMCMove*>(new_likelihood_estimator)->set_compact_stored_output(true);
              }
              else if (!annealed_inside)
              {
                // (C434; owner: "By default") an inner SMC that follows the
                // outer sequence (rare-event ABC-SMC^2): written by default,
                // as when it runs its own sequence, one run per stored outer
                // state, its latest generation, without clearing it (under
                // anneal = inside only with keep = true: AS6)
                static_cast<SMCMCMCMove*>(new_likelihood_estimator)->set_written_while_following(true);
              }

              // (dev/algorithms/conditional-smc.md CS2b-1, CS2b-2) keep =
              // true: the run's generations kept (compactly), for
              // sample_path(u) (u drawn by the final weights is distributed,
              // with the outer parameters, as their joint posterior: property
              // 4) and conditional_smc(u) (the reference: a point's lineage)
              if (bool(smc_params[3]))
              {
                // (AS6) under anneal = inside: the inner SMC's current
                // generation written at every stored outer target
                if (annealed_inside)
                  static_cast<SMCMCMCMove*>(new_likelihood_estimator)->set_written_while_following(true);
                else
                {
                  if (!nested.types.empty())
                  {
                    delete new_likelihood_estimator;
                    ilike::stop("integrate " + u_name + " with smc(…, keep = true): with an outer SMC sequence that changes the factor, sample_path is not available.");
                  }
                  SMCMCMCMove* kept = static_cast<SMCMCMCMove*>(new_likelihood_estimator);
                  kept->set_lag(SMC::all_generations);
                  if (kept_undrawn(model, u_name))
                    kept->set_inner_states({u_name});
                  else
                    kept->set_hidden_variable(u_name);
                }
              }
              } // (TW-S4: SMC with MCMC moves)
            } else {
              ilike::stop("Invalid type for 'likelihood'.");
            }

            full_index_vector.push_back(likelihood_estimators.size());
            if (factor_plan.in_weight)
              without_cancelled_index_vector.push_back(
                  likelihood_estimators.size());
            if (factor_plan.in_without_priors)
              without_priors_index_vector.push_back(likelihood_estimators.size());

            if (factor_is_annealed && !annealed_inside) {
              likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(
                  rng_in, seed_in, data_in, new_likelihood_estimator, power,
                  annealing_variable, false));
            } else {
              likelihood_estimators.push_back(new_likelihood_estimator);
            }
          } else {
            ilike::stop("likelihood factor not well specified.");
          }
        } else if (current_factor.contains("unnormalised_normaliser")) {
          // (dev/plan.md 3.20, S4) an estimate of 1/Z(theta) of an
          // unnormalised distribution (normaliser = sav(...))
          RecipeValue entry = current_factor["unnormalised_normaliser"];
          std::vector<std::string> normaliser = entry["normaliser"];
          std::vector<double> at = entry["at"];
          UnnormalisedExactFunctionPtr exact = NULL;
          if (entry.contains("exact"))
            exact = entry["exact"].function_pointer<UnnormalisedExactFunctionPtr>();
          LikelihoodEstimator *new_likelihood_estimator = new UnnormalisedNormaliserEstimator(
              rng_in, seed_in, data_in, entry["variable"].as_string(),
              entry.contains("potential") ? entry["potential"].function_pointer<UnnormalisedPotentialPtr>() : NULL, exact,
              entry.contains("sweep") ? entry["sweep"].function_pointer<UnnormalisedSweepFunctionPtr>() : NULL,
              size_t(entry["sweeps"].as_double()), size_t(entry["points"].as_double()),
              normaliser, at, factor_is_fixed_in_smc);
          // (M1, dev/algorithms/unnormalised.md) at = adaptive: theta_hat from
          // SMC_marginal's particles (before normalise, which then waits for it)
          if (entry.contains("at_adaptive") && entry["at_adaptive"].as_bool())
            static_cast<UnnormalisedNormaliserEstimator*>(new_likelihood_estimator)->set_at_adaptive();
          // (M2) path = nodes(neighbours = k, generations = L)
          if (entry.contains("path"))
            static_cast<UnnormalisedNormaliserEstimator*>(new_likelihood_estimator)->set_path(
              size_t(entry["path"]["neighbours"].as_double()), size_t(entry["path"]["generations"].as_double()));
          if (entry.contains("path") && entry["path"].contains("exact"))
            static_cast<UnnormalisedNormaliserEstimator*>(new_likelihood_estimator)->set_path_exact(entry["path"]["exact"].as_bool());
          if (entry.contains("bridges"))
            static_cast<UnnormalisedNormaliserEstimator*>(new_likelihood_estimator)->set_bridges(
              size_t(entry["bridges"].as_double()), size_t(entry["bridge_sweeps"].as_double()));
          if (entry.contains("replicates"))
            static_cast<UnnormalisedNormaliserEstimator*>(new_likelihood_estimator)->set_replicates(size_t(entry["replicates"].as_double()));
          if (entry.contains("resampling"))
            static_cast<UnnormalisedNormaliserEstimator*>(new_likelihood_estimator)->set_resampling(entry["resampling"].as_double());
          {
            // (C384, conditional-smc.md D1) the schemes of the field's own
            // populations (sav(…), normalise = smc(…), estimate(smc(…)));
            // estimate(smc(…))'s is also the general engine's evidence path's
            auto scheme_of = [](const RecipeValue &where) {
              return where.contains("resampling_scheme")
                ? resampling_scheme_from_name(where["resampling_scheme"].as_string(), "normaliser = …")
                : ResamplingScheme::stratified; // (the default, owner, C384)
            };
            const ResamplingScheme population = scheme_of(entry);
            const ResamplingScheme plugin = entry.contains("plugin") ? scheme_of(entry["plugin"]) : ResamplingScheme::stratified;
            const ResamplingScheme normalise = entry.contains("normalise") ? scheme_of(entry["normalise"]) : plugin;
            static_cast<UnnormalisedNormaliserEstimator*>(new_likelihood_estimator)->set_resampling_schemes(population, normalise, plugin);
          }
          if (factor_plan.data_tempered)
            static_cast<UnnormalisedNormaliserEstimator*>(new_likelihood_estimator)->set_data_tempering(plan.data_variable);
          if (entry.contains("engine")) {
            // (dev/plan.md 3.22 U4) a distribution written as a block: the
            // general engine (the package's SMC on its inner model) for its
            // draws, its paths and normalise
            std::string x = entry["engine"].as_string();
            size_t bridges = entry.contains("bridges") ? size_t(entry["bridges"].as_double()) : 0;
            size_t bridge_sweeps = entry.contains("bridge_sweeps") ? size_t(entry["bridge_sweeps"].as_double()) : 1;
            size_t points = size_t(entry["points"].as_double());
            size_t waste_free = entry.contains("waste_free") ? size_t(entry["waste_free"].as_double()) : 0;
            SMCPath *single = NULL, *population = NULL, *normalise = NULL;
            if (entry.contains("plugin")) {
              // (dev/plan.md 3.22 U9 R1) only the SMC from the base measure
              RecipeValue n = entry["plugin"];
              normalise = make_smc_path(rng_in, seed_in, data_in, model, model_parameters, x, "evidence",
                                        size_t(n["particles"].as_double()), size_t(n["steps"].as_double()),
                                        size_t(n["sweeps"].as_double()), n["resampling"].as_double(), waste_free);
            } else if (entry.contains("resampling"))
              population = make_smc_path(rng_in, seed_in, data_in, model, model_parameters, x, "path", points, bridges + 1,
                                         bridge_sweeps, entry["resampling"].as_double(), waste_free, false,
                                         entry.contains("target") ? entry["target"] : RecipeValue()); // (L8)
            else
              single = make_smc_path(rng_in, seed_in, data_in, model, model_parameters, x, "path", 1, bridges + 1,
                                     bridge_sweeps, 1.0, 0);
            if (entry.contains("normalise")) {
              RecipeValue n = entry["normalise"];
              normalise = make_smc_path(rng_in, seed_in, data_in, model, model_parameters, x, "evidence",
                                        size_t(n["particles"].as_double()), size_t(n["steps"].as_double()),
                                        size_t(n["sweeps"].as_double()),
                                        n.contains("resampling") ? n["resampling"].as_double() : 1.0, waste_free, false,
                                        n.contains("target") ? n["target"] : RecipeValue()); // (L8)
            }
            static_cast<UnnormalisedNormaliserEstimator*>(new_likelihood_estimator)->set_engine(
              single, population, normalise, size_t(entry["sweeps"].as_double()));
          }
          if (entry.contains("plugin")) {
            RecipeValue n = entry["plugin"];
            static_cast<UnnormalisedNormaliserEstimator*>(new_likelihood_estimator)->set_plugin(
              size_t(n["particles"].as_double()), size_t(n["steps"].as_double()), size_t(n["sweeps"].as_double()),
              n["resampling"].as_double());
          }
          if (entry.contains("roulette"))
            static_cast<UnnormalisedNormaliserEstimator*>(new_likelihood_estimator)->set_roulette(
              entry["roulette"]["continue"].as_double(), entry["roulette"]["scale"].as_double());
          if (entry.contains("taylor"))
          {
            RecipeValue ty = entry["taylor"];
            static_cast<UnnormalisedNormaliserEstimator*>(new_likelihood_estimator)->set_taylor(
              ty["cycling"].as_bool(), size_t(ty["pilot"].as_double()), ty["level"].as_double(), ty["alpha"].as_double(),
              ty["continue"].as_double(), ty["joint"].as_bool());
          }
          if (entry.contains("block_poisson"))
            static_cast<UnnormalisedNormaliserEstimator*>(new_likelihood_estimator)->set_block_poisson(
              size_t(entry["block_poisson"]["blocks"].as_double()), entry["block_poisson"]["mean"].as_double(),
              entry["block_poisson"]["lower"].as_double(), entry["block_poisson"]["correlated"].as_bool());
          if (entry.contains("normalise")) {
            RecipeValue normalise = entry["normalise"];
            static_cast<UnnormalisedNormaliserEstimator*>(new_likelihood_estimator)->set_normalise(
              size_t(normalise["particles"].as_double()), size_t(normalise["steps"].as_double()),
              size_t(normalise["sweeps"].as_double()), *seed_in,
              normalise.contains("resampling") ? normalise["resampling"].as_double() : 1.0);
          }
          full_index_vector.push_back(likelihood_estimators.size());
          if (factor_plan.in_weight)
            without_cancelled_index_vector.push_back(likelihood_estimators.size());
          if (factor_plan.in_without_priors)
            without_priors_index_vector.push_back(likelihood_estimators.size());
          if (factor_is_annealed) {
            likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(
                rng_in, seed_in, data_in, new_likelihood_estimator, power,
                annealing_variable, false));
          } else {
            likelihood_estimators.push_back(new_likelihood_estimator);
          }
        } else if (current_factor.contains("unnormalised_gradient")) {
          // (dev/plan.md 3.22 U1b) the estimated gradient of log 1/Z(beta),
          // value 0 (gradient = estimate(...))
          RecipeValue entry = current_factor["unnormalised_gradient"];
          UnnormalisedExactFunctionPtr exact = NULL;
          if (entry.contains("exact"))
            exact = entry["exact"].function_pointer<UnnormalisedExactFunctionPtr>();
          LikelihoodEstimator *new_likelihood_estimator = new UnnormalisedGradientEstimator(
              rng_in, seed_in, data_in, entry["variable"].as_string(),
              entry["statistic"].function_pointer<UnnormalisedPotentialPtr>(), exact,
              entry.contains("sweep") ? entry["sweep"].function_pointer<UnnormalisedSweepFunctionPtr>() : NULL,
              size_t(entry["sweeps"].as_double()), size_t(entry["points"].as_double()),
              entry["parameter"].as_string());
          if (entry.contains("replicates"))
            static_cast<UnnormalisedGradientEstimator*>(new_likelihood_estimator)->set_replicates(size_t(entry["replicates"].as_double()));
          // (L6) a block: its draws by the general engine
          if (entry.contains("engine"))
            static_cast<UnnormalisedGradientEstimator*>(new_likelihood_estimator)->set_engine(
              make_smc_path(rng_in, seed_in, data_in, model, model_parameters, entry["engine"].as_string(), "draw", 1, 1,
                            size_t(entry["sweeps"].as_double()), 1.0, 0));
          full_index_vector.push_back(likelihood_estimators.size());
          if (factor_plan.in_weight)
            without_cancelled_index_vector.push_back(likelihood_estimators.size());
          if (factor_plan.in_without_priors)
            without_priors_index_vector.push_back(likelihood_estimators.size());
          likelihood_estimators.push_back(new_likelihood_estimator);
        } else if (current_factor.contains("simulate_data_model")) {
          // sbi(simulate = …, data = …) without a method: only MFDS uses a
          // simulator directly
          ilike::stop("Factor " + std::to_string(i + 1) + " is a simulator without a method (sbi(simulate = …, data = …)): "
               "only MFDS can use it. For other algorithms, give the simulation-based method, e.g. "
               "sbi(sl(100), simulate = …, data = …).");
        } else {
          ilike::stop("Invalid factor.");
        }
      } else {
        ilike::stop("Error in factors section of model file.");
      }
    }

    // (DA1, mcmc-kernels.md DA) a surrogate (surrogate s = … in the model) is
    // a factor outside the target: it is built and kept in each particle, but
    // left out of every index of the target (so of the weights, the evidence
    // and the moves' default factors); only the moves' screens read it. For
    // now only MCMC() uses it (MCMC() sets ilike_surrogates_allowed)
    std::set<size_t> surrogate_positions;
    for (size_t i = 0; i < factors.size(); ++i)
      if (factors[i].is_list() && factors[i].contains("surrogate"))
        surrogate_positions.insert(i);
    if (!surrogate_positions.empty()) {
      if (!model.contains("ilike_surrogates_allowed"))
        ilike::stop("factor " + std::to_string(*surrogate_positions.begin() + 1) + " is a surrogate (surrogate … = …), which only "
             "the moves of MCMC() and SMC_with_MCMC() use (in screen = […]), for now.");
      if (likelihood_estimators.size() != factors.size())
        ilike::stop("surrogate factors: the model's factors were not built one per entry.");
      auto drop_surrogates = [&](std::vector<size_t> &index) {
        std::vector<size_t> kept;
        for (size_t k : index)
          if (!surrogate_positions.count(k))
            kept.push_back(k);
        index = kept;
      };
      drop_surrogates(full_index_vector);
      drop_surrogates(without_cancelled_index_vector);
      drop_surrogates(without_priors_index_vector);
      // nor are their outputs written (LikelihoodEstimator::not_written)
      for (size_t k : surrogate_positions)
        if (likelihood_estimators[k] != NULL)
          likelihood_estimators[k]->not_written = true;
    }
    // (DA3, mcmc-kernels.md DA-3a) sbi(…, seeds = s): the two factors share
    // their random numbers (common seeds), each point from its own stream
    for (size_t i = 0; i < factors.size(); ++i) {
      if (!factors[i].is_list() || !factors[i].contains("seeds_from"))
        continue;
      const size_t p = size_t(factors[i]["seeds_from"].as_double()) - 1;
      const std::string who = "sbi(…, seeds = …) on factor " + std::to_string(i + 1);
      if ((p >= factors.size()) || (p == i) || (likelihood_estimators.size() != factors.size()))
        ilike::stop(who + ": seeds names another factor of the model.");
      for (size_t k : {i, p}) {
        SMC* run = dynamic_cast<SMC*>(likelihood_estimators[k]);
        if (run == NULL)
          ilike::stop(who + ": both factors must be simulation-based likelihoods estimated by simulation (sbi with an ABC "
               "method), not annealed (give the sequence the factors to anneal, leaving these out).");
        if (run->runs_in_parallel())
          ilike::stop(who + ": not available with parallel simulations of the points (parallel = TRUE in the method).");
        if (likelihood_estimators[k]->seed_partner >= 0)
          ilike::stop(who + ": a factor can share its seeds with one other factor only.");
      }
      SMC* first = dynamic_cast<SMC*>(likelihood_estimators[i]);
      SMC* second = dynamic_cast<SMC*>(likelihood_estimators[p]);
      if (first->get_number_of_particles() != second->get_number_of_particles())
        ilike::stop(who + ": the two factors must simulate the same number of points (" +
             std::to_string(first->get_number_of_particles()) + " and " + std::to_string(second->get_number_of_particles()) + ").");
      first->use_per_point_streams();
      second->use_per_point_streams();
      likelihood_estimators[i]->seed_partner = int(p);
      likelihood_estimators[p]->seed_partner = int(i);
    }
  }

  // (C3730) a factor whose current run conditional_smc runs again
  // conditionally (pf(…, path = x), integrate u with smc(…, keep = true)):
  // all its runs resample by one scheme, the move's if it gives one
  if (model.contains("mh_proposal") && !model["mh_proposal"].is_null()) {
    const RecipeValue &entries = model["mh_proposal"];
    std::map<size_t, std::string> given;
    for (size_t i = 0; i < entries.size(); ++i) {
      if (!entries[i].is_list() || !entries[i].contains("conditional_smc"))
        continue;
      const RecipeValue &settings = entries[i]["conditional_smc"];
      if (!settings.contains("factor") || (settings.contains("model_variable") && settings["model_variable"].as_bool()))
        continue;
      const size_t k = size_t(settings["factor"].as_double()) - 1;
      if ((k >= likelihood_estimators.size()) || (likelihood_estimators.size() != model["factor"].size()) || (likelihood_estimators[k] == NULL))
        continue;
      SMC* run = dynamic_cast<SMC*>(estimator_of(likelihood_estimators[k]));
      if (run == NULL) // (ssm(…, path = x): its conditional runs are the move's own, and no other move sees them)
        continue;
      run->set_run_conditionally_too(true);
      if (settings.contains("resampling_scheme")) {
        const std::string who = "conditional_smc(" + settings["variable"].as_string() + ", …)";
        const std::string scheme = settings["resampling_scheme"].as_string();
        if (given.count(k) && (given[k] != scheme))
          ilike::stop(who + ": two moves run the same factor with different schemes (resampling_scheme = " + given[k] + " and " + scheme +
               "): all the runs of a factor use one, so give the moves the same.");
        given[k] = scheme;
        run->set_resampling_scheme(resampling_scheme_from_name(scheme, who));
      }
    }
  }

  // (C3410) in a sampler that a move of an annealing SMC builds from the model
  // (its bridges): each factor also has the power it has in that SMC's current
  // target, whose variable every particle holds. (Before the factors that are
  // made from these: the geometric bridge's, and a jump's mapped back.)
  if (model.contains("ilike_held_sequence") && !model["ilike_held_sequence"].is_null()) {
    const RecipeValue &held = model["ilike_held_sequence"];
    for (const char* which : {"up", "down"})
      if (held.contains(which))
        for (double number : static_cast<std::vector<double>>(held[which])) {
          const size_t i = size_t(number) - 1;
          if ((i >= likelihood_estimators.size()) || (likelihood_estimators[i] == NULL))
            ilike::stop("a move's bridges: factor " + std::to_string(i + 1) + " was not built (please report this).");
          likelihood_estimators[i] = at_held_power(model, i + 1, likelihood_estimators[i], rng_in, seed_in, data_in);
        }
  }

  // Default annealing (all factors) with an importance proposal q: the target
  // path is (all factors)^p q^(1-p), starting at q. When only chosen factors
  // are annealed, the path is (other factors) (chosen factors)^p, with no q
  // term; the first weights are then (target / q) as usual.
  // (stage B) annealed reversible jump's bridges: for each annealed jump of
  // the algorithm, the start f0 (the model at k through the map, power
  // 1 - t) and q(u' | x') (power t), t the jump's path variable. They are
  // factors of the model too, where t is absent and their powers are 0 (not
  // evaluated), so the moves' factor indices include them and the path can
  // run the cycle's own moves; in the jump's path, the move's own factors
  // are annealed with power t as well (the model at k')
  // (L11, dev/algorithms/unnormalised.md) an annealed move's geometric
  // bridge: each factor the path changes (numbered from 1) evaluated at both
  // ends and mixed with the path variable, in its own position
  if (model.contains("ilike_geometric_bridge") && !model["ilike_geometric_bridge"].is_null()) {
    for (double number : static_cast<std::vector<double>>(model["ilike_geometric_bridge"])) {
      const size_t i = size_t(number) - 1;
      if (i < likelihood_estimators.size())
        likelihood_estimators[i] = new BridgeLikelihoodEstimator(rng_in, seed_in, data_in, likelihood_estimators[i], "ilike_path_t");
    }
  }
  if (model.contains("jump_paths") && !model["jump_paths"].is_null()) {
    const RecipeValue &jumps = model["jump_paths"];
    // the move's own factors, unannealed: their own instances, from the model
    RecipeValue plain = model;
    plain.set("jump_paths", RecipeValue());
    plain.set("tsmc", RecipeValue());
    for (size_t j = 0; j < jumps.size(); ++j) {
      const RecipeValue &jump = jumps[j];
      const std::string kind = jump["kind"].as_string();
      const RecipeValue &settings = jump["settings"];
      std::vector<double> numbers = jump["factors"];
      VectorIndex *plain_without_cancelled = NULL, *plain_without_priors = NULL, *plain_full = NULL;
      CancellationPlan plain_plan;
      std::vector<std::string> no_types, no_variables;
      std::vector<std::vector<double>> no_schedules;
      std::vector<LikelihoodEstimator *> plain_estimators = get_likelihood_estimators(
          rng_in, seed_in, data_in, plain, model_parameters, algorithm_parameters, KernelDeclaration(),
          no_types, no_variables, no_schedules, NULL, plain_without_cancelled, plain_without_priors, plain_full,
          plain_plan, std::vector<int>(), data_created_in_get_likelihood_estimators,
          data_created_in_get_measurement_covariance_estimators);
      delete plain_without_cancelled; delete plain_without_priors; delete plain_full;
      std::vector<LikelihoodEstimator *> inner;
      std::vector<size_t> inner_factors;
      for (size_t i = 0; i < plain_estimators.size(); ++i) {
        if (std::find(numbers.begin(), numbers.end(), double(i + 1)) != numbers.end()) {
          inner.push_back(plain_estimators[i]);
          inner_factors.push_back(i);
        } else
          delete plain_estimators[i];
      }
      std::vector<std::string> variables = settings["variables"];
      const std::string t = jump_path_variable(j);
      MappedBackFactor *start = new MappedBackFactor(read_involution_functions(settings, kind, data_in),
                                                     settings["indicator"].as_string(), variables, inner, inner_factors, data_in);
      ReverseAuxiliaryFactor *reverse = new ReverseAuxiliaryFactor(read_involution_functions(settings, kind, data_in), data_in);
      // (the other side's, mapped: 1 - t; the side's own auxiliary density: t;
      // swapped on a path run from the larger model's side to the smaller)
      AnnealedLikelihoodEstimator *start_factor = new AnnealedLikelihoodEstimator(
          rng_in, seed_in, data_in, new ExactLikelihoodEstimator(rng_in, seed_in, data_in, start, false),
          reversed_path ? jump_end_power : jump_start_power, t, false);
      AnnealedLikelihoodEstimator *end_factor = new AnnealedLikelihoodEstimator(
          rng_in, seed_in, data_in, new ExactLikelihoodEstimator(rng_in, seed_in, data_in, reverse, false),
          reversed_path ? jump_start_power : jump_end_power, t, false);
      start_factor->set_skip_at_zero(true);
      end_factor->set_skip_at_zero(true);
      for (AnnealedLikelihoodEstimator *factor : {start_factor, end_factor}) {
        plan.appended_factors.push_back(likelihood_estimators.size());
        full_index_vector.push_back(likelihood_estimators.size());
        without_cancelled_index_vector.push_back(likelihood_estimators.size());
        likelihood_estimators.push_back(factor);
      }
    }
  }

  // (dev/algorithms/smc.md U7, C461) SMC with transformations: in transition
  // i (t = s - i) the bridges pi(k', x')^t q(u' | x')^t f0^(1 - t), with the
  // model's own factors whole: f0 (the mapped-back factor) with power 1 - t,
  // q(u' | x') with power t and the new model's own factors (the jump's index)
  // again with power t - 1 (C465: only those not annealed on s; the annealed
  // ones take power t themselves); all at power 0 (not evaluated) in the first
  // model's annealing. They are factors of the model, so the moves see them.
  if (tsmc) {
    const RecipeValue &spec = model["tsmc"];
    const std::string kind = spec["kind"].as_string();
    const RecipeValue &settings = spec["settings"];
    std::vector<double> numbers = spec["factors"];
    const std::string s_variable = spec["variable"].as_string();
    RecipeValue plain = model;
    plain.set("jump_paths", RecipeValue());
    plain.set("tsmc", RecipeValue());
    // the jump's factors, unannealed: their own instances for f0, and for the
    // new model's own factors those that are not annealed on s (C465)
    std::vector<LikelihoodEstimator *> mapped_inner, own_inner;
    std::vector<size_t> inner_factors;
    std::vector<AnnealedLikelihoodEstimator *> switched;
    for (int copy = 0; copy < 2; ++copy) {
      VectorIndex *plain_without_cancelled = NULL, *plain_without_priors = NULL, *plain_full = NULL;
      CancellationPlan plain_plan;
      std::vector<std::string> no_types, no_variables;
      std::vector<std::vector<double>> no_schedules;
      std::vector<LikelihoodEstimator *> plain_estimators = get_likelihood_estimators(
          rng_in, seed_in, data_in, plain, model_parameters, algorithm_parameters, KernelDeclaration(),
          no_types, no_variables, no_schedules, NULL, plain_without_cancelled, plain_without_priors, plain_full,
          plain_plan, std::vector<int>(), data_created_in_get_likelihood_estimators,
          data_created_in_get_measurement_covariance_estimators);
      delete plain_without_cancelled; delete plain_without_priors; delete plain_full;
      for (size_t i = 0; i < plain_estimators.size(); ++i) {
        if (std::find(numbers.begin(), numbers.end(), double(i + 1)) != numbers.end()) {
          // (C465) the jump's likelihood factors annealed on s take the
          // transition's power themselves (tsmc_jump_likelihood_power), so
          // the second instance holds only the jump's other factors (priors)
          AnnealedLikelihoodEstimator *annealed = (i < likelihood_estimators.size())
            ? dynamic_cast<AnnealedLikelihoodEstimator *>(likelihood_estimators[i]) : NULL;
          const bool own_power = (annealed != NULL) && (annealed->get_power_function() == tsmc_likelihood_power);
          if (copy == 0) {
            mapped_inner.push_back(plain_estimators[i]);
            inner_factors.push_back(i);
          } else if (own_power) {
            if (std::find(switched.begin(), switched.end(), annealed) == switched.end())
              switched.push_back(annealed);
            delete plain_estimators[i];
          } else
            own_inner.push_back(plain_estimators[i]);
        } else
          delete plain_estimators[i];
      }
    }
    for (AnnealedLikelihoodEstimator *annealed : switched)
    {
      annealed->set_power_function(tsmc_jump_likelihood_power);
      annealed->set_power_point_variables({tsmc_from_name, tsmc_reversed_name}); // (U7 item 10: the particle's transition)
    }
    std::vector<std::string> variables = settings["variables"];
    MappedBackFactor *start = new MappedBackFactor(read_involution_functions(settings, kind, data_in),
                                                   settings["indicator"].as_string(), variables, mapped_inner, inner_factors, data_in);
    // (C464) routes = marginal: f0 averaged over the jump's routes
    if (spec.contains("routes") && (spec["routes"].as_string() == "marginal"))
      start->set_marginal(true);
    ReverseAuxiliaryFactor *reverse = new ReverseAuxiliaryFactor(read_involution_functions(settings, kind, data_in), data_in);
    JumpOwnFactor *own = new JumpOwnFactor(own_inner, data_in);
    // (C465) their values fixed in SMC (as the model's annealed factors'): the
    // bisection for the next target changes only their powers, so each is
    // evaluated once per particle at each target, not at every s it tries
    std::vector<AnnealedLikelihoodEstimator *> bridge_factors = {
      new AnnealedLikelihoodEstimator(rng_in, seed_in, data_in, new ExactLikelihoodEstimator(rng_in, seed_in, data_in, start, true),
                                      tsmc_start_power, s_variable, false),
      new AnnealedLikelihoodEstimator(rng_in, seed_in, data_in, new ExactLikelihoodEstimator(rng_in, seed_in, data_in, reverse, true),
                                      tsmc_end_power, s_variable, false),
      new AnnealedLikelihoodEstimator(rng_in, seed_in, data_in, new ExactLikelihoodEstimator(rng_in, seed_in, data_in, own, true),
                                      tsmc_own_power, s_variable, false)};
    for (AnnealedLikelihoodEstimator *factor : bridge_factors) {
      factor->set_skip_at_zero(true);
      factor->set_power_point_variables({tsmc_from_name, tsmc_reversed_name}); // (U7 item 10: the particle's transition)
      plan.appended_factors.push_back(likelihood_estimators.size());
      full_index_vector.push_back(likelihood_estimators.size());
      without_cancelled_index_vector.push_back(likelihood_estimators.size());
      likelihood_estimators.push_back(factor);
    }
  }

  // (dev/algorithms/conditional-smc.md B4c) for each conditional_smc(u) on u
  // in the model: u's own log density given the rest, with power 1 - t, t
  // its sampler's variable; a factor of the model too, where t is absent and
  // its power is 0 (not evaluated), so the moves' factor indices include it
  // and the sampler can run the cycle's own moves
  if (model.contains("conditional_own") && !model["conditional_own"].is_null()) {
    const RecipeValue &owns = model["conditional_own"];
    for (size_t j = 0; j < owns.size(); ++j) {
      const RecipeValue &own = owns[j];
      AnnealedLikelihoodEstimator *own_factor = new AnnealedLikelihoodEstimator(
          rng_in, seed_in, data_in,
          new ExactLikelihoodEstimator(rng_in, seed_in, data_in, own["log_own"].function_pointer<EvaluateLogDistributionPtr>(), false),
          jump_start_power, conditional_power_variable(own["variable"].as_string()), false);
      own_factor->set_skip_at_zero(true);
      plan.appended_factors.push_back(likelihood_estimators.size());
      full_index_vector.push_back(likelihood_estimators.size());
      without_cancelled_index_vector.push_back(likelihood_estimators.size());
      likelihood_estimators.push_back(own_factor);
    }
  }

  // (X) the level set: the objective's factors (duplicated) inside one
  // level-set factor, which replaces the likelihood factors in the target
  // (the priors stay, as its base measure; for objective = posterior they are
  // also in the sum)
  if (plan.level_set) {
    std::vector<LikelihoodEstimator *> objective;
    std::set<size_t> likelihood_positions(without_priors_index_vector.begin(), without_priors_index_vector.end());
    for (size_t position : without_priors_index_vector)
      objective.push_back(likelihood_estimators[position]->duplicate());
    if (plan.level_set_objective == "posterior")
      for (size_t position : prior_positions)
        objective.push_back(likelihood_estimators[position]->duplicate());
    if (objective.empty())
      ilike::stop("sequence = level_set(…): the model has no factors in the objective.");
    auto drop = [&](std::vector<size_t> &index) {
      std::vector<size_t> kept;
      for (size_t k : index)
        if (!likelihood_positions.count(k))
          kept.push_back(k);
      index = kept;
    };
    drop(full_index_vector);
    drop(without_cancelled_index_vector);
    plan.appended_factors.push_back(likelihood_estimators.size());
    full_index_vector.push_back(likelihood_estimators.size());
    without_cancelled_index_vector.push_back(likelihood_estimators.size());
    likelihood_estimators.push_back(new LevelSetLikelihoodEstimator(rng_in, seed_in, data_in, objective, plan.level_set_variable));
  }

  // (G) objective = posterior or whole_posterior with the priors cancelling:
  // each prior again, raised to its excess power (in the weights and the
  // moves)
  if (plan.add_prior_excess_factors) {
    PowerFunctionPtr excess = (plan.annealing_objective == "whole_posterior") ? annealing_excess_power_whole
                                                                             : annealing_excess_power_above_one;
    for (size_t position : prior_positions) {
      plan.appended_factors.push_back(likelihood_estimators.size());
      full_index_vector.push_back(likelihood_estimators.size());
      without_cancelled_index_vector.push_back(likelihood_estimators.size());
      // (not skipped at power 0: SMC's reweighting along the annealing reads
      // the inner value kept from the first evaluation, which a skip would
      // leave unset; a prior's evaluation is cheap)
      likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(
          rng_in, seed_in, data_in, likelihood_estimators[position]->duplicate(), excess, annealing_variable, false));
    }
  }

  if (plan.add_proposal_path_factor) {
    // (dev/algorithms/smc.md MIS-2) annealing from a mixture: the path
    // starts at psi(x) = sum_j c_j q_j(x), which needs the balance heuristic;
    // the others' weights read the component that drew the point, so they
    // are not a density of the point alone (MIS-3: the path on the
    // component and the point together)
    // (MIS-3) with the label named, the path on the pair (x, l) instead
    // (Medina-Aguayo & Everitt, section 3): it starts at the pair's density
    // c_l q_l(x) (the mixture's extended mode) and ends at gamma(x) nu_l(x),
    // nu_l = omega_l the heuristic's share, a factor appended here and
    // annealed with the model's. Any heuristic gives sum_l nu_l = 1, so the
    // end's normalising constant is Z. Moves keep l, so each particle's moves
    // target its own component's conditional, eta(x | l).
    MixtureProposalKernel *mixture = dynamic_cast<MixtureProposalKernel *>(proposal_in);
    const bool extended = (mixture != NULL) && mixture->extended_path_requested();
    if ((mixture != NULL) && !extended && !mixture->density_of_x_alone())
      ilike::stop("Annealing from proposal = mixture(…) needs heuristic = balance (the default) without groups: the other heuristics, "
           "and groups, weight a point by the component that drew it, which is not a density of the point that the path could start from. "
           "Or name the label (label = …), for the path on the point and its component together.");
    if (extended && (plan.clamp_proposal_path || reversed_path || tsmc))
      ilike::stop("mixture(…, label = …): the path on the point and its component is written for an annealing from the mixture to the target "
           "(not with this sequence).");
    plan.appended_factors.push_back(likelihood_estimators.size());
    full_index_vector.push_back(likelihood_estimators.size());
    without_cancelled_index_vector.push_back(likelihood_estimators.size());

    ExactLikelihoodEstimator *proposal_for_evaluation =
        new ExactLikelihoodEstimator(rng_in, seed_in, data_in, proposal_in,
                                     true);
    likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(
        rng_in, seed_in, data_in, proposal_for_evaluation, second_power,
        annealing_variable, false));

    if (extended) {
      mixture->set_extended(true);
      plan.appended_factors.push_back(likelihood_estimators.size());
      full_index_vector.push_back(likelihood_estimators.size());
      without_cancelled_index_vector.push_back(likelihood_estimators.size());
      likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(
          rng_in, seed_in, data_in,
          new ExactLikelihoodEstimator(rng_in, seed_in, data_in, new BalanceHeuristicFactor(mixture), true),
          path_power, annealing_variable, false));
    }
  }

  // (dev/algorithms/active-subspaces.md AS7, AS13) the points T of a subspace
  // (adaptive or prior AS-SMC, AS-MH): the
  // prior's correction -(N - 1) log p_a(a) in the subspace's current basis,
  // a prior term appended to every move's factors (not the weights, which it
  // would leave unchanged, nor the basis estimate); only when an SMC's or
  // MCMC's subspaces are being built
  if (model.contains("subspace_points") && !model["subspace_points"].is_null()) {
    const RecipeValue &list = model["subspace_points"];
    for (size_t k = 0; k < list.size(); ++k) {
      std::shared_ptr<SubspaceBasis> basis = find_building_subspace_if_any(list[k]["subspace"].as_string());
      if (!basis)
        continue;
      plan.appended_factors.push_back(likelihood_estimators.size());
      full_index_vector.push_back(likelihood_estimators.size());
      likelihood_estimators.push_back(new ExactLikelihoodEstimator(rng_in, seed_in, data_in,
          new SubspacePointsPriorFactor(basis, list[k]["variable"].as_string()), true));
    }
  }

  // (DC-a) a divide-and-conquer node's target: each plate restricted to the
  // terms whole at the node, a second copy of it with the node's own terms
  // annealed in, the factors that are not plates the root's, and the
  // distributions annealed out or kept whole
  if (dc_node != NULL) {
    if (!model.contains("factor"))
      ilike::stop("SMC with tree = …: internal error in a node's factors.");
    const RecipeValue &factors = model["factor"];
    const size_t n_model = factors.size();
    if ((likelihood_estimators.size() != n_model) || (dc_node->whole_terms.size() != n_model) ||
        (dc_node->new_terms.size() != n_model))
      ilike::stop("SMC with tree = …: internal error in a node's factors.");
    auto append = [&](LikelihoodEstimator *estimator) {
      plan.appended_factors.push_back(likelihood_estimators.size());
      full_index_vector.push_back(likelihood_estimators.size());
      without_cancelled_index_vector.push_back(likelihood_estimators.size());
      likelihood_estimators.push_back(estimator);
    };
    for (size_t i = 0; i < n_model; ++i) {
      PlateLikelihoodEstimator *plate = dynamic_cast<PlateLikelihoodEstimator *>(likelihood_estimators[i]);
      if (plate != NULL) {
        plate->set_term_subset(dc_node->whole_terms[i]);
        if (!dc_node->new_terms[i].empty()) {
          PlateLikelihoodEstimator *own = dynamic_cast<PlateLikelihoodEstimator *>(
              make_model_statement_estimator(factors[i], model, rng_in, seed_in, data_in, true));
          if (own == NULL)
            ilike::stop("SMC with tree = …: internal error in a node's factors.");
          own->set_term_subset(dc_node->new_terms[i]);
          append(new AnnealedLikelihoodEstimator(rng_in, seed_in, data_in, own, annealing_power,
                                                 dc_node->power_variable, false));
        }
      } else if (dc_node->root) {
        likelihood_estimators[i] = new AnnealedLikelihoodEstimator(rng_in, seed_in, data_in, likelihood_estimators[i],
                                                                   annealing_power, dc_node->power_variable, false);
      } else {
        AnnealedLikelihoodEstimator *absent = new AnnealedLikelihoodEstimator(rng_in, seed_in, data_in, likelihood_estimators[i],
                                                                              0.0, false);
        absent->set_skip_at_zero(true);
        likelihood_estimators[i] = absent;
      }
    }
    for (const std::shared_ptr<DistributionFactor> &factor : dc_node->whole)
      append(new ExactLikelihoodEstimator(rng_in, seed_in, data_in, factor->distribution_factor_duplicate(), true));
    for (const std::shared_ptr<DistributionFactor> &factor : dc_node->annealed_in)
      append(new AnnealedLikelihoodEstimator(rng_in, seed_in, data_in,
                                             new ExactLikelihoodEstimator(rng_in, seed_in, data_in, factor->distribution_factor_duplicate(), true),
                                             annealing_power, dc_node->power_variable, false));
    for (const std::shared_ptr<DistributionFactor> &factor : dc_node->annealed_out)
      append(new AnnealedLikelihoodEstimator(rng_in, seed_in, data_in,
                                             new ExactLikelihoodEstimator(rng_in, seed_in, data_in, factor->distribution_factor_duplicate(), true),
                                             annealing_one_minus_power, dc_node->power_variable, false));
  }

  full_index = new VectorIndex(full_index_vector);
  without_cancelled_index = new VectorIndex(without_cancelled_index_vector);
  without_priors_index = new VectorIndex(without_priors_index_vector);

  return likelihood_estimators;

}

// The factors that a Kalman or ensemble Kalman method would leave out: every
// factor of the target is used, drawn from, or refused here. used[i]: a
// measurement of the update. chosen: likelihood = [...] names the factors, so
// those it does not name are left out on purpose.
static void refuse_factors_left_out(const RecipeValue &model, const std::vector<bool> &used,
                                    const std::vector<size_t> &chosen, const std::string &can_use)
{
  const RecipeValue &factors = model["factor"];
  std::vector<std::string> names;
  if (model.contains("factor_names") && model["factor_names"].is_string())
    names = model["factor_names"].as_strings();
  for (size_t i = 0; i < factors.size(); ++i)
  {
    if (used[i] || !factors[i].is_list())
      continue;
    const RecipeValue &factor = factors[i];
    if (!chosen.empty() && (std::find(chosen.begin(), chosen.end(), i) == chosen.end()))
      continue;
    // the priors that are drawn from; a surrogate, which is not in the target;
    // the data's density given a latent Gaussian measurement, which the
    // ensemble filter evaluates
    if (factor.contains("prior") || factor.contains("simulate_prior") || factor.contains("simulate_prior_given") ||
        factor.contains("drawn_by_model_prior") || factor.contains("surrogate") || factor.contains("latent_measurement"))
      continue;
    const std::string name = ((i < names.size()) && !names[i].empty()) ? names[i] : std::to_string(i + 1);
    if (factor.contains("evaluate_log_prior"))
      ilike::stop("The factor " + name + " is a prior given by its log density alone. This method draws from the prior and has no weights, so it "
           "would leave the factor out. Give it with a simulator, or use an algorithm with weights (SMC, or PF for a state-space model).");
    ilike::stop("The factor " + name + " cannot be used by this method, which would leave it out of the likelihood: it uses only " + can_use + ".");
  }
}

std::vector<KalmanUpdater *> get_kalman_updaters(const RecipeValue &model,
                                                 const RecipeValue &model_parameters) {
  std::vector<KalmanUpdater *> updaters;
  std::vector<bool> used;

  if (model.contains("factor")) {
    RecipeValue factors = model["factor"];
    used.assign(factors.size(), false);

    for (size_t i = 0; i < factors.size(); ++i) {

      if ((factors[i]).is_list()) {
        RecipeValue current_factor = factors[i];

        if (is_linear_gaussian_data_model(current_factor)) {
          LinearGaussianSpec lg = get_linear_gaussian_data_model(current_factor, model_parameters);
          size_t type = lg.is_function ? 2 : 1;
          used[i] = true;

          if (type == 1) {
            updaters.push_back(new ExactKalmanUpdater(
                lg.state_variable_string,
                lg.variable,
                lg.matrix,
                lg.covariance));
          } else if (type == 2) {
            updaters.push_back(new ExactKalmanUpdater(
                lg.state_variable_string,
                lg.variable,
                lg.matrix_function,
                lg.covariance_function));
          } else {
            ilike::stop("linear_gaussian specificiation is invalid.");
          }
        } else if (current_factor.contains(
                       "nonlinear_gaussian_data_covariance")) {
          ilike::stop("Unscented Kalman filter not yet supported.");

        }
      } else {
        ilike::stop("Error in factors section of model file.");
      }
    }
  } else {
    ilike::stop("No factors found in model file.");
  }

  if (updaters.size() == 0)
    ilike::stop("Valid Kalman updater not found.");
  refuse_factors_left_out(model, used, std::vector<size_t>(), "linear_gaussian(...) measurements");
  return updaters;
}

KalmanPredictor *get_kalman_predictor(const RecipeValue &model,
                                      const RecipeValue &model_parameters) {

  if (model.contains("transition_model")) {
    RecipeValue factors = model["transition_model"];

    for (size_t i = 0; i < factors.size(); ++i) {

      if ((factors[i]).is_list()) {
        RecipeValue current_factor = factors[i];

        if (is_linear_gaussian_transition_model(current_factor)) {
          LinearGaussianSpec lg = get_linear_gaussian_transition_model(
              current_factor, model_parameters, false);
          if (!lg.is_function) {
            return new ExactKalmanPredictor(lg.matrix, lg.covariance);
          } else {
            return new ExactKalmanPredictor(lg.matrix_function,
                                            lg.covariance_function);
          }
        } else if (current_factor.contains(
                       "nonlinear_gaussian_transition_covariance")) {
          ilike::stop("Unscented Kalman filter not yet supported.");

        }
      } else {
        ilike::stop("Error in transition_models section of model file.");
      }
    }
  } else {
    ilike::stop("No transition_models found in model file.");
  }

  for (size_t i = 0; i < model["transition_model"].size(); ++i)
    if (model["transition_model"][i].contains("sde"))
      ilike::stop("The Kalman filter needs a linear Gaussian transition, transition x = linear_gaussian(...); here the state follows an sde(...). "
           "Use the particle filter or the ensemble Kalman filter, or, for a linear equation, write its exact transition as linear_gaussian(...).");
  ilike::stop("The Kalman filter needs a linear Gaussian transition, transition x = linear_gaussian(...); this model's is of another kind.");
}

// (QM-6) early rejection in ensemble MCMC: a Gaussian data model whose noise
// covariance is constant, numbers, or an expression (which reads parameters
// only) has a density bound known before the filter's run
static void mark_noise_bound(MeasurementCovarianceEstimator* estimator, const RecipeValue &factor,
                             const std::string &prefix, size_t type)
{
  DirectGaussianMeasurementCovarianceEstimator* direct = dynamic_cast<DirectGaussianMeasurementCovarianceEstimator*>(estimator);
  if (direct == NULL)
    return;
  if ((type == 1) || factor.contains(prefix + "_covariance_numeric") || factor.contains(prefix + "_covariance_parameters_only"))
    direct->set_noise_reads_parameters_only();
}

// (C269, PMMH P1) a transition's reads = [...] (what its matrix and covariance
// functions read): never the state variable nor the time index's variables
static std::vector<std::string> transition_declared_reads(const RecipeValue &model, const RecipeValue &model_parameters,
                                                          const RecipeValue &factor, const std::string &key,
                                                          const std::string &state_variable)
{
  std::vector<std::string> reads;
  if (!factor.contains(key))
    return reads;
  reads = factor[key].as_strings();
  std::set<std::string> forbidden;
  forbidden.insert(state_variable);
  if (model.contains("method"))
  {
    RecipeValue methods = model["method"];
    for (size_t i = 0; i < methods.size(); ++i)
      if (methods[i].contains("ssm"))
      {
        RecipeValue ssm = get_ssm_info(model, model_parameters);
        forbidden.insert(ssm[0].as_string()); // (the index)
        forbidden.insert(ssm[3].as_string()); // (the time)
        forbidden.insert(ssm[5].as_string()); // (the time difference)
        break;
      }
  }
  // (C376) reads filled in from the matrix and covariance written as
  // expressions: one reading a time index's variable changes within a run, so
  // there is no cache (allowed, the owner's decision)
  if (factor.contains(key + "_automatic"))
  {
    for (const std::string &name : reads)
      if (forbidden.count(name))
        return std::vector<std::string>();
    return reads;
  }
  for (const std::string &name : reads)
    if (forbidden.count(name))
      ilike::stop("a transition's reads = [...] may name only parameters, not the state (" + state_variable +
           ") or the time index's variables: " + name + " is one of them (its value changes within a filter run).");
  return reads;
}

ProposalKernel *get_transition_proposal(const RecipeValue &model,
                                        const RecipeValue &model_parameters) {

  if (model.contains("transition_proposal")) {
    RecipeValue factors = model["transition_proposal"];

    for (size_t i = 0; i < factors.size(); ++i) {

      if ((factors[i]).is_list()) {
        RecipeValue current_factor = factors[i];

        if (current_factor.contains(
                "linear_gaussian_transition_covariance")) {
          if (!current_factor.contains(
                  "linear_gaussian_transition_matrix")) {
            ilike::stop("linear_gaussian must contain both matrix and covariance.");
          }

          if (!current_factor.contains("type")) {
            ilike::stop("linear_gaussian must contain a type.");
          }

          if (!current_factor.contains(
                  "linear_gaussian_transition_variable")) {
            ilike::stop("linear_gaussian must contain "
                 "linear_gaussian_transition_variable.");
          }

          RecipeValue linear_gaussian_transition_matrix_value =
              current_factor["linear_gaussian_transition_matrix"];
          RecipeValue linear_gaussian_transition_covariance_value =
              current_factor["linear_gaussian_transition_covariance"];
          RecipeValue linear_gaussian_transition_variable_value =
              current_factor["linear_gaussian_transition_variable"];

          size_t type = current_factor["type"];
          ProposalKernel *proposal;
          if (type == 1) {
            proposal = new LinearGaussianNoiseProposalKernel(
                (linear_gaussian_transition_variable_value).function_pointer<StringPtr>()(),
                (linear_gaussian_transition_variable_value).function_pointer<StringPtr>()(),
                (linear_gaussian_transition_matrix_value).function_pointer<GetNoParamsMatrixPtr>()(),
                (linear_gaussian_transition_covariance_value).function_pointer<GetNoParamsMatrixPtr>()());
          } else if (type == 2) {
            LinearGaussianNoiseFunctionProposalKernel *kernel = new LinearGaussianNoiseFunctionProposalKernel(
                (linear_gaussian_transition_variable_value).function_pointer<StringPtr>()(),
                (linear_gaussian_transition_variable_value).function_pointer<StringPtr>()(),
                (linear_gaussian_transition_matrix_value).function_pointer<GetMatrixPtr>(),
                (linear_gaussian_transition_covariance_value).function_pointer<GetMatrixPtr>());
            // (C269, PMMH P1) a constant covariance beside a matrix function
            if (current_factor.contains("linear_gaussian_transition_covariance_constant") &&
                current_factor["linear_gaussian_transition_covariance_constant"].as_bool())
              kernel->set_covariance_constant();
            kernel->set_declared_reads(transition_declared_reads(model, model_parameters, current_factor,
                                                                 "linear_gaussian_transition_reads", (linear_gaussian_transition_variable_value).function_pointer<StringPtr>()()));
            proposal = kernel;
          } else {
            ilike::stop("linear_gaussian_transition specificiation is invalid.");
          }

          attach_gaussian_vjps(proposal, current_factor); // (C375)

          return proposal;
        } else if (current_factor.contains(
                       "nonlinear_gaussian_transition_covariance")) {

          if (!current_factor.contains(
                  "nonlinear_gaussian_transition_function")) {
            ilike::stop("nonlinear_gaussian_transition must contain both function and "
                 "covariance.");
          }

          if (!current_factor.contains("type")) {
            ilike::stop("nonlinear_gaussian_transition must contain a type.");
          }

          if (!current_factor.contains(
                  "nonlinear_gaussian_transition_variable")) {
            ilike::stop("nonlinear_gaussian_transition must contain "
                 "nonlinear_gaussian_transition_variable.");
          }

          RecipeValue nonlinear_gaussian_transition_function_value =
              current_factor["nonlinear_gaussian_transition_function"];
          RecipeValue nonlinear_gaussian_transition_covariance_value =
              current_factor["nonlinear_gaussian_transition_covariance"];
          RecipeValue nonlinear_gaussian_transition_variable_value =
              current_factor["nonlinear_gaussian_transition_variable"];
          size_t type = current_factor["type"];
          ProposalKernel *proposal;
          if (type == 1) {
            proposal = new NonLinearGaussianNoiseProposalKernel(
                (nonlinear_gaussian_transition_variable_value).function_pointer<StringPtr>()(),
                std::make_shared<Transform>((nonlinear_gaussian_transition_function_value).function_pointer<TransformPtr>()),
                (nonlinear_gaussian_transition_covariance_value).function_pointer<GetNoParamsMatrixPtr>()());
          } else if (type == 2) {
            NonLinearGaussianNoiseFunctionProposalKernel *kernel = new NonLinearGaussianNoiseFunctionProposalKernel(
                (nonlinear_gaussian_transition_variable_value).function_pointer<StringPtr>()(),
                std::make_shared<Transform>((nonlinear_gaussian_transition_function_value).function_pointer<TransformPtr>()),
                (nonlinear_gaussian_transition_covariance_value).function_pointer<GetMatrixPtr>());
            // (C269, PMMH P1) a constant covariance beside a function
            if (current_factor.contains("nonlinear_gaussian_transition_covariance_constant") &&
                current_factor["nonlinear_gaussian_transition_covariance_constant"].as_bool())
              kernel->set_covariance_constant();
            kernel->set_declared_reads(transition_declared_reads(model, model_parameters, current_factor,
                                                                 "nonlinear_gaussian_transition_reads", (nonlinear_gaussian_transition_variable_value).function_pointer<StringPtr>()()));
            proposal = kernel;
          } else {
            ilike::stop("nonlinear_gaussian_transition specificiation is invalid.");
          }

          attach_gaussian_vjps(proposal, current_factor); // (C375)

          return proposal;
        } else if (current_factor.contains("transition_proposal")) {

          if ((current_factor["transition_proposal"]).is_list()) {

            RecipeValue current_transition_proposal =
                current_factor["transition_proposal"];
            if (current_transition_proposal.contains("type") &&
                current_transition_proposal.contains("variables")) {
              return make_builtin_symmetric_proposal(current_transition_proposal, BuiltinRole::TransitionProposal, model_parameters);
            } else {
              ilike::stop("Missing information in transition model section of model "
                   "file.");
            }
          } else {
            ilike::stop("Error in factors section of model file.");
          }
        } else if (current_factor.contains(
                       "simulate_transition_proposal")) {
          RecipeValue simulate_transition_proposal_value =
              current_factor["simulate_transition_proposal"];

          if (current_factor.contains(
                  "evaluate_log_transition_proposal")) {
            RecipeValue evaluate_log_transition_proposal_value =
                current_factor["evaluate_log_transition_proposal"];
            return new CustomGuidedNoParamsProposalKernel(
                (simulate_transition_proposal_value).function_pointer<SimulateGuidedNoParamsMCMCProposalPtr>(),
                (evaluate_log_transition_proposal_value).function_pointer<EvaluateLogGuidedNoParamsMCMCProposalPtr>());
          } else {
            return new CustomGuidedNoParamsProposalKernel(
                (simulate_transition_proposal_value).function_pointer<SimulateGuidedNoParamsMCMCProposalPtr>());
          }
        }
      } else {
        ilike::stop("Error in transition_proposals section of model file.");
      }
    }
  } else {
    return NULL;
  }

  ilike::stop("No valid transition proposal found.");
}

// one transition statement's kernel (the statement's entry of the recipe)
static ProposalKernel *make_transition_kernel(const RecipeValue &model,
                                              const RecipeValue &model_parameters,
                                              const RecipeValue &current_factor) {

    if (current_factor.contains("sde")) {
      // (SD1, dev/algorithms/state-space.md) x ~ sde(…), stepped by the
      // algorithm's scheme = … (default lie_trotter()); the step h is the
      // ssm's time difference
      RecipeValue sde = current_factor["sde"];
      SDEKernel::Scheme scheme = SDEKernel::Scheme::lie_trotter;
      size_t flow_steps = 10;
      double tolerance = 0.0, absolute_tolerance = 0.0; // (OD5, OD6)
      bool stiff = false;                               // (C3420)
      if (model.contains("scheme")) {
        BuiltinArguments a = bind_builtin(model["scheme"]["builtin"], BuiltinRole::SDEScheme, model_parameters);
        if (a.builtin() == "euler_maruyama")
          scheme = SDEKernel::Scheme::euler_maruyama;
        else if (a.builtin() == "strang") {
          scheme = SDEKernel::Scheme::strang;
          flow_steps = size_t(a.integer("flow_steps"));
        } else if (a.builtin() == "lie_trotter") {
          flow_steps = size_t(a.integer("flow_steps"));
          stiff = a.logical("stiff");
          tolerance = absolute_tolerance = a.real("flow_tolerance");
          if (stiff && (tolerance == 0.0))
            tolerance = absolute_tolerance = 1e-6;
        } else if (a.builtin() == "linear_noise") {
          scheme = SDEKernel::Scheme::linear_noise;
          tolerance = a.real("tolerance");
          absolute_tolerance = a.real("absolute_tolerance");
          stiff = a.logical("stiff");
        }
        else
          ilike::stop("scheme: the built-in " + a.builtin() + " is not built here (internal error).");
      }
      RecipeValue info = get_ssm_info(model, model_parameters);
      // (SD3) [y, u] ~ sde(…): the stacked variables, the observed ones
      std::vector<std::string> variables = sde.contains("variables") ? sde["variables"].as_strings()
                                           : std::vector<std::string>(1, current_factor["transition_variable"].as_string());
      std::vector<std::string> observed = sde.contains("observed") ? sde["observed"].as_strings() : std::vector<std::string>();
      SDEKernel *kernel = new SDEKernel(variables, observed, info[5].as_string(), scheme);
      if (sde.contains("linear"))
        kernel->set_linear(sde["linear"].as_matrix());
      if (sde.contains("linear_function"))
        kernel->set_linear(sde["linear_function"].function_pointer<SDEMatrixPtr>());
      if (sde.contains("diffusion"))
        kernel->set_diffusion(sde["diffusion"].as_matrix());
      if (sde.contains("diffusion_function"))
        kernel->set_diffusion(sde["diffusion_function"].function_pointer<SDEMatrixPtr>());
      if (sde.contains("nonlinear"))
        kernel->set_drift(sde["nonlinear"].function_pointer<SDEDriftPtr>());
      if (sde.contains("drift")) // (OD5) the whole drift
        kernel->set_whole_drift(sde["drift"].function_pointer<SDEDriftPtr>());
      if (sde.contains("jacobian"))
        kernel->set_jacobian(sde["jacobian"].function_pointer<SDEJacobianPtr>(), sde["reads_state"].as_matrix());
      // (FN1) each may be one function or a list, one per variable
      if (sde.contains("flow"))
      {
        if (sde["flow"].is_list())
        {
          std::vector<SDEFlowPtr> f;
          for (size_t j = 0; j < sde["flow"].size(); ++j)
            f.push_back(sde["flow"][j].function_pointer<SDEFlowPtr>());
          kernel->set_flows(f);
        }
        else
          kernel->set_flow(sde["flow"].function_pointer<SDEFlowPtr>());
      }
      if (sde.contains("inverse_flow"))
      {
        if (sde["inverse_flow"].is_list())
        {
          std::vector<SDEFlowPtr> f;
          for (size_t j = 0; j < sde["inverse_flow"].size(); ++j)
            f.push_back(sde["inverse_flow"][j].function_pointer<SDEFlowPtr>());
          kernel->set_inverse_flows(f);
        }
        else
          kernel->set_inverse_flow(sde["inverse_flow"].function_pointer<SDEFlowPtr>());
      }
      if (sde.contains("log_jacobian"))
      {
        if (sde["log_jacobian"].is_list())
        {
          std::vector<SDELogJacobianPtr> f;
          for (size_t j = 0; j < sde["log_jacobian"].size(); ++j)
            f.push_back(sde["log_jacobian"][j].function_pointer<SDELogJacobianPtr>());
          kernel->set_log_jacobians(f);
        }
        else
          kernel->set_log_jacobian(sde["log_jacobian"].function_pointer<SDELogJacobianPtr>());
      }
      kernel->set_flow_steps(flow_steps);
      kernel->set_tolerances(tolerance, absolute_tolerance);
      kernel->set_stiff(stiff);
      kernel->check();
      return kernel;
    }

    // (FS1, dev/algorithms/state-space.md FS) transition x = categorical(matrix = P):
    // a state with the values 1..K, its next value drawn from row x of P
    if (current_factor.contains("categorical_transition_matrix")) {
      if (!current_factor.contains("transition_variable"))
        ilike::stop("categorical(matrix = P): the transition's variable is missing (internal error).");
      CategoricalTransitionKernel *kernel = new CategoricalTransitionKernel(
          current_factor["transition_variable"].as_string(),
          current_factor["categorical_transition_matrix"].function_pointer<GetMatrixPtr>());
      if (current_factor.contains("categorical_transition_matrix_vjp"))
        kernel->set_vjp(current_factor["categorical_transition_matrix_vjp"].function_pointer<MatrixVJPPtr>());
      if (current_factor.contains("categorical_transition_matrix_numeric"))
        kernel->set_numeric(true);
      // (FS7) its second derivatives, for the Hessian of forward(inner)
      if (current_factor.contains("categorical_transition_matrix_hvp"))
        kernel->set_hvp(current_factor["categorical_transition_matrix_hvp"].function_pointer<MatrixHVPPtr>());
      return kernel;
    }

    if (is_linear_gaussian_transition_model(current_factor)) {
      LinearGaussianSpec lg = get_linear_gaussian_transition_model(
          current_factor, model_parameters, true);
      ProposalKernel *proposal;
      // (ST1) state = [x, v]: what the matrix multiplies, stacked (default: the own variable)
      std::vector<std::string> multiplied = current_factor.contains("transition_state")
                                            ? current_factor["transition_state"].as_strings()
                                            : std::vector<std::string>(1, lg.variable);
      if (!lg.is_function) {
        proposal = new LinearGaussianNoiseProposalKernel(
            lg.variable, multiplied, lg.matrix, lg.covariance);
      } else {
        LinearGaussianNoiseFunctionProposalKernel *kernel = new LinearGaussianNoiseFunctionProposalKernel(
            lg.variable, multiplied, lg.matrix_function,
            lg.covariance_function);
        // (C269, PMMH P1) a constant covariance beside a matrix function
        if (current_factor.contains("linear_gaussian_transition_covariance_constant") &&
            current_factor["linear_gaussian_transition_covariance_constant"].as_bool())
          kernel->set_covariance_constant();
        kernel->set_declared_reads(transition_declared_reads(model, model_parameters, current_factor,
                                                             "linear_gaussian_transition_reads", lg.variable));
        proposal = kernel;
      }

      attach_gaussian_vjps(proposal, current_factor); // (C375)

      return proposal;
    } else if (current_factor.contains(
                   "nonlinear_gaussian_transition_covariance")) {

      if (!current_factor.contains(
              "nonlinear_gaussian_transition_function")) {
        ilike::stop("nonlinear_gaussian_transition must contain both function and "
             "covariance.");
      }

      if (!current_factor.contains("type")) {
        ilike::stop("nonlinear_gaussian_transition must contain a type.");
      }

      if (!current_factor.contains(
              "nonlinear_gaussian_transition_variable")) {
        ilike::stop("nonlinear_gaussian_transition must contain "
             "nonlinear_gaussian_transition_variable.");
      }

      RecipeValue nonlinear_gaussian_transition_function_value =
          current_factor["nonlinear_gaussian_transition_function"];
      RecipeValue nonlinear_gaussian_transition_covariance_value =
          current_factor["nonlinear_gaussian_transition_covariance"];
      RecipeValue nonlinear_gaussian_transition_variable_value =
          current_factor["nonlinear_gaussian_transition_variable"];
      size_t type = current_factor["type"];
      ProposalKernel *proposal;
      if (type == 1) {
        proposal = new NonLinearGaussianNoiseProposalKernel(
            (nonlinear_gaussian_transition_variable_value).function_pointer<StringPtr>()(),
            std::make_shared<Transform>((nonlinear_gaussian_transition_function_value).function_pointer<TransformPtr>()),
            (nonlinear_gaussian_transition_covariance_value).function_pointer<GetNoParamsMatrixPtr>()());
      } else if (type == 2) {
        NonLinearGaussianNoiseFunctionProposalKernel *kernel = new NonLinearGaussianNoiseFunctionProposalKernel(
            (nonlinear_gaussian_transition_variable_value).function_pointer<StringPtr>()(),
            std::make_shared<Transform>((nonlinear_gaussian_transition_function_value).function_pointer<TransformPtr>()),
            (nonlinear_gaussian_transition_covariance_value).function_pointer<GetMatrixPtr>());
        // (C269, PMMH P1) a constant covariance beside a function
        if (current_factor.contains("nonlinear_gaussian_transition_covariance_constant") &&
            current_factor["nonlinear_gaussian_transition_covariance_constant"].as_bool())
          kernel->set_covariance_constant();
        kernel->set_declared_reads(transition_declared_reads(model, model_parameters, current_factor,
                                                             "nonlinear_gaussian_transition_reads", (nonlinear_gaussian_transition_variable_value).function_pointer<StringPtr>()()));
        proposal = kernel;
      } else {
        ilike::stop("nonlinear_gaussian_transition specificiation is invalid.");
      }

      attach_gaussian_vjps(proposal, current_factor); // (C375)

      return proposal;
    } else if (current_factor.contains("transition_model")) {
      if ((current_factor["transition_model"]).is_list()) {

        RecipeValue current_transition_model = current_factor["transition_model"];
        if (current_transition_model.contains("type") &&
            current_transition_model.contains("variables")) {
          return make_builtin_symmetric_proposal(current_transition_model, BuiltinRole::TransitionModel, model_parameters);
        } else {
          ilike::stop("Missing information in transition model section of model "
               "file.");
        }
      } else {
        ilike::stop("Error in factors section of model file.");
      }
    } else if (current_factor.contains(
                   "simulate_transition_model")) {
      RecipeValue simulate_transition_model_value =
          current_factor["simulate_transition_model"];

      if (current_factor.contains(
              "evaluate_log_transition_model")) {
        RecipeValue evaluate_log_transition_model_value =
            current_factor["evaluate_log_transition_model"];
        CustomNoParamsProposalKernel *kernel = new CustomNoParamsProposalKernel(
            (simulate_transition_model_value).function_pointer<SimulateNoParamsMCMCProposalPtr>(),
            (evaluate_log_transition_model_value).function_pointer<EvaluateLogNoParamsMCMCProposalPtr>());
        // (C375) its gradient in a parameter it reads (density(…, gradient = …))
        if (current_factor.contains("evaluate_gradient_log_transition_model"))
          kernel->set_parameter_gradient(current_factor["evaluate_gradient_log_transition_model"]
                                             .function_pointer<EvaluateGradientLogNoParamsMCMCProposalPtr>());
        // (FS15) and its second derivatives (generated for statements)
        if (current_factor.contains("evaluate_second_gradient_log_transition_model"))
          kernel->set_parameter_hessian(current_factor["evaluate_second_gradient_log_transition_model"]
                                            .function_pointer<EvaluateHessianLogNoParamsMCMCProposalPtr>());
        return kernel;
      } else {
        return new CustomNoParamsProposalKernel(
            (simulate_transition_model_value).function_pointer<SimulateNoParamsMCMCProposalPtr>());
      }
    }
  ilike::stop("No valid transition model found.");
}

// the transition model: one statement's kernel, or (dev/algorithms/state-space.md
// ST1) several statements' kernels in a CompositeProposalKernel, each drawing
// its variable from the previous state and the new values of its given
// variables (the lowering put the statements in an order respecting given)
ProposalKernel *get_transition_model(const RecipeValue &model,
                                     const RecipeValue &model_parameters) {
  if (!model.contains("transition_model"))
    ilike::stop("No transition_models found in model file.");
  RecipeValue factors = model["transition_model"];
  std::vector<ProposalKernel*> kernels;
  std::vector<std::string> variables;
  std::vector<std::vector<std::string>> given;
  for (size_t i = 0; i < factors.size(); ++i) {
    if (!(factors[i]).is_list())
      ilike::stop("Error in transition_models section of model file.");
    RecipeValue current_factor = factors[i];
    kernels.push_back(make_transition_kernel(model, model_parameters, current_factor));
    variables.push_back(current_factor.contains("transition_variable") ? current_factor["transition_variable"].as_string() : std::string());
    given.push_back(current_factor.contains("transition_given") ? current_factor["transition_given"].as_strings() : std::vector<std::string>());
  }
  if (kernels.empty())
    ilike::stop("No valid transition model found.");
  if (kernels.size() == 1)
    return kernels[0];
  for (const std::string &v : variables)
    if (v.empty())
      ilike::stop("Several transition models need the variable of each (write the model in the ilike language).");
  return new CompositeProposalKernel(kernels, variables, given);
}

void get_gaussian_prior_moments(const RecipeValue &model, const RecipeValue &model_parameters,
                                Parameters &means, Parameters &covariances,
                                std::vector<std::string> &log_variables) {
  const std::string requirement =
      "MFDS requires a Gaussian prior on every parameter, or a log-normal one (the exp of a Gaussian): "
      "theta ~ norm(mean, sd), mvnorm(mean, covariance), lnorm(meanlog, sdlog) or "
      "mvlnorm(meanlog, covlog), with arguments that do not depend on parameters.";
  if (!model.contains("factor"))
    ilike::stop(requirement + " No prior was found.");
  RecipeValue factors = model["factor"];
  size_t number_found = 0;
  for (size_t i = 0; i < factors.size(); ++i) {
    RecipeValue current_factor = factors[i];
    if (current_factor.contains("evaluate_log_prior") ||
        current_factor.contains("simulate_prior"))
      ilike::stop(requirement + " Factor " + std::to_string(i + 1) + " is a user-defined prior.");
    if (!current_factor.contains("prior"))
      continue;
    RecipeValue current_prior = current_factor["prior"];
    std::string type = current_prior["type"];
    BuiltinArguments arguments = bind_builtin(current_prior, BuiltinRole::Prior, model_parameters);
    std::string variable = arguments.variable("variable");
    if (iequals(type, "norm")) {
      double sd = arguments.real("sd");
      means[variable] = arma::mat(1, 1, arma::fill::value(arguments.real("mean")));
      covariances[variable] = arma::mat(1, 1, arma::fill::value(sd * sd));
    } else if (iequals(type, "mvnorm")) {
      means[variable] = arma::mat(arguments.vector("mean"));
      covariances[variable] = arguments.matrix("cov");
    } else if (iequals(type, "lnorm")) {
      // (the Gaussian is on log(variable))
      double sdlog = arguments.real("sdlog");
      means[variable] = arma::mat(1, 1, arma::fill::value(arguments.real("meanlog")));
      covariances[variable] = arma::mat(1, 1, arma::fill::value(sdlog * sdlog));
      log_variables.push_back(variable);
    } else if (iequals(type, "mvlnorm")) {
      means[variable] = arma::mat(arguments.vector("meanlog"));
      covariances[variable] = arguments.matrix("covlog");
      log_variables.push_back(variable);
    } else {
      ilike::stop(requirement + " Factor " + std::to_string(i + 1) +
           " is a built-in prior of type " + type + ".");
    }
    number_found = number_found + 1;
  }
  if (number_found == 0)
    ilike::stop(requirement + " No prior was found.");
}

RecipeValue get_prior_mean_and_covariance(const RecipeValue &model,
                                   const RecipeValue &model_parameters,
                                   const std::string &variable) {
  if (!model.contains("factor"))
    ilike::stop(kf_prior_requirement + " No prior was found.");

  RecipeValue factors = model["factor"];

  for (size_t i = 0; i < factors.size(); ++i) {

    if (!(factors[i]).is_list())
      ilike::stop("Error in factors section of model file.");

    RecipeValue current_factor = factors[i];

    if (current_factor.contains("evaluate_log_prior") ||
        current_factor.contains("simulate_prior"))
      ilike::stop(kf_prior_requirement + " Factor " + std::to_string(i + 1) +
           " is a user-defined prior.");

    if (!current_factor.contains("prior"))
      continue;

    if (!(current_factor["prior"]).is_list())
      ilike::stop("Error in factors section of model file.");

    RecipeValue current_prior = current_factor["prior"];
    if (!(current_prior.contains("type") &&
          current_prior.contains("variables")))
      ilike::stop("Missing information for prior in model file.");
    // (ST1) the prior of one variable of a stacked state
    if (!variable.empty() && (current_prior["variables"].as_string() != variable))
      continue;

    std::string type = current_prior["type"];

    if (iequals(type, "norm")) {
      BuiltinArguments arguments =
          bind_builtin(current_prior, BuiltinRole::Prior, model_parameters);
      double sd = arguments.real("sd");

      arma::colvec mean_vec(1);
      mean_vec[0] = arguments.real("mean");

      arma::mat cov(1, 1);
      cov(0, 0) = sd * sd;

      return RecipeValue::list({mean_vec, cov});
    } else if (iequals(type, "mvnorm")) {
      BuiltinArguments arguments =
          bind_builtin(current_prior, BuiltinRole::Prior, model_parameters);
      return RecipeValue::list({arguments.vector("mean"), arguments.matrix("cov")});
    } else {
      ilike::stop(kf_prior_requirement + " Factor " + std::to_string(i + 1) +
           " is a built-in prior of type " + type + ".");
    }
  }

  if (!variable.empty())
    ilike::stop(kf_prior_requirement + " No prior of " + variable + " was found.");
  ilike::stop(kf_prior_requirement + " No prior was found.");
}

// (dev/algorithms/state-space.md ST1) the Kalman filter of a state drawn by
// several transition statements: the state is the variables of the statements
// stacked in their order (the recipe's, which respects given), each with its
// own Gaussian prior (independent); the prediction is StackedKalmanPredictor;
// each measurement's matrix is placed in the columns of the variables it reads
void make_stacked_kalman(const RecipeValue &model, const RecipeValue &model_parameters,
                         arma::colvec &prior_mean, arma::mat &prior_covariance,
                         KalmanPredictor *&predictor, std::vector<KalmanUpdater*> &updaters,
                         std::vector<std::string> &names, std::vector<size_t> &sizes) {
  RecipeValue transitions = model["transition_model"];
  names.clear();
  sizes.clear();
  std::vector<size_t> starts;
  std::vector<arma::colvec> means;
  std::vector<arma::mat> covariances;
  size_t total = 0;
  for (size_t j = 0; j < transitions.size(); ++j) {
    RecipeValue entry = transitions[j];
    if (!entry.contains("transition_variable"))
      ilike::stop("kf: several transition models need the variable of each (write the model in the ilike language).");
    std::string name = entry["transition_variable"].as_string();
    RecipeValue prior = get_prior_mean_and_covariance(model, model_parameters, name);
    arma::colvec mean = prior[0];
    arma::mat covariance = prior[1];
    names.push_back(name);
    sizes.push_back(mean.n_elem);
    starts.push_back(total);
    means.push_back(mean);
    covariances.push_back(covariance);
    total += mean.n_elem;
  }
  prior_mean.zeros(total);
  prior_covariance.zeros(total, total);
  for (size_t j = 0; j < names.size(); ++j) {
    prior_mean.subvec(starts[j], starts[j] + sizes[j] - 1) = means[j];
    prior_covariance.submat(starts[j], starts[j], starts[j] + sizes[j] - 1, starts[j] + sizes[j] - 1) = covariances[j];
  }
  auto position = [&](const std::string &name, const std::string &who) {
    auto found = std::find(names.begin(), names.end(), name);
    if (found == names.end())
      ilike::stop("kf: " + who + " reads " + name + ", which is not a variable of the state.");
    return size_t(found - names.begin());
  };
  std::vector<StackedTransitionPart> parts;
  for (size_t j = 0; j < transitions.size(); ++j) {
    RecipeValue entry = transitions[j];
    if (!is_linear_gaussian_transition_model(entry))
      ilike::stop("kf: with several transition statements, each must be linear_gaussian(…); transition " + names[j] + " is not.");
    LinearGaussianSpec lg = get_linear_gaussian_transition_model(entry, model_parameters, true);
    StackedTransitionPart part;
    part.variable = names[j];
    part.row_start = starts[j];
    part.rows = sizes[j];
    std::vector<std::string> state = entry.contains("transition_state") ? entry["transition_state"].as_strings()
                                                                         : std::vector<std::string>(1, names[j]);
    std::vector<std::string> given = entry.contains("transition_given") ? entry["transition_given"].as_strings()
                                                                         : std::vector<std::string>();
    for (const std::string &v : state) {
      size_t k = position(v, "transition " + names[j]);
      part.column_starts.push_back(starts[k]);
      part.column_sizes.push_back(sizes[k]);
      part.column_new.push_back(std::find(given.begin(), given.end(), v) != given.end());
    }
    if (lg.is_function) {
      part.matrix_function = lg.matrix_function;
      part.covariance_function = lg.covariance_function;
    } else {
      part.matrix = lg.matrix;
      part.covariance = lg.covariance;
    }
    parts.push_back(part);
  }
  delete predictor;
  predictor = new StackedKalmanPredictor(parts, total);
  std::string stacked_name;
  for (const std::string &n : names)
    stacked_name += (stacked_name.empty() ? "" : ";") + n;
  for (KalmanUpdater *updater : updaters) {
    ExactKalmanUpdater *exact = dynamic_cast<ExactKalmanUpdater*>(updater);
    if (exact == NULL)
      ilike::stop("kf: with several transition statements, each measurement must be linear_gaussian(…).");
    std::vector<std::pair<size_t, size_t>> blocks;
    for (const std::string &v : split(updater->get_state_variable(), ';')) {
      size_t k = position(v, "the measurement of " + updater->get_measurement_variable());
      blocks.push_back(std::make_pair(starts[k], sizes[k]));
    }
    exact->place_in_stacked_state(total, blocks, stacked_name);
  }
}

std::vector<MeasurementCovarianceEstimator *>
get_measurement_covariance_estimators(
    RandomNumberGenerator *rng_in, size_t *seed_in, Data *data_in,
    const RecipeValue &model, const RecipeValue &model_parameters,
    const std::vector<size_t> &factor_indices,
    std::shared_ptr<Transform> transform,
    std::deque<Data> &data_created_in_get_measurement_covariance_estimators) {

  std::vector<MeasurementCovarianceEstimator *>
      measurement_covariance_estimators;
  std::vector<bool> used;

  if (model.contains("factor")) {
    RecipeValue factors = model["factor"];
    used.assign(factors.size(), false);

    std::vector<size_t> indices_to_use;
    if (factor_indices.size() == 0) {
      indices_to_use.reserve(factors.length());
      for (size_t i = 0; i < factors.length(); ++i) {
        indices_to_use.push_back(i);
      }
    } else {
      indices_to_use = factor_indices;
    }

    for (size_t i = 0; i < indices_to_use.size(); ++i) {
      if (indices_to_use[i] >= factors.length()) {
        ilike::stop("Error in enk_likelihood_index: index does not index a specified "
             "factor.");
      }

      const size_t number_before = measurement_covariance_estimators.size();
      if ((factors[indices_to_use[i]]).is_list()) {
        RecipeValue current_factor = factors[indices_to_use[i]];
        SimulateModelPtr simulate_data_model_in;
        if (current_factor.contains("simulate_data_model")) {
          RecipeValue simulate_data_model_value = current_factor["simulate_data_model"];
          simulate_data_model_in =
              (simulate_data_model_value).function_pointer<SimulateModelPtr>();

          if (!current_factor.contains("data_variable")) {
            ilike::stop("simulator-based model must be associated with a "
                 "data_variable.");
          }

          RecipeValue data_variable_value = current_factor["data_variable"];

          std::string augmented_data_variable_names =
              (data_variable_value).function_pointer<StringPtr>()();
          std::vector<std::string> data_variable_names =
              split(augmented_data_variable_names, ';');

          MeasurementCovarianceEstimator *new_measurement_covariance_estimator;

          if (current_factor.contains("summary_statistics")) {
            RecipeValue summary_statistics_value = current_factor["summary_statistics"];
            SummaryStatisticsPtr summary_stats =
                (summary_statistics_value).function_pointer<SummaryStatisticsPtr>();

            data_created_in_get_measurement_covariance_estimators.push_back(
                summary_stats(*data_in));

            new_measurement_covariance_estimator =
                new GenericMeasurementCovarianceEstimator(
                    rng_in, seed_in,
                    &data_created_in_get_measurement_covariance_estimators
                         .back(),
                    transform, std::make_shared<Transform>(summary_stats),
                    simulate_data_model_in, data_variable_names);
          } else {

            new_measurement_covariance_estimator =
                new GenericMeasurementCovarianceEstimator(
                    rng_in, seed_in, data_in, transform, NULL,
                    simulate_data_model_in, data_variable_names);
          }

          measurement_covariance_estimators.push_back(
              new_measurement_covariance_estimator);
        } else if (is_linear_gaussian_data_model(current_factor)) {
          LinearGaussianSpec lg = get_linear_gaussian_data_model(current_factor, model_parameters);
          size_t type = lg.is_function ? 2 : 1;

          std::string augmented_state_variable_names =
              lg.state_variable_string;
          std::vector<std::string> state_variable_names =
              split(augmented_state_variable_names, ';');

          MeasurementCovarianceEstimator *new_measurement_covariance_estimator;

          if (current_factor.contains("summary_statistics")) {
            RecipeValue summary_statistics_value = current_factor["summary_statistics"];
            SummaryStatisticsPtr summary_stats =
                (summary_statistics_value).function_pointer<SummaryStatisticsPtr>();

            data_created_in_get_measurement_covariance_estimators.push_back(
                summary_stats(*data_in));

            if (type == 1) {
              new_measurement_covariance_estimator =
                  new DirectLinearGaussianMeasurementCovarianceEstimator(
                      rng_in, seed_in,
                      &data_created_in_get_measurement_covariance_estimators
                           .back(),
                      transform, std::make_shared<Transform>(summary_stats),
                      lg.matrix,
                      lg.covariance,
                      lg.variable,
                      state_variable_names);
            } else if (type == 2) {
              new_measurement_covariance_estimator =
                  new DirectLinearGaussianMeasurementCovarianceEstimator(
                      rng_in, seed_in, data_in,
                      //&data_created_in_get_measurement_covariance_estimators.back(),
                      transform,
                      // std::make_shared<Transform>(summary_stats),
                      NULL,
                      lg.matrix_function,
                      lg.covariance_function,
                      lg.variable,
                      state_variable_names);
            } else {
              ilike::stop("linear_gaussian_data specificiation is invalid.");
            }
          } else {

            if (type == 1) {
              new_measurement_covariance_estimator =
                  new DirectLinearGaussianMeasurementCovarianceEstimator(
                      rng_in, seed_in, data_in, transform, NULL,
                      lg.matrix,
                      lg.covariance,
                      lg.variable,
                      state_variable_names);
            } else if (type == 2) {
              new_measurement_covariance_estimator =
                  new DirectLinearGaussianMeasurementCovarianceEstimator(
                      rng_in, seed_in, data_in, transform, NULL,
                      lg.matrix_function,
                      lg.covariance_function,
                      lg.variable,
                      state_variable_names);
            } else {
              ilike::stop("linear_gaussian_data specificiation is invalid.");
            }
          }

          mark_noise_bound(new_measurement_covariance_estimator, current_factor, "linear_gaussian_data", type);
          measurement_covariance_estimators.push_back(
              new_measurement_covariance_estimator);
        } else if (current_factor.contains(
                       "nonlinear_gaussian_data_covariance")) {
          if (!current_factor.contains(
                  "nonlinear_gaussian_data_function")) {
            ilike::stop("nonlinear_gaussian_data must contain both function and "
                 "covariance.");
          }

          if (!current_factor.contains("type")) {
            ilike::stop("nonlinear_gaussian_data must contain a type.");
          }

          RecipeValue nonlinear_gaussian_data_function_value =
              current_factor["nonlinear_gaussian_data_function"];
          RecipeValue nonlinear_gaussian_data_covariance_value =
              current_factor["nonlinear_gaussian_data_covariance"];
          RecipeValue nonlinear_gaussian_data_variable_value =
              current_factor["nonlinear_gaussian_data_variable"];
          size_t type = current_factor["type"];

          TransformPtr nonlinear_gaussian_data_function =
              (nonlinear_gaussian_data_function_value).function_pointer<TransformPtr>();

          MeasurementCovarianceEstimator *new_measurement_covariance_estimator;

          if (current_factor.contains("summary_statistics")) {
            RecipeValue summary_statistics_value = current_factor["summary_statistics"];
            SummaryStatisticsPtr summary_stats =
                (summary_statistics_value).function_pointer<SummaryStatisticsPtr>();

            data_created_in_get_measurement_covariance_estimators.push_back(
                summary_stats(*data_in));

            if (type == 1) {
              new_measurement_covariance_estimator =
                  new DirectNonLinearGaussianMeasurementCovarianceEstimator(
                      rng_in, seed_in,
                      &data_created_in_get_measurement_covariance_estimators
                           .back(),
                      transform, std::make_shared<Transform>(summary_stats),
                      std::make_shared<Transform>(
                          nonlinear_gaussian_data_function),
                      (nonlinear_gaussian_data_covariance_value).function_pointer<GetNoParamsMatrixPtr>()(),
                      (nonlinear_gaussian_data_variable_value).function_pointer<StringPtr>()());
            } else if (type == 2) {
              new_measurement_covariance_estimator =
                  new DirectNonLinearGaussianMeasurementCovarianceEstimator(
                      rng_in, seed_in, data_in,
                      //&data_created_in_get_measurement_covariance_estimators.back(),
                      transform,
                      // std::make_shared<Transform>(summary_stats),
                      NULL,
                      std::make_shared<Transform>(
                          nonlinear_gaussian_data_function),
                      (nonlinear_gaussian_data_covariance_value).function_pointer<GetMatrixPtr>(),
                      (nonlinear_gaussian_data_variable_value).function_pointer<StringPtr>()());
            } else {
              ilike::stop("nonlinear_gaussian_data specificiation is invalid.");
            }
          } else {

            if (type == 1) {
              new_measurement_covariance_estimator =
                  new DirectNonLinearGaussianMeasurementCovarianceEstimator(
                      rng_in, seed_in, data_in, transform, NULL,
                      std::make_shared<Transform>(
                          nonlinear_gaussian_data_function),
                      (nonlinear_gaussian_data_covariance_value).function_pointer<GetNoParamsMatrixPtr>()(),
                      (nonlinear_gaussian_data_variable_value).function_pointer<StringPtr>()());
            } else if (type == 2) {
              new_measurement_covariance_estimator =
                  new DirectNonLinearGaussianMeasurementCovarianceEstimator(
                      rng_in, seed_in, data_in, transform, NULL,
                      std::make_shared<Transform>(
                          nonlinear_gaussian_data_function),
                      (nonlinear_gaussian_data_covariance_value).function_pointer<GetMatrixPtr>(),
                      (nonlinear_gaussian_data_variable_value).function_pointer<StringPtr>()());
            } else {
              ilike::stop("nonlinear_gaussian_data specificiation is invalid.");
            }
          }

          mark_noise_bound(new_measurement_covariance_estimator, current_factor, "nonlinear_gaussian_data", type);
          measurement_covariance_estimators.push_back(
              new_measurement_covariance_estimator);
        }
      }
      used[indices_to_use[i]] = (measurement_covariance_estimators.size() > number_before);
    }
  }

  // The update moves the ensemble by a gain computed from the measurements:
  // with none there is no gain to compute (it was read through a null pointer)
  if (measurement_covariance_estimators.empty())
    ilike::stop("An ensemble Kalman method (IENKI, EnKF, enkf(...)) needs a likelihood it can predict measurements from: a factor "
         "linear_gaussian(...) or nonlinear_gaussian(...), or one with a simulator, sbi(..., simulate = ...). This model has none. "
         "A data statement such as y ~ norm(theta, 1) is not used by these methods: write it as "
         "factor f = linear_gaussian(y, theta, 1, 1) (data, state, matrix, covariance).");
  refuse_factors_left_out(model, used, factor_indices, "linear_gaussian(...), nonlinear_gaussian(...) and simulators, sbi(..., simulate = ...)");

  return measurement_covariance_estimators;

}


// (dev/plan.md 3.22 U4, "The engines") The general engine of an unnormalised
// distribution written as a block: its inner model (the base measure and the
// terms, with the moves the lowering made and the R binding prepared:
// model["unnormalised_engines"][x]) run by the package's SMC.
//  mode "path": an annealed path between two values of the normaliser's
//   parameters, through `steps` steps of t from 0 to 1, with `particles`
//   particles started from given states (exchange, SAV/MAV);
//  mode "evidence": from the base measure to the distribution at given
//   parameters, the terms raised to a power from 0 to 1 in `steps` steps
//   (normalise).
// Both draw by MCMC (simulate = sweeps(m)) and from the base measure.
// sweeps: iterations of the kernel at each step; resampling: the ESS
// fraction below which the SMC resamples (1: at every step); waste_free:
// waste-free chains (0: none).
// (dev/plan.md 3.22 U4, "The engines"; stage A) the inner SMC of an annealed
// path: the package's SMC with MCMC moves on run_model, one schedule variable
// ilike_path_t from 0 to 1 at k/steps, k = 0, ..., steps (mode "path": a
// parameter path, along which Sequencer::set_path moves the path's
// parameters; mode "evidence": an annealing power), changing the factors
// path_factors (numbered from 1), with `sweeps` iterations of the moves at
// each step and resampling below the ESS fraction `resampling`. given_start:
// the runs start from given particles (SMC::set_initial_particles), not from
// draws from the prior, so no factor cancels with an importance proposal.
// variable: the schedule variable (annealed jump j's own, so that only its
// bridges' factors have powers that are not 0).
static RecipeValue path_iterations(size_t k)
{
  RecipeValue values = RecipeValue::list();
  values.push_back(RecipeValue(std::to_string(k)), "");
  RecipeValue termination = RecipeValue::list();
  termination.push_back(RecipeValue("iterations"), "method");
  termination.push_back(values, "values");
  return termination;
}

SMCMCMCMove *make_path_smc(RandomNumberGenerator *rng, size_t *seed, Data *data,
                           const RecipeValue &run_model_in, const RecipeValue &model_parameters,
                           const RecipeValue &weights, const std::string &mode,
                           const std::vector<double> &path_factors, bool given_start,
                           size_t particles, size_t steps, size_t sweeps,
                           double resampling, size_t waste_free,
                           std::deque<Data> &data_a, std::deque<Data> &data_b,
                           const std::string &variable = "ilike_path_t",
                           const std::vector<double> &schedule_in = std::vector<double>(),
                           const RecipeValue *adaptive_target_in = NULL)
{
  RecipeValue run_model = run_model_in;
  // (AS13 step 3) a path's SMC runs the outer algorithm's moves, which read
  // the outer algorithm's subspaces (still being built); it declares none of its own
  if (run_model.contains("subspaces"))
    run_model.set("subspaces", RecipeValue());
  // (C3410) nor the outer annealing's from = [...]: the factors that leave
  // have their power from the sequence outside (ilike_held_sequence)
  if (run_model.contains("annealing_from"))
    run_model.set("annealing_from", RecipeValue(std::vector<double>()));
  // the SMC's resampling: an ESS fraction
  {
    RecipeValue parameters = RecipeValue::list();
    parameters.push_back(RecipeValue(resampling), "");
    RecipeValue criterion = RecipeValue::list();
    criterion.push_back(RecipeValue("ess"), "type");
    criterion.push_back(parameters, "parameters");
    RecipeValue entry = RecipeValue::list();
    entry.push_back(criterion, "adaptive_resampling");
    RecipeValue methods = RecipeValue::list();
    methods.push_back(entry, "");
    run_model.set("method", methods);
  }
  const size_t T = std::max(steps, size_t(1));
  std::vector<double> schedule(T + 1);
  for (size_t k = 0; k <= T; ++k)
    schedule[k] = (k == T) ? 1.0 : double(k)/double(T);
  // (CS2b-4b) a schedule given as it is: a parameter sequence (e.g. decreasing tolerances)
  if (!schedule_in.empty())
    schedule = schedule_in;
  // (L8) an adaptive schedule (the biased option): the SMC chooses each next
  // point between the current one and the end, as for SMC's target = cess(p).
  // (C3860) set before the sequence takes its copy: set after it, the run
  // still stopped at each of the default steps
  if (adaptive_target_in != NULL)
    schedule = std::vector<double>{0.0, 1.0};
  RecipeValue sequence = RecipeValue::list();
  sequence.push_back(RecipeValue(mode == "path" ? std::string("parameter") : std::string("annealing")), "ilike_path_type");
  sequence.push_back(RecipeValue(variable), "ilike_path_variable");
  sequence.push_back(RecipeValue(schedule), "ilike_path_schedule");
  sequence.push_back(RecipeValue(path_factors), "ilike_path_factors");
  if (given_start)
    sequence.push_back(RecipeValue(true), "ilike_path_given_start");
  RecipeValue adaptive_target = RecipeValue::list();
  if (adaptive_target_in != NULL)
    adaptive_target = *adaptive_target_in;
  else
    adaptive_target.push_back(RecipeValue("positive"), "method");
  NestedSequence nested; // (no message about the proposal)
  SMCMCMCMove *smc = get_smc_mcmc_move(rng, data, run_model, model_parameters, Parameters(), std::max(particles, size_t(1)),
                                       path_iterations(std::max(sweeps, size_t(1))), weights, sequence, adaptive_target,
                                       RecipeValue::list(), 2, false, false, 1, "", seed, data_a, data_b, &nested);
  if (waste_free > 0)
    smc->set_waste_free_chains(waste_free);
  return smc;
}

SMCPath *make_smc_path(RandomNumberGenerator *rng, size_t *seed, Data *data,
                       const RecipeValue &model, const RecipeValue &model_parameters,
                       const std::string &x, const std::string &mode,
                       size_t particles, size_t steps, size_t sweeps,
                       double resampling, size_t waste_free, bool symmetric, const RecipeValue &target)
{
  if (!model.contains("unnormalised_engines") || !model["unnormalised_engines"].contains(x))
    ilike::stop(x + " ~ unnormalised(…) { … }: its inner model was not prepared (compile the file with ilike::compile).");
  const RecipeValue &engine = model["unnormalised_engines"][x];
  if (!engine.contains("model"))
    ilike::stop(x + " ~ unnormalised(…) { … }: its inner model was not prepared (compile the file with ilike::compile).");
  RecipeValue inner = engine["model"];
  std::vector<std::string> normaliser;
  if (engine.contains("normaliser") && !engine["normaliser"].is_null())
    normaliser = static_cast<std::vector<std::string>>(engine["normaliser"]);
  RecipeValue weights = engine.contains("mcmc_weights") ? engine["mcmc_weights"] : RecipeValue::list();
  auto iterations = [](size_t k) {
    RecipeValue values = RecipeValue::list();
    values.push_back(RecipeValue(std::to_string(k)), "");
    RecipeValue termination = RecipeValue::list();
    termination.push_back(RecipeValue("iterations"), "method");
    termination.push_back(values, "values");
    return termination;
  };
  // (the inner estimators' data, kept alive by the engine)
  std::shared_ptr<std::deque<Data>> data_a = std::make_shared<std::deque<Data>>();
  std::shared_ptr<std::deque<Data>> data_b = std::make_shared<std::deque<Data>>();
  std::shared_ptr<std::deque<Data>> data_c = std::make_shared<std::deque<Data>>();
  std::shared_ptr<std::deque<Data>> data_d = std::make_shared<std::deque<Data>>();

  SMCMCMCMove *smc = NULL;
  if ((mode == "path") || (mode == "evidence"))
  {
    // on a path the run starts from given states, not from the base measure,
    // so the base measure is part of the target's ratio between steps (with
    // the base measure as the importance proposal it would cancel): it enters
    // the path's SMC as a factor of the target, like the terms
    RecipeValue run_model = inner;
    if (mode == "path")
    {
      RecipeValue factors = RecipeValue::list();
      const RecipeValue &old_factors = inner["factor"];
      for (size_t i = 0; i < old_factors.size(); ++i)
      {
        const RecipeValue &factor = old_factors[i];
        if ((i == 0) && factor.contains("evaluate_log_prior"))
        {
          RecipeValue renamed = RecipeValue::list();
          std::vector<std::string> names = factor.names();
          for (size_t k = 0; k < factor.size(); ++k)
            renamed.push_back(factor[k], (names[k] == "evaluate_log_prior") ? std::string("evaluate_log_likelihood") : names[k]);
          factors.push_back(renamed, "");
        }
        else
          factors.push_back(factor, "");
      }
      run_model.set("factor", factors);
      // (stage C) the kernel at each bridge as a symmetric scan of the
      // block's moves, a reversible kernel: annealed exchange is exact only
      // with reversible kernels at the bridges (Murray, Ghahramani & MacKay
      // 2006, section 5; C292)
      if (symmetric)
        run_model.set("symmetric_scan", RecipeValue(true));
    }
    smc = make_path_smc(rng, seed, data, run_model, model_parameters, weights, mode,
                        // the factors the sequence changes: on a path, the base measure (whose
                        // parameters, if it reads any, are on the path: step 2b) and the terms;
                        // annealing raises only the terms to the power
                        (mode == "path") ? std::vector<double>{1.0, 2.0} : std::vector<double>{2.0},
                        false, particles, steps, sweeps, resampling, waste_free, *data_a, *data_b,
                        "ilike_path_t", std::vector<double>(), target.is_null() ? NULL : &target);
  }

  // draws by MCMC: the inner model's factors and its kernel, one iteration at a time
  VectorIndex *without_cancelled_index = NULL;
  VectorIndex *without_priors_index = NULL;
  VectorIndex *full_index = NULL;
  CancellationPlan plan;
  std::vector<std::string> no_types, no_variables;
  std::vector<std::vector<double>> no_schedules;
  std::vector<int> no_factors;
  std::vector<LikelihoodEstimator *> estimators = get_likelihood_estimators(
      rng, seed, data, inner, model_parameters, Parameters(), KernelDeclaration(),
      no_types, no_variables, no_schedules, NULL,
      without_cancelled_index, without_priors_index, full_index, plan, no_factors, *data_c, *data_d);
  Factors *factors = new VectorFactors(estimators);
  MCMC *kernel = make_mcmc(inner, model_parameters, data, iterations(1), weights, full_index, estimators);
  delete without_cancelled_index;
  delete without_priors_index;

  SMCPath *path = new SMCPath(smc, factors, full_index, kernel, std::vector<std::string>{x}, normaliser);
  path->set_base(get_prior_as_simulate_only_proposal(inner, model_parameters));
  path->keep_data(data_a);
  path->keep_data(data_b);
  path->keep_data(data_c);
  path->keep_data(data_d);
  return path;
}


// (dev/plan.md 3.22, "Every annealed path on the general engine", stage A)
// AIS MCMC's path: the general engine (an SMC with one particle) on the outer
// model, whose algorithm is the annealed move's kernel (inner: the kernel's
// moves, made by the lowering) as a symmetric scan, along a parameter path
// (the move's proposed parameters, from their current to their proposed
// values, given on each run) with steps = bridges + 1 and `sweeps` scans at
// each step, changing the factors path_factors (numbered from 1)
SMCPath *make_annealed_path(RandomNumberGenerator *rng, size_t *seed, Data *data,
                            const RecipeValue &model, const RecipeValue &model_parameters,
                            const RecipeValue &inner, const std::vector<double> &path_factors,
                            size_t steps, size_t sweeps, const std::vector<double> &schedule, bool geometric)
{
  refuse_held_sequence(model, "annealed(…, bridges = K)");
  RecipeValue run_model = model;
  std::vector<std::string> keys = inner.names();
  for (size_t k = 0; k < inner.size(); ++k)
    run_model.set(keys[k], inner[k]);
  run_model.set("symmetric_scan", RecipeValue(true));
  // (L11) the geometric bridge: the path's factors wrapped (in place, so
  // that the kernel's factor indices are unchanged)
  if (geometric)
    run_model.set("ilike_geometric_bridge", RecipeValue(path_factors));
  std::shared_ptr<std::deque<Data>> data_a = std::make_shared<std::deque<Data>>();
  std::shared_ptr<std::deque<Data>> data_b = std::make_shared<std::deque<Data>>();
  SMCMCMCMove *smc = make_path_smc(rng, seed, data, run_model, model_parameters, RecipeValue::list(), "path",
                                   path_factors, true, 1, steps, sweeps, 1.0, 0, *data_a, *data_b, "ilike_path_t", schedule);
  SMCPath *path = new SMCPath(smc, NULL, NULL, NULL, std::vector<std::string>(), std::vector<std::string>());
  path->set_geometric(geometric);
  path->set_held_variables(held_sequence_variables(model));
  path->keep_data(data_a);
  path->keep_data(data_b);
  return path;
}

// (dev/algorithms/conditional-smc.md CS2b-4) conditional_smc(u, particles =
// N, bridges = K, kernel = g, sweeps = s) with u in the model: the general
// engine on the model with N particles, its algorithm the kernel's moves
// (inner) as a symmetric scan, along an annealing sequence from 0 to 1 at
// k/(K + 1): the move's factors (annealed_factors, numbered from 1: every
// factor reading u) with power t, u's own density (a factor appended to the
// model's, conditional_own) with power 1 - t, the others whole (B4c), so
// that the first target is u's own distribution given the rest. Its runs
// start from given points (the reference's first point and draws from u's
// statements), weighted from the first target (set_initial_particles).
SMCPath *make_conditional_sampler(RandomNumberGenerator *rng, size_t *seed, Data *data,
                                  const RecipeValue &model, const RecipeValue &model_parameters,
                                  const RecipeValue &inner, const std::vector<double> &annealed_factors,
                                  size_t particles, size_t steps, size_t sweeps,
                                  const std::string &sequence_variable, const std::vector<double> &schedule,
                                  size_t waste_free, const std::string &power_variable, const std::vector<size_t> &start_leaves_out)
{
  refuse_held_sequence(model, "conditional_smc(…, bridges = K)");
  RecipeValue run_model = model;
  std::vector<std::string> keys = inner.names();
  for (size_t k = 0; k < inner.size(); ++k)
    run_model.set(keys[k], inner[k]);
  run_model.set("symmetric_scan", RecipeValue(true));
  std::shared_ptr<std::deque<Data>> data_a = std::make_shared<std::deque<Data>>();
  std::shared_ptr<std::deque<Data>> data_b = std::make_shared<std::deque<Data>>();
  // (CS2b-4b) sequence = parameter(epsilon, [...]): the factors reading the
  // parameter (annealed_factors) evaluated at each of the given values in turn.
  // (A2) The power's variable has a name of its own, not an annealed path's
  // ilike_path_t: the sampler may run inside an annealed move's bridge, whose
  // particles hold that path's value fixed
  SMCMCMCMove *smc = sequence_variable.empty()
    ? make_path_smc(rng, seed, data, run_model, model_parameters, RecipeValue::list(), "evidence",
                    annealed_factors, true, particles, steps, sweeps, 1.0, waste_free, *data_a, *data_b, power_variable,
                    schedule) // ((B1) the powers given by sequence = annealing([…]); empty: equal steps)
    : make_path_smc(rng, seed, data, run_model, model_parameters, RecipeValue::list(), "path",
                    annealed_factors, true, particles, steps, sweeps, 1.0, waste_free, *data_a, *data_b, sequence_variable, schedule);
  smc->set_start_leaves_out(start_leaves_out);
  SMCPath *path = new SMCPath(smc, NULL, NULL, NULL, std::vector<std::string>(), std::vector<std::string>());
  path->keep_data(data_a);
  path->keep_data(data_b);
  return path;
}

// (dev/plan.md 3.22, stage B) annealed reversible jump's path: the general
// engine (one particle) on the model, its algorithm the path's kernel (inner:
// the kernel's moves) as a symmetric scan, along an annealing sequence from
// t = 0 to 1 at k/(bridges + 1): the move's factors (path_factors, numbered
// from 1) with power t, the start f0 with power 1 - t and q(u' | x') with
// power t (ilike_jump: added by get_likelihood_estimators)
SMCPath *make_jump_path(RandomNumberGenerator *rng, size_t *seed, Data *data,
                        const RecipeValue &model, const RecipeValue &model_parameters,
                        const RecipeValue &path, const std::vector<double> &path_factors, bool reversed)
{
  refuse_held_sequence(model, "A jump with bridges (rj or birth_death(…, bridges = K))");
  RecipeValue run_model = model;
  if (reversed)
    run_model.set("ilike_path_reversed", RecipeValue(true));
  const RecipeValue &inner = path["inner"];
  std::vector<std::string> keys = inner.names();
  for (size_t k = 0; k < inner.size(); ++k)
    run_model.set(keys[k], inner[k]);
  run_model.set("symmetric_scan", RecipeValue(true));
  std::shared_ptr<std::deque<Data>> data_a = std::make_shared<std::deque<Data>>();
  std::shared_ptr<std::deque<Data>> data_b = std::make_shared<std::deque<Data>>();
  SMCMCMCMove *smc = make_path_smc(rng, seed, data, run_model, model_parameters, RecipeValue::list(), "evidence",
                                   path_factors, true, 1, size_t(path["bridges"].as_double()) + 1,
                                   size_t(path["sweeps"].as_double()), 1.0, 0, *data_a, *data_b,
                                   jump_path_variable(size_t(path["jump"].as_double())));
  SMCPath *engine = new SMCPath(smc, NULL, NULL, NULL, std::vector<std::string>(), std::vector<std::string>());
  engine->set_held_variables(held_sequence_variables(model));
  engine->keep_data(data_a);
  engine->keep_data(data_b);
  return engine;
}

std::string conditional_power_variable(const std::string &u)
{
  return "ilike_conditional_t_" + u;
}

RecipeValue with_held_sequence(const RecipeValue &model, const CancellationPlan &plan, const std::vector<std::string> &types,
                               const std::vector<std::string> &variables, bool is_path)
{
  // (a path of parameters, an annealed move's: its factors keep the powers of
  // the sequence outside it, already in the model)
  if (types.empty() || (is_path && iequals(types[0], "parameter")))
    return model;
  RecipeValue output = model;
  RecipeValue held = RecipeValue::list();
  std::string refused;
  if (is_path)
    refused = "inside the bridges of another move, or a sampler of a tree";
  else if (types.size() != 1)
    refused = "with several sequences";
  else if (model.contains("tsmc") && !model["tsmc"].is_null())
    refused = "with sequence = models(…)";
  else if (iequals(types[0], "parameter"))
    held.push_back(RecipeValue(variables[0]), "variable");
  else if (!iequals(types[0], "annealing") && !iequals(types[0], "tempering"))
    refused = "with sequence = " + types[0] + "(…)";
  else if (plan.add_proposal_path_factor)
    refused = "with an annealing that starts from an importance proposal (list the factors to anneal: annealing(…, factors = […]))";
  else if (plan.annealing_objective != "likelihood")
    refused = "with annealing(…, objective = " + plan.annealing_objective + ")";
  else {
    held.push_back(RecipeValue(plan.annealing_variable), "variable");
    std::vector<double> up, down;
    for (size_t i = 0; i < plan.factors.size(); ++i)
      if (plan.factors[i].annealed)
        (plan.factors[i].annealed_down ? down : up).push_back(double(i + 1));
    if (!up.empty())
      held.push_back(RecipeValue(up), "up");
    if (!down.empty())
      held.push_back(RecipeValue(down), "down");
  }
  if (!refused.empty()) {
    held = RecipeValue::list();
    held.push_back(RecipeValue(refused), "refused");
  }
  output.set("ilike_held_sequence", held);
  return output;
}

// whether at_held_power() raises factor number to a power
bool has_held_power(const RecipeValue &model, size_t number)
{
  if (!model.contains("ilike_held_sequence") || model["ilike_held_sequence"].is_null())
    return false;
  for (const char* which : {"up", "down"})
    if (model["ilike_held_sequence"].contains(which)) {
      std::vector<double> numbers = model["ilike_held_sequence"][which];
      if (std::find(numbers.begin(), numbers.end(), double(number)) != numbers.end())
        return true;
    }
  return false;
}

LikelihoodEstimator *at_held_power(const RecipeValue &model, size_t number, LikelihoodEstimator *estimator, RandomNumberGenerator *rng, size_t *seed, Data *data)
{
  if (!model.contains("ilike_held_sequence") || model["ilike_held_sequence"].is_null())
    return estimator;
  const RecipeValue &held = model["ilike_held_sequence"];
  for (const char* which : {"up", "down"}) {
    if (!held.contains(which))
      continue;
    std::vector<double> numbers = held[which];
    if (std::find(numbers.begin(), numbers.end(), double(number)) == numbers.end())
      continue;
    const PowerFunctionPtr function = (std::string(which) == "up") ? annealing_power : annealing_one_minus_power;
    const std::string variable = held["variable"].as_string();
    // (path_sampling(method = "mcmc"): one power for the whole run)
    const bool constant = model.contains("ilike_held_constant");
    AnnealedLikelihoodEstimator *annealed = dynamic_cast<AnnealedLikelihoodEstimator *>(estimator);
    if (annealed == NULL) {
      annealed = new AnnealedLikelihoodEstimator(rng, seed, data, estimator, 1.0, false);
      estimator = annealed;
    }
    if (constant) {
      Parameters at;
      at[variable] = model["ilike_held_constant"].as_double();
      annealed->multiply_power(function(at, variable));
    }
    else
      annealed->add_held_power(function, variable);
  }
  return estimator;
}

void refuse_held_sequence(const RecipeValue &model, const std::string &who)
{
  if (model.contains("ilike_held_sequence") && !model["ilike_held_sequence"].is_null() && model["ilike_held_sequence"].contains("refused"))
    ilike::stop(who + " is not available " + model["ilike_held_sequence"]["refused"].as_string() +
         ": its sampler cannot follow those targets yet, and the move would not leave them invariant.");
}

std::vector<std::string> held_sequence_variables(const RecipeValue &model)
{
  if (!model.contains("ilike_held_sequence") || model["ilike_held_sequence"].is_null() || !model["ilike_held_sequence"].contains("variable"))
    return std::vector<std::string>();
  return std::vector<std::string>{model["ilike_held_sequence"]["variable"].as_string()};
}

// (2026-11-27) the recipe given to make_mcmc, with the positions of the
// factors the algorithm appended (they join every move's factor index)
RecipeValue with_appended_factors(const RecipeValue &model, const CancellationPlan &plan)
{
  if (plan.appended_factors.empty())
    return model;
  RecipeValue output = model;
  std::vector<double> positions;
  for (size_t i : plan.appended_factors)
    positions.push_back(double(i));
  output.set("ilike_appended_factors", RecipeValue(positions));
  return output;
}
