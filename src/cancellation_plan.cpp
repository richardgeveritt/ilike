#include <Rcpp.h>
#include "cancellation_plan.h"

namespace ilike
{

CancellationPlan plan_cancellations(const TargetSpecification &target,
                                    const KernelDeclaration &importance_proposal)
{
  CancellationPlan plan;
  plan.annealing = target.annealing;
  plan.annealing_variable = target.annealing_variable;
  plan.data_variable = target.data_variable;
  plan.factors.resize(target.kinds.size());

  // (S2) data tempering acts alone, on likelihood factors
  if (target.data_tempering && (target.number_of_sequences > 1))
    Rcpp::stop("smc_sequence: data tempering (data(...)) cannot be combined with another sequence yet.");

  // rule (ii): an importance proposal that is the prior simulates exactly
  // from the priors, so they cancel with it in the weights
  const bool priors_cancel = importance_proposal.simulates_priors;

  for (size_t i = 0; i < target.kinds.size(); ++i)
  {
    FactorPlan &factor = plan.factors[i];
    const bool listed = target.listed[i];
    // annealing raises the listed factors to the power (all factors if none
    // are listed); the others are unchanged along the sequence, so they
    // cancel between successive targets (rule i)
    const bool annealed_if_in_target = target.annealing && (!target.factors_listed || listed);
    // another sequence (a parameter of the factors) changes the listed
    // factors (all, if none are listed): those are evaluated again when the
    // target changes; under annealing a factor's value is fixed and only its
    // power changes (the cost saving of evaluating it once)
    const bool changes_with_sequence = target.sequence && (!target.factors_listed || listed);
    factor.fixed_in_smc = target.annealing || !changes_with_sequence;

    switch (target.kinds[i])
    {
      case FactorKind::prior:
        if (target.data_tempering && target.factors_listed && listed)
          Rcpp::stop("smc_sequence data tempering: factor " + std::to_string(i + 1) +
                     " is a prior; data tempering applies to likelihood factors.");
        if (priors_cancel && target.annealing && listed)
          Rcpp::stop("smc_sequence annealing: factor " + std::to_string(i + 1) +
                     " is a prior that is also used as the importance proposal, so it "
                     "cancels and cannot be annealed. Remove it from the factors to "
                     "anneal, or give an is_proposal.");
        factor.in_weight = !priors_cancel;
        factor.in_without_priors = false;
        if (target.data_tempering)
          factor.fixed_in_smc = true; // (data tempering leaves the priors unchanged)
        factor.annealed = annealed_if_in_target && !priors_cancel;
        break;
      case FactorKind::likelihood:
        factor.in_weight = true;
        factor.in_without_priors = true;
        factor.annealed = annealed_if_in_target;
        // (S2) the listed factors (all the likelihood factors, if none are
        // listed) take their data points in along the sequence; their value
        // changes with it, so they are evaluated again at each step
        factor.data_tempered = target.data_tempering && (!target.factors_listed || listed);
        break;
      case FactorKind::none:
        break;
    }
  }

  // annealing every factor from an importance proposal q that is not the
  // prior: the path (all factors)^p q^(1 - p) starts at q, so q enters as a
  // factor with power 1 - p; when only chosen factors are annealed, the path
  // is (other factors) (chosen factors)^p and the first weights are target / q
  plan.add_proposal_path_factor = !priors_cancel && target.annealing && !target.factors_listed;

  // (X) level_set: alone, on the objective's factors (no list)
  plan.level_set = target.level_set;
  plan.level_set_variable = target.level_set_variable;
  plan.level_set_objective = target.level_set_objective;
  if (target.level_set)
  {
    if (target.number_of_sequences > 1)
      Rcpp::stop("sequence = level_set(…) cannot be combined with another sequence.");
    if (target.factors_listed)
      Rcpp::stop("sequence = level_set(…): its objective is the likelihood's factors or the posterior's (objective = …), not a list.");
  }

  // (G) annealing(…, objective = posterior | whole_posterior)
  // (an evaluation of the section's target with no sequence, evaluate_log or
  // maximise()'s objective, ignores it)
  plan.annealing_objective = target.sequence ? target.annealing_objective : std::string("likelihood");
  if (plan.annealing_objective != "likelihood")
  {
    if (!target.annealing)
      Rcpp::stop("objective = " + target.annealing_objective + " is an option of sequence = annealing(…).");
    if (target.factors_listed)
      Rcpp::stop("annealing(…, objective = " + target.annealing_objective + "): with factors = [...] the listed factors are raised "
                 "and the others stay at power 1; leave factors out to raise the priors too.");
    plan.clamp_proposal_path = true;
    plan.add_prior_excess_factors = priors_cancel;
  }

  // rule (ii) again: the prior as proposal is not evaluated in the first weights
  plan.proposal_is_evaluated = kernel_density_is_evaluated(importance_proposal);
  return plan;
}

}
