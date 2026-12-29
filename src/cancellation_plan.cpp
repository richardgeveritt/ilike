#include "linear_algebra.h"
#include "hooks.h"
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
    ilike::stop("smc_sequence: data tempering (data(...)) cannot be combined with another sequence yet.");

  // rule (ii): an importance proposal that is the prior simulates exactly
  // from the priors, so they cancel with it in the weights
  const bool priors_cancel = importance_proposal.simulates_priors;
  // (path-sampling.md PS-7) a prior that reads the variable of sequence =
  // parameter(s, …) changes along it: with the prior (at the first value) as
  // the proposal, it stays in the weights, and the proposal's density (the
  // prior at the first value, read at the particle) is taken off the first
  // weights, where the two cancel; each later weight then has the prior's
  // ratio between successive values of s
  const bool prior_moves = priors_cancel && target.prior_reads_sequence && target.sequence && !target.annealing;

  for (size_t i = 0; i < target.kinds.size(); ++i)
  {
    FactorPlan &factor = plan.factors[i];
    const bool listed = target.listed[i];
    // annealing raises the listed factors to the power (all factors if none
    // are listed); the others are unchanged along the sequence, so they
    // cancel between successive targets (rule i)
    // (kalman.md QM-7) a factor in from = [...] is raised to 1 - power
    const bool from = (i < target.from_listed.size()) && target.from_listed[i];
    if (from && listed)
      ilike::stop("sequence = annealing(…, factors = [...], from = [...]): factor " + std::to_string(i + 1) +
                 " is in both lists; a factor is annealed in (factors) or out (from), not both.");
    if (from && (target.kinds[i] != FactorKind::likelihood))
      ilike::stop("sequence = annealing(…, from = [...]): factor " + std::to_string(i + 1) +
                 " is not a likelihood factor; from lists the factors the path starts with and leaves (such as an enkf likelihood).");
    factor.annealed_down = from;
    const bool annealed_if_in_target = target.annealing && (from || !target.factors_listed || listed);
    // another sequence (a parameter of the factors) changes the listed
    // factors (all, if none are listed): those are evaluated again when the
    // target changes; under annealing a factor's value is fixed and only its
    // power changes (the cost saving of evaluating it once)
    const bool changes_with_sequence = target.sequence && (!target.factors_listed || listed || from);
    factor.fixed_in_smc = target.annealing || !changes_with_sequence;

    switch (target.kinds[i])
    {
      case FactorKind::prior:
        if (target.data_tempering && target.factors_listed && listed)
          ilike::stop("smc_sequence data tempering: factor " + std::to_string(i + 1) +
                     " is a prior; data tempering applies to likelihood factors.");
      {
        // the prior as proposal draws from the priors with a simulator only:
        // one given by its log density alone is not in the proposal's density,
        // so it does not cancel and stays in the weights (at power 1, unless
        // the sequence lists it)
        const bool cancels = priors_cancel && (target.drawn.empty() || target.drawn[i]);
        if (cancels && target.annealing && listed)
          ilike::stop("smc_sequence annealing: factor " + std::to_string(i + 1) +
                     " is a prior that is also used as the importance proposal, so it "
                     "cancels and cannot be annealed. Remove it from the factors to "
                     "anneal, or give an is_proposal.");
        factor.in_weight = !cancels || prior_moves;
        factor.in_without_priors = false;
        if (target.data_tempering)
          factor.fixed_in_smc = true; // (data tempering leaves the priors unchanged)
        factor.annealed = annealed_if_in_target && (!priors_cancel || (!cancels && listed));
        break;
      }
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
      case FactorKind::surrogate:
        if (target.factors_listed && listed)
          ilike::stop("smc_sequence: factor " + std::to_string(i + 1) + " is a surrogate, which is not part of the target, "
                     "so a sequence cannot change it.");
        factor.fixed_in_smc = true;
        break;
    }
  }

  // (DA2) a surrogate "for lik" is annealed with lik (its screen then has the
  // power of the factor it approximates); not data-tempered (it keeps all its
  // data, which is exact: the stages correct for it)
  for (size_t i = 0; (i < target.approximates.size()) && (i < plan.factors.size()); ++i)
  {
    const int a = target.approximates[i];
    if ((a < 0) || (target.kinds[i] != FactorKind::surrogate))
      continue;
    if ((size_t(a) >= plan.factors.size()) || (target.kinds[a] == FactorKind::surrogate))
      ilike::stop("surrogate for factor " + std::to_string(a + 1) + ": not a factor of the target.");
    plan.factors[i].annealed = plan.factors[a].annealed;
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
      ilike::stop("sequence = level_set(…) cannot be combined with another sequence.");
    if (target.factors_listed)
      ilike::stop("sequence = level_set(…): its objective is the likelihood's factors or the posterior's (objective = …), not a list.");
  }

  // (G) annealing(…, objective = posterior | whole_posterior)
  // (an evaluation of the section's target with no sequence, evaluate_log or
  // maximise()'s objective, ignores it)
  plan.annealing_objective = target.sequence ? target.annealing_objective : std::string("likelihood");
  if (plan.annealing_objective != "likelihood")
  {
    if (!target.annealing)
      ilike::stop("objective = " + target.annealing_objective + " is an option of sequence = annealing(…).");
    if (target.factors_listed)
      ilike::stop("annealing(…, objective = " + target.annealing_objective + "): with factors = [...] the listed factors are raised "
                 "and the others stay at power 1; leave factors out to raise the priors too.");
    plan.clamp_proposal_path = true;
    plan.add_prior_excess_factors = priors_cancel;
  }

  // (kalman.md QM-7) from = [...] goes with an annealing that lists its factors
  for (size_t i = 0; i < target.from_listed.size(); ++i)
    if (target.from_listed[i] && (!target.annealing || !target.factors_listed))
      ilike::stop("sequence = annealing(power, schedule, factors = [...], from = [...]): from needs the factors annealed in, "
                 "listed with factors = [...] (the path goes from the from factors to the listed ones).");

  // rule (ii) again: the prior as proposal is not evaluated in the first weights
  plan.proposal_is_evaluated = kernel_density_is_evaluated(importance_proposal) || prior_moves;
  return plan;
}

}
