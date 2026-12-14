#ifndef MODELJUMPTRANSFORMATION_H
#define MODELJUMPTRANSFORMATION_H

#include <memory>
#include <string>
#include <vector>
#include "smc_transformation.h"
#include "distributions.h"
#include "parameters.h"

namespace ilike
{

class Factors;
class Index;
class ProposalKernel;
class InvolutionFunctions;
class Particles;

// (dev/algorithms/smc.md U7, C461) The transform of SMC with
// transformations (TSMC, Everitt, Culliford, Medina-Aguayo & Wilson,
// arXiv:1612.06468, section 2.3), between model m_i and m_{i+1} of
// sequence = models(k, [m1, …, mK], transform = …). At s = i (the sequence
// variable ilike_tsmc_s, an integer from 1 to K - 1), before the next target
// is chosen, each particle (x at model m_i, from the moves at that target)
// drops the previous transition's auxiliary variables, draws u ~ q(. | x)
// and is mapped, (x', u') = phi(x, u), with the jump's own functions
// (InvolutionFunctions, as the rj and birth_death moves): k becomes m_{i+1},
// and u' and the old value m_i (<k>_proposed) are kept under the prefix
// ilike_jump_, with ilike_tsmc_from = i, as a particle of annealed reversible
// jump's path. The jumped particles have exactly the density f0 (the start
// of the transition's bridges), so the transform has weight 1: the particles
// are evaluated again at s = i and that is their previous target.
class ModelJumpTransformation : public SMCTransformation
{
public:
  ModelJumpTransformation(InvolutionFunctions* functions_in, // (owned)
                          const std::string &indicator_in,
                          const std::vector<std::string> &variables_in,
                          const std::vector<double> &models_in,
                          Factors* factors_in,
                          const Index* index_in,
                          const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
                          const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
                          RandomNumberGenerator* rng_in,
                          size_t check_in = 0,
                          bool marginal_in = false);
  ~ModelJumpTransformation();
  // (run at schedule points instead, transform_at)
  void transform(SMCOutput* current_state, arma::colvec &log_weight_increments, bool initial) {}
  bool at_schedule_point() const { return true; }
  // the jump of every particle of the latest generation, if s is a model
  // point at which a transition starts and the particles have not jumped yet
  void transform_at(SMCOutput* current_state, double s);
  // (U7 item 10) the jump needs whole particles only at the models' points
  bool needs_rich_generations() const { return false; }
  bool acts_at(const SMCOutput* current_state, double s) const;
  bool acts_after_weighting(const SMCOutput* current_state, double s) const;
  // (C463) a transition to a smaller model runs its bridges on the old
  // (larger) model's side, as annealed reversible jump's paths do: at s = i
  // only u ~ q(. | x) is drawn (ilike_tsmc_reversed = 1 swaps the bridge
  // factors' powers), and at s = i + 1, after the weights, the map is
  // applied (a change of variables: weight 1)
  void transform_after_weighting(SMCOutput* current_state, double s);
  // (stage 2) the log evidence estimate at each model point s = i reached so
  // far (i = 1, …; the last model's is the SMC's final estimate)
  const std::vector<double>& model_log_evidences() const { return this->log_evidences; }
protected:
  Parameters mapped(const Parameters &state, const Parameters &xi, double k, double k_new,
                    const std::vector<std::string> &existing, const std::vector<std::string> &auxiliary_names);
  // (U7 item 9) how the estimates of the particle's factors are made at the
  // new parameters: carry_all, every estimate kept (the state does not change:
  // a transition down starts); fresh_jump, the jump's estimates drawn afresh
  // and the others kept (a transition up starts: s_new); records_jump, the
  // jump's estimates drawn again from the records in `records` (a transition
  // down ends: s_new) and the others kept
  enum class Estimates { carry_all, fresh_jump, records_jump };
  void remake(Particles &generation, size_t p, const Parameters &parameters,
              Estimates estimates = Estimates::carry_all, const Parameters* records = NULL);
  // the model's estimated factors (0-based), and which of them the jump changes
  void find_estimated_factors();
  bool estimated_found = false;
  std::vector<size_t> estimated, jump_estimated;
  std::vector<double> log_evidences;
  std::unique_ptr<InvolutionFunctions> functions;
  std::string indicator;
  std::vector<std::string> variables;
  std::vector<double> models;
  Factors* factors;
  const Index* index;
  const std::vector<const ProposalKernel*>* proposals_to_transform_for;
  const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for;
  RandomNumberGenerator* rng;
  // (C463) the user's map: the jump back checked to undo the jump on the
  // first `check` draws (as rj(…, check = 10) does)
  size_t check = 0;
  size_t checked_draws = 0;
  // (C464) routes = marginal: the bridges' start f0 is averaged over the
  // routes (MappedBackFactor::set_marginal), so the particle's route is not
  // part of the target; at the end of a transition down it is drawn from its
  // conditional distribution given x under f0 before the map
  bool marginal = false;
};

}

#endif
