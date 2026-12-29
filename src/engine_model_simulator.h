#ifndef ENGINEMODELSIMULATOR_H
#define ENGINEMODELSIMULATOR_H

#include "linear_algebra.h"
#include "custom_independent_proposal_kernel.h"
#include "smc_path.h"

namespace ilike
{

// (L6, dev/algorithms/unnormalised.md) the model simulator of an sbi
// likelihood (likelihood = abc(…) | sl(…)) for a distribution written as a
// block: the general engine's draw of the field at the given parameters (its
// kernel, `sweeps` iterations from a draw from its base measure), as the
// exchange move's and the estimated gradient's engine draws. The sbi
// estimators take their simulator as this kind of object (an independent
// proposal over the simulated data), so a function pointer (the other
// fields' simulators) and the engine are the same to them.
class EngineModelSimulator : public CustomIndependentProposalKernel
{
public:
  EngineModelSimulator(SMCPath* engine_in, const std::string &variable_in, size_t sweeps_in)
    : CustomIndependentProposalKernel(), variable(variable_in), sweeps(sweeps_in) { this->engine.reset(engine_in); }
  EngineModelSimulator(const EngineModelSimulator &another)
    : CustomIndependentProposalKernel(another), engine(another.engine), variable(another.variable), sweeps(another.sweeps) {}

  Kernel* duplicate() const { return new EngineModelSimulator(*this); }
  ProposalKernel* proposal_kernel_duplicate() const { return new EngineModelSimulator(*this); }
  IndependentProposalKernel* independent_proposal_kernel_duplicate() const { return new EngineModelSimulator(*this); }

  Parameters independent_simulate(RandomNumberGenerator &rng) const
  {
    return this->draw(rng, (this->proposal_parameters != NULL) ? *this->proposal_parameters : Parameters());
  }
  Parameters independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const
  {
    return this->draw(rng, (this->proposal_parameters != NULL) ? this->proposal_parameters->merge(conditioned_on_parameters)
                                                               : conditioned_on_parameters);
  }
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng) const { return this->independent_simulate(rng); }
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const
  {
    return this->independent_simulate(rng, conditioned_on_parameters);
  }
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng, const std::string &variable) const { return this->independent_simulate(rng); }
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng, const std::string &variable,
                                            const Parameters &conditioned_on_parameters) const
  {
    return this->independent_simulate(rng, conditioned_on_parameters);
  }
  void independent_simulate_many(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters, size_t number_of_points,
                                 std::vector<Parameters> &output) const
  {
    Parameters merged = (this->proposal_parameters != NULL) ? this->proposal_parameters->merge(conditioned_on_parameters) : conditioned_on_parameters;
    for (size_t i = 0; i < number_of_points; ++i)
      output.push_back(this->draw(rng, merged));
  }
  // (a simulator only: no density)
  bool can_be_evaluated() const { return false; }

private:
  Parameters draw(RandomNumberGenerator &rng, const Parameters &parameters) const
  {
    Parameters state = parameters.deep_copy();
    if (state.find_vector(this->variable) == NULL)
      state[this->variable] = this->engine->draw_base(rng, parameters)[this->variable];
    this->engine->draw(rng, state, parameters, std::max(this->sweeps, size_t(1)));
    return Parameters(this->variable, state[this->variable]);
  }
  ClonePtr<SMCPath> engine;
  std::string variable;
  size_t sweeps;
};

}

#endif
