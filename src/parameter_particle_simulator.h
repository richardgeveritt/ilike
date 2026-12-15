#ifndef PARAMETERPARTICLESIMULATOR_H
#define PARAMETERPARTICLESIMULATOR_H

#include "particle_simulator.h"

#include "ilike_header.h"
#include "distributions.h"

namespace ilike
{

class IndependentProposalKernel;
class LikelihoodEstimator;

class ParameterParticleSimulator : public ParticleSimulator
{
public:
  
  ParameterParticleSimulator();
  ParameterParticleSimulator(const IndependentProposalKernel* proposal_in,
                             const std::vector<LikelihoodEstimator*> &likelihood_estimators_in);
  virtual ~ParameterParticleSimulator();
  
  ParameterParticleSimulator(const ParameterParticleSimulator &another);
  void operator=(const ParameterParticleSimulator &another);
  ParticleSimulator* duplicate() const;
  
  Particle simulate(RandomNumberGenerator &rng,
                    const Factors* factors,
                    const std::vector<const ProposalKernel*>* proposals_to_transform_for,
                    const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for) const;
  
  Particle subsample_simulate(RandomNumberGenerator &rng,
                              const Factors* factors,
                              const std::vector<const ProposalKernel*>* proposals_to_transform_for,
                              const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for) const;
  
  Particle simulate(RandomNumberGenerator &rng,
                    const Factors* factors,
                    const std::vector<const ProposalKernel*>* proposals_to_transform_for,
                    const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for,
                    const Parameters &sequencer_parameters) const;
  
  Particle subsample_simulate(RandomNumberGenerator &rng,
                              const Factors* factors,
                              const std::vector<const ProposalKernel*>* proposals_to_transform_for,
                              const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for,
                              const Parameters &sequencer_parameters) const;
  
  Particle simulate(RandomNumberGenerator &rng,
                    const Factors* factors,
                    const std::vector<const ProposalKernel*>* proposals_to_transform_for,
                    const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for,
                    const Parameters &conditioned_on_parameters,
                    const Parameters &sequencer_parameters) const;
  
  Particle subsample_simulate(RandomNumberGenerator &rng,
                              const Factors* factors,
                              const std::vector<const ProposalKernel*>* proposals_to_transform_for,
                              const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for,
                              const Parameters &conditioned_on_parameters,
                              const Parameters &sequencer_parameters) const;

  void simulate_into(RandomNumberGenerator &rng,
                     Particle &target,
                     const Factors* factors,
                     const std::vector<const ProposalKernel*>* proposals_to_transform_for,
                     const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for,
                     const Parameters &sequencer_parameters) const;

  void simulate_into(RandomNumberGenerator &rng,
                     Particle &target,
                     const Factors* factors,
                     const std::vector<const ProposalKernel*>* proposals_to_transform_for,
                     const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for,
                     const Parameters &conditioned_on_parameters,
                     const Parameters &sequencer_parameters) const;

  // (MIS-1) drawn by position when the proposal is
  bool draws_by_position() const;
  void prepare_positions(size_t seed, size_t number_of_points) const;
  Particle simulate_at(size_t position,
                       RandomNumberGenerator &rng,
                       const Factors* factors,
                       const std::vector<const ProposalKernel*>* proposals_to_transform_for,
                       const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for,
                       const Parameters &sequencer_parameters) const;
  Particle simulate_at(size_t position,
                       RandomNumberGenerator &rng,
                       const Factors* factors,
                       const std::vector<const ProposalKernel*>* proposals_to_transform_for,
                       const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for,
                       const Parameters &conditioned_on_parameters,
                       const Parameters &sequencer_parameters) const;
  void simulate_into_at(size_t position,
                        RandomNumberGenerator &rng,
                        Particle &target,
                        const Factors* factors,
                        const std::vector<const ProposalKernel*>* proposals_to_transform_for,
                        const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for,
                        const Parameters &sequencer_parameters) const;
  void simulate_into_at(size_t position,
                        RandomNumberGenerator &rng,
                        Particle &target,
                        const Factors* factors,
                        const std::vector<const ProposalKernel*>* proposals_to_transform_for,
                        const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for,
                        const Parameters &conditioned_on_parameters,
                        const Parameters &sequencer_parameters) const;

  double evaluate(const Particle &input) const;

  double subsample_evaluate(const Particle &input) const;

  // (C2) its proposal pointed at `to` where it pointed at `from` (a copied SMC's own parameters)
  void repoint_proposal_parameters(const Parameters* from, Parameters* to);

  // (CS2) one draw of the proposal's variables (the state's names)
  Parameters simulate_parameters(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const;

  // (TW3) the proposal it draws from (a particle filter twisting its
  // initial distribution resets a Gaussian proposal's moments between runs)
  const IndependentProposalKernel* get_proposal() const { return this->proposal.get(); }
  // (MIS-5) a new proposal (owned from now on), for iterated importance
  // sampling between its runs
  void replace_proposal(const IndependentProposalKernel* proposal_in);

protected:
  
  void make_copy(const ParameterParticleSimulator &another);

  // stored here
  std::unique_ptr<const IndependentProposalKernel> proposal;
  
  // Not stored here.
  std::vector<LikelihoodEstimator*> likelihood_estimators;
};
}

#endif
