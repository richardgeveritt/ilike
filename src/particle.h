#ifndef PARTICLE_H
#define PARTICLE_H

#include "particle_tuning.h"
#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;
#include <vector>
#include <iostream>
#include <boost/unordered_map.hpp>
#include "parameters.h"
#include "index.h"
#include "distributions.h"
#include "proposal_store.h"

namespace ilike
{

class ModelAndAlgorithm;
class LikelihoodEstimatorOutput;
class Transform;
class ProposalKernel;
class GradientEstimatorOutput;
class GradientEstimator;
class Factors;
class EnsembleFactors;
class FactorVariables;
class EnsembleFactorVariables;

// Whether the last proposal of each proposal kernel was accepted, keyed by the
// kernel's instance index (read by MCMC adaptors). A particle meets a handful
// of kernels at most, so a vector searched linearly replaces the hash map
// used before: copying an empty record allocates nothing, and a particle is
// copied at every proposal (dev/plan.md, Stage 3 item 2).
class AcceptanceRecords
{
public:
  typedef std::vector<std::pair<int, bool>>::const_iterator const_iterator;

  bool& operator[](int key)
  {
    for (auto i = this->records.begin(); i != this->records.end(); ++i)
      if (i->first == key)
        return i->second;
    this->records.emplace_back(key, false);
    return this->records.back().second;
  }

  const_iterator find(int key) const
  {
    for (auto i = this->records.begin(); i != this->records.end(); ++i)
      if (i->first == key)
        return i;
    return this->records.end();
  }

  const_iterator begin() const { return this->records.begin(); }
  const_iterator end() const { return this->records.end(); }
  size_t size() const { return this->records.size(); }
  void clear() { this->records.clear(); }

private:
  std::vector<std::pair<int, bool>> records;
};

// (dev/efficiency.md item 3) what a particle of an inner algorithm points to
// in the algorithm that made it (its factors, the schedule variables its
// parameters share, its lists of proposals; in an SMC sampler, C2370, the moves
// that its particles' chains point to), so that it can be made to point to
// another copy of that algorithm (Particle::repoint_home)
class MCMC;
struct ParticleHome
{
  const Factors* factors = NULL;
  const Parameters* schedule = NULL;
  const std::vector<const ProposalKernel*>* proposals_to_transform_for = NULL;
  const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for = NULL;
  const MCMC* mcmc = NULL;
};

class Particle
{
  
public:
  
  Particle();
  
  Particle(const Parameters &parameters_in);
  
  Particle(const Parameters &parameters_in,
           const Factors* factors_in,
           const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
           const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in);
  
  Particle(const Parameters &parameters_in,
           const Factors* factors_in,
           const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
           const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
           const Parameters &conditioned_on_parameters);
  
  Particle(const Parameters &parameters_in,
           const Factors* factors_in,
           const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
           const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
           const Parameters &conditioned_on_parameters,
           const Parameters &sequencer_parameters);
  
  Particle(const Parameters &parameters_in,
           FactorVariables* factor_variables_in);
  
  Particle(const Parameters &parameters_in,
           FactorVariables* factor_variables_in,
           double previous_target_evaluated_in);
  
  Particle(const Parameters &parameters_in,
           const EnsembleFactors* ensemble_factors_in);
  
  Particle(const Parameters &parameters_in,
           const EnsembleFactors* ensemble_factors_in,
           const Parameters &conditioned_on_parameters);
  
  Particle(const Parameters &parameters_in,
           const EnsembleFactors* ensemble_factors_in,
           const Parameters &conditioned_on_parameters,
           const Parameters &sequencer_parameters);
  
  Particle(const Parameters &parameters_in,
           EnsembleFactorVariables* ensemble_factor_variables_in);

  Particle(Parameters &&parameters_in);
  
  Particle(Parameters &&parameters_in,
           const Factors* factors_in,
           const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
           const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in);
  
  Particle(Parameters &&parameters_in,
           const Factors* factors_in,
           const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
           const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
           const Parameters &conditioned_on_parameters);
  
  Particle(Parameters &&parameters_in,
           const Factors* factors_in,
           const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
           const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
           const Parameters &conditioned_on_parameters,
           const Parameters &sequencer_parameters);
  
  Particle(Parameters &&parameters_in,
           FactorVariables* factor_variables_in);
  
  Particle(Parameters &&parameters_in,
           FactorVariables* factor_variables_in,
           double previous_target_evaluated_in);
  
  Particle(Parameters &&parameters_in,
           const EnsembleFactors* ensemble_factors_in);
  
  Particle(Parameters &&parameters_in,
           const EnsembleFactors* ensemble_factors_in,
           const Parameters &conditioned_on_parameters);
  
  Particle(Parameters &&parameters_in,
           const EnsembleFactors* ensemble_factors_in,
           const Parameters &conditioned_on_parameters,
           const Parameters &sequencer_parameters);
  
  Particle(Parameters &&parameters_in,
           EnsembleFactorVariables* ensemble_factor_variables_in);

  virtual ~Particle();
  
  void setup(Factors* factors_in);
  void setup(Factors* factors_in,
             const Parameters &conditioned_on_parameters);
  void setup(Factors* factors_in,
             const Parameters &conditioned_on_parameters,
             const Parameters &sequencer_parameters);
  void setup(const Parameters &parameters_in,
             Factors* factors_in);
  void setup(const Parameters &parameters_in,
             Factors* factors_in,
             const Parameters &conditioned_on_parameters);
  void setup(const Parameters &parameters_in,
             Factors* factors_in,
             const Parameters &conditioned_on_parameters,
             const Parameters &sequencer_parameters);
  void setup(const Parameters &parameters_in,
             EnsembleFactors* factors_in);
  void setup(const Parameters &parameters_in,
             EnsembleFactors* factors_in,
             const Parameters &conditioned_on_parameters);
  void setup(const Parameters &parameters_in,
             EnsembleFactors* factors_in,
             const Parameters &conditioned_on_parameters,
             const Parameters &sequencer_parameters);
  
  Particle copy_without_factor_variables() const;
  // (C2230) a copy that takes this particle's factor variables rather than
  // duplicating them; this particle is left without any
  Particle copy_taking_factor_variables();
  
  Particle(const Particle &another);
  Particle& operator=(const Particle &another);
  
  Particle(Particle &&another);
  Particle& operator=(Particle &&another);
  
  friend std::ostream& operator<<(std::ostream& os, const Particle &p);
  
  void simulate_factor_variables();
  void simulate_ensemble_factor_variables();
  // Make this particle what Particle(std::move(parameters_in), factors_in,
  // proposals_to_transform_for_in, proposals_to_find_gradient_for_in,
  // conditioned_on_parameters) would be, reusing its factor-variable and
  // output objects where they support it (dev/plan.md 2.6a: the reused
  // particle objects of a chunk). The outputs receive exactly the calls a new
  // object's would.
  void refill(Parameters &&parameters_in,
              const Factors* factors_in,
              const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
              const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
              const Parameters &conditioned_on_parameters,
              const Parameters* second_conditioned_on_parameters = NULL);

  // (C2840, AL-1) a particle a move has dropped, whose factor objects are
  // about to be destroyed: its inner algorithms' outputs may hand their
  // objects to their estimators for the next run (an inner particle
  // filter's latest generation). Its factor outputs must not be read after.
  void give_objects_for_reuse();

  void simulate_proposal_variables(const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
                                   const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in);

  void evaluate_smcfixed_part_of_likelihoods(const Index* index);
  double evaluate_smcadaptive_part_given_smcfixed_likelihoods(const Index* index);
  // (2026-11-28) the gradients the proposals stored are of the previous target
  void forget_gradients();

  double evaluate_likelihoods(const Index* index);
  // (dev/plan.md 3.21) early rejection
  bool simulation_pending(const Index* index) const;
  double evaluate_likelihoods_with_threshold(const Index* index, double threshold, bool &below);

  // Sum of the cached factor values over index (no evaluation; see
  // FactorVariables::get_cached_likelihoods).
  double get_cached_likelihoods(const Index* index) const;
  double subsample_get_cached_likelihoods(const Index* index) const; // (C2300)

  void subsample_evaluate_smcfixed_part_of_likelihoods(const Index* index);
  double subsample_evaluate_smcadaptive_part_given_smcfixed_likelihoods(const Index* index);

  double subsample_evaluate_likelihoods(const Index* index);

  double evaluate_ensemble_likelihood_ratios(const Index* index,
                                             double incremental_temperature,
                                             const std::vector<arma::mat> &inv_sigma_precomps,
                                             const std::vector<double> &log_det_precomps) const;
  
  double subsample_evaluate_ensemble_likelihood_ratios(const Index* index,
                                                       double incremental_temperature,
                                                       const std::vector<arma::mat> &inv_sigma_precomps,
                                                       const std::vector<double> &log_det_precomps) const;

  double evaluate_all_likelihoods(const Index* index);

  double subsample_evaluate_all_likelihoods(const Index* index);

  arma::colvec get_colvec(const std::string &state_name) const;
  
  arma::rowvec get_rowvec(const std::string &state_name) const;
  
  arma::colvec get_colvec(const std::vector<std::string> &state_names) const;
  
  arma::rowvec get_rowvec(const std::vector<std::string> &state_names) const;
  
  // The particle's parameters on the scale the proposal works on: the
  // parameters themselves for a proposal without a transform (by reference:
  // returning a copy made every density evaluation and simulation copy the
  // parameter hash map), otherwise the transformed parameters stored for the
  // proposal (computed and kept on first use).
  const Parameters& get_transformed_parameters(const ProposalKernel* proposal_in) const;

  // Exchange the whole state of two particles (every member), keeping each
  // one's factor variables pointing back to the particle that now holds them.
  // Used to accept a proposal held in a scratch particle in O(1).
  void swap(Particle &another);

  // (dev/efficiency.md item 3) make this particle point to `home` instead of
  // the copy of the algorithm that made it: its factor variables, the
  // schedule variables (shared again with home's), its proposal lists; its
  // proposal store is cleared (transforms and gradients are recomputed from
  // the variables when needed). False if not possible.
  bool repoint_home(const ParticleHome &home);
  
  GradientEstimatorOutput* get_gradient_estimator_output(const ProposalKernel* proposal_in) const;

  Parameters parameters;
  
  // parameters after they've been put through the transformation of the move recent move
  //Parameters move_transformed_parameters;
  //Parameters previous_move_transformed_parameters;
  
  // mutable: get_transformed_parameters (const) keeps a transform it computes
  
  mutable boost::unordered_map< int, ProposalStore> current_proposal_store;
  
  // NULL unless set: several constructors left these uninitialised, and code
  // tests them against NULL before following them (B26)
  const std::vector<const ProposalKernel*>* proposals_to_transform_for_pointer = NULL;
  const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_pointer = NULL;

  // not stored here - this points to one of the above, depending on which one if being used by the current move
  //Parameters* move_parameters;
  
  // not stored here
  //Transform* move_transform;
  
  // Parameters stored here, proposal kernel is pointed to.
  //boost::unordered_map< const ProposalKernel*, GradientEstimatorOutput*> gradient_estimator_outputs;
  
  // pointer returned will be owned by this class
  // function is member of Variables since we will not always create a new GradientEstimatorOutput if one already exists for this proposal
  
  // take the transformed parameters, store them in the ProposalInfo, and also go through the inverse transform to set the parameters
  //void set_parameters(const ProposalKernel* proposal,
  //                    const Parameters &proposed_transformed);
  
  // Proposal kernel is pointed to
  AcceptanceRecords accepted_outputs;
  
  void set_acceptance(const ProposalKernel* proposal_in,
                      bool accepted_in);
  
  void erase_mcmc_adaptation_info();
  
  // What happened at the last target.
  double previous_target_evaluated;
  double subsample_previous_target_evaluated;
  
  // What happened at the current step (whether the true target or the one we are trying in adaptive SMC).
  double target_evaluated;
  // set by a proposal whose density is only known at simulation (HMC,
  // C208): the proposed particle's serial is the one it was proposed from
  // plus one, and proposal_log_ratio is log q(old | new) - log q(new | old)
  unsigned long long proposal_serial = 0;
  double proposal_log_ratio = 0.0;
  // this particle's tuning values for kernels tuned by esjd in SMC (C211;
  // owned by the SMC move, NULL otherwise: one pointer, no allocation)
  const ParticleTuning* tuning = NULL;
  // (C520, dev/algorithms/pdmp.md W1-2) state that a move keeps with the
  // particle between its iterations, under names of the move's own (the
  // velocity of a discrete-time bouncy sampler): copied with the particle,
  // so SMC resampling carries it, and passed to the particles proposed from
  // it; never written. A move that finds none of its state draws it afresh.
  // NULL unless such a move runs, so other algorithms pay a null pointer's
  // copy and no allocation; moves replace it, never change it in place, so
  // copies may share it.
  std::shared_ptr<const Parameters> move_state;
  double subsample_target_evaluated;
  
  double previous_ensemble_target_evaluated;
  double subsample_previous_ensemble_target_evaluated;
  
  double ensemble_target_evaluated;
  double subsample_ensemble_target_evaluated;
  
  // Stored here.
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<FactorVariables> factor_variables;
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<EnsembleFactorVariables> ensemble_factor_variables;
  
  arma::mat direct_get_gradient_of_log(const std::string &variable,
                                       const Index* index) const;

  arma::mat direct_subsample_get_gradient_of_log(const std::string &variable,
                                                 const Index* index) const;

  void simulate_factor_variables(const Factors* factors);

  // Replace this particle's factor variables with
  // current->copy_with_new_outputs(this->parameters, new_outputs_index).
  void simulate_factor_variables(const FactorVariables* current,
                                 const Index* new_outputs_index);
  
  void simulate_ensemble_factor_variables(const EnsembleFactors* ensemble_factors);

  void subsample_simulate_factor_variables(const Factors* factors);
  // (C2300) current->subsample_copy_with_new_outputs
  void subsample_simulate_factor_variables(const FactorVariables* current,
                                           const Index* new_outputs_index);
  
  void subsample_simulate_ensemble_factor_variables(const EnsembleFactors* ensemble_factors);

  // not stored here
  const Particle* previous_self = NULL;
  
  void tell_factors_to_forget_they_were_already_written_to_file();
  
protected:
  
  void make_copy(const Particle &another);
  
  void make_copy(Particle &&another);
  
};
}

#endif
