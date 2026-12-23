#ifndef PARTICLES_H
#define PARTICLES_H

#include "resampling_scheme.h"
#include <RcppArmadillo.h>
#include <memory>
#include <iostream>

using namespace Rcpp;

#include "particle.h"
#include "sample_store.h"
#include "distributions.h"

namespace ilike
{

class SMC;
class SequentialSMCWorker;
class MoveOutput;
class Factors;
class FactorVariables;
class Index;

class Particles
{
public:
  
  Particles();
  Particles(size_t number_of_particles_in);
  Particles(const std::vector< MoveOutput* > &particles_in);
  Particles(std::vector<Parameters> &initial_values_in,
            const arma::colvec &log_probabilities_of_initial_values_in,
            Factors* factors_in,
            const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
            const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
            const Parameters &conditioned_on_parameters);
  Particles(std::vector<Parameters> &initial_values_in,
            const arma::colvec &log_probabilities_of_initial_values_in,
            Factors* factors_in,
            const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
            const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
            const Parameters &conditioned_on_parameters,
            const Parameters &sequencer_parameters);

  void setup(std::vector<Parameters> &initial_values_in,
             const arma::colvec &log_probabilities_of_initial_values_in,
             Factors* factors_in,
             const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
             const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
             const Parameters &conditioned_on_parameters);
  
  void setup(std::vector<Parameters> &initial_values_in,
             const arma::colvec &log_probabilities_of_initial_values_in,
             Factors* factors_in,
             const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
             const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
             const Parameters &conditioned_on_parameters,
             const Parameters &sequencer_parameters);
  
  virtual ~Particles();
  
  Particles(const Particles &another);
  Particles& operator=(const Particles &another);
  
  Particles(Particles &&another);
  Particles& operator=(Particles &&another);
  
  void reserve(size_t number_of_particles_in);
  void push_back(MoveOutput* move_output_in);
  void push_back(Parameters &&parameters_in,
                 Factors* factors_in,
                 const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
                 const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in);
  void push_back(Particle &&particle_in);
  void push_back(const Parameters &parameters_in,
                 Factors* factors_in,
                 const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
                 const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in);
  void push_back(const Particle &particle_in);
  
  Particle* add_particle();
  
  void simulate_resampling_variables(RandomNumberGenerator &rng);

  void initialise_weights();
  void update_weights(const arma::colvec &latest_unnormalised_log_incremental_weights);
  double calculate_log_normalising_constant();
  void normalise_weights();
  void resample(ResamplingScheme scheme = ResamplingScheme::stratified);
  
  arma::rowvec get_output_lengths() const;
  
  void set_previous_target_evaluated_to_target_evaluated();
  void subsample_set_previous_target_evaluated_to_target_evaluated();
  
  arma::mat get_most_recent_matrix_particles(const std::vector<std::string> &vector_variables) const;

  friend std::ostream& operator<<(std::ostream& os, const Particles &p);
  
  // Access only elements in std::vector<Particle>.
  //double& operator[](const size_t &i);
  //double operator[](const size_t &i) const;
  
  MoveOutput* operator[](const size_t &i);
  MoveOutput* operator[](const size_t &i) const;
  
  MoveOutput* back();
  MoveOutput* back() const;
  
  size_t size() const;
  
  // Outer vector is over particles, inner is stored here
  // owned (dev/plan.md 3.5, CH3)
  std::vector<std::unique_ptr<MoveOutput>> particles;

  // Objects of a dropped generation, given to this one to be reused for its
  // new particles (dev/plan.md, Stage 3 (a); used by the particle filter).
  // Owned: deleted with this object if not taken. Not copied.
  std::vector<std::unique_ptr<MoveOutput>> spare;
  MoveOutput* take_spare();
  
  arma::colvec unnormalised_log_weights;
  
  arma::colvec incremental_log_weights;
  // (TW5) a particle filter with a look-ahead: log H_t at each particle
  // (empty otherwise), so that the filtering weights (W_t / H_t) can be written
  arma::colvec lookahead_log_values;
  
  arma::colvec normalised_log_weights;
  
  arma::colvec previous_normalised_log_weights;
  
  double log_normalising_constant_ratio;
  
  // Also store anything that needs to be stored in a different structure across all particles.
  arma::colvec resampling_variables;
  std::vector<size_t> ancestor_variables;
  
  bool resampled_flag;

  // (LW, dev/algorithms/smc.md) a generation made of waste-free chains: the
  // number of chains M (its particles are M chains of N/M states, which count
  // as M independent units in the variance estimate of the evidence); 0 for
  // every other generation (one unit per particle)
  size_t chains = 0;

  // (C2250) true once the moves have taken this generation's factor outputs
  // for its offspring (AncestorHandOver): its particles have none, and
  // writing them is an error
  bool factors_handed_over = false;
  
  // only here for output
  Parameters schedule_parameters;
  
  // NaN until computed (MCMC output used to write uninitialised memory here).
  double ess = arma::datum::nan;
  // (dev/algorithms/smc.md OA1) the conditional ESS of this generation's
  // reweighting, N (sum W g)^2 / (sum W)(sum W g^2) from the weights before
  // the reweighting (W) and the incremental weights (g); NaN when the
  // generation was not reweighted (no previous weights)
  double cess = arma::datum::nan;
  void calculate_cess();
  // (P7 stage 3) with smoothing = pareto, the k-hat of the raw weights the
  // smoothing fitted (the weights kept are the smoothed ones); NaN otherwise
  double raw_pareto_k = arma::datum::nan;
  // (P7 stage 3) with smoothing only at steps that resample (or only at those
  // that do not), the decision taken on the raw weights: 1 resample, 0 not;
  // -1 when none was taken (resample() applies the rule itself)
  int resampling_decision = -1;
  // (P7) with smoothing = pareto(use = adaptation): the smoothed copy of the
  // weights that the adaptors read (population_weights); the estimates,
  // resampling and output keep the raw weights. Empty otherwise.
  arma::colvec adaptation_log_weights;

  // (AS9) only here for output: each subspace's k at this target, and the
  // median ESS fraction of the ESS rule at it (NaN for the other rules)
  std::vector<std::string> subspace_names;
  std::vector<double> subspace_dimensions, subspace_median_ess;

  // Flat form of a generation (dev/plan.md 2.6a): the points kept as numbers
  // instead of one MoveOutput (a rich Particle) each. Used by algorithms that
  // simulate and weight a generation in chunks with reused particle objects
  // (chunked importance sampling). In the flat form `particles` is empty, and
  // the accessors that hand out a rich particle (operator[], back()) stop, so
  // that a reader the flat form does not serve is found by a message.
  //  - flat_points: the variables of every point (and, as extra columns, the
  //    compact factor records, when the factor output is to be written and
  //    every factor has one);
  //  - flat_factor_variables: when the factor output is to be written but a
  //    factor has no compact record, each point's factor variables, kept whole
  //    (owned; detached from any particle);
  //  - flat_record_writer: a factor-variables object of the same factors, used
  //    only to write the compact records (owned);
  //  - flat_incremental_log_weights: each point's incremental log weight at
  //    the generation's target (what weight_for_adapting_sequence returns).
  bool flat = false;
  size_t flat_size = 0;
  SampleStore flat_points;
  std::vector<std::unique_ptr<FactorVariables>> flat_factor_variables;
  std::unique_ptr<FactorVariables> flat_record_writer;
  arma::colvec flat_incremental_log_weights;
  // (dev/plan.md 3.22 U9 R5) each point's sign, when the factor estimates may be negative (empty otherwise)
  arma::colvec flat_signs;
  //  - for a generation made by MCMC moves (dev/plan.md 2.6a, G3):
  //    flat_points holds every stored chain state, particle by particle,
  //    flat_output_lengths the number stored for each particle, and
  //    flat_final_points the final state of each particle's chain (from
  //    which the next moves start, with the adaptive summaries below).
  std::vector<double> flat_output_lengths;
  //  - flat_records_from_summaries: the compact factor records were taken
  //    before the generation's target was chosen (a first SMC generation),
  //    and are recomputed from the summaries once it has been
  //    (SMC::finish_weighting_from_summaries), as the per-particle path wrote
  //    the values its last weighting left.
  bool flat_records_from_summaries = false;
  SampleStore flat_final_points;
  bool is_flat() const { return this->flat; }
  // (SMC^2 memory, item 2) a rich generation of single points that no step
  // will move from again made flat: these variables of its points kept as
  // numbers (flat_points), with its weights, ancestors and scalars as they
  // are, and its particle objects (each with its factor outputs) handed over
  // in `freed`. False, with nothing changed, if it is flat already or the
  // variables do not have the same shape in every point.
  bool make_flat(const std::vector<std::string> &variables,
                 std::vector<std::unique_ptr<MoveOutput>> &freed);

  // (WS, WP; dev/algorithms/smc.md) the output of an SMC with MCMC moves
  // (no waste-free chains) is each particle's final state: set when a
  // generation's chains recorded more states (they adapt or record
  // diagnostics), so that the writers keep only the final ones
  // (keep_only_final_states, once)
  bool final_states_only = false;
  void keep_only_final_states();
  void clear_flat();

  // Adaptive summaries of this generation's points (dev/plan.md 2.6a, G2):
  // each point's adaptive summary over an index (one column per point) and
  // its previous_target_evaluated, so that weights at a trial target are a
  // loop over these numbers (SMC::weight_from_summaries_if_possible).
  // Extracted once, on first use, from the rich particles (whose factor
  // values must be up to date); for a flat generation, filled while it is
  // simulated. Derived data: not copied (a copy extracts them again).
  //  - adaptive_summary_state: 0 not tried, 1 available, -1 not available;
  //  - adaptive_summary_evaluator: factor variables of the same factors used
  //    to evaluate summaries (one of the particles', or flat_summary_evaluator);
  //  - adaptive_summaries_used / last_trial_schedule: weights were last
  //    computed from summaries, at these schedule parameters (so that the
  //    particles' cached values can be brought to that state afterwards).
  arma::mat adaptive_summaries;
  arma::colvec adaptive_previous_targets;
  const Index* adaptive_summary_index = NULL;
  int adaptive_summary_state = 0;
  const FactorVariables* adaptive_summary_evaluator = NULL;
  std::unique_ptr<FactorVariables> flat_summary_evaluator; // owned
  bool adaptive_summaries_used = false;
  Parameters last_trial_schedule;
  bool prepare_adaptive_summaries(const Index* index);

  // Make the factor-variables objects of a flat generation belong to
  // `factors` (G5); false if the generation holds rich particles.
  bool repoint_flat_to(const Factors* factors,
                       const Index* index = NULL);
  void forget_adaptive_summaries();
  // (dev/efficiency.md item 3) a rich generation's particles repointed to
  // `home` (Particle::repoint_home), its summaries forgotten (they were over
  // the copy's index); false if a particle cannot be repointed
  bool repoint_rich_to(const ParticleHome &home);
  
  void close_ofstreams();
  
protected:

  void make_copy(const Particles &another);
  
  void make_copy(Particles &&another);
  
  // Stored here. // moved to model_and_algorithm
  //std::vector<LikelihoodEstimator*> likelihood_estimators;
  
};
}

#endif
