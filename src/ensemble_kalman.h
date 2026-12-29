#ifndef ENSEMBLEKALMAN_H
#define ENSEMBLEKALMAN_H

#include <RcppArmadillo.h>
#include "hooks.h"
using namespace Rcpp;

#include <vector>
#include <string>
#include <memory>
#include <functional>

#include "likelihood_estimator.h"
#include "ilike_header.h"
#include "parameters.h"
#include "ensemble_sequencer.h"
#include "packing_instructions.h"
#include "ensemble.h"
#include "rqmc_points.h"
#include "ilike_hdf5_utils.h"

namespace ilike
{

class EnsembleKalmanOutput;
class EnsembleKalmanWorker;
class SequentialEnsembleKalmanWorker;
class MeasurementCovarianceEstimator;
class IndependentProposalKernel;
class ProposalKernel;
class EnsembleFactors;
class EnsembleShifter;
class MoveOutput;
class EnsembleSequencer;
class Transform;

class EnsembleKalman : public LikelihoodEstimator
{
  
public:
  // (C5240) for a run of its own: the variables of its sequence that must not be
  // the model's (own_sequence_names), checked at its trial draw
  void set_sequence_names(const std::vector<std::string> &names) { this->sequence_names = names; }
protected:
  std::vector<std::string> sequence_names;
public:
  bool is_estimate() const { return true; } // (dev/plan.md 3.21 (c3))
  bool gives_gradient() const { return false; } // (C2990)

  // (dev/plan.md 3.22 U9 R3b) correlated pseudo-marginal MCMC with this
  // estimate: each member's random numbers from its own seed (its output's
  // member_seeds), and a proposed output keeping the current seeds but k
  // (refresh_members), so that successive estimates are correlated. While a
  // correlated output runs, member_seeds points at its seeds; NULL otherwise
  // (then the members draw as before). The output holds its own copy of the
  // estimator, so the pointer belongs to that copy.
  void set_correlated(bool correlated_in, size_t refresh_members_in, double crank_nicolson_sd_in = 0.0)
  {
    this->correlated = correlated_in;
    this->refresh_members = std::max(refresh_members_in, size_t(1));
    this->crank_nicolson_sd = crank_nicolson_sd_in;
  }
  // (C306) correlated = crank_nicolson(sd): u is the members' standard
  // normals, one D x N matrix per step (while a correlated output runs,
  // cn_normals points at its store), moved all at once by a proposal
  double crank_nicolson_sd = 0.0;
  std::vector<arma::mat>* cn_normals = NULL;
  // (kalman.md QM-12) and the latent observation's step: one vector of
  // normals per update, read in a fixed order (uniforms as Phi(normal))
  std::vector<arma::colvec>* cn_latent = NULL;
  bool correlated = false;
  size_t refresh_members = 1;
  const std::vector<uint64_t>* member_seeds = NULL;
  // (kalman.md QM-12) with correlated = true and a latent observation, one
  // seed more than the members: the latent step's, kept and refreshed as a
  // member's is (set by EnsembleKalmanFilter::set_latent_measurement)
  bool latent_seed = false;
  uint64_t member_step = 0; // (the step's tag: 0 at the initial draw, then one more per move)
  // (dev/algorithms/kalman.md QM-4) random_numbers = rqmc: 0 for plain
  // random numbers, else RQMCPoints::owen or RQMCPoints::shift. Each run
  // takes a new key (its randomisation); at each step the members' standard
  // normals are the step's randomised Sobol' points, in rqmc_store (D x N,
  // filled as members need rows, emptied at the next step).
  int random_numbers = 0;
  RQMCPoints rqmc_points;
  arma::mat rqmc_store;
  std::vector<uint32_t> rqmc_order; // (the step's point for each member)

  
  EnsembleKalman();
  
  EnsembleKalman(RandomNumberGenerator* rng_in,
                 size_t* seed_in,
                 Data* data_in,
                 size_t number_of_ensemble_members_in,
                 size_t lag_in,
                 EnsembleShifter* shifter_in,
                 std::shared_ptr<Transform> transform_in,
                 bool smcfixed_flag_in,
                 bool sequencer_limit_is_fixed_in,
                 const std::string &results_name_in);
  
  virtual ~EnsembleKalman();
  
  EnsembleKalman(const EnsembleKalman &another);
  
  void operator=(const EnsembleKalman &another);
  virtual EnsembleKalman* ensemble_kalman_duplicate() const=0;

  LikelihoodEstimatorOutput* initialise();
  
  EnsembleKalmanOutput* run();
  EnsembleKalmanOutput* run(const Parameters &conditioned_on_parameters);
  
  LikelihoodEstimatorOutput* initialise(const Parameters &parameters);
  
  void setup();
  void setup(const Parameters &parameters);
  void setup_variables();
  void setup_variables(const Parameters &parameters);
  
  void set_packing_instructions();
  
  void simulate_ensemble_member(RandomNumberGenerator &rng,
                                Particle* new_particle,
                                const Parameters &sequencer_parameters) const;
  void simulate_ensemble_member(RandomNumberGenerator &rng,
                                Particle* new_particle,
                                const Parameters &sequencer_parameters,
                                const Parameters &conditioned_on_parameters) const;
  
  virtual MoveOutput* move(RandomNumberGenerator &rng,
                           Particle &particle)=0;
  // (C264) as move, building the moved member in a dropped ensemble's member
  // (spare), when reuses_member_objects(); the default deletes spare and moves
  virtual bool reuses_member_objects() const { return false; }
  // (C279) compact ensembles (dev/plan.md, "members stored compactly"):
  // whether this method keeps its members as rows of matrices; the start of a
  // new compact ensemble (initial, or the next one for a move); one member
  // simulated from the proposal or moved, written into its rows. Not used
  // by default (the members stay objects).
  bool uses_compact_members() const;
  void start_compact_ensemble(Ensemble* next_ensemble,
                              const Ensemble* current_ensemble,
                              const Parameters* conditioned_on_parameters);
  void simulate_compact_member(RandomNumberGenerator &rng,
                               Ensemble* next_ensemble,
                               size_t i,
                               const Parameters* conditioned_on_parameters);
  // each method's move of one member (the filter: the transition; EnKI and
  // MFDS: the state kept, its predicted measurement and noise made again)
  void move_compact_member(RandomNumberGenerator &rng,
                           const Ensemble* current_ensemble,
                           size_t i,
                           Ensemble* next_ensemble);

  // (C2070) the members' own work (drawing a member, moving it, simulating
  // its predicted measurement and noise) in chunks of chunk_size members
  // (grain_size in R), in parallel threads when parallel is set. What one
  // member's work goes through: the measurement factors (and, for the
  // filter, the transition they hold), the scratch members, and the rows it
  // is written into (member i into row i - first_row). The sequential path
  // uses the method's own objects and the ensemble's rows; a chunk group its
  // own copies, and its chunk's own rows.
  struct CompactMemberWork
  {
    EnsembleFactors* factors = NULL; // (the filter's transition is in them)
    IndependentProposalKernel* draw = NULL; // (NULL: the method's proposal)
    Particle* current = NULL;
    Particle* next = NULL;
    arma::mat* packed = NULL;
    std::vector<arma::mat>* measurement_states = NULL;
    std::vector<arma::mat>* noise = NULL;
    size_t first_row = 0;
  };
  virtual void move_compact_member_with(RandomNumberGenerator &rng,
                                        const Ensemble* current_ensemble,
                                        size_t i,
                                        CompactMemberWork &work) { ilike::stop("EnsembleKalman::move_compact_member - not available."); }
  void simulate_compact_member_with(RandomNumberGenerator &rng,
                                    CompactMemberWork &work,
                                    size_t i,
                                    const Parameters* conditioned_on_parameters);
  void compact_member_rows_with(CompactMemberWork &work, size_t i, const Parameters &parameters);
  // the settings (parallel, grain_size; the number of threads RcppParallel
  // uses), and whether this ensemble's members' work runs in chunks: compact
  // members with independent random numbers (not correlated estimates or
  // quasi-random points, whose members have their own numbers already) and
  // more members than chunk_size. With one chunk the sequential code runs.
  void set_member_chunks(bool parallel_in, size_t chunk_size_in) { this->parallel = parallel_in; this->chunk_size = chunk_size_in; }
  void set_number_of_threads(size_t number_of_threads_in) { this->number_of_threads = std::max(number_of_threads_in, size_t(1)); }
  bool members_in_chunks() const;
  // body(the member's generator (NULL when member_stream_first is NULL),
  // work, i) for every member, chunk by chunk: chunk k's member generator is
  // member_stream_first jumped k times; its measurement noise is drawn from
  // the method's generator (chunk 0, as the sequential code draws it) or from
  // that generator jumped k times (chunk k > 0). The rows are written into
  // packed, measurement_states and noise (N rows each) after all chunks.
  void compact_members_in_chunks(const RandomNumberGenerator* member_stream_first,
                                 size_t N,
                                 const Particle &scratch,
                                 arma::mat &packed,
                                 std::vector<arma::mat> &measurement_states,
                                 std::vector<arma::mat> &noise,
                                 const std::function<void(RandomNumberGenerator*, CompactMemberWork&, size_t)> &body);
  // (dev/plan.md 3.21 (c2''')) the caller's move stage, for a filter that
  // follows the caller's data tempering; by default, nothing
  virtual void advance_at_caller_target_enk(EnsembleKalmanOutput* current_state,
                                            const Parameters &conditioned_on_parameters) {}
  // (QM-6) a deferred run evaluated against a threshold (early rejection);
  // by default a full evaluation
  virtual double run_with_threshold(EnsembleKalmanOutput* simulation,
                                    const Parameters &conditioned_on_parameters,
                                    double threshold,
                                    bool &below);
  virtual MoveOutput* move_reusing(RandomNumberGenerator &rng,
                                   Particle &particle,
                                   MoveOutput* spare);
  
  virtual MoveOutput* subsample_move(RandomNumberGenerator &rng,
                                     Particle &particle)=0;

protected:
  
  void specific_change_data(Data* new_data);

  // (C279, C280) compact ensembles: a method's own conditions on top of the
  // shared ones (default: not compact); the decision (-1: not made yet; made
  // once the set-up has found the variables); and the two scratch members
  // a compact ensemble's members go through (not copied: a copy makes its own)
  virtual bool compact_conditions() const { return false; }
  // (C281) whether a transform on the members is allowed (MFDS: drawn
  // members are transformed, written ones transformed back), and whether the
  // scratch member is pointed at the current schedule before a move (C277;
  // MFDS's moved members are its predicted members, which carry only their
  // states, so its member objects do not see the schedule there)
  virtual bool compact_allows_transform() const { return false; }
  virtual bool compact_points_at_schedule() const { return true; }
  mutable int compact_decision = -1;
  Particle compact_current;
  Particle compact_next;
  // (C2070) the members' work in chunks (see set_member_chunks)
  bool parallel = false;
  size_t chunk_size = 0;
  size_t number_of_threads = 1;
  CompactMemberWork own_work(Ensemble* ensemble);
  void compact_member_state(const Ensemble* ensemble, size_t i, Particle &member) const;
  void compact_member_rows(Ensemble* ensemble, size_t i, const Parameters &parameters);
  void compact_from_points(Ensemble* next_ensemble, const Parameters* conditioned_on_parameters);
  
  friend EnsembleKalmanOutput;
  friend EnsembleKalmanWorker;
  friend SequentialEnsembleKalmanWorker;
  friend EnsembleSequencer;
  
  EnsembleSequencer sequencer;
  
  // Stored here.
  std::unique_ptr<EnsembleKalmanWorker> the_worker;
  
  EnsembleKalmanOutput* ensemble_kalman_initialise();
  virtual EnsembleKalmanOutput* specific_ensemble_kalman_initialise()=0;

  virtual void ensemble_kalman_evaluate(EnsembleKalmanOutput* simulation,
                                        const Parameters &conditioned_on_parameters)=0;
  virtual void ensemble_kalman_subsample_evaluate(EnsembleKalmanOutput* simulation,
                                                  const Parameters &conditioned_on_parameters)=0;

  EnsembleKalmanOutput* ensemble_kalman_initialise(const Parameters &parameters);
  virtual EnsembleKalmanOutput* specific_ensemble_kalman_initialise(const Parameters &parameters)=0;
  virtual void ensemble_kalman_simulate(EnsembleKalmanOutput* simulation)=0;
  virtual void ensemble_kalman_simulate(EnsembleKalmanOutput* simulation,
                                        const Parameters &conditioned_on_parameters)=0;
  
  virtual void ensemble_kalman_evaluate_smcfixed_part(EnsembleKalmanOutput* simulation,
                                                      const Parameters &conditioned_on_parameters)=0;
  virtual void ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* simulation,
                                                                        const Parameters &conditioned_on_parameters)=0;

  virtual void ensemble_kalman_subsample_evaluate_smcfixed_part(EnsembleKalmanOutput* simulation,
                                                                const Parameters &conditioned_on_parameters)=0;
  virtual void ensemble_kalman_subsample_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* simulation,
                                                                                  const Parameters &conditioned_on_parameters)=0;

  void simulate_proposal(EnsembleKalmanOutput* simulation,
                         const Index* index);
  void simulate_proposal(EnsembleKalmanOutput* simulation,
                         const Index* index,
                         const Parameters &conditioned_on_parameters);
  
  virtual EnsembleKalmanOutput* specific_run()=0;
  virtual EnsembleKalmanOutput* specific_run(const Parameters &conditioned_on_parameters)=0;
  
  void find_measurement_covariances(EnsembleKalmanOutput* simulation);
  
  void set_reciprocal_schedule_scale(double reciprocal_schedule_scale_in);
  
  // not stored here
  //Parameters* sequencer_parameters;
  
  bool sequencer_limit_is_fixed;
  
  size_t lag;
  size_t number_of_ensemble_members;

  // stored here
  //std::vector<MeasurementCovarianceEstimator*> measurement_covariance_estimators;
  
  // stored here
  std::unique_ptr<IndependentProposalKernel> proposal;
  
  // stored here
  std::unique_ptr<EnsembleFactors> ensemble_factors;
  
  // stored here
  std::unique_ptr<EnsembleShifter> ensemble_shifter;

  PackingInstructions packing_instructions;
  
  std::vector<std::string> vector_variables;
  std::vector<std::string> any_variables;
  
  std::vector<size_t> vector_variable_sizes;
  
  std::string results_name;
  
  bool proposed_particles_inputted;
  std::vector<Parameters> initial_ensemble; // not needed, unless initial values provided
  
  std::shared_ptr<Transform> transform;
  
  bool initialised;
  
  double reciprocal_schedule_scale;
  
  // Stored here.
  //EnsembleKalmanOutput* output;
  
  std::shared_ptr<HighFive::File> h5_file;
  std::string h5_file_path;
  
  void make_copy(const EnsembleKalman &another);
  
};
}

#endif
