#ifndef SMCOUTPUT_H
#define SMCOUTPUT_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <deque>
#include <chrono>
#include <iterator>
#include <memory>
#include <type_traits>
#include <vector>

#include "likelihood_estimator_output.h"
#include "particles.h"
#include "sequencer.h"

namespace ilike
{
struct CoupledCategoricalDraws;

class SMC;
class ImportanceSampler;
class SMCMCMCMove;
class SMCMarginal;
class SMCGeneric;
class ParticleFilter;
class QuadraticPolicy;

// (SMC² memory, item 3) the stored generations of an SMC run, each its own
// allocation, held by pointer. A std::deque<Particles> allocates under libc++
// (macOS) in blocks of 16 elements, and a Particles is about 4 KB, so each
// output took 64 KB even when it keeps two generations (an inner filter of
// SMC²). Here the container holds only pointers (a few bytes for the usual two
// generations), and a generation stays at one address for its life, as in the
// deque. Only the operations SMCOutput and its callers use; the iterators read
// as iterators over Particles (`*(output->end() - 2)` is the previous
// generation).
class GenerationStore
{
public:
  template<class Base, class T>
  class Iterator
  {
  public:
    using iterator_category = std::random_access_iterator_tag;
    using value_type = typename std::remove_const<T>::type;
    using difference_type = std::ptrdiff_t;
    using pointer = T*;
    using reference = T&;
    Iterator(Base base_in) : base(base_in) {}
    T& operator*() const { return **this->base; }
    T* operator->() const { return this->base->get(); }
    Iterator& operator++() { ++this->base; return *this; }
    Iterator& operator--() { --this->base; return *this; }
    Iterator operator+(difference_type n) const { return Iterator(this->base + n); }
    Iterator operator-(difference_type n) const { return Iterator(this->base - n); }
    difference_type operator-(const Iterator &other) const { return this->base - other.base; }
    bool operator==(const Iterator &other) const { return this->base == other.base; }
    bool operator!=(const Iterator &other) const { return this->base != other.base; }
  private:
    Base base;
  };
  typedef std::vector<std::unique_ptr<Particles>> Store;
  typedef Iterator<Store::iterator, Particles> iterator;
  typedef Iterator<Store::const_iterator, const Particles> const_iterator;

  GenerationStore() {}
  GenerationStore(const GenerationStore &another) { this->copy_from(another); }
  GenerationStore& operator=(const GenerationStore &another)
  {
    if (this != &another)
      this->copy_from(another);
    return *this;
  }

  size_t size() const { return this->generations.size(); }
  bool empty() const { return this->generations.empty(); }
  void clear() { this->generations.clear(); }
  Particles& operator[](size_t g) { return *this->generations[g]; }
  const Particles& operator[](size_t g) const { return *this->generations[g]; }
  Particles& front() { return *this->generations.front(); }
  const Particles& front() const { return *this->generations.front(); }
  Particles& back() { return *this->generations.back(); }
  const Particles& back() const { return *this->generations.back(); }
  void push_back(const Particles &generation) { this->generations.push_back(std::unique_ptr<Particles>(new Particles(generation))); }
  void push_back(Particles &&generation) { this->generations.push_back(std::unique_ptr<Particles>(new Particles(std::move(generation)))); }
  // the oldest n generations removed (the others keep their addresses)
  void pop_front(size_t n = 1)
  {
    n = std::min(n, this->generations.size());
    this->generations.erase(this->generations.begin(), this->generations.begin() + n);
  }
  // the generation before the last removed
  void erase_before_last()
  {
    if (this->generations.size() > 1)
      this->generations.erase(this->generations.end() - 2);
  }
  iterator begin() { return iterator(this->generations.begin()); }
  iterator end() { return iterator(this->generations.end()); }
  const_iterator begin() const { return const_iterator(this->generations.begin()); }
  const_iterator end() const { return const_iterator(this->generations.end()); }

private:
  void copy_from(const GenerationStore &another)
  {
    this->generations.clear();
    this->generations.reserve(another.generations.size());
    for (const auto &g : another.generations)
      this->generations.push_back(std::unique_ptr<Particles>(new Particles(*g)));
  }
  Store generations;
};

class SMCOutput : public LikelihoodEstimatorOutput
{
  
public:

  // (dev/algorithms/conditional-smc.md CS2, CS4) one path through the run's
  // stored generations (the first to the last; all must be kept), as the
  // chosen particle's index at each generation: the last generation's drawn
  // by its weights, then each earlier one either its ancestor (ancestral) or
  // drawn by its weight times the algorithm's backward density to the
  // chosen particle (backward sampling, Godsill, Doucet & West 2004). Works
  // on rich and on compacted runs (a compacted run's points are rebuilt,
  // with `conditioned` (the caller's parameters, as the algorithm saw them)
  // for the backward density).
  // (unbiased MCMC, UM-8.6) coupled: the final and backward draws recorded or coupled (NULL: none)
  std::vector<size_t> select_path(RandomNumberGenerator &rng, bool backward, const Parameters &conditioned,
                                  CoupledCategoricalDraws* coupled = NULL) const;
  // the algorithm's own variables of particle i at stored generation g (a
  // rich particle's parameters; a compacted point's variables, as columns)
  Parameters stored_point(size_t g, size_t i) const;
  // a variable along a path (one row per generation, the variable's elements in a row)
  arma::mat path_matrix(const std::vector<size_t> &chosen, const std::string &variable, const std::string &who) const;
  // a stored generation's (unnormalised) log weights
  const arma::colvec& stored_log_weights(size_t g) const
  {
    return this->compacted ? this->compact_generations[g].unnormalised_log_weights : this->all_particles[g].unnormalised_log_weights;
  }
  size_t number_of_stored_generations() const { return this->compacted ? this->compact_generations.size() : this->all_particles.size(); }
  // (TW4) a stored generation of a rich run (stops on a compacted one)
  const Particles& stored_generation(size_t g) const;
  
  SMCOutput();
  virtual ~SMCOutput();
  
  SMCOutput(SMC* estimator_in,
            size_t lag_in,
            size_t lag_proposed_in,
            const std::string &results_name_in);
  
  SMCOutput(const SMCOutput &another);
  void operator=(const SMCOutput &another);
  LikelihoodEstimatorOutput* duplicate() const;
  SMCOutput* smc_duplicate() const;
  
  // Additional functions compared to some other LikelihoodEstimators, since we often run SMC without it simply being to estimate a likelihood.
  void simulate();
  void evaluate_smcfixed_part();
  void evaluate_smcadaptive_part_given_smcfixed();
  
  void simulate(const Parameters &parameters);

  // (dev/plan.md 3.21) a run deferred to evaluation (when the estimator
  // defers it), and evaluated with early stopping
  bool simulation_pending() const { return this->pending; }
  void simulate_when_needed(const Parameters &parameters);
  double evaluate_with_threshold(const Parameters &parameters, double threshold, bool &below);
  void advance_at_caller_target(const Parameters &parameters);
  // (dev/plan.md 3.21 (c2)) the latest generation's log likelihood, replaced
  // (its entry was made when it was made: one entry per generation)
  void set_latest_llhd(double llhd_in);
  // (dev/plan.md 3.21 (c2)) an inner SMC following the caller's target: TRUE
  // once its run from the start has been made (later evaluations are trials
  // at the caller's candidate targets), and its log likelihood at the last
  // target it was advanced to
  bool caught_up = false;
  double committed_log_likelihood = 0.0;
  size_t followed_steps = 0; // (a particle filter following data tempering, c2': the observations committed)
  // (C434) a following particle filter: whether its latest generation has
  // been weighted by an observation since it was propagated (by the trial at
  // the caller's target, or by a commit that was the last); if not, the
  // generation before it is the most recent weighted one
  bool latest_generation_weighted = false;
  // (C2330) a following particle filter: the log of its estimate of the next
  // observation's likelihood ratio, once its latest generation has been
  // weighted by it (ParticleFilter::next_ratio); it does not depend on the
  // caller's target, so it is worked out once
  bool next_ratio_known = false;
  double next_log_ratio = 0.0;
  void evaluate_smcfixed_part(const Parameters &parameters);
  void evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);
  int adaptive_summary_size() const;
  void adaptive_summary(double *values) const;
  double smcadaptive_from_summary(const double *values,
                                  const Parameters &parameters) const;
  bool repoint_estimator(LikelihoodEstimator* estimator_in);
  // (C2840, C3190) a dropped or compacted run: its generations' objects to
  // its sampler, for its next runs (SMC::keep_dropped_generations)
  void give_objects_for_reuse();
  
  void subsample_simulate();
  void subsample_evaluate_smcfixed_part();
  void subsample_evaluate_smcadaptive_part_given_smcfixed();
  
  void subsample_simulate(const Parameters &parameters);
  void subsample_evaluate_smcfixed_part(const Parameters &parameters);
  void subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);
  
  Particles back() const;
  Particles& back();
  
  GenerationStore::iterator end();
  GenerationStore::const_iterator end() const;
  
  // (P7 stage 3) with its SMC's smoothing = pareto, the latest weights are
  // Pareto smoothed first, wherever a sampler takes its evidence step
  double calculate_latest_log_normalising_constant_ratio();
  
  arma::mat get_gradient_of_log(const std::string &variable,
                                const Parameters &x);
  arma::mat subsample_get_gradient_of_log(const std::string &variable,
                                          const Parameters &x);
  
  // (dev/algorithms/smc.md OA2a) make this output a stand-in holding one
  // generation, for giving SMC adaptors another run's population
  void hold_generation(const Particles &generation) { this->all_particles.clear(); this->all_particles.push_back(generation); }
  Particles* add_particles();
  Particles* add_particles(Particles* most_recent_particles);
  // (C2870) a backward sampler with moves beside its kernel: a step makes a
  // generation of moved copies of the resampled particles, which the new
  // particles are drawn from and weighted by, but which is no generation of
  // the run. begin, before it is added: room for it beside the generations to
  // store. end, once the new particles are weighted: it is removed, so that
  // the generations stay aligned with the evidences and times (when only two
  // are kept it is the one before the latest, and stays), and the new
  // particles' ancestors are those of the resampling
  void begin_moved_copies();
  void end_moved_copies();
  void free_untaken_spares();
  // (SMC^2 memory, item 2) the generation before the latest kept as numbers
  // from now on (Particles::make_flat), its particle objects handed over in
  // `freed`: for an algorithm that has finished the step from it and will not
  // read its particles again (ParticleFilter::flatten_previous_generation)
  void flatten_previous_generation(std::vector<std::unique_ptr<MoveOutput>> &freed);
  void add_proposed_particles(const Particles &latest_proposals);
  void update_weights(const arma::colvec &latest_unnormalised_log_incremental_weights);
  void normalise_and_resample_weights();
  void resample();
  void mcmc_move();
  
  LikelihoodEstimator* get_likelihood_estimator() const;
  
  size_t number_of_smc_iterations() const;
  
  void increment_smc_iteration();
  size_t get_smc_iteration() const { return this->smc_iteration; } // (the steps so far, whatever is kept)
  void decrement_smc_iteration();
  
  void set_time();
  void set_llhd(double llhd_in);
  
  void set_time_and_reset_start();
  
  void print(std::ostream &os) const;
  
  double log_likelihood_pre_last_step;
  
  void close_ofstreams();
  
  void forget_you_were_already_written_to_file();
  
  void terminate();

  // The divergent iterations after warm-up, and all iterations after warm-up,
  // over the chains of the last generation (nuts; C212).
  void count_divergences(size_t &divergent, size_t &iterations) const;
  // (C521) the bound violations of zig_zag and bps moves, as count_divergences
  void count_bound_violations(size_t &violations) const;
  // (C415) whether the chains stored no point (thin above the iterations run)
  bool stored_nothing() const;
  
  std::deque<double> times;
  
  std::deque<double> llhds;

  // (dev/plan.md 3.22 U9 R3c, C307) correlated = crank_nicolson(sd) in a
  // particle filter: u, the run's standard normals: the propagation normals
  // (one D x N matrix per step, a column per particle slot) and one
  // resampling normal per resampling (empty: drawn as needed); and whether a
  // Crank-Nicolson step on them is to be made when the run starts. A
  // proposed output gets the current output's (carry_over_from).
  // (dev/plan.md 3.22 U9 R5) a run whose factor estimates may be negative:
  // false otherwise; else true, with mean_sign = sum_i W_i s_i over the final
  // particles (W their normalised weights, s the signs of their estimates),
  // so that the evidence of the true model is estimated by exp(log_likelihood)
  // times mean_sign
  bool weighted_mean_sign(double &mean_sign) const;
  // (found by terminate(), before it drops the generations that are not
  // stored: with nothing stored, the final particles are gone by the end)
  bool mean_sign_found = false, mean_sign_signed = false;
  double found_mean_sign = 1.0;
  bool compute_weighted_mean_sign(double &mean_sign) const;

  // (LW, dev/algorithms/smc.md) Lee & Whiteley's single-run estimate of
  // var(Zhat)/Z^2. Each particle's Eve (its ancestor in the first
  // generation) is carried with the latest generation: eves[i] is the Eve of
  // particle i of the generation numbered eves_of (in the count
  // generations_added; empty: every particle its own Eve), and
  // log_eve_factor the sum of log(u/(u - 1)) over the generations resampled
  // so far (u their independent units: the particles, or the waste-free
  // chains). advance_eves() applies a generation's ancestors once the
  // generation after it exists (they are final then: waste-free chains
  // redraw them after the resampling criterion); a generation that was not
  // resampled changes nothing. The estimate is made in terminate(), from the
  // final weights, while the final particles are here.
  void advance_eves();
  void start_or_advance_eves();
  bool relative_variance(double &value, size_t &distinct_ancestors) const;
  std::vector<size_t> eves;
  size_t eves_of = 0;
  size_t generations_added = 0;
  double log_eve_factor = 0.0;
  size_t resamplings = 0; // (the generations resampled, of the eves_of before the latest)
  bool eves_lost = false;
  bool relative_variance_found = false;
  bool run_terminated = false; // (GB-16) terminate() has run: the last stored generation is the final one
  double found_relative_variance = arma::datum::nan;
  size_t found_distinct_ancestors = 0;
  bool compute_relative_variance(double &value, size_t &distinct_ancestors) const;

  std::vector<arma::mat> cn_normals;
  std::vector<double> cn_resampling;
  bool cn_move_pending = false;
  // random_numbers = rqmc in a particle filter: the key of this run's points
  uint64_t rqmc_key = 0;
  // (C2220) twisting in a sampler used as a factor (SMCGeneric): the policy
  // this run's pilot runs fitted, from its first generation to its
  // evaluation, since a chunk of outer points simulates every first
  // generation before it evaluates any (NULL otherwise)
  std::shared_ptr<const QuadraticPolicy> fitted_policy;
  bool carries_over() const;
  bool carries_random_numbers() const { return this->carries_over(); }
  void carry_over_from(const LikelihoodEstimatorOutput &previous,
                       const Parameters &previous_parameters,
                       const Parameters &new_parameters,
                       const std::vector<std::string>* changed = NULL);
  
protected:

  // Stored in ModelAndAlgorithm or in main.
  SMC* estimator;
  
  GenerationStore all_particles;
  size_t beside = 0; // (C2870) 1 while moved copies are held beside the stored generations
  std::vector<size_t> moved_copies_ancestors;

  // The stored generations of a nested run in compact form (see
  // SMC::compact_stored_output): once compacted, all_particles is empty and
  // these are what is written.
  struct CompactGeneration
  {
    size_t iteration;
    arma::mat points_transposed;   // one column per point
    arma::colvec unnormalised_log_weights;
    arma::colvec normalised_log_weights;
    std::vector<size_t> ancestors; // empty if the previous generation was not stored
    std::vector<double> output_lengths;
    double incremental_log_likelihood;
    double ess;
    double raw_pareto_k; // (P7 stage 3) NaN unless smoothing found it
    int resampled;
    std::string schedule_parameters;
  };
  std::vector<CompactGeneration> compact_generations;
  bool compacted = false;
  void compact();
  void write_compact_nested(const std::string &dir_name);
  // (SMC² memory, 2026-12-16) the same, for a run's log-likelihood, time and
  // generations given (write_compact_values writes a stored state's record)
  void write_compact_nested(const std::string &dir_name,
                            double log_likelihood_in,
                            double time_in,
                            const std::vector<CompactGeneration> &generations);
  // the generation write_to_file writes for a filter that follows its caller;
  // false if there is none
  bool following_written_generation(size_t &g) const;
  // (AS6) the compact records of the stored generations from first on, the
  // particles kept
  void fill_compact_generations(size_t first, size_t last = size_t(-1), bool renormalise = false);
  
  GenerationStore all_proposed;
  
  size_t lag;
  size_t output_lag;
  
  size_t lag_proposed;
  
  size_t smc_iteration;
  
  int iteration_written_to_file;
  
  std::string results_name;
  
  std::chrono::high_resolution_clock::time_point start_time;
  
  void write_to_file(const std::string &directory_name,
                     const std::string &index = "");
  
  void close_ofstreams(size_t deque_index);
  
  void make_copy(const SMCOutput &another);

  bool pending = false;
public:
  // (SMC² memory, dev/efficiency.md, 2026-12-16) a compact record of what
  // write_to_file writes (see LikelihoodEstimatorOutput::compact_size), for a
  // particle filter that follows its caller (SMC²) and keeps its number of
  // particles (no exchange step): the generation it writes, as numbers. A
  // stored MCMC state of the caller then keeps these numbers rather than a
  // copy of the whole filter. 0 (no record) otherwise.
  size_t compact_size() const;
  size_t record_size(const double *values) const { return size_t(values[0]); }
  void compact_values(double *values) const;
  void write_compact_values(const std::string &directory_name,
                            const std::string &index,
                            const double *values);
  // (C2) an importance sampler's estimate whose run has ended (terminate():
  // its points are gone): evaluating it again would read them, so it keeps
  // its value (a new run, simulate, clears this): estimate_complete, and the
  // record of the run's seeds, in LikelihoodEstimatorOutput since C382
  // (C2) the chunk size its last run was made with (0: not in chunks)
  size_t drawn_chunk_size = 0;
  // (C453) integrate … with is(…, as = P): each point's gradient of log l at
  // power 1 (divided by the power it was taken at), for the points it was
  // taken at; at another power p (a new target) the gradient is p times it,
  // as the SMC paper caches them, so the points' gradients are not taken again
  arma::mat cached_gradient_points;
  std::vector<arma::mat> cached_point_gradients;
  // (C2) a particle filter's or SMC sampler's run goes on after simulate (its
  // first step) when it is evaluated, possibly after other outputs have
  // drawn: its seeds recorded by LikelihoodEstimatorOutput::begin_run_draw
protected:
  void run_if_pending(const Parameters &parameters);
  
};
}

#endif
