#ifndef STANDARDMCMCOUTPUT_H
#define STANDARDMCMCOUTPUT_H

#include <RcppArmadillo.h>
#include <memory>
#include <map>
using namespace Rcpp;

#include <vector>
#include "move_output.h"
#include "particle.h"
#include "sample_store.h"
#include "parameters.h"
#include "ilike_header.h"

namespace ilike
{

class MCMCTermination;
class Index;
class MCMC;

class StandardMCMCOutput : public MoveOutput
{
  
public:
  
  StandardMCMCOutput();
  
  StandardMCMCOutput(MCMCTermination* termination_in);
  
  virtual ~StandardMCMCOutput();
  
  StandardMCMCOutput(const StandardMCMCOutput &another);
  
  void operator=(const StandardMCMCOutput &another);
  
  void push_back(const Particle &particle_in);

  // Store an iteration (subject to thin) without changing the current state.
  void record(const Particle &particle_in);

  // Set the current state, taking it over.
  void set_current(Particle &&particle_in);

  void set_thin(size_t thin_in);
  // (IF3, C420) iterations 1..burn_in are run but not stored; thinning counts after them
  void set_burn_in(size_t burn_in_in);
  // (dev/plan.md 3.21 (c6), step 2) make a finished chain's output ready for
  // a new chain run by mcmc_in, handing over its kept final particle (whose
  // objects the new chain's proposals reuse); false when it cannot be reused
  // (another kernel, or a kernel that adapts or records diagnostics)
  bool reset_for_new_chain(const MCMC* mcmc_in, Particle &scratch);

  void mcmc_adapt(const Particle &current_particle);
  
  Particle& back();
  Particle back() const;
  
  std::vector<Parameters> get_vector_of_parameters() const;
  
  void write_vector_points(const std::vector<std::string> &variables,
                           std::ofstream &file_stream,
                           std::shared_ptr<Transform> transform) const;
  void write_any_points(const std::vector<std::string> &variables,
                        std::ofstream &file_stream) const;

  size_t fill_vector_points_transposed(const std::vector<std::string> &variables,
                                       arma::mat &destination,
                                       size_t first_column) const;

  arma::mat get_matrix_of_vector_points(const std::vector<std::string> &variables,
                                        std::shared_ptr<Transform> transform) const;
  
  void write_factors(const std::string &directory_name,
                     const std::string &index) const;
  void write_ensemble_factors(const std::string &directory_name,
                              const std::string &index) const;
  
  size_t length() const;
  bool repoint_to(const Factors* factors);
  bool repoint_home(const ParticleHome &home);
  
  void close_ofstreams();
  
  size_t* get_iteration_counter_pointer();
  
  void increment_counter();
  
  void reset_counter();
  
  void mcmc_adapt();
  
  Particle move(RandomNumberGenerator &rng,
                const Particle &particle) const;
  
  Particle subsample_move(RandomNumberGenerator &rng,
                          const Particle &particle) const;
  
  bool terminate() const;
  bool terminate(const Particle &current) const; // (C551)
  
  virtual MCMC* get_mcmc()=0;
  virtual const MCMC* get_mcmc() const=0;
  
  Parameters get_current_algorithm_parameters() const;

  // Adaptation output (dev/plan.md 3.2): from start_recording_adaptation on,
  // each stored iteration also stores the move's adaptation trace;
  // finish_adaptation stores its final state.
  void start_recording_adaptation();
  void finish_adaptation();
  size_t adaptation_trace_columns() const;
  size_t adaptation_final_columns() const;
  size_t fill_adaptation_trace_transposed(arma::mat &destination,
                                          size_t first_column) const;
  void fill_adaptation_final(arma::mat &destination,
                             size_t column) const;
  void adaptation_names(std::vector<std::string> &trace_names,
                        std::vector<std::string> &final_names) const;

  // Per-iteration diagnostics (nuts; C212): note_diagnostics gives each
  // iteration's row, stored with the iteration if it is stored (thin), and
  // counted towards the divergences after warm-up (column "divergent").
  void start_recording_diagnostics(const std::vector<std::string> &names);
  void note_diagnostics(const double* row, bool after_warm_up);
  size_t diagnostics_columns() const { return this->diagnostics ? this->diagnostics->names.size() : 0; }
  bool records_signs() const { return this->signs_recorded; }
  size_t fill_signs(std::vector<double> &destination) const;
  size_t fill_diagnostics_transposed(arma::mat &destination,
                                     size_t first_column) const;
  void diagnostics_names(std::vector<std::string> &names) const;
  void count_divergences(size_t &divergent, size_t &iterations) const;
  void count_bound_violations(size_t &violations) const;
  void record_names(std::vector<std::string> &names) const;
  size_t fill_record(const std::string &name, std::vector<double> &rows, size_t &width) const;

  // (WS, dev/algorithms/smc.md) with index not NULL, each state stored from
  // now on keeps its adaptive summary over index and its target over it
  // (its cached value), from which its weight at an SMC's next target is
  // computed (stored_state_log_incremental_weights); NULL: none kept
  void capture_state_summaries(const Index* index);
  bool stored_state_log_incremental_weights(const Parameters &schedule,
                                            std::vector<double> &values) const;
  bool last_stored_is_final() const { return this->last_iteration_stored; }
  void keep_only_final_state();

protected:

  // (behind one pointer, NULL for moves without diagnostics: a chain's output
  // costs other moves 8 bytes)
  struct Diagnostics
  {
    std::vector<std::string> names;
    std::vector<double> rows;     // stored iterations, row after row
    std::vector<double> pending;  // the latest iteration's row
    std::vector<size_t> divergent_columns; // ("divergent", or "moveK.divergent" in a scan)
    size_t divergent_after_warm_up = 0;
    std::vector<size_t> violation_columns; // (C521: "bound_violations", or "moveK.bound_violations")
    size_t violations_after_warm_up = 0;
    // (C528) each variable's skeleton rows (iteration, time, kind, x, v), the
    // rows' width, and the last time added (a run is added once)
    size_t stored_iterations = 0;
    // (C534) and each variable's recorded gradients: the records by their
    // dataset's name, with the rows' width and the last time or count added
    std::map<std::string, std::vector<double>> records;
    std::map<std::string, size_t> record_width;
    std::map<std::string, double> record_last;
    size_t iterations_after_warm_up = 0;
  };
  std::unique_ptr<Diagnostics> diagnostics;
  // (WS) the stored states' summaries (behind one pointer, NULL unless an SMC
  // asked for them): for each stored state, its summary (size numbers) then
  // its target; available false once a state had none (size -1 until the
  // first stored state)
  struct StateSummaries
  {
    const Index* index = NULL;
    int size = -1;
    bool available = true;
    std::vector<double> values;
  };
  std::unique_ptr<StateSummaries> state_summaries;
  void capture_state_summary(const Particle &particle_in);
  // (dev/plan.md 3.22 U9 R2) each stored iteration's sign, when a factor's
  // estimate may be negative
  bool signs_recorded = false;
  std::vector<double> signs;

  bool records_adaptation = false;
  size_t adaptation_columns = 0;
  std::vector<double> adaptation_trace; // stored iterations, row after row
  std::vector<double> adaptation_final;

  size_t iteration_counter;
  
  // Stored here.
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<MCMCTermination> termination;
  
  void make_copy(const StandardMCMCOutput &another);
  
  // The current state of the chain: what back() returns.
  Particle current;

  // Stored iterations (dev/plan.md 2.5, "Stage 2 - concrete design", item
  // 2): their parameter values and, as extra columns, one compact record per
  // factor (LikelihoodEstimatorOutput::compact_value). A stored MCMC
  // iteration then costs 8 (d + number of factors) bytes instead of a
  // Particle (about 1.7 KB at d = 1).
  SampleStore store;

  // Full copies of the stored iterations, used instead of the store when an
  // iteration cannot be stored compactly: ensemble factor variables, or a
  // factor output without a compact record (density/synthetic likelihood,
  // annealed, nested algorithms, ...). Decided at the first stored
  // iteration (rich_storage).
  std::deque<Particle> output;
  // (AS6) whether the chain's last iteration was stored (then the last stored
  // state is the current state, as it was when stored)
  bool last_iteration_stored = false;
  bool storage_decided;
  bool rich_storage;

  // Store every thin-th iteration only (the current state is always kept).
  size_t thin;
  size_t burn_in = 0;
  size_t number_of_iterations_seen;

  std::vector<double> compact_scratch;
  
  std::deque<Parameters> algorithm_parameters;
  
};
}

#endif
