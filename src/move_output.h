#ifndef MOVEOUTPUT_H
#define MOVEOUTPUT_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include <iostream>
#include "particle.h"
#include "ilike_header.h"

namespace ilike
{

class Ensemble;
class Particles;

// For outputs whose columns are matched by name (the adaptation of MCMC moves):
// the position in `all` of each of `names` (a name that occurs k times is
// matched to its occurrences in turn), and `names` added to `all` where missing.
std::vector<size_t> positions_of_names(const std::vector<std::string> &names, const std::vector<std::string> &all);
void add_missing_names(std::vector<std::string> &all, const std::vector<std::string> &names);

class MoveOutput
{
  
public:
  
  MoveOutput();
  virtual ~MoveOutput();
  
  MoveOutput(const MoveOutput &another);
  
  void operator=(const MoveOutput &another);
  virtual MoveOutput* duplicate() const=0;
  
  virtual Particle& back()=0;
  virtual Particle back() const=0;

  // The current state replaced from outside a chain (an SMC's transformation
  // of its particles between two steps), and with it the stored record of
  // that state, which is what the output is written from. (A caller that only
  // changes back() leaves an output that stores its states with the old one.)
  virtual void replace_current(Particle &&particle_in) { this->back() = std::move(particle_in); }
  
  virtual std::vector<Parameters> get_vector_of_parameters() const=0;
  
  virtual void write_vector_points(const std::vector<std::string> &variables,
                                   std::ofstream &file_stream,
                                   std::shared_ptr<Transform> transform) const=0;
  virtual void write_any_points(const std::vector<std::string> &variables,
                                std::ofstream &file_stream) const=0;

  // Returns all vector points as a matrix (one row per MCMC step / particle).
  virtual arma::mat get_matrix_of_vector_points(const std::vector<std::string> &variables,
                                                std::shared_ptr<Transform> transform) const=0;

  // Write this output's points into columns first_column, first_column + 1,
  // ... of destination (one column per point, the variables' values down
  // the column): the transpose of get_matrix_of_vector_points(variables,
  // NULL). Used to write all points of a generation without intermediate
  // copies. Returns the number of columns written.
  virtual size_t fill_vector_points_transposed(const std::vector<std::string> &variables,
                                               arma::mat &destination,
                                               size_t first_column) const
  {
    arma::mat m = this->get_matrix_of_vector_points(variables, NULL);
    if (m.n_rows > 0)
      destination.cols(first_column, first_column + m.n_rows - 1) = m.t();
    return m.n_rows;
  }
  
  // The adaptation trace (one row per stored point, columns as named by
  // adaptation_names) and the state at the end of the chain (one row), for
  // outputs of moves that adapt (dev/plan.md 3.2); none by default.
  virtual size_t adaptation_trace_columns() const { return 0; }
  virtual size_t adaptation_final_columns() const { return 0; }
  virtual size_t fill_adaptation_trace_transposed(arma::mat &destination,
                                                  size_t first_column) const { return 0; }
  virtual void fill_adaptation_final(arma::mat &destination,
                                     size_t column) const {}
  virtual void adaptation_names(std::vector<std::string> &trace_names,
                                std::vector<std::string> &final_names) const {}

  // Per-iteration diagnostics of moves that record them (nuts; C212): one
  // row per stored point; and the divergences after warm-up; none by default.
  virtual size_t diagnostics_columns() const { return 0; }
  // (dev/plan.md 3.22 U9 R2) the sign of each stored point, when a factor's
  // estimate may be negative (signed pseudo-marginal); none otherwise
  virtual bool records_signs() const { return false; }
  virtual size_t fill_signs(std::vector<double> &destination) const { return 0; }
  virtual size_t fill_diagnostics_transposed(arma::mat &destination,
                                             size_t first_column) const { return 0; }
  virtual void diagnostics_names(std::vector<std::string> &names) const {}
  virtual void count_divergences(size_t &divergent, size_t &iterations) const {}
  // (C521) zig_zag and bps: proposed event times where the rate passed its bound
  virtual void count_bound_violations(size_t &violations) const {}
  // (C528, C534) the records moves left with the chain's stored iterations,
  // by the name of their dataset: "skeleton_<variable>" (a PDMP's corners:
  // iteration, time, kind, x, v) and "gradient_<variable>" (a Langevin move's
  // start point and gradient: iteration, x, g); one record's rows (width
  // columns) appended to rows
  virtual void record_names(std::vector<std::string> &names) const {}
  virtual size_t fill_record(const std::string &name, std::vector<double> &rows, size_t &width) const { return 0; }

  // (WS, WP; dev/algorithms/smc.md) the stored states reduced to the
  // chain's final state (an SMC's output is each particle's final state);
  // nothing by default
  virtual void keep_only_final_state() {}

  virtual void write_factors(const std::string &directory_name,
                             const std::string &index) const=0;
  virtual void write_ensemble_factors(const std::string &directory_name,
                                      const std::string &index) const=0;
  
  virtual size_t length() const=0;

  // Make the factor variables of every particle held here belong to
  // `factors` (an object equal to theirs; dev/plan.md 2.6b, G5). False if not
  // possible (the default).
  virtual bool repoint_to(const Factors* factors) { return false; }
  // (dev/efficiency.md item 3) every particle it holds repointed to `home`
  // (Particle::repoint_home); false if not possible (the default)
  virtual bool repoint_home(const ParticleHome &home) { return false; }
  
  virtual void close_ofstreams()=0;
  
  virtual Parameters get_current_algorithm_parameters() const=0;
  
protected:
  
  void make_copy(const MoveOutput &another);

};
}

#endif
