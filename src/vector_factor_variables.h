#ifndef VECTORFACTORVARIABLES_H
#define VECTORFACTORVARIABLES_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include <memory>
#include <string>
#include "factor_variables.h"

namespace ilike
{

class VectorFactors;

class LikelihoodEstimatorOutput;

class VectorFactorVariables : public FactorVariables
{
  
public:
  
  VectorFactorVariables();
  
  VectorFactorVariables(const VectorFactors* vector_factors,
                        std::vector<LikelihoodEstimatorOutput*> likelihood_estimator_outputs_in);

  VectorFactorVariables(VectorFactors* vector_factors,
                        std::vector<LikelihoodEstimatorOutput*> likelihood_estimator_outputs_in,
                        Particle* particle_in);
  
  virtual ~VectorFactorVariables();
  
  VectorFactorVariables(const VectorFactorVariables &another);
  
  void operator=(const VectorFactorVariables &another);
  FactorVariables* duplicate() const;
  FactorVariables* copy_with_new_outputs(const Parameters &new_parameters,
                                         const Index* new_outputs_index) const;
  
  void evaluate_smcfixed_part_of_likelihoods(const Index* index);
  double evaluate_smcadaptive_part_given_smcfixed_likelihoods(const Index* index);
  void advance_at_caller_target();
  // (dev/plan.md 3.21 (c2''), F2) a new output for factor i at the
  // particle's parameters (a new run of its estimator, e.g. a filter with
  // more particles); returns the change in the factor's value
  double replace_output(size_t i);
  
  double evaluate_likelihoods(const Index* index) const;
  bool simulation_pending(const Index* index) const;
  // (DA3) factor i's partner by common seeds (NULL: none)
  const LikelihoodEstimatorOutput* paired_output(size_t i) const;
  // (DA4) each output's cached value set from its adaptive summary at these
  // parameters (a screen's tolerance chosen by pass(eps, A))
  void set_values_from_summary(const Index* index, const double* values, const Parameters &parameters);
  double evaluate_likelihoods_with_threshold(const Index* index, double threshold, bool &below) const;
  double get_cached_likelihoods(const Index* index) const;
  double subsample_get_cached_likelihoods(const Index* index) const;
  FactorVariables* subsample_copy_with_new_outputs(const Parameters &new_parameters,
                                                   const Index* new_outputs_index) const;
  std::vector<size_t> find_changed_exact_factors(const Index* new_outputs_index) const;
  
  void subsample_evaluate_smcfixed_part_of_likelihoods(const Index* index);
  double subsample_evaluate_smcadaptive_part_given_smcfixed_likelihoods(const Index* index);

  double subsample_evaluate_likelihoods(const Index* index) const;
  
  arma::mat direct_get_gradient_of_log(const std::string &variable) const;
  
  arma::mat direct_subsample_get_gradient_of_log(const std::string &variable) const;
  
  arma::mat direct_get_hessian_of_log_at(const Index* index,
                                         const std::vector<std::string> &variables,
                                         const Parameters &at) const;
  std::vector<arma::mat> direct_get_gradients_of_log_at(const Index* index,
                                                        const std::vector<std::string> &variables,
                                                        const Parameters &at) const;
  std::vector<arma::mat> direct_get_gradients_of_log(const Index* index,
                                                     const std::vector<std::string> &variables) const;
  double evaluate_likelihoods_with_gradients(const Index* index,
                                             const std::vector<std::string> &variables,
                                             std::vector<arma::mat> &gradients);
  arma::mat direct_get_gradient_of_log(const Index* index,
                                       const std::string &variable) const;
  
  arma::mat direct_subsample_get_gradient_of_log(const Index* index,
                                                 const std::string &variable) const;
  arma::mat direct_get_subsampled_gradient_of_log(const Index* index,
                                                  const std::string &variable,
                                                  size_t m,
                                                  RandomNumberGenerator &rng,
                                                  const Parameters &x) const; // (C532; x, C535)
  arma::mat direct_get_control_variate_gradient_of_log(const Index* index,
                                                       const std::string &variable,
                                                       size_t m,
                                                       RandomNumberGenerator &rng,
                                                       const Parameters &x,
                                                       const Parameters &centre,
                                                       const std::map<size_t, arma::mat> &full) const; // (C533; x, C535)
  std::map<size_t, arma::mat> subsampled_gradients_at(const Index* index,
                                                      const std::string &variable,
                                                      size_t m,
                                                      const Parameters &centre) const; // (C533)
  
  const Factors* get_factors() const;
  
  void forget_you_were_already_written_to_file();
  
  void write_to_file(const std::string &directory_name,
                     const std::string &index) const;

  // (AS6) see FactorVariables::write_to_file_with_current
  void write_to_file_with_current(const std::string &directory_name,
                                  const std::string &index,
                                  const FactorVariables* current) const;
  // see FactorVariables::write_compact_values_with_current
  void write_compact_values_with_current(const std::string &directory_name,
                                         const std::string &index,
                                         const double *values) const;

  void redo_carry_over(const FactorVariables* source,
                       const Parameters &new_parameters,
                       const Index* index);
  bool recycle_with_new_outputs(const FactorVariables* source,
                                const Parameters &new_parameters,
                                const Index* new_outputs_index);

  bool recycle_all_outputs(const Factors* factors,
                           const Parameters &new_parameters);
  void give_objects_for_reuse();

  int adaptive_summary_size(const Index* index) const;
  void adaptive_summary(const Index* index, double* values) const;
  double smcadaptive_from_summary(const Index* index,
                                  const double* values,
                                  const Parameters &parameters) const;
  bool summaries_need_points(const Index* index) const;
  void smcadaptive_from_summaries(const Index* index,
                                  const double* values,
                                  size_t stride,
                                  size_t n,
                                  const Parameters &parameters,
                                  double* results,
                                  const SampleStore* points = NULL,
                                  size_t first_point = 0) const;

  bool restore_from_summary(const Index* index,
                            const Index* other_index,
                            const double* values,
                            const Parameters &parameters,
                            const Parameters* variables = NULL);

  bool repoint_to(const Factors* factors);
  void redraw_on_final_step(const Index* index);
  void refresh_after_smc_adapt(const Index* index);

  bool may_be_negative() const;
  double sign() const;
  bool has_compact_values() const;
  size_t number_of_compact_values() const;
  void compact_values(double *values) const;
  void write_compact_values(const std::string &directory_name,
                            const std::string &index,
                            const double *values) const;
  
  void close_ofstreams();
  
  // In-place moves (dev/plan.md I4c-2): factor i's output; a new output of
  // factor i for parameters (made and simulated as a proposal's would be),
  // put in place of the current one, which is returned.
  LikelihoodEstimatorOutput* get_output(size_t i) const;
  size_t number_of_outputs() const { return this->likelihood_estimator_outputs.size(); }
  // (C368, dev/algorithms/conditional-smc.md C4 case B) redraw mode: the
  // estimates of these factors, when evaluated with other values of these
  // variables than they were drawn at, are drawn again there from their own
  // seeds (common random numbers: Zhat(theta', u, s) for Zhat(theta, u, s));
  // set on an annealed path's particles for the estimates reading the moved
  // variables
  void set_redraw(const std::vector<size_t> &factors, const std::vector<std::string> &variables, const std::string &who)
  {
    this->redraw_factors = factors;
    this->redraw_variables = variables;
    this->redraw_who = who;
  }
  std::unique_ptr<LikelihoodEstimatorOutput> replace_with_new_output(size_t i, const Parameters &parameters);
  void put_back_output(size_t i, std::unique_ptr<LikelihoodEstimatorOutput> output);

protected:
  
  // not stored here
  const VectorFactors* vector_factors;
  
  void make_copy(const VectorFactorVariables &another);
  
  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::vector<std::unique_ptr<LikelihoodEstimatorOutput>> likelihood_estimator_outputs;
  std::vector<size_t> redraw_factors;
  std::vector<std::string> redraw_variables;
  std::string redraw_who;
  void redraw_if_moved(size_t factor) const;

  // The factor directory names (directory + "/factorK") for the directory
  // they were last built for: write_compact_values is called once per stored
  // iteration with the same directory, and building the names each time was
  // most of the cost of writing a chain's factor records. Not copied. Behind
  // a pointer (NULL until first used) so that the many particles that never
  // write compact records (IS, SMC) carry 8 bytes, not two containers.
  struct FactorDirectories
  {
    std::string directory;
    std::vector<std::string> names;
  };
  mutable std::unique_ptr<FactorDirectories> factor_directories;
  // write_compact_values, and with with_current its _with_current form
  void write_compact(const std::string &directory_name,
                     const std::string &index,
                     const double *values,
                     bool with_current) const;

};
}

#endif
