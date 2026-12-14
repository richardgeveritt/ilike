#ifndef HMMINDEX_H
#define HMMINDEX_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include "index.h"

namespace ilike
{

class HMMIndex : public Index
{
  
public:
  
  HMMIndex();
  HMMIndex(const std::vector<size_t> &factor_indices_time_zero_in,
           //bool evaluate_prior_in,
           const std::vector<size_t> &factor_indices_time_not_zero_in,
           bool evaluate_transition_model_in,
           size_t first_time_index_in);
  
  virtual ~HMMIndex();
  
  HMMIndex(const HMMIndex &another);
  
  void operator=(const HMMIndex &another);
  Index* duplicate() const;
  HMMIndex* hmm_index_duplicate() const;
  
  std::vector<size_t>::const_iterator begin() const;
  std::vector<size_t>::const_iterator end() const;
  
  size_t size() const;
  
  arma::uvec get_uvec() const;

  void set_time_index(size_t time_index_in);
  
  bool get_transition_model() const;
  // (TW3) a twisted filter's proposal is evaluated, so the transition
  // model's density enters the weights
  void set_evaluate_transition_model(bool evaluate) { this->evaluate_transition_model = evaluate; }
  // (SD2) a bridge step between observation times: no measurement is
  // evaluated (set_time_index sets it back to observed)
  void set_observed(bool observed_in) { this->observed = observed_in; }

protected:
  
  void make_copy(const HMMIndex &another);
  
  size_t time_index;
  size_t first_time_index;
  
  // If time = 0, which parts of HMMFactors are we evaluating?
  std::vector<size_t> likelihood_indices_time_zero;
  
  // If time is not zero, which parts of HMMFactors are we evaluating?
  std::vector<size_t> likelihood_indices_time_not_zero;
  bool evaluate_transition_model;
  bool observed = true; // (SD2)
  // the factors evaluated now: none at a bridge step
  const std::vector<size_t> &current() const;
  
};
}

#endif
