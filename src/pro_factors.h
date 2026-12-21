#ifndef PROFACTORS_H
#define PROFACTORS_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include "likelihood_factor.h"
#include "custom_independent_proposal_kernel.h"

namespace ilike
{

class PlateLikelihoodEstimator;

// (GB5, dev/algorithms/generalised-bayes.md GB-5) predictively oriented
// (PrO) posteriors, factor f = pro(lik, copies = m, rate = w): the model's
// parameters are replicated m times (the language rewrites each prior v ~
// d(…) as v[j] ~ d(…) for j = 1, …, m, so a scalar is an m-vector, and a
// vector's prior v[k] ~ … or v ~ mvnorm(…) as v[j, k] ~ … or v[j, ] ~
// mvnorm(…), one row per copy), and the
// factor scores the mixture predictive m^-1 sum_j P_{theta_j}:
// exp(-w sum_i S(mixture, y_i)).

// the parameters of copy j (from 0): each replicated variable's row j, as a column
Parameters pro_copy(const Parameters &parameters, const std::vector<std::string> &variables, arma::uword j);
// (GB-17) whether variable is copy j of a copied matrix (named <name>_(j + 1))
bool pro_matrix_copy(const std::string &variable, const std::vector<std::string> &variables, const Parameters &parameters,
                     std::string &name, arma::uword &j);

// the log score: w sum_i log(m^-1 sum_j p(y_i | theta_j)), with log p(y_i |
// theta_j) the terms of the likelihood written as model statements (one term
// per observation), evaluated at each copy
class ProLogScoreFactor : public LikelihoodFactor
{
public:
  ProLogScoreFactor(PlateLikelihoodEstimator* plate_in, size_t copies_in,
                    const std::vector<std::string> &variables_in, double rate_in, Data* data_in);
  virtual ~ProLogScoreFactor();
  ProLogScoreFactor(const ProLogScoreFactor &another);
  void operator=(const ProLogScoreFactor &another);
  Factor* duplicate() const;
  LikelihoodFactor* likelihood_factor_duplicate() const;
  double likelihood_evaluate(const Parameters &input) const;
  arma::mat likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const;
  std::vector<double> term_values(const Parameters &input) const; // (GB13)
protected:
  void specific_set_data();
  void make_copy(const ProLogScoreFactor &another);
  arma::colvec term_weights(const Parameters &input, arma::uword n) const; // (GB11)
  std::shared_ptr<PlateLikelihoodEstimator> plate;
  size_t copies;
  std::vector<std::string> variables;
  double rate;
};

// a scoring rule's simulations of the mixture: number_of_points / m
// simulations of the inner simulator at each copy, pooled (so the scoring
// rule, with equal weights, scores the mixture)
class CopiesSimulator : public CustomIndependentProposalKernel
{
public:
  CopiesSimulator(IndependentProposalKernel* inner_in, size_t copies_in, const std::vector<std::string> &variables_in);
  virtual ~CopiesSimulator();
  CopiesSimulator(const CopiesSimulator &another);
  void operator=(const CopiesSimulator &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;
  IndependentProposalKernel* independent_proposal_kernel_duplicate() const;
  Parameters independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const;
  void independent_simulate_many(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters,
                                 size_t number_of_points, std::vector<Parameters> &output) const;
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const;
  // (the inner simulator's proposal parameters are the ones given here)
  void set_proposal_parameters(Parameters* proposal_parameters_in);
  // (GB-19 S3b2) the inner simulator's data (with covariates, it simulates at them)
  void set_data(Data* data_in) { this->inner->set_data(data_in); }
  // (dev/efficiency.md, parallel sbi factors) the simulator of each copy
  const IndependentProposalKernel* get_inner() const { return this->inner.get(); }
protected:
  void make_copy(const CopiesSimulator &another);
  std::shared_ptr<IndependentProposalKernel> inner;
  size_t copies;
  std::vector<std::string> variables;
};

}

#endif
