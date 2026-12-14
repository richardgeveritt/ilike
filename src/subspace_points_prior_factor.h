#ifndef SUBSPACEPOINTSPRIORFACTOR_H
#define SUBSPACEPOINTSPRIORFACTOR_H

#include <memory>
#include <string>
#include "distribution_factor.h"
#include "subspace_basis.h"

namespace ilike
{

// (dev/algorithms/active-subspaces.md AS7) The prior of adaptive AS-SMC's
// points T (N rows sharing their active part in the subspace's basis) is
// p(a) prod_n p(i^n | a). T's statements (C438's rows) give prod_n p(T_n) =
// p(a)^N prod_n p(i^n | a) there; this factor is the correction
// -(N - 1) log p_a(a), a = A'(T_1 - c), with p_a theta's Gaussian prior of the
// active coordinates in the current basis. A prior term: it joins the moves'
// targets, not the annealing nor the basis estimate. 0 before the subspace is
// estimated (no move runs then).
class SubspacePointsPriorFactor : public DistributionFactor
{
public:

  SubspacePointsPriorFactor(std::shared_ptr<SubspaceBasis> basis_in, const std::string &variable_in);
  virtual ~SubspacePointsPriorFactor();
  SubspacePointsPriorFactor(const SubspacePointsPriorFactor &another);
  void operator=(const SubspacePointsPriorFactor &another);
  Factor* duplicate() const;
  DistributionFactor* distribution_factor_duplicate() const;

  double distribution_evaluate(const Parameters &input) const;
  arma::mat distribution_evaluate_gradient(const std::string &variable, const Parameters &input) const;
  bool gradient_available(const std::string &variable) const { return variable == this->variable; }

private:

  // a's prior: mean 0 (c is the prior mean) and covariance A' Sigma A
  void a_prior(arma::mat &inverse_covariance, double &log_determinant) const;
  std::shared_ptr<SubspaceBasis> basis;
  std::string variable;
};

}

#endif
