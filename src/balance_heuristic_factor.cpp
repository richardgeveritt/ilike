#include "balance_heuristic_factor.h"
#include "mixture_proposal_kernel.h"

namespace ilike
{

BalanceHeuristicFactor::BalanceHeuristicFactor(const MixtureProposalKernel *mixture_in)
  : DistributionFactor(), mixture(mixture_in)
{
}

BalanceHeuristicFactor::~BalanceHeuristicFactor()
{
}

BalanceHeuristicFactor::BalanceHeuristicFactor(const BalanceHeuristicFactor &another)
  : DistributionFactor(another), mixture(another.mixture)
{
}

void BalanceHeuristicFactor::operator=(const BalanceHeuristicFactor &another)
{
  if (this == &another)
    return;
  DistributionFactor::operator=(another);
  this->mixture = another.mixture;
}

Factor* BalanceHeuristicFactor::duplicate() const
{
  return new BalanceHeuristicFactor(*this);
}

DistributionFactor* BalanceHeuristicFactor::distribution_factor_duplicate() const
{
  return new BalanceHeuristicFactor(*this);
}

double BalanceHeuristicFactor::distribution_evaluate(const Parameters &input) const
{
  return this->mixture->log_partition_weight(input);
}

arma::mat BalanceHeuristicFactor::distribution_evaluate_gradient(const std::string &variable, const Parameters &input) const
{
  return this->mixture->log_partition_weight_gradient(variable, input);
}

bool BalanceHeuristicFactor::gradient_available(const std::string &variable) const
{
  return this->mixture->independent_gradient_available(variable);
}

}
