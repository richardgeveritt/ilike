#ifndef BALANCEHEURISTICFACTOR_H
#define BALANCEHEURISTICFACTOR_H

#include "distribution_factor.h"

namespace ilike
{

class MixtureProposalKernel;

// (dev/algorithms/smc.md MIS-3; Medina-Aguayo & Everitt 2025, section 3) The
// factor nu_l(x) of the extended target gamma(x) nu_l(x) on the point x and
// the component l that drew it: nu_l = omega_l, the mixture's heuristic's
// share of x for component l (balance: c_l q_l(x) / psi(x)). Since
// sum_l nu_l(x) = 1, the extended target's normalising constant is Z. In SMC
// it is annealed with the model's factors, from the path's start
// c_l q_l(x) (the mixture's density in its extended mode), so that a
// particle's moves, which keep l, target eta(x | l) propto
// (c_l q_l)^(1 - beta) (gamma nu_l)^beta. It reads the mixture, which the
// SMC's simulator owns (as the path factor q^(1 - p) does).
class BalanceHeuristicFactor : public DistributionFactor
{
public:

  BalanceHeuristicFactor(const MixtureProposalKernel *mixture_in);
  virtual ~BalanceHeuristicFactor();
  BalanceHeuristicFactor(const BalanceHeuristicFactor &another);
  void operator=(const BalanceHeuristicFactor &another);
  Factor* duplicate() const;
  DistributionFactor* distribution_factor_duplicate() const;

  double distribution_evaluate(const Parameters &input) const;
  arma::mat distribution_evaluate_gradient(const std::string &variable, const Parameters &input) const;
  bool gradient_available(const std::string &variable) const;

private:

  const MixtureProposalKernel *mixture; // (not owned)
};

}

#endif
