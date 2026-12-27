#ifndef COMPOSITEMCMCADAPTOR_H
#define COMPOSITEMCMCADAPTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <vector>
#include "mcmc_adaptor.h"

namespace ilike
{

// (P, dev/algorithms/optimisation.md) adapt = [a, b, …] on an MCMC move:
// several adaptors of one kernel, applied in order after each move, each
// with its own until = … (as smc_adapt = [gaussian(), esjd(…)] for SMC,
// C211). It needs the acceptance rate when any of them does, and stops when
// every one with an until has stopped. (Its own until is not set, so the
// move's warm-up is not marked in the diagnostics.)
class CompositeMCMCAdaptor : public MCMCAdaptor
{
public:
  CompositeMCMCAdaptor();
  virtual ~CompositeMCMCAdaptor();
  CompositeMCMCAdaptor(const CompositeMCMCAdaptor &another);
  MCMCAdaptor* duplicate() const;
  void add(MCMCAdaptor* adaptor, const std::string &label); // (takes ownership; label: for the step at which it stopped)
  void set_proposal(ProposalKernel* proposal_in);
  void prepare_for_move();
  void adapt(const AdaptationStep &step);
  void append_state(std::vector<std::string> *names, std::vector<double> *values, bool final, const std::string &prefix) const;
  bool needs_acceptance() const;
  std::string state_label() const { return "the adaptors"; }
protected:
  std::vector<std::unique_ptr<MCMCAdaptor>> adaptors;
  std::vector<std::string> labels;
};

}

#endif
