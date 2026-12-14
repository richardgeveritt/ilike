#include "composite_mcmc_adaptor.h"

namespace ilike
{

CompositeMCMCAdaptor::CompositeMCMCAdaptor()
:MCMCAdaptor()
{
}

CompositeMCMCAdaptor::~CompositeMCMCAdaptor()
{
}

CompositeMCMCAdaptor::CompositeMCMCAdaptor(const CompositeMCMCAdaptor &another)
:MCMCAdaptor(another)
{
  for (const auto &adaptor : another.adaptors)
    this->adaptors.push_back(std::unique_ptr<MCMCAdaptor>(adaptor->duplicate()));
}

MCMCAdaptor* CompositeMCMCAdaptor::duplicate() const
{
  return new CompositeMCMCAdaptor(*this);
}

void CompositeMCMCAdaptor::add(MCMCAdaptor* adaptor)
{
  adaptor->set_proposal(this->proposal);
  this->adaptors.push_back(std::unique_ptr<MCMCAdaptor>(adaptor));
}

void CompositeMCMCAdaptor::set_proposal(ProposalKernel* proposal_in)
{
  MCMCAdaptor::set_proposal(proposal_in);
  for (auto &adaptor : this->adaptors)
    adaptor->set_proposal(proposal_in);
}

void CompositeMCMCAdaptor::prepare_for_move()
{
  for (auto &adaptor : this->adaptors)
    adaptor->prepare_for_move();
}

void CompositeMCMCAdaptor::adapt(const AdaptationStep &step)
{
  bool all_stopped = true;
  for (auto &adaptor : this->adaptors)
  {
    adaptor->adapt_unless_stopped(step);
    if (!adaptor->has_until() || !adaptor->has_stopped())
      all_stopped = false;
  }
  if (all_stopped)
    this->stopped = true;
}

void CompositeMCMCAdaptor::append_state(std::vector<std::string> *names, std::vector<double> *values, bool final, const std::string &prefix) const
{
  for (const auto &adaptor : this->adaptors)
    adaptor->append_state(names, values, final, prefix);
}

bool CompositeMCMCAdaptor::needs_acceptance() const
{
  for (const auto &adaptor : this->adaptors)
    if (adaptor->needs_acceptance())
      return true;
  return false;
}

}
