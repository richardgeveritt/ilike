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
:MCMCAdaptor(another), labels(another.labels)
{
  for (const auto &adaptor : another.adaptors)
    this->adaptors.push_back(std::unique_ptr<MCMCAdaptor>(adaptor->duplicate()));
}

MCMCAdaptor* CompositeMCMCAdaptor::duplicate() const
{
  return new CompositeMCMCAdaptor(*this);
}

void CompositeMCMCAdaptor::add(MCMCAdaptor* adaptor, const std::string &label)
{
  adaptor->set_proposal(this->proposal);
  this->adaptors.push_back(std::unique_ptr<MCMCAdaptor>(adaptor));
  this->labels.push_back(label);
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
  for (size_t k = 0; k < this->adaptors.size(); ++k)
  {
    this->adaptors[k]->append_state(names, values, final, prefix);
    // with until =: the adaptation step at which it stopped (0: it did not), as for one adaptor
    if (final && this->adaptors[k]->has_until())
    {
      if (names != NULL)
        names->push_back(prefix + this->labels[k] + ".adaptation_stopped_at");
      if (values != NULL)
        values->push_back(double(this->adaptors[k]->stopped_at()));
    }
  }
}

bool CompositeMCMCAdaptor::needs_acceptance() const
{
  for (const auto &adaptor : this->adaptors)
    if (adaptor->needs_acceptance())
      return true;
  return false;
}

}
