#include "subspace_prior_smc_adaptor.h"
#include "pcn_proposal_kernel.h"

namespace ilike
{

SubspacePriorSMCAdaptor::SubspacePriorSMCAdaptor(std::shared_ptr<SubspaceBasis> basis_in, const std::string &block_in)
  : SMCAdaptor(), basis(basis_in), block(block_in)
{
}

SubspacePriorSMCAdaptor::~SubspacePriorSMCAdaptor()
{
}

SubspacePriorSMCAdaptor::SubspacePriorSMCAdaptor(const SubspacePriorSMCAdaptor &another)
  : SMCAdaptor(another), basis(another.basis), block(another.block), set_for_version(another.set_for_version)
{
}

void SubspacePriorSMCAdaptor::operator=(const SubspacePriorSMCAdaptor &another)
{
  if (this == &another)
    return;
  SMCAdaptor::operator=(another);
  this->basis = another.basis;
  this->block = another.block;
  this->set_for_version = another.set_for_version;
}

SMCAdaptor* SubspacePriorSMCAdaptor::duplicate() const
{
  return new SubspacePriorSMCAdaptor(*this);
}

void SubspacePriorSMCAdaptor::smc_adapt(SMCOutput* current_state)
{
  if (!this->basis->is_estimated() || (this->basis->get_version() == this->set_for_version))
    return;
  PCNProposalKernel* pcn = dynamic_cast<PCNProposalKernel*>(this->proposal);
  if (pcn == NULL)
    Rcpp::stop("subspace " + this->basis->get_name() + ": the prior's moments are for a pcn proposal.");
  // (AS7) a points variable: the active block's prior given every row's
  // inactive part is not one row's conditional (the inactive block of any
  // subspace is moved by the pcn kernel's subspace mode, AS8)
  if (this->basis->points() > 0)
    Rcpp::stop("subspace " + this->basis->get_name() + ": pcn and prior on the active block of a points variable are not available "
               "(a given every point is not one row's conditional); move a with another proposal.");
  arma::mat gain, covariance;
  this->basis->block_prior(this->block, gain, covariance);
  const std::string other = (this->block == "active") ? "inactive" : "active";
  pcn->set_gaussian(arma::colvec(covariance.n_rows, arma::fill::zeros), covariance,
                    this->basis->block_variable(other), gain);
  this->set_for_version = this->basis->get_version();
}

void SubspacePriorSMCAdaptor::ensemble_adapt(EnsembleKalmanOutput* current_state)
{
  Rcpp::stop("subspace " + this->basis->get_name() + ": moves on a subspace are for SMC.");
}

}
