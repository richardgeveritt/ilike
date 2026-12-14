#ifndef GAUSSIANNOISEPROPOSALKERNEL_H
#define GAUSSIANNOISEPROPOSALKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include <algorithm>

#include "proposal_kernel.h"
#include "particle.h"
#include "distributions.h"
#include "ilike_header.h"

namespace ilike
{

// (TW2) independent Gaussian blocks stacked into one: means one after
// another, the covariances on the diagonal
inline void stack_gaussian_blocks(const std::vector<arma::colvec> &means, const std::vector<arma::mat> &covariances,
                                  arma::colvec &mean, arma::mat &covariance)
{
  arma::uword total = 0;
  for (const arma::colvec &m : means)
    total += m.n_elem;
  mean.set_size(total);
  covariance.zeros(total, total);
  arma::uword start = 0;
  for (size_t j = 0; j < means.size(); ++j)
  {
    arma::uword n = means[j].n_elem;
    if (n == 0)
      continue;
    mean.subvec(start, start + n - 1) = means[j];
    covariance.submat(start, start, start + n - 1, start + n - 1) = covariances[j];
    start += n;
  }
}

// (TW2) the keys of a kernel's per-variable information, sorted, so that
// the stacking order does not depend on the hash map's
template<class Map>
inline std::vector<std::string> sorted_keys(const Map &map)
{
  std::vector<std::string> keys;
  for (auto i = map.begin(); i != map.end(); ++i)
    keys.push_back(i->first);
  std::sort(keys.begin(), keys.end());
  return keys;
}

class GaussianNoiseProposalKernel : public ProposalKernel
{
  
public:
  
  GaussianNoiseProposalKernel();
  virtual ~GaussianNoiseProposalKernel();
  
  GaussianNoiseProposalKernel(const GaussianNoiseProposalKernel &another);
  
  void operator=(const GaussianNoiseProposalKernel &another);
  virtual GaussianNoiseProposalKernel* gaussian_noise_proposal_kernel_duplicate() const=0;
  
  bool can_be_evaluated() const;
  
  void set_data(Data* data_in);
  
protected:
  
  void make_copy(const GaussianNoiseProposalKernel &another);
  
};
}

#endif
