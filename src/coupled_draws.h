#ifndef COUPLEDDRAWS_H
#define COUPLEDDRAWS_H

#include <RcppArmadillo.h>
#include <algorithm>
#include <map>
#include <string>
#include <vector>
#include "distributions.h"

namespace ilike
{

// (unbiased MCMC, dev/algorithms/unbiased-mcmc.md UM-8.5, UM-8.6) The second
// half of a maximal coupling of two categorical distributions p (chain X's,
// from which X drew) and q (chain Y's) (Jacob, O'Leary & Atchade 2020, section
// 4.1): Y keeps X's index i with probability min(1, q_i/p_i), else draws from
// the residual (q - min(p, q)), normalised. Given X's draw from p, Y's index
// has the law q. The residual is computed once, so that many draws (a
// generation's ancestors) cost O(log N) each.
class CoupledCategorical
{
public:
  CoupledCategorical(const arma::colvec &p_in, const arma::colvec &q_in)
  : p(p_in), q(q_in), cumulative(q_in.n_elem)
  {
    double total = 0.0;
    for (arma::uword k = 0; k < this->q.n_elem; ++k)
    {
      total = total + std::max(0.0, this->q[k] - ((k < this->p.n_elem) ? this->p[k] : 0.0));
      this->cumulative[k] = total;
    }
  }
  size_t follow(RandomNumberGenerator &rng, size_t drawn) const
  {
    if ((drawn < this->p.n_elem) && (drawn < this->q.n_elem) && (this->p[drawn] > 0.0) &&
        (runif(rng)*this->p[drawn] <= this->q[drawn]))
      return drawn;
    const double total = (this->cumulative.n_elem > 0) ? this->cumulative[this->cumulative.n_elem - 1] : 0.0;
    if (!(total > 0.0))
      return drawn;
    const double u = runif(rng)*total;
    const double* begin = this->cumulative.memptr();
    const double* found = std::upper_bound(begin, begin + this->cumulative.n_elem, u);
    return std::min(size_t(found - begin), size_t(this->cumulative.n_elem - 1));
  }
private:
  arma::colvec p;
  arma::colvec q;
  arma::colvec cumulative;
};

// the probabilities of normalised log weights
inline arma::colvec probabilities_of_log_weights(const arma::colvec &log_weights)
{
  if (log_weights.n_elem == 0)
    return arma::colvec();
  arma::colvec w = arma::exp(log_weights - log_weights.max());
  return w/arma::accu(w);
}

// (UM-8.6) The categorical draws of one coupled step of a conditional SMC
// move, by key: chain X's run records each draw's probabilities and indices;
// chain Y's run replaces each of its draws by the second half of the maximal
// coupling with X's (its extra uniforms from `generator`, so that the
// algorithm's own random numbers stay the same in both runs). A draw X did not
// make is left as Y's own.
struct CoupledCategoricalDraws
{
  bool following = false;
  RandomNumberGenerator generator;
  struct Record
  {
    arma::colvec probabilities;
    std::vector<size_t> chosen;
  };
  std::map<std::string, Record> records;
  // the indices from position first on are the draw's
  void couple(const std::string &key, const arma::colvec &probabilities, std::vector<size_t> &indices, size_t first = 0)
  {
    if (!this->following)
    {
      Record &record = this->records[key];
      record.probabilities = probabilities;
      record.chosen.assign(indices.begin() + std::min(first, indices.size()), indices.end());
      return;
    }
    auto found = this->records.find(key);
    if ((found == this->records.end()) || (found->second.probabilities.n_elem != probabilities.n_elem) ||
        (found->second.chosen.size() + first != indices.size()))
      return;
    CoupledCategorical coupling(found->second.probabilities, probabilities);
    for (size_t k = first; k < indices.size(); ++k)
      indices[k] = coupling.follow(this->generator, found->second.chosen[k - first]);
  }
  size_t couple_one(const std::string &key, const arma::colvec &probabilities, size_t index)
  {
    std::vector<size_t> indices(1, index);
    this->couple(key, probabilities, indices);
    return indices[0];
  }
};

}

#endif
