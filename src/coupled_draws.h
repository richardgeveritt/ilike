#ifndef COUPLEDDRAWS_H
#define COUPLEDDRAWS_H

#include "linear_algebra.h"
#include "hooks.h"
#include <algorithm>
#include <map>
#include <functional>
#include <string>
#include <vector>
#include "distributions.h"
#include "transport_plan.h"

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
  // (UM-26) couple_one_transport's draws by the W2 coupling rather than the
  // maximal one (set by the coupled step from the move's coupling)
  bool transport = false;
  RandomNumberGenerator generator;
  struct Record
  {
    arma::colvec probabilities;
    std::vector<size_t> chosen;
    // (UM-26) the points of X's draw (one column each), for the W2 coupling
    arma::mat points;
    // (UM-27.3) a Gibbs block's draw: X's conditional (its mean, its draw)
    // in points, and the Cholesky factor of its precision here
    arma::mat matrix;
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
  // (UM-20) the order of a resampling's ancestors for schemes that draw them
  // jointly (stratified, systematic, residual). indices[first..] hold the
  // chain's ancestors, sorted; they are given to the positions in a uniformly
  // random order, which each chain's run uses in place of the scheme's own
  // (the theory takes the positions after the reference to be in a uniformly
  // random order, so this is the scheme's conditional law with that order).
  // X's sorted list is recorded; Y first pairs its ancestors with X's (equal
  // values together, the rest in increasing order), then both use the same
  // random order from `order`, so positions whose ancestors are equal in the
  // two chains get the same ancestor. Y's order is still uniform: a fixed
  // pairing followed by a uniform permutation drawn independently of it.
  void arrange(const std::string &key, std::vector<size_t> &indices, size_t first, RandomNumberGenerator &order)
  {
    first = std::min(first, indices.size());
    std::sort(indices.begin() + first, indices.end());
    const std::vector<size_t> sorted(indices.begin() + first, indices.end());
    const size_t n = sorted.size();
    std::vector<size_t> placed = sorted;
    if (!this->following)
    {
      Record &record = this->records[key];
      record.probabilities.reset();
      record.chosen = sorted;
    }
    else
    {
      auto found = this->records.find(key);
      if ((found != this->records.end()) && (found->second.chosen.size() == n))
      {
        const std::vector<size_t> &x = found->second.chosen;
        std::vector<size_t> open_positions, open_values;
        size_t i = 0, j = 0;
        while ((i < n) && (j < n))
        {
          if (x[i] == sorted[j])
          {
            placed[i] = sorted[j];
            ++i;
            ++j;
          }
          else if (x[i] < sorted[j])
            open_positions.push_back(i++);
          else
            open_values.push_back(sorted[j++]);
        }
        while (i < n)
          open_positions.push_back(i++);
        while (j < n)
          open_values.push_back(sorted[j++]);
        for (size_t k = 0; k < open_positions.size(); ++k)
          placed[open_positions[k]] = open_values[k];
      }
    }
    // a uniformly random order, the same in both chains
    std::vector<size_t> permutation(n);
    for (size_t k = 0; k < n; ++k)
      permutation[k] = k;
    for (size_t k = n; k > 1; --k)
      std::swap(permutation[k - 1], permutation[std::min(size_t(runif(order)*double(k)), k - 1)]);
    for (size_t k = 0; k < n; ++k)
      indices[first + k] = placed[permutation[k]];
  }
  // (UM-26; Xu, Fjelde, Sutton & Ge 2021, section 3.2) a draw of one of
  // several points (a column each): coupled maximally, or, with transport,
  // by the W2 coupling, the optimal transport plan P between X's
  // probabilities and Y's for the cost |x_i - y_j|^2, Y's index drawn from
  // P's row of X's index (so Y's index has Y's law: P's columns sum to it)
  size_t couple_one_transport(const std::string &key, const arma::colvec &probabilities, const arma::mat &points, size_t index)
  {
    if (!this->transport)
      return this->couple_one(key, probabilities, index);
    if (!this->following)
    {
      Record &record = this->records[key];
      record.probabilities = probabilities;
      record.chosen.assign(1, index);
      record.points = points;
      return index;
    }
    auto found = this->records.find(key);
    if ((found == this->records.end()) || (found->second.chosen.size() != 1) ||
        (found->second.points.n_rows != points.n_rows) || (found->second.points.n_cols != found->second.probabilities.n_elem) ||
        (points.n_cols != probabilities.n_elem))
      return index;
    const Record &x = found->second;
    arma::mat D(x.points.n_cols, points.n_cols);
    for (arma::uword i = 0; i < x.points.n_cols; ++i)
      for (arma::uword j = 0; j < points.n_cols; ++j)
        D(i, j) = arma::accu(arma::square(x.points.col(i) - points.col(j)));
    const arma::mat plan = transport_plan(x.probabilities, probabilities, D);
    const size_t i = x.chosen[0];
    const double row = (i < plan.n_rows) ? arma::accu(plan.row(i)) : 0.0;
    if (!(row > 0.0))
      return index;
    const double u = runif(this->generator)*row;
    double total = 0.0;
    for (arma::uword j = 0; j < plan.n_cols; ++j)
    {
      total += plan(i, j);
      if ((u < total) && (plan(i, j) > 0.0))
        return j;
    }
    for (arma::uword j = plan.n_cols; j > 0; --j)
      if (plan(i, j - 1) > 0.0)
        return j - 1;
    return index;
  }
  size_t couple_one(const std::string &key, const arma::colvec &probabilities, size_t index)
  {
    std::vector<size_t> indices(1, index);
    this->couple(key, probabilities, indices);
    return indices[0];
  }
};

// (UM-25) the record of the coupled step a kernel is making a proposal for
// (NULL outside one): set by ProposalKernel::build_coupled around the
// kernel's move_into, for kernels that couple a choice of their own
// (couples_by_choice); per thread, so parallel pairs do not share it
CoupledCategoricalDraws*& coupled_proposal_choice();

// (unbiased-mcmc.md UM-27.3, UM-30) a Gibbs block drawn exactly from its full
// conditional, in a coupled pair by common random numbers: X records its
// conditional (as the numbers `law`) and its draw under key; Y, when its own
// conditional agrees with X's up to rounding, replaces its draw by the second
// half of the maximal coupling of the two laws (X's draw kept with
// probability min(1, q_Y/q_X) there, else draws from Y's law accepted where
// U q_Y > q_X; its extra numbers from the record's generator). log_q(value,
// law) is a law's normalised log density, draw(generator) a draw from Y's
// law. True when Y's value was replaced (its ratio is then recomputed by the
// caller).
inline bool coupled_block_draw(const std::string &key, const arma::colvec &law, arma::colvec &value,
                               const std::function<double(const arma::colvec&, const arma::colvec&)> &log_q,
                               const std::function<arma::colvec(RandomNumberGenerator&)> &draw)
{
  CoupledCategoricalDraws* coupled = coupled_proposal_choice();
  if (coupled == NULL)
    return false;
  if (!coupled->following)
  {
    CoupledCategoricalDraws::Record &record = coupled->records[key];
    record.points = arma::mat(std::max(law.n_elem, value.n_elem), 2, arma::fill::zeros);
    record.points.col(0).head(law.n_elem) = law;
    record.points.col(1).head(value.n_elem) = value;
    return false;
  }
  auto found = coupled->records.find(key);
  if (found == coupled->records.end())
    return false;
  const arma::mat &points = found->second.points;
  if ((points.n_cols != 2) || (points.n_rows != std::max(law.n_elem, value.n_elem)))
    return false;
  const arma::colvec law_x = points.col(0).head(law.n_elem), drawn_x = points.col(1).head(value.n_elem);
  if (arma::abs(law_x - law).max() > 1e-8*std::max(1.0, arma::abs(law).max()))
    return false;
  if (std::log(runif(coupled->generator)) <= log_q(drawn_x, law) - log_q(drawn_x, law_x))
  {
    value = drawn_x;
    return true;
  }
  for (size_t attempts = 1; ; ++attempts)
  {
    arma::colvec w = draw(coupled->generator);
    if (std::log(runif(coupled->generator)) + log_q(w, law) > log_q(w, law_x))
    {
      value = w;
      return true;
    }
    if ((attempts % 100000) == 0)
      ilike::check_user_interrupt();
  }
}
// (C1810) while true, a kernel's draws ignore its model indicator (C1765): set
// by ProposalKernel::coupled_proposals while it couples the unmasked laws
bool& coupled_proposal_unmasked();

}

#endif
