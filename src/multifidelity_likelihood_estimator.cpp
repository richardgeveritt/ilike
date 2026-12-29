#include <algorithm>
#include "hooks.h"
#include <cmath>
#include <sstream>
#include <vector>
#include "multifidelity_likelihood_estimator.h"
#include "multifidelity_likelihood_estimator_output.h"
#include "chunk_parallel.h"

namespace ilike
{
MultifidelityLikelihoodEstimator::MultifidelityLikelihoodEstimator()
:LikelihoodEstimator()
{
}

MultifidelityLikelihoodEstimator::MultifidelityLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                                                   size_t* seed_in,
                                                                   Data* data_in,
                                                                   LikelihoodEstimator* low_in,
                                                                   LikelihoodEstimator* high_in,
                                                                   double eta1_in,
                                                                   double eta2_in,
                                                                   double scale_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), true)
{
  if (!(eta1_in > 0.0) || (eta1_in > 1.0) || !(eta2_in > 0.0) || (eta2_in > 1.0))
    ilike::stop("multifidelity(…, continuation = [eta1, eta2]): each continuation probability is in (0, 1].");
  if (!(scale_in > 0.0) || !std::isfinite(scale_in))
    ilike::stop("multifidelity(…, scale = s): s is a positive number.");
  this->low.reset(low_in);
  this->high.reset(high_in);
  this->eta1 = eta1_in;
  this->eta2 = eta2_in;
  this->scale = scale_in;
}

MultifidelityLikelihoodEstimator::~MultifidelityLikelihoodEstimator()
{
}

MultifidelityLikelihoodEstimator::MultifidelityLikelihoodEstimator(const MultifidelityLikelihoodEstimator &another)
:LikelihoodEstimator(another)
{
  this->make_copy(another);
}

void MultifidelityLikelihoodEstimator::operator=(const MultifidelityLikelihoodEstimator &another)
{
  if (this == &another)
    return;
  LikelihoodEstimator::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimator* MultifidelityLikelihoodEstimator::duplicate() const
{
  return new MultifidelityLikelihoodEstimator(*this);
}

void MultifidelityLikelihoodEstimator::make_copy(const MultifidelityLikelihoodEstimator &another)
{
  this->low.reset((another.low != NULL) ? another.low->duplicate() : NULL);
  this->high.reset((another.high != NULL) ? another.high->duplicate() : NULL);
  this->eta1 = another.eta1;
  this->eta2 = another.eta2;
  this->scale = another.scale;
  this->optimal = another.optimal;
  this->pilot = another.pilot;
  this->cost_low = another.cost_low;
  this->cost_high = another.cost_high;
  this->floor1 = another.floor1;
  this->floor2 = another.floor2;
  this->adapt = another.adapt;
  this->adapt_steps = another.adapt_steps;
  this->common_seeds = another.common_seeds;
  this->rates = another.rates;
}

void MultifidelityLikelihoodEstimator::set_optimal(size_t pilot_in, double cost_low_in, double cost_high_in,
                                                   double floor1_in, double floor2_in, bool adapt_in, bool adapt_steps_in)
{
  if ((pilot_in < 1) || !(cost_low_in > 0.0) || !(cost_high_in > 0.0) || !(floor1_in > 0.0) || (floor1_in > 1.0) ||
      !(floor2_in > 0.0) || (floor2_in > 1.0))
    ilike::stop("multifidelity(…, continuation = optimal(pilot = M, cost = [c_low, c_high], floor = [f1, f2])): M at least 1, "
               "positive costs, floors in (0, 1].");
  this->optimal = true;
  this->pilot = pilot_in;
  this->cost_low = cost_low_in;
  this->cost_high = cost_high_in;
  this->floor1 = floor1_in;
  this->floor2 = floor2_in;
  this->adapt = adapt_in;
  this->adapt_steps = adapt_steps_in;
  this->rates = std::make_shared<Rates>();
}

void MultifidelityLikelihoodEstimator::current_etas(double &eta1_now, double &eta2_now) const
{
  if (!this->optimal)
  {
    eta1_now = this->eta1;
    eta2_now = this->eta2;
    return;
  }
  eta1_now = this->rates->eta1;
  eta2_now = this->rates->eta2;
}

static double multifidelity_phi(double tp, double fp, double fn, double c_low, double cp, double cn, double e1, double e2)
{
  return (tp - fp + fp/e1 + fn/e2) * (c_low + e1*cp + e2*cn);
}

void MultifidelityLikelihoodEstimator::optimal_etas(double tp, double fp, double fn, double c_low, double cp, double cn,
                                                    double floor1, double floor2, double &eta1_out, double &eta2_out)
{
  auto clamp = [](double value, double floor) { return std::isfinite(value) ? std::min(1.0, std::max(floor, value)) : 1.0; };
  std::vector<std::pair<double, double>> candidates;
  candidates.push_back(std::make_pair(1.0, 1.0));
  // the interior solution (Lemma 3.2): R0 = tp - fp > 0
  const double R0 = tp - fp;
  if (R0 > 0.0)
    candidates.push_back(std::make_pair(clamp(std::sqrt(fp*c_low/cp/R0), floor1), clamp(std::sqrt(fn*c_low/cn/R0), floor2)));
  // on the boundaries (Lemma 3.3): eta1 = 1, then the best eta2; eta2 = 1, then the best eta1
  if (tp > 0.0)
    candidates.push_back(std::make_pair(1.0, clamp(std::sqrt(fn*(c_low + cp)/(tp*cn)), floor2)));
  if (tp - fp + fn > 0.0)
    candidates.push_back(std::make_pair(clamp(std::sqrt(fp*(c_low + cn)/((tp - fp + fn)*cp)), floor1), 1.0));
  // the floors themselves
  candidates.push_back(std::make_pair(floor1, floor2));
  candidates.push_back(std::make_pair(1.0, floor2));
  candidates.push_back(std::make_pair(floor1, 1.0));
  double best = arma::datum::inf;
  eta1_out = 1.0;
  eta2_out = 1.0;
  for (const auto &c : candidates)
  {
    const double value = multifidelity_phi(tp, fp, fn, c_low, cp, cn, c.first, c.second);
    if (std::isfinite(value) && (value < best))
    {
      best = value;
      eta1_out = c.first;
      eta2_out = c.second;
    }
  }
}

void MultifidelityLikelihoodEstimator::update_between_steps()
{
  if (!this->adapts_between_steps())
    return;
  Rates &r = *this->rates;
  if (r.n < this->pilot)
    return;
  const double n = double(r.n);
  optimal_etas(r.tp/n, r.fp/n, r.fn/n, this->cost_low, this->cost_high, this->cost_high,
               this->floor1, this->floor2, r.eta1, r.eta2);
  r.chosen = true;
}

void MultifidelityLikelihoodEstimator::record(bool low_positive, bool continued, bool high_positive, double eta_used)
{
  if (!this->optimal)
    return;
  Rates &r = *this->rates;
  r.n = r.n + 1;
  if (continued)
  {
    if (low_positive && high_positive)
      r.tp += 1.0/eta_used;
    else if (low_positive && !high_positive)
      r.fp += 1.0/eta_used;
    else if (!low_positive && high_positive)
      r.fn += 1.0/eta_used;
  }
  if ((r.n < this->pilot) || (r.chosen && !this->adapt))
    return;
  const double n = double(r.n);
  // (the high costs after a low accept and a low reject: both the high cost)
  optimal_etas(r.tp/n, r.fp/n, r.fn/n, this->cost_low, this->cost_high, this->cost_high,
               this->floor1, this->floor2, r.eta1, r.eta2);
  if (!r.chosen)
  {
    // (not shown from a worker thread, where the front end may not be called:
    // the tries of multiple_try(..., parallel = true))
    std::ostringstream note;
    note << "multifidelity: after " << r.n << " points, rates (agree, false positive, false negative) = ("
         << r.tp/n << ", " << r.fp/n << ", " << r.fn/n << "): continuation = [" << r.eta1 << ", " << r.eta2 << "]";
    inform_from_run(note.str());
    if (this->adapt && !r.warned)
    {
      ilike::warning("multifidelity(…, continuation = optimal(…, adapt = TRUE)): the continuation probabilities change after every "
                    "point, so the estimates are no longer guaranteed to be consistent (Prescott and Baker); for a guarantee, "
                    "run again with continuation fixed at the values found.");
      r.warned = true;
    }
  }
  r.chosen = true;
}

LikelihoodEstimatorOutput* MultifidelityLikelihoodEstimator::initialise()
{
  return new MultifidelityLikelihoodEstimatorOutput(this, this->low->initialise());
}

LikelihoodEstimatorOutput* MultifidelityLikelihoodEstimator::initialise(const Parameters &parameters)
{
  return new MultifidelityLikelihoodEstimatorOutput(this, this->low->initialise(parameters));
}

void MultifidelityLikelihoodEstimator::setup()
{
  this->low->setup();
  this->high->setup();
}

void MultifidelityLikelihoodEstimator::setup(const Parameters &parameters)
{
  this->low->setup(parameters);
  this->high->setup(parameters);
}

void MultifidelityLikelihoodEstimator::specific_change_data(Data* new_data)
{
  this->low->change_data_with_raw_pointer(new_data);
  this->high->change_data_with_raw_pointer(new_data);
}

void MultifidelityLikelihoodEstimator::redirect_random_numbers(RandomNumberGenerator* rng_in, size_t* seed_in)
{
  LikelihoodEstimator::redirect_random_numbers(rng_in, seed_in);
  this->low->redirect_random_numbers(rng_in, seed_in);
  this->high->redirect_random_numbers(rng_in, seed_in);
}
}
