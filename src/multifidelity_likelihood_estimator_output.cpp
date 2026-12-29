#include <cmath>
#include "hooks.h"
#include "multifidelity_likelihood_estimator_output.h"
#include "multifidelity_likelihood_estimator.h"
#include "distributions.h"
#include "seed_partner.h"

namespace ilike
{
MultifidelityLikelihoodEstimatorOutput::MultifidelityLikelihoodEstimatorOutput()
:LikelihoodEstimatorOutput()
{
}

MultifidelityLikelihoodEstimatorOutput::MultifidelityLikelihoodEstimatorOutput(MultifidelityLikelihoodEstimator* estimator_in,
                                                                               LikelihoodEstimatorOutput* low_output_in)
:LikelihoodEstimatorOutput()
{
  this->estimator = estimator_in;
  this->low_output.reset(low_output_in);
}

MultifidelityLikelihoodEstimatorOutput::~MultifidelityLikelihoodEstimatorOutput()
{
}

MultifidelityLikelihoodEstimatorOutput::MultifidelityLikelihoodEstimatorOutput(const MultifidelityLikelihoodEstimatorOutput &another)
:LikelihoodEstimatorOutput(another)
{
  this->make_copy(another);
}

void MultifidelityLikelihoodEstimatorOutput::operator=(const MultifidelityLikelihoodEstimatorOutput &another)
{
  if (this == &another)
    return;
  LikelihoodEstimatorOutput::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimatorOutput* MultifidelityLikelihoodEstimatorOutput::duplicate() const
{
  return new MultifidelityLikelihoodEstimatorOutput(*this);
}

void MultifidelityLikelihoodEstimatorOutput::make_copy(const MultifidelityLikelihoodEstimatorOutput &another)
{
  this->estimator = another.estimator;
  this->low_output.reset((another.low_output != NULL) ? another.low_output->duplicate() : NULL);
  this->high_output.reset((another.high_output != NULL) ? another.high_output->duplicate() : NULL);
  this->low_weight = another.low_weight;
  this->uniform = another.uniform;
  this->eta = another.eta;
  this->continued = another.continued;
  this->high_weight = another.high_weight;
  this->evaluated = another.evaluated;
  this->smcfixed_value = another.smcfixed_value;
}

// U from its own seed (one from the counter), so the low and high draws are
// those they would be without it
void MultifidelityLikelihoodEstimatorOutput::draw_uniform()
{
  RandomNumberGenerator* rng = this->estimator->get_rng_pointer();
  size_t* seed = this->estimator->get_seed_pointer();
  if ((rng == NULL) || (seed == NULL))
    ilike::stop("multifidelity: no random number generator (internal error).");
  RandomNumberGenerator stream(*rng);
  stream.seed(*seed);
  *seed = *seed + 1;
  this->uniform = runif(stream);
}

void MultifidelityLikelihoodEstimatorOutput::simulate()
{
  this->draw_uniform();
  this->low_output->simulate();
  this->high_output.reset();
  this->continued = false;
  this->evaluated = false;
}

void MultifidelityLikelihoodEstimatorOutput::simulate(const Parameters &parameters)
{
  this->draw_uniform();
  this->low_output->simulate(parameters);
  this->high_output.reset();
  this->continued = false;
  this->evaluated = false;
}

void MultifidelityLikelihoodEstimatorOutput::evaluate_smcfixed_part(const Parameters &parameters)
{
  if (this->evaluated)
    return;
  const double log_low = this->low_output->evaluate(parameters);
  this->low_weight = (log_low == -arma::datum::inf) ? 0.0 : this->estimator->scale * std::exp(log_low);
  double eta1_now, eta2_now;
  this->estimator->current_etas(eta1_now, eta2_now);
  this->eta = (this->low_weight > 0.0) ? eta1_now : eta2_now;
  double value = this->low_weight;
  this->continued = (this->uniform < this->eta);
  if (this->continued)
  {
    // (common_seeds) the high run from the low one's seeds (a full simulator
    // that draws the cheap part with the same calls continues it)
    if (this->high_output == NULL)
    {
      this->high_output.reset(this->estimator->high->initialise(parameters));
      SeedFromPartner seeded(this->estimator->common_seeds ? this->high_output.get() : NULL,
                             this->estimator->common_seeds ? this->low_output.get() : NULL);
      this->high_output->simulate(parameters);
    }
    double log_high;
    {
      SeedFromPartner seeded(this->estimator->common_seeds ? this->high_output.get() : NULL,
                             this->estimator->common_seeds ? this->low_output.get() : NULL);
      log_high = this->high_output->evaluate(parameters);
    }
    this->high_weight = (log_high == -arma::datum::inf) ? 0.0 : this->high_output->sign * std::exp(log_high);
    value = this->low_weight + (this->high_weight - this->low_weight) / this->eta;
  }
  // (optimal) this point's outcome, for the rates
  this->estimator->record(this->low_weight > 0.0, this->continued, this->continued && (this->high_weight != 0.0), this->eta);
  this->sign = (value < 0.0) ? -1.0 : 1.0;
  this->log_likelihood = (value == 0.0) ? -arma::datum::inf : std::log(std::abs(value));
  this->smcfixed_value = this->log_likelihood;
  this->evaluated = true;
}

void MultifidelityLikelihoodEstimatorOutput::evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  // (the whole estimate is the smcfixed part: it does not change along a
  // sequence)
  this->log_likelihood = this->smcfixed_value;
}

void MultifidelityLikelihoodEstimatorOutput::subsample_simulate(const Parameters &parameters)
{
  ilike::stop("multifidelity(…): not available with subsampling.");
}

void MultifidelityLikelihoodEstimatorOutput::subsample_evaluate_smcfixed_part(const Parameters &parameters)
{
  ilike::stop("multifidelity(…): not available with subsampling.");
}

void MultifidelityLikelihoodEstimatorOutput::subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  ilike::stop("multifidelity(…): not available with subsampling.");
}

LikelihoodEstimator* MultifidelityLikelihoodEstimatorOutput::get_likelihood_estimator() const
{
  return this->estimator;
}

arma::mat MultifidelityLikelihoodEstimatorOutput::get_gradient_of_log(const std::string &variable, const Parameters &x)
{
  ilike::stop("multifidelity(…): its estimate has no gradient (use moves without gradients).");
  return arma::mat();
}

arma::mat MultifidelityLikelihoodEstimatorOutput::subsample_get_gradient_of_log(const std::string &variable, const Parameters &x)
{
  ilike::stop("multifidelity(…): its estimate has no gradient (use moves without gradients).");
  return arma::mat();
}

void MultifidelityLikelihoodEstimatorOutput::forget_you_were_already_written_to_file()
{
}

void MultifidelityLikelihoodEstimatorOutput::close_ofstreams()
{
}

void MultifidelityLikelihoodEstimatorOutput::print(std::ostream &os) const
{
  os << "multifidelity: low " << this->low_weight << ", U " << this->uniform << ", eta " << this->eta
     << (this->continued ? ", high " : "") << (this->continued ? std::to_string(this->high_weight) : std::string()) << std::endl;
}

// (its parts are not written: the estimate's value is the factor's)
void MultifidelityLikelihoodEstimatorOutput::write_to_file(const std::string &directory_name, const std::string &index)
{
}
}
