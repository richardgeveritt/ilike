#include <cmath>
#include "hooks.h"
#include "spsa_adaptor.h"
#include "proposal_kernel.h"
#include "hmc_proposal_kernel.h"
#include "gaussian_random_walk_proposal_kernel.h"
#include "langevin_proposal_kernel.h"
#include "pcn_langevin_proposal_kernel.h"

namespace ilike
{

SPSAAdaptor::SPSAAdaptor()
:MCMCAdaptor()
{
  this->generator.seed(1);
}

SPSAAdaptor::SPSAAdaptor(const std::string &variable_in, const std::vector<std::string> &settings_in,
                         double c_in, double c_decay_in, double rate_in, double decay_in, double offset_in,
                         size_t repeats_in, size_t measurements_in)
:MCMCAdaptor(), variable(variable_in), settings(settings_in), repeats(repeats_in)
{
  this->perturbation.c = c_in;
  this->perturbation.decay = c_decay_in;
  this->perturbation.measurements = measurements_in;
  this->gain = Gain{rate_in, offset_in, decay_in};
  this->generator.seed(1);
}

SPSAAdaptor::~SPSAAdaptor()
{
}

SPSAAdaptor::SPSAAdaptor(const SPSAAdaptor &another)
:MCMCAdaptor(another)
{
  this->make_copy(another);
}

void SPSAAdaptor::operator=(const SPSAAdaptor &another)
{
  if (this == &another)
    return;
  MCMCAdaptor::operator=(another);
  this->make_copy(another);
}

MCMCAdaptor* SPSAAdaptor::duplicate() const
{
  return new SPSAAdaptor(*this);
}

void SPSAAdaptor::make_copy(const SPSAAdaptor &another)
{
  this->variable = another.variable;
  this->settings = another.settings;
  this->perturbation = another.perturbation;
  this->gain = another.gain;
  this->repeats = another.repeats;
  this->hamiltonian = another.hamiltonian;
  this->slots = another.slots;
  this->values = another.values;
  this->theta = another.theta;
  this->delta = another.delta;
  this->phase = another.phase;
  this->in_phase = another.in_phase;
  this->sum_plus = another.sum_plus;
  this->sum_minus = another.sum_minus;
  this->k = another.k;
  this->mean_jump = another.mean_jump;
  this->jumps = another.jumps;
  this->mean_x = another.mean_x;
  this->sum_squares_x = another.sum_squares_x;
  this->n_x = another.n_x;
  this->generator = another.generator;
  this->started = another.started;
}

void SPSAAdaptor::set_proposal(ProposalKernel* proposal_in)
{
  MCMCAdaptor::set_proposal(proposal_in);
  if (this->proposal == NULL)
    return;
  if (!this->started)
  {
    // the kernel's tuning slots and the settings' first values
    HMCProposalKernel* hmc = dynamic_cast<HMCProposalKernel*>(this->proposal);
    const bool walk = (dynamic_cast<GaussianRandomWalkProposalKernel*>(this->proposal) != NULL) ||
                      ((dynamic_cast<LangevinProposalKernel*>(this->proposal) != NULL) &&
                       (dynamic_cast<PCNLangevinProposalKernel*>(this->proposal) == NULL));
    if (hmc != NULL)
    {
      this->hamiltonian = true;
      this->values = {hmc->step_size(), double(hmc->get_steps())};
      if (this->settings.empty())
        this->settings = {"step"};
      for (const std::string &setting : this->settings)
      {
        if (setting == "step")
          this->slots.push_back(0);
        else if (setting == "steps")
          this->slots.push_back(1);
        else
          ilike::stop("adapt = spsa(…): hmc and nuts are tuned by step and steps (hmc), not " + setting + ".");
      }
    }
    else if (walk)
    {
      this->values = {1.0};
      if (this->settings.empty())
        this->settings = {"scale"};
      for (const std::string &setting : this->settings)
      {
        if (setting != "scale")
          ilike::stop("adapt = spsa(…): random walks and langevin are tuned by scale (a multiplier of the step), not " + setting + ".");
        this->slots.push_back(0);
      }
    }
    else
      ilike::stop("adapt = spsa(…) is available for ilike::norm_rw, ilike::mvnorm_rw, ilike::componentwise_rw, ilike::pc_rw, ilike::langevin, ilike::hop, ilike::hmc and ilike::nuts.");
    for (size_t i = 0; i < this->slots.size(); ++i)
      for (size_t j = 0; j < i; ++j)
        if (this->slots[i] == this->slots[j])
          ilike::stop("adapt = spsa(…): " + this->settings[i] + " is named twice.");
    this->theta = arma::zeros(this->slots.size());
    for (size_t i = 0; i < this->slots.size(); ++i)
      this->theta(i) = std::log(this->values[this->slots[i]]);
    this->delta = rademacher(this->generator, this->slots.size());
    this->started = true;
  }
  this->write_values(this->has_stopped() ? 0.0 : ((this->phase == 0) ? 1.0 : -1.0));
}

void SPSAAdaptor::write_values(double sign)
{
  const double c = this->perturbation.c_at(double(this->k), 0.101);
  for (size_t i = 0; i < this->slots.size(); ++i)
    this->values[this->slots[i]] = std::exp(this->theta(i) + sign*c*this->delta(i));
  if (this->hamiltonian)
    this->values[1] = std::max(1.0, std::round(this->values[1]));
  // the kernel reads the values from here (this chain's copy of it)
  this->proposal->set_own_tuning(this->values.data());
}

void SPSAAdaptor::prepare_for_move()
{
  if (this->proposal == NULL)
    ilike::stop("MCMC adaptor: not attached to a proposal.");
  this->write_values(this->has_stopped() ? 0.0 : ((this->phase == 0) ? 1.0 : -1.0));
}

void SPSAAdaptor::adapt(const AdaptationStep &step)
{
  // the jump, in the metric of the chain's running variances, per unit of cost
  const arma::colvec x = step.previous->get_transformed_parameters(this->proposal).get_colvec(this->variable);
  const arma::colvec y = step.proposed->get_transformed_parameters(this->proposal).get_colvec(this->variable);
  const arma::colvec now = step.current->get_transformed_parameters(this->proposal).get_colvec(this->variable);
  if (this->n_x == 0)
  {
    this->mean_x = arma::zeros(now.n_elem);
    this->sum_squares_x = arma::zeros(now.n_elem);
  }
  this->n_x = this->n_x + 1;
  const arma::colvec change = now - this->mean_x;
  this->mean_x = this->mean_x + change/double(this->n_x);
  this->sum_squares_x = this->sum_squares_x + change%(now - this->mean_x);
  arma::colvec weights = arma::ones(x.n_elem);
  if (this->n_x > 10)
  {
    const arma::colvec variances = this->sum_squares_x/double(this->n_x - 1);
    if (arma::all(variances > 0.0))
      weights = 1.0/variances;
  }
  const arma::colvec jump = y - x;
  double J = step.acceptance_probability*arma::accu(jump%jump%weights);
  if (this->hamiltonian)
    J = J/this->values[1];
  if (!std::isfinite(J))
    J = 0.0;

  if (this->phase == 0)
    this->sum_plus = this->sum_plus + J;
  else
    this->sum_minus = this->sum_minus + J;
  this->in_phase = this->in_phase + 1;
  if (this->in_phase < this->repeats)
    return;
  this->in_phase = 0;
  const bool two = (this->perturbation.measurements == 2);
  if (two && (this->phase == 0))
  {
    this->phase = 1;
    return;
  }
  // the end of a measurement: the SPSA step on log tau
  const double c = this->perturbation.c_at(double(this->k), 0.101);
  // on log J: a step whose proposals are nearly always rejected still has a
  // positive Rao-Blackwellised jump, whose log shows the way down (its value
  // itself is too small to compare with a running mean)
  const double plus = std::log(std::max(this->sum_plus/double(this->repeats), 1e-300));
  const double minus = std::log(std::max(this->sum_minus/double(this->repeats), 1e-300));
  double slope = 0.0;
  if (two)
    slope = (plus - minus)/(2.0*c);
  else
  {
    // one measurement: the running mean of log J over the blocks as a control variate (E[Delta] = 0)
    if (this->jumps > 0)
      slope = (plus - this->mean_jump)/c;
    this->jumps = this->jumps + 1;
    this->mean_jump = this->mean_jump + (plus - this->mean_jump)/double(this->jumps);
  }
  // each element's change of log tau at most 0.5 (a safeguard while the
  // log jump is steep, far from the optimum)
  arma::colvec change_of_log = this->gain.at(double(this->k))*slope*this->delta; // 1/Delta_i = Delta_i
  this->theta = this->theta + arma::clamp(change_of_log, -0.5, 0.5);
  this->k = this->k + 1;
  this->phase = 0;
  this->sum_plus = 0.0;
  this->sum_minus = 0.0;
  this->delta = rademacher(this->generator, this->slots.size());
}

void SPSAAdaptor::on_stop()
{
  this->write_values(0.0);
}

void SPSAAdaptor::append_state(std::vector<std::string> *names,
                               std::vector<double> *values_out,
                               bool final,
                               const std::string &prefix) const
{
  if (!this->started)
    return;
  for (size_t i = 0; i < this->settings.size(); ++i)
  {
    if (names != NULL)
      names->push_back(prefix + this->variable + "." + this->settings[i]);
    if (values_out != NULL)
    {
      double value = std::exp(this->theta(i));
      if (this->hamiltonian && (this->slots[i] == 1))
        value = std::max(1.0, std::round(value));
      values_out->push_back(value);
    }
  }
}

bool SPSAAdaptor::watched(const std::string &name, std::vector<double> &values_out) const
{
  for (size_t i = 0; i < this->settings.size(); ++i)
    if (name == this->settings[i])
    {
      values_out = {std::exp(this->theta(i))};
      return true;
    }
  return false;
}

std::vector<std::string> SPSAAdaptor::watchable() const
{
  return this->settings;
}

}
