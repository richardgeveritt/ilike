#include <algorithm>
#include "hooks.h"
#include "jump_factors.h"
#include "likelihood_estimator.h"
#include "likelihood_estimator_output.h"
#include "annealed_likelihood_estimator.h"
#include "exact_likelihood_estimator.h"
#include "vector_factors.h"
#include "vector_factor_variables.h"
#include "estimate_replay.h"
#include "particle.h"

namespace ilike
{

const char* jump_prefix = "ilike_jump_";

static bool prefixed(const std::string &name)
{
  return name.compare(0, std::string(jump_prefix).size(), jump_prefix) == 0;
}

Parameters jump_model_parameters(const Parameters &input)
{
  Parameters output;
  for (auto v = input.vector_begin(); v != input.vector_end(); ++v)
    if (!prefixed(v->first))
      output[v->first] = *v->second.first;
  return output;
}

Parameters jump_reverse_parameters(const Parameters &input)
{
  Parameters output;
  const size_t n = std::string(jump_prefix).size();
  for (auto v = input.vector_begin(); v != input.vector_end(); ++v)
    output[prefixed(v->first) ? v->first.substr(n) : v->first] = *v->second.first;
  return output;
}

double jump_start_power(const Parameters &parameters, const std::string &variable)
{
  const arma::mat* t = parameters.find_vector(variable);
  return (t != NULL) ? 1.0 - (*t)(0) : 0.0;
}

double jump_end_power(const Parameters &parameters, const std::string &variable)
{
  const arma::mat* t = parameters.find_vector(variable);
  return (t != NULL) ? (*t)(0) : 0.0;
}

std::string jump_path_variable(size_t jump)
{
  return "ilike_jump_t_" + std::to_string(jump);
}

// ---- (U7, C461) TSMC's powers --------------------------------------------------

const char* tsmc_from_name = "ilike_tsmc_from";
const char* tsmc_reversed_name = "ilike_tsmc_reversed";

static bool tsmc_reversed(const Parameters &parameters)
{
  const arma::mat* reversed = parameters.find_vector(tsmc_reversed_name);
  return (reversed != NULL) && ((*reversed)(0) != 0.0);
}

double tsmc_likelihood_power(const Parameters &parameters, const std::string &variable)
{
  const arma::mat* s = parameters.find_vector(variable);
  return (s != NULL) ? std::min((*s)(0), 1.0) : 1.0;
}

// t in transition i, or -1 before the first transition
static double tsmc_t(const Parameters &parameters, const std::string &variable)
{
  const arma::mat* from = parameters.find_vector(tsmc_from_name);
  const arma::mat* s = parameters.find_vector(variable);
  if ((from == NULL) || (s == NULL))
    return -1.0;
  return std::max(0.0, std::min(1.0, (*s)(0) - (*from)(0)));
}

double tsmc_jump_likelihood_power(const Parameters &parameters, const std::string &variable)
{
  const double t = tsmc_t(parameters, variable);
  if (t < 0.0)
    return tsmc_likelihood_power(parameters, variable);
  return tsmc_reversed(parameters) ? 1.0 - t : t;
}

double tsmc_start_power(const Parameters &parameters, const std::string &variable)
{
  const double t = tsmc_t(parameters, variable);
  if (t < 0.0)
    return 0.0;
  return tsmc_reversed(parameters) ? t : 1.0 - t;
}

double tsmc_end_power(const Parameters &parameters, const std::string &variable)
{
  const double t = tsmc_t(parameters, variable);
  if (t < 0.0)
    return 0.0;
  return tsmc_reversed(parameters) ? 1.0 - t : t;
}

double tsmc_own_power(const Parameters &parameters, const std::string &variable)
{
  const double t = tsmc_t(parameters, variable);
  if (t < 0.0)
    return 0.0;
  return tsmc_reversed(parameters) ? -t : t - 1.0;
}

// ---- (U7, C461) the new model's own factors ---------------------------------------

JumpOwnFactor::JumpOwnFactor(const std::vector<LikelihoodEstimator*> &inner_in, Data* data_in)
  : LikelihoodFactor(data_in)
{
  for (LikelihoodEstimator* e : inner_in)
  {
    if (e->value_is_estimated())
      ilike::stop("sequence = models(…): the factors the transform changes must be exact (estimated factors are not written yet).");
    this->inner.emplace_back(e);
  }
}

JumpOwnFactor::JumpOwnFactor(const JumpOwnFactor &another)
  : LikelihoodFactor(another)
{
  for (const auto &e : another.inner)
    this->inner.emplace_back(e->duplicate());
}

JumpOwnFactor::~JumpOwnFactor()
{
}

Factor* JumpOwnFactor::duplicate() const
{
  return new JumpOwnFactor(*this);
}

LikelihoodFactor* JumpOwnFactor::likelihood_factor_duplicate() const
{
  return new JumpOwnFactor(*this);
}

void JumpOwnFactor::make_inner_outputs(const Parameters &model) const
{
  if (this->inner_outputs.size() != this->inner.size())
  {
    this->inner_outputs.clear();
    for (const auto &e : this->inner)
    {
      e->setup(model);
      this->inner_outputs.emplace_back(e->initialise(model));
      this->inner_outputs.back()->simulate(model);
    }
  }
}

double JumpOwnFactor::likelihood_evaluate(const Parameters &input) const
{
  Parameters model = jump_model_parameters(input);
  this->make_inner_outputs(model);
  double log_pi = 0.0;
  for (const auto &output : this->inner_outputs)
  {
    log_pi += output->evaluate(model);
    if (log_pi == -arma::datum::inf)
      return log_pi;
  }
  return log_pi;
}

arma::mat JumpOwnFactor::likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const
{
  if (prefixed(variable))
    ilike::stop("sequence = models(…): the gradient with respect to " + variable + ", which the moves do not change.");
  Parameters model = jump_model_parameters(input);
  this->make_inner_outputs(model);
  arma::mat gradient;
  for (const auto &output : this->inner_outputs)
  {
    output->evaluate(model);
    arma::mat g = output->get_gradient_of_log(variable, model);
    if (gradient.n_elem == 0)
      gradient = g;
    else if (g.n_elem > 0)
      gradient = gradient + g;
  }
  return gradient;
}

// ---- q(u' | x') ---------------------------------------------------------------

ReverseAuxiliaryFactor::ReverseAuxiliaryFactor(InvolutionFunctions* functions_in, Data* data_in)
  : LikelihoodFactor(data_in), functions(functions_in)
{
}

ReverseAuxiliaryFactor::ReverseAuxiliaryFactor(const ReverseAuxiliaryFactor &another)
  : LikelihoodFactor(another), functions(another.functions->duplicate())
{
}

ReverseAuxiliaryFactor::~ReverseAuxiliaryFactor()
{
}

Factor* ReverseAuxiliaryFactor::duplicate() const
{
  return new ReverseAuxiliaryFactor(*this);
}

LikelihoodFactor* ReverseAuxiliaryFactor::likelihood_factor_duplicate() const
{
  return new ReverseAuxiliaryFactor(*this);
}

double ReverseAuxiliaryFactor::likelihood_evaluate(const Parameters &input) const
{
  return this->functions->log_density(jump_reverse_parameters(input));
}

// (stage C) with respect to the model's variables (the kernel moves only those)
arma::mat ReverseAuxiliaryFactor::likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const
{
  if (prefixed(variable))
    ilike::stop("Annealed reversible jump: the gradient with respect to " + variable + ", which the kernel does not move.");
  return this->functions->log_density_gradient(variable, jump_reverse_parameters(input));
}

// ---- f0 -------------------------------------------------------------------------

MappedBackFactor::MappedBackFactor(InvolutionFunctions* functions_in, const std::string &indicator_in,
                                   const std::vector<std::string> &variables_in,
                                   const std::vector<LikelihoodEstimator*> &inner_in,
                                   const std::vector<size_t> &inner_factors_in, Data* data_in)
  : LikelihoodFactor(data_in), functions(functions_in), indicator(indicator_in), variables(variables_in),
    inner_factors(inner_factors_in)
{
  for (LikelihoodEstimator* e : inner_in)
    this->inner.emplace_back(e);
  if (this->inner_factors.size() != this->inner.size())
    ilike::stop("Annealed reversible jump: the mapped-back factor needs the number of each of its factors.");
}

// (a copy has no templates: they are given for one run of a path)
MappedBackFactor::MappedBackFactor(const MappedBackFactor &another)
  : LikelihoodFactor(another), marginal(another.marginal), functions(another.functions->duplicate()), indicator(another.indicator),
    variables(another.variables), inner_factors(another.inner_factors)
{
  for (const auto &e : another.inner)
    this->inner.emplace_back(e->duplicate());
}

MappedBackFactor::~MappedBackFactor()
{
}

Factor* MappedBackFactor::duplicate() const
{
  return new MappedBackFactor(*this);
}

LikelihoodFactor* MappedBackFactor::likelihood_factor_duplicate() const
{
  return new MappedBackFactor(*this);
}

// xi' (reverse: the particle's parameters unprefixed), the state at k
// (mapped) and xi = (k, z, k', u) (source)
void MappedBackFactor::at_image(const Parameters &input, Parameters &reverse, Parameters &mapped, Parameters &source) const
{
  const std::string to_name = this->indicator + "_proposed";
  // xi' = (k', z', k, u'), and (z, u) = phi(xi')
  reverse = jump_reverse_parameters(input);
  Parameters image = this->functions->map(reverse);
  // the state at k
  mapped = jump_model_parameters(input);
  const double k_new = static_cast<const Parameters&>(mapped)[this->indicator](0);
  for (const std::string &v : this->variables)
  {
    const arma::mat* value = static_cast<const Parameters&>(image).find_vector(v);
    if (value == NULL)
      ilike::stop("Annealed reversible jump: the map does not return " + v + ".");
    mapped[v] = *value;
  }
  mapped[this->indicator] = static_cast<const Parameters&>(reverse)[to_name];
  // xi = (k, z, k', u): u, what the map returns besides the jump's variables
  source = mapped;
  source[to_name] = arma::mat(1, 1, arma::fill::value(k_new));
  for (auto v = image.vector_begin(); v != image.vector_end(); ++v)
    if ((std::find(this->variables.begin(), this->variables.end(), v->first) == this->variables.end()) &&
        (v->first != this->indicator) && (v->first != to_name))
      source[v->first] = *v->second.first;
}

void MappedBackFactor::make_inner_outputs(const Parameters &mapped) const
{
  if (this->inner_outputs.size() != this->inner.size())
  {
    this->inner_outputs.clear();
    for (const auto &e : this->inner)
    {
      e->setup(mapped);
      this->inner_outputs.emplace_back(e->initialise(mapped));
      this->inner_outputs.back()->simulate(mapped);
    }
  }
}

void MappedBackFactor::set_templates(const Particle* other, const std::string &who) const
{
  this->templates.clear();
  this->drawn_at.clear();
  this->drawn_at_known = false;
  this->templates_who = who;
  if (other == NULL)
    return;
  const VectorFactorVariables* outputs = dynamic_cast<const VectorFactorVariables*>(other->factor_variables.get());
  this->templates.resize(this->inner.size());
  for (size_t j = 0; j < this->inner.size(); ++j)
  {
    if (!this->inner[j]->value_is_estimated())
      continue;
    const size_t f = this->inner_factors[j];
    if (outputs == NULL)
      ilike::stop(who + ": the model's factors are needed as a list of outputs.");
    const LikelihoodEstimatorOutput* original = estimate_of(outputs->get_output(f));
    if (original == NULL)
      ilike::stop(who + ": factor " + std::to_string(f + 1) + " has no estimate to carry into the path.");
    // (the stream checked once, where the estimate enters the path: drawn
    // again from its seed at other's point, it must give other's value)
    LikelihoodEstimatorOutput* replayed = replay_estimate(estimator_of(this->inner[j].get()), other->parameters, *original, who, f);
    delete replayed;
    this->templates[j].reset(original->duplicate());
  }
}

std::string tsmc_seed_name(size_t factor)
{
  return "ilike_tsmc_seed_" + std::to_string(factor + 1);
}

bool tsmc_seed_named(const std::string &name)
{
  return name.compare(0, 16, "ilike_tsmc_seed_") == 0;
}

bool MappedBackFactor::inner_is_estimated(size_t j) const
{
  return this->inner[j]->value_is_estimated();
}

void MappedBackFactor::redraw_from_records(const Parameters &input, const Parameters &mapped) const
{
  if (!this->templates.empty())
    return; // (C373: annealed reversible jump's path)
  for (size_t j = 0; j < this->inner.size(); ++j)
  {
    if (!this->inner[j]->value_is_estimated())
      continue;
    const size_t f = this->inner_factors[j];
    const arma::mat* record = input.find_vector(tsmc_seed_name(f));
    if (record == NULL)
      ilike::stop("The bridges of a jump: factor " + std::to_string(f + 1) + " is an estimate, and the random numbers of the "
                 "other model's estimate are not known here (its estimate would be drawn once and kept).");
    this->inner_outputs[j].reset(redraw_from_record(estimator_of(this->inner[j].get()), mapped, arma::vectorise(*record),
                                                    "sequence = models(…)", f));
  }
}

void MappedBackFactor::redraw_estimates(const Parameters &mapped) const
{
  if (this->templates.empty())
    return;
  std::vector<std::pair<std::string, arma::mat>> now;
  for (auto v = mapped.vector_begin(); v != mapped.vector_end(); ++v)
    now.emplace_back(v->first, *v->second.first);
  bool same = this->drawn_at_known && (now.size() == this->drawn_at.size());
  for (size_t i = 0; same && (i < now.size()); ++i)
    same = (now[i].first == this->drawn_at[i].first) && (arma::size(now[i].second) == arma::size(this->drawn_at[i].second)) &&
           arma::approx_equal(now[i].second, this->drawn_at[i].second, "absdiff", 0.0);
  if (same)
    return;
  for (size_t j = 0; j < this->templates.size(); ++j)
    if (this->templates[j])
      this->inner_outputs[j].reset(redraw_estimate(estimator_of(this->inner[j].get()), mapped, *this->templates[j],
                                                   this->templates_who, this->inner_factors[j]));
  this->drawn_at = now;
  this->drawn_at_known = true;
}

void MappedBackFactor::set_marginal(bool marginal_in)
{
  if (marginal_in && this->functions->route_name().empty())
    ilike::stop("sequence = models(…, routes = marginal): the transform's routes are not known (they are for birth_death).");
  this->marginal = marginal_in;
}

// the particle with its (prefixed) route variable set to r
Parameters MappedBackFactor::at_route(const Parameters &input, size_t r) const
{
  Parameters at = input;
  at.overwrite_variable(std::string(jump_prefix) + this->functions->route_name(), arma::mat(1, 1, arma::fill::value(double(r))));
  return at;
}

arma::colvec MappedBackFactor::route_log_values(const Parameters &input) const
{
  const size_t R = this->functions->number_of_routes(jump_reverse_parameters(input));
  arma::colvec values(R);
  for (size_t r = 0; r < R; ++r)
    values(r) = this->conditional_evaluate(this->at_route(input, r));
  return values;
}

static double log_mean_exp(const arma::colvec &values)
{
  if (values.n_elem == 0)
    ilike::stop("sequence = models(…, routes = marginal): the jump has no routes.");
  const double largest = values.max();
  if (largest == -arma::datum::inf)
    return largest;
  return largest + std::log(arma::mean(arma::exp(values - largest)));
}

double MappedBackFactor::likelihood_evaluate(const Parameters &input) const
{
  if (this->marginal)
    return log_mean_exp(this->route_log_values(input));
  return this->conditional_evaluate(input);
}

// (C464) the gradient of the log of the average: the routes' gradients
// weighted by their shares of the average
arma::mat MappedBackFactor::likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const
{
  if (!this->marginal)
    return this->conditional_gradient(variable, input);
  const arma::colvec values = this->route_log_values(input);
  const double largest = values.max();
  if (largest == -arma::datum::inf)
    return this->conditional_gradient(variable, input);
  arma::mat gradient;
  const arma::colvec shares = arma::exp(values - largest)/arma::accu(arma::exp(values - largest));
  for (size_t r = 0; r < values.n_elem; ++r)
  {
    if (shares(r) == 0.0)
      continue;
    arma::mat one = this->conditional_gradient(variable, this->at_route(input, r));
    if (gradient.n_elem == 0)
      gradient = shares(r)*one;
    else
      gradient += shares(r)*one;
  }
  return gradient;
}

double MappedBackFactor::conditional_evaluate(const Parameters &input) const
{
  Parameters reverse, mapped, source;
  this->at_image(input, reverse, mapped, source);
  // pi(k, z): the move's factors
  this->make_inner_outputs(mapped);
  this->redraw_estimates(mapped);
  this->redraw_from_records(input, mapped);
  double log_pi = 0.0;
  for (const auto &output : this->inner_outputs)
  {
    log_pi += output->evaluate(mapped);
    if (log_pi == -arma::datum::inf)
      return log_pi;
  }
  return log_pi + this->functions->log_density(source) - this->functions->log_jacobian(source);
}

// (stage C) the gradient of log f0 = log pi(k, z) + log q(u | z) - log |J| at
// (z, u) = phi(xi'), with respect to a model variable of xi' (the kernel moves
// only those): the gradients at the image, by its names, then the chain rule
// through the map (InvolutionFunctions::pull_back)
arma::mat MappedBackFactor::conditional_gradient(const std::string &variable, const Parameters &input) const
{
  if (prefixed(variable))
    ilike::stop("Annealed reversible jump: the gradient with respect to " + variable + ", which the kernel does not move.");
  Parameters reverse, mapped, source;
  this->at_image(input, reverse, mapped, source);
  this->make_inner_outputs(mapped);
  this->redraw_estimates(mapped);
  this->redraw_from_records(input, mapped);
  // the image's names: the jump's variables, u, and the variable asked for
  // (unchanged by the map, or one of the jump's)
  const std::string to_name = this->indicator + "_proposed";
  std::vector<std::string> names = this->variables;
  if (std::find(names.begin(), names.end(), variable) == names.end())
    names.push_back(variable);
  for (auto v = source.vector_begin(); v != source.vector_end(); ++v)
    if ((v->first != to_name) && (static_cast<const Parameters&>(mapped).find_vector(v->first) == NULL))
      names.push_back(v->first);
  Parameters gradients;
  for (const std::string &name : names)
  {
    arma::mat gradient = this->functions->log_density_gradient(name, source) - this->functions->log_jacobian_gradient(name, source);
    if (static_cast<const Parameters&>(mapped).find_vector(name) != NULL)
      for (const auto &output : this->inner_outputs)
        gradient += output->get_gradient_of_log(name, mapped);
    gradients[name] = gradient;
  }
  return this->functions->pull_back(variable, reverse, gradients);
}

void set_jump_templates(const Factors* factors, const Particle* other, const std::string &who)
{
  const VectorFactors* list = dynamic_cast<const VectorFactors*>(factors);
  if (list == NULL)
    return;
  for (size_t i = 0; i < list->number_of_likelihood_estimators(); ++i)
  {
    const AnnealedLikelihoodEstimator* annealed = dynamic_cast<const AnnealedLikelihoodEstimator*>(list->get_likelihood_estimator(i));
    const ExactLikelihoodEstimator* exact = (annealed != NULL) ? dynamic_cast<const ExactLikelihoodEstimator*>(annealed->get_inner_estimator()) : NULL;
    if (exact == NULL)
      continue;
    for (size_t k = 0; k < exact->number_of_likelihood_factors(); ++k)
    {
      const MappedBackFactor* start = dynamic_cast<const MappedBackFactor*>(exact->get_likelihood_factor(k));
      if (start != NULL)
        start->set_templates(other, who);
    }
  }
}

const MappedBackFactor* find_mapped_back_factor(const Factors* factors)
{
  const VectorFactors* list = dynamic_cast<const VectorFactors*>(factors);
  if (list == NULL)
    return NULL;
  for (size_t i = 0; i < list->number_of_likelihood_estimators(); ++i)
  {
    const AnnealedLikelihoodEstimator* annealed = dynamic_cast<const AnnealedLikelihoodEstimator*>(list->get_likelihood_estimator(i));
    const ExactLikelihoodEstimator* exact = (annealed != NULL) ? dynamic_cast<const ExactLikelihoodEstimator*>(annealed->get_inner_estimator()) : NULL;
    if (exact == NULL)
      continue;
    for (size_t k = 0; k < exact->number_of_likelihood_factors(); ++k)
      if (const MappedBackFactor* start = dynamic_cast<const MappedBackFactor*>(exact->get_likelihood_factor(k)))
        return start;
  }
  return NULL;
}

}
