#include <cmath>
#include "hooks.h"
#include "zero_target.h"
#include <algorithm>
#include "involution_step.h"
#include "particle.h"
#include "index.h"
#include "distributions.h"
#include "factor_variables.h"
#include "jump_factors.h"
#include "latent_candidates.h"
#include "estimate_replay.h"
#include "vector_factor_variables.h"
#include "likelihood_estimator_output.h"

namespace ilike
{

// ---- the user's functions (involution, rj) -----------------------------------

UserInvolutionFunctions::UserInvolutionFunctions(InvolutionAuxiliaryPtr auxiliary_in, InvolutionLogDensityPtr log_auxiliary_in,
                                                 InvolutionMapPtr map_in, InvolutionLogDensityPtr log_jacobian_in, const Data* data_in)
{
  this->auxiliary = auxiliary_in;
  this->log_auxiliary = log_auxiliary_in;
  this->map_function = map_in;
  this->log_jacobian_function = log_jacobian_in;
  this->data = data_in;
}

Parameters UserInvolutionFunctions::draw(RandomNumberGenerator &rng, const Parameters &xi) const
{
  return this->auxiliary(rng, xi, *this->data);
}

double UserInvolutionFunctions::log_density(const Parameters &xi) const
{
  return this->log_auxiliary(xi, *this->data);
}

Parameters UserInvolutionFunctions::map(const Parameters &xi) const
{
  return this->map_function(xi, *this->data);
}

double UserInvolutionFunctions::log_jacobian(const Parameters &xi) const
{
  return (this->log_jacobian_function != NULL) ? this->log_jacobian_function(xi, *this->data) : 0.0;
}

// ---- birth_death's functions -------------------------------------------------

static const std::string birth_position = "ilike_birth_position";
static const std::string death_position = "ilike_death_position";

static std::string born_name(const std::string &variable)
{
  return "ilike_birth_" + variable;
}

BirthDeathFunctions::BirthDeathFunctions(const std::string &indicator_in, size_t maximum_in, const std::vector<std::string> &variables_in,
                                         SimulateIndependentProposalPtr simulate_in, EvaluateLogIndependentProposalPtr log_density_in,
                                         EvaluateGradientLogDistributionPtr gradient_in)
{
  this->gradient_function = gradient_in;
  this->indicator = indicator_in;
  this->maximum = maximum_in;
  this->variables = variables_in;
  this->simulate = simulate_in;
  this->log_density_function = log_density_in;
}

static double scalar(const Parameters &xi, const std::string &name)
{
  return static_cast<const Parameters&>(xi)[name](0);
}

Parameters BirthDeathFunctions::draw(RandomNumberGenerator &rng, const Parameters &xi) const
{
  const double k = scalar(xi, this->indicator), k_new = scalar(xi, this->indicator + "_proposed");
  const size_t K = size_t(std::lround(k));
  Parameters u;
  if (k_new > k)
  {
    // a birth at position j (0-based, 0..K; K with at_end), and the new entries
    const size_t j = this->at_end ? K : std::min(size_t(runif(rng) * double(K + 1)), K);
    u[birth_position] = arma::mat(1, 1, arma::fill::value(double(j)));
    Parameters born = this->simulate(rng, xi);
    for (const std::string &v : this->variables)
    {
      const arma::mat* b = static_cast<const Parameters&>(born).find_vector(v);
      if ((b == NULL) || (b->n_elem != 1))
        ilike::stop("birth_death: the new entry of " + v + " was not drawn as one value.");
      u[born_name(v)] = *b;
    }
  }
  else
  {
    // a death of entry j (0-based, 0..K-1; K-1 with at_end)
    const size_t j = this->at_end ? K - 1 : std::min(size_t(runif(rng) * double(K)), K - 1);
    u[death_position] = arma::mat(1, 1, arma::fill::value(double(j)));
  }
  return u;
}

double BirthDeathFunctions::log_density(const Parameters &xi) const
{
  // (the position's probability, 1/(k + 1) for a birth from k and for the
  // death back from k + 1, cancels: left out on both sides)
  if (static_cast<const Parameters&>(xi).find_vector(birth_position) == NULL)
    return 0.0;
  Parameters born;
  for (const std::string &v : this->variables)
    born[v] = static_cast<const Parameters&>(xi)[born_name(v)];
  return this->log_density_function(born, xi);
}

Parameters BirthDeathFunctions::map(const Parameters &xi) const
{
  const double k = scalar(xi, this->indicator);
  const size_t K = size_t(std::lround(k));
  const bool birth = (static_cast<const Parameters&>(xi).find_vector(birth_position) != NULL);
  const size_t j = size_t(std::lround(scalar(xi, birth ? birth_position : death_position)));
  Parameters image;
  for (const std::string &v : this->variables)
  {
    // (padded to the indicator's largest value)
    arma::mat values = arma::vectorise(static_cast<const Parameters&>(xi)[v]);
    if (values.n_elem < this->maximum)
      values.resize(this->maximum, 1);
    if (birth)
    {
      for (size_t i = K; i > j; --i)
        values(i) = values(i - 1);
      values(j) = scalar(xi, born_name(v));
    }
    else
    {
      image[born_name(v)] = arma::mat(1, 1, arma::fill::value(values(j)));
      for (size_t i = j; i + 1 < K; ++i)
        values(i) = values(i + 1);
    }
    image[v] = values;
  }
  // u': the reverse move's position
  image[birth ? death_position : birth_position] = arma::mat(1, 1, arma::fill::value(double(j)));
  return image;
}

size_t UserInvolutionFunctions::number_of_routes(const Parameters &xi) const
{
  if (this->routes_function == NULL)
    return 0;
  const double R = this->routes_function(xi, *this->data);
  if (!(R >= 1.0) || (R != std::floor(R)))
    ilike::stop("rj(…, routes = cpp::…): the number of routes is a whole number of at least 1 (it gave " + std::to_string(R) + ").");
  return size_t(R);
}

std::string BirthDeathFunctions::route_name() const
{
  return this->at_end ? std::string() : death_position;
}

size_t BirthDeathFunctions::number_of_routes(const Parameters &xi) const
{
  return size_t(std::lround(scalar(xi, this->indicator)));
}

bool BirthDeathFunctions::possible(double k, double k_new) const
{
  return ((k_new == k + 1.0) || (k_new == k - 1.0)) && (k_new >= 1.0) && (k_new <= double(this->maximum));
}

// ---- gradients (stage C) -----------------------------------------------------

static void no_gradients()
{
  ilike::stop("The bridges of a jump (annealed reversible jump's kernel, or sequence = models(…)'s transitions) are moved by moves that use gradients, "
             "which through a map written in C++ need its Jacobian: give rj(…, gradient = autodiff) or gradient = derivatives(map = cpp::…, log_auxiliary = cpp::…), "
             "or use moves without gradients.");
}

arma::mat InvolutionFunctions::pull_back(const std::string &variable, const Parameters &xi, const Parameters &image_gradients) const
{
  no_gradients();
  return arma::mat();
}

arma::mat InvolutionFunctions::log_density_gradient(const std::string &variable, const Parameters &xi) const
{
  no_gradients();
  return arma::mat();
}

arma::mat InvolutionFunctions::log_jacobian_gradient(const std::string &variable, const Parameters &xi) const
{
  no_gradients();
  return arma::mat();
}

static arma::mat zeros_like(const Parameters &xi, const std::string &variable)
{
  return arma::zeros(arma::size(static_cast<const Parameters&>(xi)[variable]));
}

// The map moves entries: a death of entry j (xi on the larger side) sends
// entry i of x' to entry i (i < j), to the new entry's value (i = j) or to
// entry i - 1 (i > j); a birth at j the reverse. So the gradient of
// g(phi(xi)) is g's gradient at the image re-indexed the same way (padding:
// 0). The variables the map does not change keep their gradients.
arma::mat BirthDeathFunctions::pull_back(const std::string &variable, const Parameters &xi, const Parameters &image_gradients) const
{
  const Parameters &G = image_gradients;
  if (std::find(this->variables.begin(), this->variables.end(), variable) == this->variables.end())
    return G[variable];
  const size_t K = size_t(std::lround(scalar(xi, this->indicator)));
  const bool birth = (static_cast<const Parameters&>(xi).find_vector(birth_position) != NULL);
  const size_t j = size_t(std::lround(scalar(xi, birth ? birth_position : death_position)));
  const arma::mat &image = G[variable];
  arma::mat gradient = zeros_like(xi, variable);
  for (size_t i = 0; (i < K) && (i < gradient.n_elem); ++i)
  {
    if (birth)
      gradient(i) = (i < j) ? image(i) : image(i + 1);
    else if (i == j)
      gradient(i) = G[born_name(variable)](0);
    else
      gradient(i) = (i < j) ? image(i) : image(i - 1);
  }
  return gradient;
}

// q(u | x): the new entries' density on a birth (the positions' probabilities
// left out, as in log_density), nothing on a death. Its gradient is that of
// the variables' statements at a state with one entry, the new one (their
// distributions read neither the position nor the variables: the lowering
// checks)
arma::mat BirthDeathFunctions::log_density_gradient(const std::string &variable, const Parameters &xi) const
{
  if (static_cast<const Parameters&>(xi).find_vector(birth_position) == NULL)
    return zeros_like(xi, variable);
  // (U7 item 8) with at_end the new entries' density reads the earlier
  // entries and the position, so its gradient is not the generated one (of
  // an entry reading neither)
  if (this->at_end)
    ilike::stop("birth_death(…, at = end): moves that use gradients are not available yet (the new entries' density reads the earlier entries).");
  if (std::find(this->variables.begin(), this->variables.end(), variable) != this->variables.end())
    return zeros_like(xi, variable);
  if (this->gradient_function == NULL)
    ilike::stop("birth_death(…) with bridges (the move's, or sequence = models(…)'s transitions): moves that use gradients move the bridges, "
               "and the density of the new entries cannot be differentiated.");
  Parameters one = xi.deep_copy();
  one[this->indicator] = arma::mat(1, 1, arma::fill::value(1.0));
  for (const std::string &v : this->variables)
    one[v] = static_cast<const Parameters&>(xi)[born_name(v)];
  for (const std::string &v : this->variables)
    if (variable == born_name(v))
      return this->gradient_function(v, one);
  return this->gradient_function(variable, one);
}

arma::mat BirthDeathFunctions::log_jacobian_gradient(const std::string &variable, const Parameters &xi) const
{
  return zeros_like(xi, variable);
}

// (C322) the user's map
void UserInvolutionFunctions::set_gradients(InvolutionVJPPtr vjp_in, EvaluateGradientLogLikelihoodPtr log_auxiliary_gradient_in,
                                            EvaluateGradientLogLikelihoodPtr log_jacobian_gradient_in)
{
  this->vjp = vjp_in;
  this->log_auxiliary_gradient = log_auxiliary_gradient_in;
  this->log_jacobian_gradient_function = log_jacobian_gradient_in;
}

// J^T G through the vector-Jacobian product, over the outputs the map
// returns; a variable the map does not return is unchanged by it, so its own
// gradient at the image passes through as well
arma::mat UserInvolutionFunctions::pull_back(const std::string &variable, const Parameters &xi, const Parameters &image_gradients) const
{
  if (this->vjp == NULL)
    no_gradients();
  Parameters image = this->map(xi);
  Parameters returned;
  for (auto v = image.vector_begin(); v != image.vector_end(); ++v)
  {
    const arma::mat* g = image_gradients.find_vector(v->first);
    if (g != NULL)
    {
      if (g->n_elem != v->second.first->n_elem)
        ilike::stop("rj(…): the map returns " + v->first + " with " + std::to_string(v->second.first->n_elem) +
                   " elements, but the variable has " + std::to_string(g->n_elem) + ".");
      returned[v->first] = *g;
    }
  }
  arma::mat gradient = this->vjp(variable, returned, xi, *this->data);
  const arma::mat &x = static_cast<const Parameters&>(xi)[variable];
  if (gradient.n_elem != x.n_elem)
    ilike::stop("rj(…, gradient = …): the gradient through the map with respect to " + variable + " has " +
               std::to_string(gradient.n_elem) + " elements, but " + variable + " has " + std::to_string(x.n_elem) + ".");
  gradient.reshape(x.n_rows, x.n_cols);
  if (static_cast<const Parameters&>(image).find_vector(variable) == NULL)
    gradient += image_gradients[variable];
  return gradient;
}

arma::mat UserInvolutionFunctions::log_density_gradient(const std::string &variable, const Parameters &xi) const
{
  if (this->log_auxiliary_gradient == NULL)
    no_gradients();
  return this->log_auxiliary_gradient(variable, xi, *this->data);
}

arma::mat UserInvolutionFunctions::log_jacobian_gradient(const std::string &variable, const Parameters &xi) const
{
  if (this->log_jacobian_function == NULL)
    return zeros_like(xi, variable);
  if (this->log_jacobian_gradient_function == NULL)
    no_gradients();
  return this->log_jacobian_gradient_function(variable, xi, *this->data);
}

// ---- the step ----------------------------------------------------------------

InvolutionStep::InvolutionStep(InvolutionFunctions* functions_in, const std::string &indicator_in, const std::vector<std::string> &variables_in, size_t check_in,
                               const AnnealedPathKernel &annealing_in)
  : annealing(annealing_in)
{
  this->functions.reset(functions_in);
  this->indicator = indicator_in;
  this->variables = variables_in;
  this->check = check_in;
  this->checked_draws = std::make_shared<std::atomic<size_t>>(0);
}

InvolutionStep::InvolutionStep(const InvolutionStep &another)
  : annealing(another.annealing)
{
  this->functions.reset(another.functions->duplicate());
  this->indicator = another.indicator;
  this->variables = another.variables;
  this->check = another.check;
  this->checked_draws = another.checked_draws; // (one count for the move and its copies)
  this->shared_streams = another.shared_streams;
}

InvolutionStep::~InvolutionStep()
{
}

RatioStep* InvolutionStep::duplicate() const
{
  return new InvolutionStep(*this);
}

double InvolutionStep::draw(RandomNumberGenerator &rng, const Parameters &from, const Parameters &to) const
{
  ilike::stop("InvolutionStep::draw: an involution move's step changes the state (draw_state).");
}

double InvolutionStep::first_direction_probability(const Particle &from, const Particle &to) const
{
  return this->functions->first_direction_probability(scalar(from.parameters, this->indicator), scalar(to.parameters, this->indicator));
}

static double largest_difference(const arma::mat &a, const arma::mat &b)
{
  if (arma::size(a) != arma::size(b))
    return arma::datum::inf;
  if (a.n_elem == 0)
    return 0.0;
  return arma::abs(a - b).max() / (1.0 + std::max(arma::abs(a).max(), arma::abs(b).max()));
}

static bool contains(const std::vector<std::string> &names, const std::string &name)
{
  return std::find(names.begin(), names.end(), name) != names.end();
}

double InvolutionStep::draw_state(RandomNumberGenerator &rng, const Index* index, const Particle &current, Particle &proposed) const
{
  const bool jumps = !this->indicator.empty();
  const std::string move_name = jumps ? "rj(…)" : "involution(…)";
  const std::string to_name = this->indicator + "_proposed";
  double k = 0.0, k_new = 0.0;
  if (jumps)
  {
    k = scalar(current.parameters, this->indicator);
    k_new = scalar(proposed.parameters, this->indicator);
    if (!this->functions->possible(k, k_new))
      return -arma::datum::inf;
  }
  // xi = (x, k', u): the state, the part of the auxiliary variables the
  // move's proposal chose (k'), and the rest, u ~ q(. | x, k')
  Parameters xi = current.parameters.deep_copy();
  if (jumps)
    xi[to_name] = arma::mat(1, 1, arma::fill::value(k_new));
  Parameters u = this->functions->draw(rng, xi);
  const std::vector<std::string> auxiliary_names = u.get_vector_variables();
  const std::vector<std::string> existing = current.parameters.get_vector_variables();
  for (const std::string &name : auxiliary_names)
  {
    if (contains(existing, name))
      ilike::stop(move_name + ": the auxiliary variable " + name + " has the name of a variable of the model.");
    xi[name] = static_cast<const Parameters&>(u)[name];
  }
  const double log_q = this->functions->log_density(xi);
  const double log_jacobian = this->functions->log_jacobian(xi);
  // (x', u') = phi(x, u); the new state is the proposed particle (its
  // factors have new outputs) with the variables the map changes
  Parameters image = this->functions->map(xi);
  Particle out = proposed;
  for (const std::string &name : this->variables)
  {
    const arma::mat* value = static_cast<const Parameters&>(image).find_vector(name);
    if (value == NULL)
      ilike::stop(move_name + ": the map does not return " + name + ".");
    out.parameters.overwrite_variable(name, *value);
  }
  // (C4930) the estimates of the move's factors at the new state. The proposed
  // particle's were made before the map (synthetic likelihoods and scoring
  // rules simulate as soon as the particle is made, at the values before the
  // jump), and with points = N the draws back start from a copy of the forward
  // state, whose estimates are made: both were taken for the mapped state's.
  // (streams = shared draws them again from the chain's seeds, below)
  if (!this->shared_streams)
    LatentCandidates::make_new_estimates(out, index, move_name);
  Parameters xi_image = out.parameters.deep_copy();
  if (jumps)
    xi_image[to_name] = arma::mat(1, 1, arma::fill::value(k));
  // u': what the map returns besides the model's variables (it may differ
  // from u: a death draws only a position, and gives the removed values)
  for (const std::string &name : image.get_vector_variables())
  {
    if (contains(existing, name) || (name == to_name))
      continue;
    xi_image[name] = static_cast<const Parameters&>(image)[name];
  }
  // the check that the map undoes itself, on the first draws
  if (this->functions->checked() && (this->checked_draws->load() < this->check))
  {
    (*this->checked_draws)++;
    const std::string wrong = jumps ? "rj(…): the map for the jump back does not undo the map for the jump: applying both does not give back "
                                    : "involution(…): the map is not an involution: applying it twice does not give back ";
    Parameters back = this->functions->map(xi_image);
    for (const std::string &name : this->variables)
    {
      const arma::mat &before = static_cast<const Parameters&>(xi)[name];
      const arma::mat* again = static_cast<const Parameters&>(back).find_vector(name);
      bool same;
      if (jumps)
      {
        // (only the entries in the model before the jump)
        const size_t active = std::min(size_t(std::lround(k)), size_t(before.n_elem));
        same = (again != NULL) && (again->n_elem >= active) &&
          (largest_difference(arma::mat(arma::vectorise(*again)).head_rows(active), arma::mat(arma::vectorise(before)).head_rows(active)) <= 1e-8);
      }
      else
        same = (again != NULL) && (largest_difference(*again, before) <= 1e-8);
      if (!same)
        ilike::stop(wrong + name + ".");
    }
    for (const std::string &name : auxiliary_names)
    {
      const arma::mat* again = static_cast<const Parameters&>(back).find_vector(name);
      if ((again == NULL) || (largest_difference(*again, static_cast<const Parameters&>(xi)[name]) > 1e-8))
        ilike::stop(wrong + "the auxiliary variable " + name + ".");
    }
  }
  const double log_q_reverse = this->functions->log_density(xi_image);
  out.current_proposal_store.clear();
  out.simulate_proposal_variables(out.proposals_to_transform_for_pointer, out.proposals_to_find_gradient_for_pointer);
  // (the proposed particle's outputs carried over from the current ones what
  // the proposal left unchanged; the map changed more)
  if ((out.factor_variables != NULL) && (current.factor_variables != NULL))
    out.factor_variables->redo_carry_over(current.factor_variables.get(), out.parameters, index);
  // (C387, conditional-smc.md C4, streams = shared) the estimates of the
  // move's factors share the chain's random numbers s across the jump: the
  // new model's drawn again from the chain's seeds at the new state, so the
  // ratio is pi_k'(x') Zhat_k'(x', s) / (pi_k(x) Zhat_k(x, s)) (correlated
  // estimates); s itself is refreshed only by other moves
  const std::string who_shared = std::string(jumps ? "rj" : "involution") + "(…, streams = shared)";
  std::vector<size_t> shared_own;
  if (this->shared_streams)
  {
    for (size_t f : estimated_factors_of(current, who_shared))
      if (std::find(index->begin(), index->end(), f) != index->end())
        shared_own.push_back(f);
    const VectorFactorVariables* chain_outputs = dynamic_cast<const VectorFactorVariables*>(current.factor_variables.get());
    for (size_t f : shared_own)
      redraw_factor(out, *estimate_of(chain_outputs->get_output(f)), f, who_shared);
  }
  const double L = current.get_cached_likelihoods(index);
  const double L_new = out.evaluate_likelihoods(index);
  if ((L_new == -arma::datum::inf) || std::isnan(L_new) || !std::isfinite(log_q) || std::isnan(log_q_reverse))
  {
    proposed = std::move(out);
    return -arma::datum::inf;
  }
  // (from a current point of zero target, any rule for the next state leaves
  // the target invariant, which puts no mass there: the plain step, without
  // a path, accepted if the new target is positive)
  if (leaves_zero_target(L_new, L))
  {
    proposed = std::move(out);
    return arma::datum::inf;
  }
  if (!this->annealing.runs())
  {
    proposed = std::move(out);
    // the target part: log pi(x') - log pi(x) + log q(u' | x') - log q(u | x) + log |J|
    return L_new - L + log_q_reverse - log_q + log_jacobian;
  }
  // (stage B) annealed reversible jump: the path from f0 (the model at k
  // through the map) to f1 (the model at k'), starting at x' with the reverse
  // move's auxiliary variables (and k, as <k>_proposed) under prefixed names;
  // its weight is the target part (with no bridges it is the one above)
  // (C373, dev/algorithms/conditional-smc.md C4) estimated factors: their
  // random numbers are part of the state. The new model's estimates of the
  // move's factors use a fresh stream, and the old model's become the
  // reverse jump's auxiliary variables: the larger model's estimates start
  // the path (the side's) and move with its kernel, the smaller model's are
  // the mapped-back factor's, drawn again from their seeds wherever the
  // path's point maps back to (held fixed along the path)
  const std::string who = std::string(jumps ? "rj" : "involution") + "(…, bridges = K)";
  const std::vector<size_t> estimated = estimated_factors_of(current, who);
  std::vector<size_t> own; // (the estimates among the move's factors)
  for (size_t f : estimated)
    if (std::find(index->begin(), index->end(), f) != index->end())
      own.push_back(f);
  if (this->shared_streams && !own.empty())
    ilike::stop(who + ": streams = shared is for jumps without bridges.");
  if (!own.empty())
  {
    // (fresh, even where the proposal carried an output over: a carried
    // stream would tie the reverse jump's auxiliary variables to the state)
    VectorFactorVariables* outputs = dynamic_cast<VectorFactorVariables*>(out.factor_variables.get());
    if (outputs == NULL)
      ilike::stop(who + ": the model's factors are needed as a list of outputs.");
    for (size_t f : own)
      outputs->replace_with_new_output(f, out.parameters);
    const double L_fresh = out.evaluate_likelihoods(index);
    if ((L_fresh == -arma::datum::inf) || std::isnan(L_fresh))
    {
      proposed = std::move(out);
      return -arma::datum::inf;
    }
  }
  // the path runs in the larger model's coordinates, with the kernel moving
  // that model's variables and the auxiliary variables of that side fixed:
  // for a jump up from the new state x' = phi(x, u) (with u' and k), for a
  // jump down from the current state x (with u and k'), its end then mapped.
  // So the reverse of a jump's path is the reverse jump's path read backwards
  const bool up = (k_new > k);
  const Particle &side = up ? out : current;
  const Parameters &side_xi = up ? xi_image : xi;
  Parameters path_state = side.parameters;
  for (auto v = side_xi.vector_begin(); v != side_xi.vector_end(); ++v)
    if (side.parameters.find_vector(v->first) == NULL)
      path_state[std::string(jump_prefix) + v->first] = *v->second.first;
  const SMCPath* engine = up ? this->annealing.path.get() : this->annealing.reverse_path.get();
  if (engine == NULL)
    ilike::stop("rj(…, bridges = K): the path's SMC was not built.");
  // (C373) the smaller model's particle, whose estimates the mapped-back
  // factor draws again; on a jump down, its fresh estimates kept for the end
  const Particle &other = up ? current : out;
  std::vector<std::unique_ptr<LikelihoodEstimatorOutput>> fresh;
  if (!up)
  {
    const VectorFactorVariables* outputs = dynamic_cast<const VectorFactorVariables*>(out.factor_variables.get());
    for (size_t f : own)
      fresh.emplace_back(estimate_of(outputs->get_output(f))->duplicate());
  }
  Particle end_particle;
  const double log_weight = estimated.empty()
    ? engine->single_state(rng, path_state, std::vector<std::string>(), Parameters(), Parameters(), current.tuning)
    : engine->single_state(rng, path_state, std::vector<std::string>(), Parameters(), Parameters(), current.tuning,
                           &side, estimated, &end_particle, std::vector<size_t>(), own.empty() ? NULL : &other);
  if (std::isnan(log_weight) || (log_weight == -arma::datum::inf))
  {
    proposed = std::move(out);
    return -arma::datum::inf;
  }
  if (up)
  {
    for (const std::string &name : this->variables)
      out.parameters.overwrite_variable(name, static_cast<const Parameters&>(path_state)[name]);
  }
  else
  {
    // the path's end, mapped to the smaller model
    Parameters end_image = this->functions->map(jump_reverse_parameters(path_state));
    for (const std::string &name : this->variables)
    {
      const arma::mat* value = static_cast<const Parameters&>(end_image).find_vector(name);
      if (value == NULL)
        ilike::stop(move_name + ": the map does not return " + name + ".");
      out.parameters.overwrite_variable(name, *value);
    }
  }
  // (C3040) the kernel may move other variables of the model too (not the
  // indicator: the lowering refuses that). The path's weight is for its last
  // point, so their values there are part of the new state, on both sides of
  // the jump (the map does not change them)
  for (auto v = path_state.vector_begin(); v != path_state.vector_end(); ++v)
  {
    if (contains(this->variables, v->first) || (v->first == this->indicator) || v->second.second)
      continue;
    const arma::mat* before = static_cast<const Parameters&>(out.parameters).find_vector(v->first);
    if ((before != NULL) && !arma::approx_equal(*before, *v->second.first, "absdiff", 0.0))
      out.parameters.overwrite_variable(v->first, *v->second.first);
  }
  // (the path changed these variables: every factor at the new state)
  if ((out.factor_variables != NULL) && (current.factor_variables != NULL))
    out.factor_variables->redo_carry_over(current.factor_variables.get(), out.parameters, this->annealing.state_index.get());
  // (C373) the new state's estimates: the larger model's, the path's last
  // point's (moved by its kernel); on a jump down, those of the move's
  // factors at the smaller model, drawn again from the fresh stream at the
  // new state (the mapped-back factor's at the path's last point)
  for (size_t f : estimated)
  {
    const auto found = std::find(own.begin(), own.end(), f);
    if (up || (found == own.end()))
      replay_factor(out, end_particle, f, who);
    else
      redraw_factor(out, *fresh[size_t(found - own.begin())], f, who);
  }
  out.current_proposal_store.clear();
  out.simulate_proposal_variables(out.proposals_to_transform_for_pointer, out.proposals_to_find_gradient_for_pointer);
  const double all = out.evaluate_likelihoods(this->annealing.state_index.get());
  proposed = std::move(out);
  if ((all == -arma::datum::inf) || std::isnan(all))
    return -arma::datum::inf;
  return log_weight;
}

}
