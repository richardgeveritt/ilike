#ifndef JUMPFACTORS_H
#define JUMPFACTORS_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <string>
#include <vector>
#include "likelihood_factor.h"
#include "involution_step.h"

namespace ilike
{

class LikelihoodEstimator;
class LikelihoodEstimatorOutput;
class Particle;
class Factors;

// The factors of annealed reversible jump's bridges (dev/plan.md 3.22,
// "Every annealed path on the general engine", stage B). After the jump the
// state is x = (k', z') with the reverse move's auxiliary variables u'; on
// that space the start of the path is
//   f0(z', u') = pi(k, z) q(u | z) / |J(z, u)|,  (z, u) = phi(z', u'),
// (the map is its own inverse) and the end is f1(z', u') = pi(k', z') q(u' | z').
// The bridges are f0^(1-t) f1^t, as factors of the path's SMC: the move's own
// factors with power t (the model at k'), q(u' | z') with power t
// (ReverseAuxiliaryFactor) and f0 with power 1 - t (MappedBackFactor), as
// SMC's annealing from an importance proposal adds the proposal with power
// 1 - t. The path's particle carries the reverse move's auxiliary variables,
// and the indicator's value k as <k>_proposed, under names prefixed
// ilike_jump_ (so they are not taken for the model's variables).
extern const char* jump_prefix;

class ReverseAuxiliaryFactor : public LikelihoodFactor
{
public:
  ReverseAuxiliaryFactor(InvolutionFunctions* functions_in, Data* data_in);
  ReverseAuxiliaryFactor(const ReverseAuxiliaryFactor &another);
  virtual ~ReverseAuxiliaryFactor();
  Factor* duplicate() const;
  LikelihoodFactor* likelihood_factor_duplicate() const;
  // log q(u' | x') at the path's particle
  double likelihood_evaluate(const Parameters &input) const;
  arma::mat likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const;
protected:
  void specific_set_data() {}
  std::unique_ptr<InvolutionFunctions> functions;
};

class MappedBackFactor : public LikelihoodFactor
{
public:
  // inner_in: the move's own factors (owned), evaluated at the model k;
  // inner_factors_in: their numbers among the model's factors (0-based)
  MappedBackFactor(InvolutionFunctions* functions_in, const std::string &indicator_in,
                   const std::vector<std::string> &variables_in,
                   const std::vector<LikelihoodEstimator*> &inner_in,
                   const std::vector<size_t> &inner_factors_in, Data* data_in);
  MappedBackFactor(const MappedBackFactor &another);
  virtual ~MappedBackFactor();
  Factor* duplicate() const;
  LikelihoodFactor* likelihood_factor_duplicate() const;
  // log f0 at the path's particle
  double likelihood_evaluate(const Parameters &input) const;
  arma::mat likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const;
  // (C373, dev/algorithms/conditional-smc.md C4) the estimates among the
  // move's factors at the model k: the other side's (other: the particle of
  // the model k, whose estimates are the jump's fresh stream on a jump down
  // and the chain's on a jump up), each checked by a replay at other's
  // parameters and then drawn again from its seed wherever the path's point
  // maps back to (common random numbers along the path: the reverse jump's
  // auxiliary variables are held fixed); NULL clears them
  void set_templates(const Particle* other, const std::string &who) const;
  // (U7 item 9) the model's factors it evaluates (0-based), and whether each is an estimate
  const std::vector<size_t> &get_inner_factors() const { return this->inner_factors; }
  bool inner_is_estimated(size_t j) const;
  LikelihoodEstimator* inner_estimator(size_t j) const { return this->inner[j].get(); }
  // its inner outputs are kept in the factor, shared by the particles
  bool thread_safe() const { return false; }
  // (U7, C464) TSMC's marginal routes (sequence = models(…, routes =
  // marginal), the paper's eq. tsmc_weight_route_rb): f0 averaged over the
  // routes r = 1, …, R that reach the particle (the values of the functions'
  // route variable; R = k for birth_death's death positions),
  //   f0(x') = (1/R) sum_r pi(k, z_r) q(u_r | z_r) / |J|,  (z_r, u_r) = phi(x', r),
  // the density of the jumped particles once the route is not kept. It is
  // still normalised by Z_k, and the end of the bridges is pi(k', x') alone.
  void set_marginal(bool marginal_in);
  bool is_marginal() const { return this->marginal; }
  // log f0 at each route (the particle's route variable set to r)
  arma::colvec route_log_values(const Parameters &input) const;
protected:
  // log f0 and its gradient at the particle's own route
  double conditional_evaluate(const Parameters &input) const;
  arma::mat conditional_gradient(const std::string &variable, const Parameters &input) const;
  Parameters at_route(const Parameters &input, size_t r) const;
  bool marginal = false;
  void specific_set_data() {}
  // (C373) the inner outputs of the estimates drawn again from their
  // templates' seeds at mapped, unless already drawn there
  void redraw_estimates(const Parameters &mapped) const;
  // (U7 item 9) TSMC: the estimates drawn again at mapped from the records
  // in the particle's parameters (input); stops for an estimate with neither
  // records nor templates (its estimate would be drawn once and kept)
  void redraw_from_records(const Parameters &input, const Parameters &mapped) const;
  void at_image(const Parameters &input, Parameters &reverse, Parameters &mapped, Parameters &source) const;
  void make_inner_outputs(const Parameters &mapped) const;
  std::unique_ptr<InvolutionFunctions> functions;
  std::string indicator;
  std::vector<std::string> variables;
  std::vector<std::unique_ptr<LikelihoodEstimator>> inner;
  std::vector<size_t> inner_factors;
  // (made at the first evaluation; each copy of the factor has its own)
  mutable std::vector<std::unique_ptr<LikelihoodEstimatorOutput>> inner_outputs;
  // (C373) the estimates' templates (NULL for exact factors and outside a
  // path with estimates), the who for messages, and the point the inner
  // outputs of the estimates were last drawn at
  mutable std::vector<std::unique_ptr<LikelihoodEstimatorOutput>> templates;
  mutable std::string templates_who;
  mutable std::vector<std::pair<std::string, arma::mat>> drawn_at;
  mutable bool drawn_at_known = false;
};

// (dev/algorithms/smc.md U7, C461) SMC with transformations (TSMC): the new
// model's own factors (the jump's factor index, evaluated at the particle's
// model, without the prefixed names), appended with power t - 1 so that, with
// the model's own factors whole, the bridges are pi(k', x')^t q(u' | x')^t
// f0^(1 - t) (the model's factors stay on ordinary annealing). Its inner
// factors must be exact.
class JumpOwnFactor : public LikelihoodFactor
{
public:
  JumpOwnFactor(const std::vector<LikelihoodEstimator*> &inner_in, Data* data_in);
  JumpOwnFactor(const JumpOwnFactor &another);
  virtual ~JumpOwnFactor();
  Factor* duplicate() const;
  LikelihoodFactor* likelihood_factor_duplicate() const;
  double likelihood_evaluate(const Parameters &input) const;
  arma::mat likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const;
  // its inner outputs are kept in the factor, shared by the particles
  bool thread_safe() const { return false; }
protected:
  void specific_set_data() {}
  void make_inner_outputs(const Parameters &model) const;
  std::vector<std::unique_ptr<LikelihoodEstimator>> inner;
  mutable std::vector<std::unique_ptr<LikelihoodEstimatorOutput>> inner_outputs;
};
// (U7) the powers of TSMC's factors, along the sequence variable s
// (ilike_tsmc_s): the model's annealed likelihoods min(s, 1) (s in [0, 1] is
// the first model's annealing); in transition i (s in [i, i + 1], the
// particle's ilike_tsmc_from = i, t = s - i) the mapped-back factor 1 - t,
// q(u' | x') t and the new model's own factors t - 1; all 0 before the first
// transition (no ilike_tsmc_from), where they are not evaluated
// (C463) a transition to a smaller model runs on the larger (old) model's
// side, as annealed reversible jump's paths do (the moves then move the
// entries the jump removes): the particle carries ilike_tsmc_reversed = 1,
// and the powers are swapped: the mapped-back factor (the new model through
// the map) t, q(u | x) (the old side's auxiliary) 1 - t, the old model's own
// factors -t
extern const char* tsmc_from_name;
extern const char* tsmc_reversed_name;
// (U7 item 9) the record of the random numbers of estimated factor f
// (0-based) of the jump, held through a transition's bridges: the old
// model's (s_old) going up, the new model's (s_new) going down
std::string tsmc_seed_name(size_t factor);
bool tsmc_seed_named(const std::string &name);
double tsmc_likelihood_power(const Parameters &parameters, const std::string &variable);
// (C465) the jump's own annealed likelihood factors: s in the first model's
// annealing, then t in each transition (1 - t on the larger side going down),
// so that only the jump's other own factors (its priors, cheap) need the
// second instance JumpOwnFactor
double tsmc_jump_likelihood_power(const Parameters &parameters, const std::string &variable);
double tsmc_start_power(const Parameters &parameters, const std::string &variable);
double tsmc_end_power(const Parameters &parameters, const std::string &variable);
double tsmc_own_power(const Parameters &parameters, const std::string &variable);
// (C373) set_templates on every MappedBackFactor among the factors (an
// annealed path's: each inside an annealed exact factor); NULL clears them
void set_jump_templates(const Factors* factors, const Particle* other, const std::string &who);
// (C464) the first MappedBackFactor among the factors (TSMC's: an SMC has no
// jump moves), NULL if none
const MappedBackFactor* find_mapped_back_factor(const Factors* factors);

// (stage B) the bridges' factors' powers: 1 - t for f0 and t for q(u' | x'),
// t the jump's path variable (ilike_jump_t_<j>), and 0 where it is absent
// (outside the jump's path, where the factors are not evaluated)
double jump_start_power(const Parameters &parameters, const std::string &variable);
double jump_end_power(const Parameters &parameters, const std::string &variable);
std::string jump_path_variable(size_t jump);

// the path's particle's parameters without the prefixed names (the model's),
// and with them unprefixed (xi': what the reverse move's functions read)
Parameters jump_model_parameters(const Parameters &input);
Parameters jump_reverse_parameters(const Parameters &input);

}

#endif
