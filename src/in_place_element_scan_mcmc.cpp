#include <cmath>
#include "hooks.h"
#include "in_place_element_scan_mcmc.h"
#include "coupled_draws.h"
#include <boost/math/distributions/gamma.hpp>
#include <boost/math/distributions/beta.hpp>
#include "conjugate_fit.h"
#include "zero_target.h"
#include "accept_step.h"
#include "esjd_adaptor.h"
#include "index.h"
#include "particle.h"
#include "vector_factor_variables.h"
#include "likelihood_estimator_output.h"
#include "plate_likelihood_estimator_output.h"
#include "exact_likelihood_estimator_output.h"
#include "annealed_likelihood_estimator_output.h"
#include "distributions.h"
#include "metropolis_mcmc.h"
#include "mcmc_adaptor.h"
#include "covariance_tools.h"
#include "smc_output.h"
#include "particles.h"
#include "move_output.h"
#include "ensemble_kalman_output.h"
#include "ensemble.h"

namespace ilike
{

InPlaceElementScanMCMC::InPlaceElementScanMCMC()
  :DeterministicScanMCMC()
{
  this->step_kind = ElementStep::normal;
}

InPlaceElementScanMCMC::InPlaceElementScanMCMC(MCMCTermination* termination_in,
                                               const std::vector<MCMC*> &element_moves_in,
                                               const std::string &variable_in,
                                               const std::vector<size_t> &rows_in,
                                               const std::vector<size_t> &columns_in,
                                               const std::vector<double> &scales_in,
                                               ElementStep step_in,
                                               const std::vector<double> &states_in)
  :DeterministicScanMCMC(termination_in, element_moves_in)
{
  this->variable = variable_in;
  this->rows = rows_in;
  this->columns = columns_in;
  this->scales = scales_in;
  this->step_kind = step_in;
  this->states = states_in;
}

InPlaceElementScanMCMC::~InPlaceElementScanMCMC()
{
}

InPlaceElementScanMCMC::InPlaceElementScanMCMC(const InPlaceElementScanMCMC &another)
  :DeterministicScanMCMC(another)
{
  this->make_copy(another);
}

void InPlaceElementScanMCMC::operator=(const InPlaceElementScanMCMC &another)
{
  if (this == &another)
    return;
  DeterministicScanMCMC::operator=(another);
  this->make_copy(another);
}

Kernel* InPlaceElementScanMCMC::duplicate() const
{
  return new InPlaceElementScanMCMC(*this);
}

MCMC* InPlaceElementScanMCMC::mcmc_duplicate() const
{
  return new InPlaceElementScanMCMC(*this);
}

DeterministicScanMCMC* InPlaceElementScanMCMC::deterministic_scan_mcmc_duplicate() const
{
  return new InPlaceElementScanMCMC(*this);
}

void InPlaceElementScanMCMC::make_copy(const InPlaceElementScanMCMC &another)
{
  this->variable = another.variable;
  this->rows = another.rows;
  this->columns = another.columns;
  this->scales = another.scales;
  this->step_kind = another.step_kind;
  this->states = another.states;
  this->free_labels = another.free_labels;
  this->balance_sqrt = another.balance_sqrt;
  this->active_indicator = another.active_indicator;
  this->active_dimension = another.active_dimension;
  this->smc_constant = another.smc_constant;
  this->index.reset((another.index != NULL) ? another.index->duplicate() : NULL);
}

ElementRandomWalkProposalKernel* InPlaceElementScanMCMC::element_kernel(size_t e) const
{
  if (e >= this->moves.size())
    return NULL;
  MetropolisMCMC* move = dynamic_cast<MetropolisMCMC*>(this->moves[e].get());
  if (move == NULL)
    return NULL;
  return dynamic_cast<ElementRandomWalkProposalKernel*>(move->get_symmetric_proposal());
}

// (gibbs, normal and gamma-type conditionals) the target zero at all three
// points the conditional is fitted from: a conditional of the family is
// positive throughout its support, so the zero comes from the rest of the
// state (in an annealed move's bridge, a parameter outside its prior's
// support, a point of zero weight), where the conditional is not defined and
// any rule leaves the target invariant; the element is left as it is, as
// the discrete-state branch does when every state has zero target
static bool zero_everywhere(double a, double b, double c)
{
  return (a == -arma::datum::inf) && (b == -arma::datum::inf) && (c == -arma::datum::inf);
}

// the element's step: its kernel's (which adaptation may change), or the
// scan's own for gibbs scans (which hold no element moves)
double InPlaceElementScanMCMC::step_scale(size_t e) const
{
  ElementRandomWalkProposalKernel* kernel = this->element_kernel(e);
  return (kernel != NULL) ? kernel->get_scale() : this->scales[e];
}

void InPlaceElementScanMCMC::adaptive_move_in_place(RandomNumberGenerator &rng,
                                                    Particle &particle,
                                                    Particle &scratch)
{
  // in place, adapting each element's kernel; otherwise the element moves'
  // own adaptive moves (the same kernels and adaptors)
  if (!this->scan_in_place(rng, particle, true))
    this->scan_moves(rng, particle, &scratch, true, false);
}

void InPlaceElementScanMCMC::append_adaptation_state(std::vector<std::string> *names,
                                                     std::vector<double> *values,
                                                     bool final,
                                                     const std::string &prefix) const
{
  // each element's columns name the element (theta[17].scale): no prefix per element move
  for (size_t k = 0; k < this->moves.size(); ++k)
    this->moves[k]->append_adaptation_state(names, values, final, prefix);
}

void InPlaceElementScanMCMC::set_steps_from(const arma::mat &points,
                                            const arma::colvec &normalised_weights,
                                            const std::vector<std::string> &names,
                                            const std::vector<size_t> &offsets,
                                            size_t number_of_rows)
{
  auto found = std::find(names.begin(), names.end(), this->variable);
  if ((found == names.end()) || (points.n_rows < 2))
    return;
  // each element's conditional variance given all the other parameters
  arma::colvec variances;
  if (!conditional_variances(points, normalised_weights, variances))
    return;
  size_t offset = offsets[found - names.begin()];
  for (size_t e = 0; e < this->rows.size(); ++e)
  {
    ElementRandomWalkProposalKernel* kernel = this->element_kernel(e);
    arma::uword column = offset + this->columns[e]*number_of_rows + this->rows[e];
    if ((kernel == NULL) || (column >= variances.n_elem))
      continue;
    double sd = std::sqrt(variances[column]);
    if (std::isfinite(sd) && (sd > 0.0))
      kernel->set_scale(this->smc_constant*sd);
  }
}

void InPlaceElementScanMCMC::smc_adapt(SMCOutput* current_state)
{
  if (this->smc_constant <= 0.0)
  {
    DeterministicScanMCMC::smc_adapt(current_state);
    return;
  }
  Particles &generation = current_state->back();
  std::vector<std::string> names;
  std::vector<size_t> offsets;
  arma::mat points = population_points(generation, names, offsets);
  if (points.n_rows == 0)
    return;
  arma::colvec weights;
  if (!population_weights(generation, points.n_rows, weights))
    return;
  size_t number_of_rows = generation.is_flat() ? generation.flat_points.parameters_at(0)[this->variable].n_rows
                                               : generation.particles[0]->back().parameters[this->variable].n_rows;
  this->set_steps_from(points, weights, names, offsets, number_of_rows);
}

void InPlaceElementScanMCMC::ensemble_adapt(EnsembleKalmanOutput* current_state)
{
  if (this->smc_constant <= 0.0)
  {
    DeterministicScanMCMC::ensemble_adapt(current_state);
    return;
  }
  Ensemble &ensemble = current_state->back();
  std::vector<std::string> names;
  std::vector<size_t> offsets;
  arma::mat points = ensemble_points(ensemble, names, offsets);
  if (points.n_rows == 0)
    return;
  size_t number_of_rows = ensemble.members[0]->back().parameters[this->variable].n_rows;
  this->set_steps_from(points, arma::colvec(points.n_rows, arma::fill::value(1.0/double(points.n_rows))),
                       names, offsets, number_of_rows);
}

void InPlaceElementScanMCMC::factor_needs(std::vector<FactorNeed> &needs) const
{
  DeterministicScanMCMC::factor_needs(needs);
  if (!this->is_gibbs())
    return;
  FactorNeed need;
  need.kind = FactorNeed::Kind::exact_value;
  need.who = "gibbs(" + this->variable + ")";
  need.because = "a gibbs move draws from the exact conditional distribution";
  need.advice = "Use a metropolis move.";
  needs.push_back(need);
}

void InPlaceElementScanMCMC::set_index(Index* index_in)
{
  DeterministicScanMCMC::set_index(index_in);
  this->index.reset((index_in != NULL) ? index_in->duplicate() : NULL);
  this->update_index_with_cut(this->index.get());
}

void InPlaceElementScanMCMC::set_index_if_null(Index* index_in)
{
  DeterministicScanMCMC::set_index_if_null(index_in);
  if ((this->index == NULL) && (index_in != NULL))
    this->index.reset(index_in->duplicate());
  this->update_index_with_cut(this->index.get());
}

void InPlaceElementScanMCMC::set_cut_index(const Index* cut_index_in)
{
  // (the element moves get theirs from the recipe)
  this->store_cut_index(cut_index_in);
  this->update_index_with_cut(this->index.get());
}

Particle InPlaceElementScanMCMC::move(RandomNumberGenerator &rng,
                                      const Particle &particle) const
{
  Particle moved = particle;
  this->move_in_place(rng, moved);
  return moved;
}

void InPlaceElementScanMCMC::move_in_place(RandomNumberGenerator &rng,
                                           Particle &particle) const
{
  if (!this->scan_in_place(rng, particle))
  {
    if (this->is_gibbs())
      ilike::stop("gibbs moves need the model's factors held as a list of outputs (not available here).");
    this->scan_moves(rng, particle, NULL, false, false);
  }
}

void InPlaceElementScanMCMC::move_in_place(RandomNumberGenerator &rng,
                                           Particle &particle,
                                           Particle &scratch) const
{
  if (!this->scan_in_place(rng, particle))
  {
    if (this->is_gibbs())
      ilike::stop("gibbs moves need the model's factors held as a list of outputs (not available here).");
    this->scan_moves(rng, particle, &scratch, false, false);
  }
}

// (unbiased MCMC, UM-8.5) the second half of a maximal coupling of two
// categorical distributions p (X's, which drew `drawn`) and q (Y's): Y keeps
// X's index with probability min(1, q/p) there, else draws from the residual
// q - min(p, q), normalised (JOA section 4.1, Algorithm 2)
static size_t coupled_categorical(RandomNumberGenerator &rng, const std::vector<double> &p, size_t drawn,
                                  const std::vector<double> &q)
{
  // (the shared coupling of coupled_draws.h)
  return CoupledCategorical(arma::colvec(p), arma::colvec(q)).follow(rng, drawn);
}

// the normalised log density of a law of the families the scan draws from
static double family_log_density(CoupledElementDraws::Family family, double first, double second, double v)
{
  switch (family)
  {
    case CoupledElementDraws::normal:
      return -0.5*((v - first)/second)*((v - first)/second) - std::log(second);
    case CoupledElementDraws::uniform:
      return ((v >= first - second) && (v <= first + second)) ? -std::log(2.0*second) : -arma::datum::inf;
    case CoupledElementDraws::gamma: // shape, rate
      return (v > 0.0) ? first*std::log(second) - std::lgamma(first) + (first - 1.0)*std::log(v) - second*v : -arma::datum::inf;
    case CoupledElementDraws::invgamma: // shape, scale
      return (v > 0.0) ? first*std::log(second) - std::lgamma(first) - (first + 1.0)*std::log(v) - second/v : -arma::datum::inf;
    case CoupledElementDraws::beta:
      return ((v > 0.0) && (v < 1.0)) ? std::lgamma(first + second) - std::lgamma(first) - std::lgamma(second) +
                                        (first - 1.0)*std::log(v) + (second - 1.0)*std::log(1.0 - v) : -arma::datum::inf;
    default:
      return -arma::datum::inf;
  }
}

static double family_draw(RandomNumberGenerator &rng, CoupledElementDraws::Family family, double first, double second)
{
  switch (family)
  {
    case CoupledElementDraws::normal:
      return rnorm(rng, first, second);
    case CoupledElementDraws::uniform:
      return runif(rng, first - second, first + second);
    case CoupledElementDraws::gamma:
      return rgamma(rng, first, second);
    case CoupledElementDraws::invgamma:
      return 1.0/rgamma(rng, first, second);
    case CoupledElementDraws::beta:
    {
      const double g1 = rgamma(rng, first, 1.0), g2 = rgamma(rng, second, 1.0);
      return g1/(g1 + g2);
    }
    default:
      ilike::stop("unbiased MCMC: an element's law cannot be drawn from.");
  }
}

// X: records its law and draw; Y: the second half of the maximal coupling of
// its law (first, second) with X's (JOA section 4.1, Algorithm 2): X's value
// with probability min(1, q/p) there, else a draw from q accepted where
// U q(w) > p(w). Y's own draw (drawn) is used when X did not draw here.
static double follow_or_record(RandomNumberGenerator &rng, CoupledElementDraws::Record &record, bool following,
                               CoupledElementDraws::Family family, double first, double second, double drawn)
{
  if (!following)
  {
    record.family = family;
    record.first = first;
    record.second = second;
    record.value = drawn;
    return drawn;
  }
  if (record.family != family)
    return drawn;
  const double v = record.value;
  if (std::log(runif(rng)) + family_log_density(family, record.first, record.second, v) <= family_log_density(family, first, second, v))
    return v;
  for (size_t attempts = 1; ; ++attempts)
  {
    const double w = family_draw(rng, family, first, second);
    if (std::log(runif(rng)) + family_log_density(family, first, second, w) > family_log_density(family, record.first, record.second, w))
      return w;
    if ((attempts % 100000) == 0)
      ilike::check_user_interrupt();
  }
}

// (UM-27.3) common random numbers for a continuous law: Y's value is
// F_Y^-1(F_X(v)), v X's draw from F_X (so uniform F_X(v), and Y's value has
// Y's law). The quantile functions are Boost's (no R API: the pairs may run
// in threads); a tail probability is taken on the side it is small, to keep
// its precision.
static double common_follow(const CoupledElementDraws::Record &record, CoupledElementDraws::Family family,
                            double first, double second, double drawn)
{
  if (record.family != family)
    return drawn;
  const double v = record.value;
  if ((record.first == first) && (record.second == second))
    return v;
  switch (family)
  {
    case CoupledElementDraws::normal:
    case CoupledElementDraws::uniform:
      // a location and a scale (sd, or half width): the same standardised value
      return first + second*((v - record.first)/record.second);
    case CoupledElementDraws::gamma:
    case CoupledElementDraws::invgamma:
    {
      // (shape, rate; an inverse gamma's value is 1/g, g gamma with rate its scale)
      const double g = (family == CoupledElementDraws::gamma) ? v : 1.0/v;
      boost::math::gamma_distribution<double> from(record.first, 1.0/record.second), to(first, 1.0/second);
      const double lower = boost::math::cdf(from, g);
      double h = (lower <= 0.5) ? boost::math::quantile(to, lower)
                                : boost::math::quantile(boost::math::complement(to, boost::math::cdf(boost::math::complement(from, g))));
      return (family == CoupledElementDraws::gamma) ? h : 1.0/h;
    }
    case CoupledElementDraws::beta:
    {
      boost::math::beta_distribution<double> from(record.first, record.second), to(first, second);
      const double lower = boost::math::cdf(from, v);
      return (lower <= 0.5) ? boost::math::quantile(to, lower)
                            : boost::math::quantile(boost::math::complement(to, boost::math::cdf(boost::math::complement(from, v))));
    }
    default:
      return drawn;
  }
}

// X records; Y follows by the maximal coupling, or by common random numbers
// (UM-27.3) when the scan's coupling says so. Two laws equal up to rounding
// are followed by the maximal coupling even then: a conditional is fitted
// from evaluations around the element's own current value, so two chains
// whose other variables are equal get laws that differ only in their last
// bits, and the quantile transform would leave their values a rounding error
// apart for ever, while the maximal coupling keeps X's value with probability
// min(1, q/p), here almost 1, and is exact. Which of the two couplings is used
// depends only on the two chains' states, so each chain's law is kept.
static bool nearly_equal(double a, double b)
{
  return std::abs(a - b) <= 1e-8*std::max(std::abs(a), std::abs(b));
}

static double follow_by_mode(RandomNumberGenerator &rng, CoupledElementDraws &coupled, CoupledElementDraws::Record &record,
                             CoupledElementDraws::Family family, double first, double second, double drawn)
{
  if (coupled.common_now() && !((record.family == family) && nearly_equal(record.first, first) && nearly_equal(record.second, second)))
    return common_follow(record, family, first, second, drawn);
  return follow_or_record(rng, record, coupled.following, family, first, second, drawn);
}

bool InPlaceElementScanMCMC::scan_in_place(RandomNumberGenerator &rng,
                                           Particle &particle,
                                           bool adapt,
                                           CoupledElementDraws* coupled,
                                           bool reversed) const
{
  VectorFactorVariables* factor_variables = dynamic_cast<VectorFactorVariables*>(particle.factor_variables.get());
  if ((factor_variables == NULL) || (particle.ensemble_factor_variables != NULL) || (this->index == NULL))
    return false;

  // the variable's matrix owned by this particle alone (copied if shared, e.g.
  // with a stored iteration), so that it can be changed in place
  {
    Parameters own;
    own[this->variable] = static_cast<const Parameters&>(particle.parameters)[this->variable];
    particle.parameters.deep_overwrite_with_variables_in_argument(own);
  }
  arma::mat &x = particle.parameters[this->variable];

  const Index* move_index = this->index.get();
  const Index* new_outputs_index = this->get_new_outputs_index(move_index);
  std::vector<LikelihoodEstimatorOutput*> changed_plates; // (plates, or annealed plates, changed in place)
  std::vector<std::pair<size_t, std::unique_ptr<LikelihoodEstimatorOutput>>> replaced;
  bool any_accepted = false;
  size_t row = 0, column = 0;

  // the factors in `which`, given the element's new value: plates in place,
  // the others with new outputs (evaluated if `evaluate`; for gibbs they must
  // be exact: factor_needs)
  auto set_new_outputs = [&](const Index* which, bool evaluate) {
    changed_plates.clear();
    replaced.clear();
    for (auto i = which->begin(); i != which->end(); ++i)
    {
      LikelihoodEstimatorOutput* output = factor_variables->get_output(*i);
      if (output == NULL)
        continue;
      if (output->change_in_place(particle.parameters, this->variable, row, column))
      {
        changed_plates.push_back(output);
        continue;
      }
      replaced.push_back(std::make_pair(*i, factor_variables->replace_with_new_output(*i, particle.parameters)));
      if (evaluate)
        factor_variables->get_output(*i)->evaluate(particle.parameters);
    }
  };
  // undo set_new_outputs
  auto restore = [&]() {
    for (auto p = changed_plates.rbegin(); p != changed_plates.rend(); ++p)
      (*p)->undo_in_place();
    for (auto r = replaced.rbegin(); r != replaced.rend(); ++r)
      factor_variables->put_back_output(r->first, std::move(r->second));
    changed_plates.clear();
    replaced.clear();
  };

  // the plates' terms valid at the current point, once for the scan (after
  // a restore from a summary in SMC they are not, and every element would
  // otherwise make and evaluate a new output)
  for (const Index* which : {move_index, new_outputs_index})
    for (auto i = which->begin(); i != which->end(); ++i)
    {
      LikelihoodEstimatorOutput* output = factor_variables->get_output(*i);
      if (output != NULL)
        output->prepare_in_place(particle.parameters);
    }

  // esjd (C226): the particle's row for the first element's kernel, which
  // holds the adaptor (one multiplier of every element's step)
  const ParticleTuning::Row* tuned_row = NULL;
  if ((particle.tuning != NULL) && !this->rows.empty())
  {
    ElementRandomWalkProposalKernel* first = this->element_kernel(0);
    if (first != NULL)
      for (const auto &r : particle.tuning->rows)
        if (r.instance == first->get_instance_index())
          tuned_row = &r;
  }

  // (T1 stage d) the free-label rule: how many elements hold each label 1..L
  std::vector<size_t> label_counts;
  const size_t L = this->states.size();
  if (this->free_labels)
  {
    label_counts.assign(L + 1, 0);
    for (arma::uword k = 0; k < x.n_elem; ++k)
    {
      const double v = x(k);
      if ((v < 1.0) || (v > double(L)) || (v != std::floor(v)))
        ilike::stop("gibbs(" + this->variable + "[…]): " + this->variable + " holds " + std::to_string(v) + ", which is not one of the labels 1, …, " +
                   std::to_string(L) + ".");
      ++label_counts[size_t(v)];
    }
  }

  // (C540, mcmc-kernels.md Q5-Q8 D1) locally balanced proposal (Zanella
  // 2020): one move of the whole list of elements, not a scan. Its
  // neighbours are the single-element changes y of x to another state, each
  // proposed with probability g(pi(y)/pi(x))/Z(x), Z(x) the sum over the
  // neighbours, g a balancing function (g(t) = t g(1/t): Barker's t/(1 + t),
  // or sqrt(t)). Each neighbour's ratio is exact, from the in-place
  // evaluation of the terms reading the element (as gibbs). The reverse
  // proposal needs Z(y); with g balanced, pi(y) g(pi(x)/pi(y)) / (pi(x)
  // g(pi(y)/pi(x))) = 1, so the acceptance probability is min(1, Z(x)/Z(y)).
  bool locally_balanced = (this->step_kind == ElementStep::locally_balanced);
  if (locally_balanced)
  {
    struct Neighbour { size_t e; double state; double log_weight; };
    auto log_g = [&](double r) -> double {
      if (std::isnan(r) || (r == -arma::datum::inf))
        return -arma::datum::inf;
      if (this->balance_sqrt)
        return 0.5*r;
      return (r > 0.0) ? -std::log1p(std::exp(-r)) : (r - std::log1p(std::exp(r)));
    };
    // the neighbours of the current x and the log of their sum Z(x)
    auto neighbours = [&](std::vector<Neighbour> &list) -> double {
      list.clear();
      const double base = particle.get_cached_likelihoods(move_index);
      double largest = -arma::datum::inf;
      for (size_t e = 0; e < this->rows.size(); ++e)
      {
        row = this->rows[e];
        column = this->columns[e];
        if ((row >= x.n_rows) || (column >= x.n_cols))
          ilike::stop("locally_balanced(" + this->variable + "): " + this->variable + " has no element (" + std::to_string(row + 1) + ", " +
                     std::to_string(column + 1) + ").");
        const double held = x(row, column);
        for (double s : this->states)
        {
          if (s == held)
            continue;
          x(row, column) = s;
          set_new_outputs(move_index, true);
          const double w = log_g(particle.get_cached_likelihoods(move_index) - base);
          restore();
          list.push_back({e, s, w});
          largest = std::max(largest, w);
        }
        x(row, column) = held;
      }
      if (largest == -arma::datum::inf)
        return -arma::datum::inf;
      double total = 0.0;
      for (const Neighbour &n : list)
        total = total + std::exp(n.log_weight - largest);
      return largest + std::log(total);
    };
    std::vector<Neighbour> forward, reverse;
    const double log_Zx = neighbours(forward);
    const double u = runif(rng);
    if (log_Zx > -arma::datum::inf)
    {
      size_t chosen = forward.size() - 1;
      double cumulative = 0.0;
      for (size_t k = 0; k < forward.size(); ++k)
      {
        cumulative = cumulative + std::exp(forward[k].log_weight - log_Zx);
        if (u < cumulative)
        {
          chosen = k;
          break;
        }
      }
      // to y (its terms committed, so that y's neighbours are evaluated from it)
      row = this->rows[forward[chosen].e];
      column = this->columns[forward[chosen].e];
      const double old_value = x(row, column);
      x(row, column) = forward[chosen].state;
      set_new_outputs(new_outputs_index, true);
      for (LikelihoodEstimatorOutput* plate : changed_plates)
        plate->commit_in_place();
      replaced.clear();
      const double log_Zy = neighbours(reverse);
      AcceptUniforms uniforms(rng);
      if (AcceptanceTest::passes(draw_threshold(this->acceptance, uniforms), log_Zx - log_Zy))
        any_accepted = true;
      else
      {
        row = this->rows[forward[chosen].e];
        column = this->columns[forward[chosen].e];
        x(row, column) = old_value;
        set_new_outputs(new_outputs_index, true);
        for (LikelihoodEstimatorOutput* plate : changed_plates)
          plate->commit_in_place();
        replaced.clear();
      }
      particle.target_evaluated = particle.get_cached_likelihoods(move_index);
      this->refresh_cut_factors(particle);
      this->check_carried_over_factors(particle, move_index);
    }
  }

  for (size_t e_order = 0; e_order < (locally_balanced ? size_t(0) : this->rows.size()); ++e_order)
  {
    // (U5a) move_in_place_reversed: the elements in reverse order
    const size_t e = reversed ? (this->rows.size() - 1 - e_order) : e_order;
    row = this->rows[e];
    column = this->columns[e];
    // (C468) an entry beyond the model indicator's value: not in the target
    if (!this->active(e, particle.parameters))
      continue;
    if ((row >= x.n_rows) || (column >= x.n_cols))
      ilike::stop("The move on " + this->variable + "[" + std::to_string(row + 1) +
                 (x.n_cols > 1 || column > 0 ? ", " + std::to_string(column + 1) : std::string("")) +
                 "] is outside the variable, which has " + std::to_string(x.n_rows) + " row(s) and " +
                 std::to_string(x.n_cols) + " column(s).");
    double old_value = x(row, column);
    double denominator = particle.get_cached_likelihoods(move_index);
    // (UM-27.3) the previous element's outcome: X writes its value after the
    // update; Y, with maximal_then_common, compares its own and switches to
    // common random numbers at the first difference (elements are updated
    // once a scan, so the value now is the value after its update)
    if ((coupled != NULL) && !coupled->following && !coupled->records.empty())
    {
      CoupledElementDraws::Record &previous = coupled->records.back();
      previous.after = x(previous.row, previous.column);
    }
    if ((coupled != NULL) && coupled->following && (coupled->mode == CoupledElementDraws::maximal_then_common) &&
        !coupled->switched && (coupled->position > 0) && (coupled->position <= coupled->records.size()))
    {
      const CoupledElementDraws::Record &previous = coupled->records[coupled->position - 1];
      if (x(previous.row, previous.column) != previous.after)
        coupled->switched = true;
    }
    // (unbiased MCMC, UM-8.5) this element's record: X writes it, Y follows it
    CoupledElementDraws::Record* record = (coupled != NULL) ? &coupled->next() : NULL;
    const bool following = (coupled != NULL) && coupled->following;
    if ((record != NULL) && !following)
    {
      record->row = row;
      record->column = column;
    }

    // the proposal, and the factors' new outputs, in the order of the moves
    // through proposed particles (so the same random numbers)
    if (this->free_labels)
    {
      // (T1 stage d, Neal's Algorithm 3) the target is symmetric in the
      // labels, so the labels no other element holds give it the same value:
      // the labels the others hold are evaluated, and one free label (the
      // element's own if it is free, else the smallest) stands for all F free
      // ones with weight F times its value; if it is drawn, the label is drawn
      // uniformly among the free ones. The same full conditional, at the cost
      // of the labels in use.
      const size_t own = size_t(old_value);
      --label_counts[own];
      std::vector<double> candidates;
      double representative = 0.0;
      size_t free_count = 0;
      for (size_t k = 1; k <= L; ++k)
        if (label_counts[k] > 0)
          candidates.push_back(double(k));
        else
        {
          ++free_count;
          if (representative == 0.0)
            representative = double(k);
        }
      if (label_counts[own] == 0)
        representative = old_value;
      if (free_count > 0)
        candidates.push_back(representative);
      std::vector<double> values(candidates.size()), log_weights(candidates.size());
      double largest = -arma::datum::inf;
      for (size_t k = 0; k < candidates.size(); ++k)
      {
        x(row, column) = candidates[k];
        set_new_outputs(move_index, true);
        values[k] = particle.get_cached_likelihoods(move_index);
        log_weights[k] = values[k];
        if ((free_count > 0) && (k + 1 == candidates.size()))
          log_weights[k] = log_weights[k] + std::log(double(free_count));
        largest = std::max(largest, log_weights[k]);
        restore();
      }
      x(row, column) = old_value;
      double u = runif(rng);
      if (largest == -arma::datum::inf)
      {
        ++label_counts[own];
        continue;
      }
      double total = 0.0;
      for (double w : log_weights)
        total = total + std::exp(w - largest);
      size_t chosen = candidates.size() - 1;
      double cumulative = 0.0;
      for (size_t k = 0; k < candidates.size(); ++k)
      {
        cumulative = cumulative + std::exp(log_weights[k] - largest)/total;
        if (u < cumulative)
        {
          chosen = k;
          break;
        }
      }
      double label = candidates[chosen];
      if ((free_count > 1) && (chosen + 1 == candidates.size()))
      {
        // a free label, uniformly: the j-th in increasing order
        size_t j = std::min(size_t(std::floor(runif(rng)*double(free_count))), free_count - 1);
        for (size_t k = 1; k <= L; ++k)
          if (label_counts[k] == 0)
          {
            if (j == 0)
            {
              label = double(k);
              break;
            }
            --j;
          }
      }
      ++label_counts[size_t(label)];
      x(row, column) = label;
      set_new_outputs(new_outputs_index, true);
      for (LikelihoodEstimatorOutput* plate : changed_plates)
        plate->commit_in_place();
      replaced.clear();
      // (every free label has the representative's value)
      particle.target_evaluated = values[chosen];
      this->refresh_cut_factors(particle);
      this->check_carried_over_factors(particle, move_index);
      if (label != old_value)
        any_accepted = true;
      continue;
    }
    if (!this->states.empty())
    {
      // gibbs: the full conditional over the states
      std::vector<double> log_weights(this->states.size());
      double largest = -arma::datum::inf;
      for (size_t k = 0; k < this->states.size(); ++k)
      {
        x(row, column) = this->states[k];
        set_new_outputs(move_index, true);
        log_weights[k] = particle.get_cached_likelihoods(move_index);
        largest = std::max(largest, log_weights[k]);
        restore();
      }
      x(row, column) = old_value;
      double u = runif(rng);
      if (largest == -arma::datum::inf)
        continue;
      double total = 0.0;
      for (double w : log_weights)
        total = total + std::exp(w - largest);
      size_t chosen = this->states.size() - 1;
      double cumulative = 0.0;
      for (size_t k = 0; k < this->states.size(); ++k)
      {
        cumulative = cumulative + std::exp(log_weights[k] - largest)/total;
        if (u < cumulative)
        {
          chosen = k;
          break;
        }
      }
      if (record != NULL)
      {
        std::vector<double> probabilities(this->states.size());
        for (size_t k = 0; k < this->states.size(); ++k)
          probabilities[k] = std::exp(log_weights[k] - largest)/total;
        if (!following)
        {
          record->family = CoupledElementDraws::categorical;
          record->probabilities = probabilities;
          record->chosen = chosen;
          record->uniform = u;
        }
        else if ((record->family == CoupledElementDraws::categorical) && (record->probabilities.size() == probabilities.size()))
        {
          if (coupled->common_now())
          {
            // (UM-27.3) X's uniform through Y's own inverse distribution function
            chosen = this->states.size() - 1;
            double cumulative_y = 0.0;
            for (size_t k = 0; k < this->states.size(); ++k)
            {
              cumulative_y = cumulative_y + probabilities[k];
              if (record->uniform < cumulative_y)
              {
                chosen = k;
                break;
              }
            }
          }
          else
            chosen = coupled_categorical(rng, record->probabilities, record->chosen, probabilities);
        }
      }
      x(row, column) = this->states[chosen];
      set_new_outputs(new_outputs_index, true);
      for (LikelihoodEstimatorOutput* plate : changed_plates)
        plate->commit_in_place();
      replaced.clear();
      particle.target_evaluated = log_weights[chosen];
      this->refresh_cut_factors(particle);
      this->check_carried_over_factors(particle, move_index);
      if (this->states[chosen] != old_value)
        any_accepted = true;
      continue;
    }

    if (this->step_kind == ElementStep::normal_conditional)
    {
      // the log target as a function of the element, f(v) = A v^2 + B v + C
      // when the conditional is normal: from f at old - h, old, old + h; h is
      // then set to the conditional's sd and f evaluated again if they differ
      // by more than a factor of 10 (the second difference loses relative
      // accuracy about eps |f| / (|A| h^2))
      auto target_at = [&](double v) {
        x(row, column) = v;
        set_new_outputs(move_index, true);
        double value = particle.get_cached_likelihoods(move_index);
        restore();
        return value;
      };
      // (the fit is shared with SAEM: conjugate_fit.h)
      double A = 0.0, slope = 0.0;
      int fitted = fit_normal_conditional(target_at, old_value, denominator, A, slope);
      if (fitted == 2)
        ilike::stop("gibbs(" + this->variable + "[…]): the log density of " + this->variable + "[" +
                   std::to_string(row + 1) + (x.n_cols > 1 ? ", " + std::to_string(column + 1) : std::string("")) +
                   "] given the rest is not a concave quadratic at its current value, so its full conditional is not normal "
                   "(is every factor reading it normal in it?).");
      x(row, column) = old_value;
      if (fitted == 1)
        continue;
      double sd = std::sqrt(-1.0/(2.0*A));
      double mean = old_value - slope/(2.0*A);
      double proposed = rnorm(rng, mean, sd);
      if (record != NULL)
        proposed = follow_by_mode(rng, *coupled, *record, CoupledElementDraws::normal, mean, sd, proposed);
      x(row, column) = proposed;
      set_new_outputs(new_outputs_index, false);
      AcceptUniforms uniforms = (record != NULL) ? AcceptUniforms(rng, &record->uniforms) : AcceptUniforms(rng);
      double threshold = draw_threshold(this->acceptance, uniforms);
      for (auto &r : replaced)
        if (std::find(move_index->begin(), move_index->end(), r.first) != move_index->end())
          factor_variables->get_output(r.first)->evaluate(particle.parameters);
      double numerator = particle.get_cached_likelihoods(move_index);
      // independent proposal q = N(mean, sd^2): ratio pi(new) q(old) / (pi(old) q(new))
      double log_q_old = -0.5*(old_value - mean)*(old_value - mean)/(sd*sd);
      double log_q_new = -0.5*(proposed - mean)*(proposed - mean)/(sd*sd);
      bool accept = leaves_zero_target(numerator, denominator) || // (C364)
                    ((numerator != -arma::datum::inf) && (denominator != -arma::datum::inf) &&
                     AcceptanceTest::passes(threshold, numerator - denominator + log_q_old - log_q_new));
      if (accept)
      {
        for (LikelihoodEstimatorOutput* plate : changed_plates)
          plate->commit_in_place();
        replaced.clear();
        particle.target_evaluated = numerator;
        this->refresh_cut_factors(particle);
        this->check_carried_over_factors(particle, move_index);
        any_accepted = true;
      }
      else
      {
        x(row, column) = old_value;
        restore();
      }
      continue;
    }

    if ((this->step_kind == ElementStep::gamma_conditional) || (this->step_kind == ElementStep::invgamma_conditional) ||
        (this->step_kind == ElementStep::beta_conditional))
    {
      // the log target as a function of the element, f(v) = a phi1(v) +
      // b phi2(v) + c exactly when the conditional is in the family (C215):
      // from f at three values inside the support (around the current value
      // on the log or logit scale), a and b by a 2 x 2 solve
      bool beta = (this->step_kind == ElementStep::beta_conditional);
      bool inverse = (this->step_kind == ElementStep::invgamma_conditional);
      // (the fit is shared with SAEM: conjugate_fit.h)
      const ConjugateFamily family_kind = beta ? ConjugateFamily::beta : (inverse ? ConjugateFamily::invgamma : ConjugateFamily::gamma);
      auto phi = [&](double v, double &p1, double &p2) { conjugate_phi(family_kind, v, p1, p2); };
      auto target_at = [&](double v) {
        x(row, column) = v;
        set_new_outputs(move_index, true);
        double value = particle.get_cached_likelihoods(move_index);
        restore();
        return value;
      };
      bool inside = conjugate_inside(family_kind, old_value);
      double v[3], f[3];
      conjugate_trial_points(family_kind, old_value, v);
      for (int k = 0; k < 3; ++k)
        f[k] = ((k == 1) && inside) ? denominator : target_at(v[k]);
      if (zero_everywhere(f[0], f[1], f[2]))
      {
        x(row, column) = old_value;
        continue;
      }
      double a, b;
      conjugate_coefficients(family_kind, v, f, a, b);
      // the conditional's parameters
      double first, second;
      const char* family = beta ? "beta" : (inverse ? "inverse gamma" : "gamma");
      if (beta)
      {
        first = a + 1.0;
        second = b + 1.0;
      }
      else if (inverse)
      {
        first = -a - 1.0; // shape
        second = -b;      // scale
      }
      else
      {
        first = a + 1.0;  // shape
        second = -b;      // rate
      }
      if (!(first > 0.0) || !(second > 0.0) || !std::isfinite(first) || !std::isfinite(second))
        ilike::stop("gibbs(" + this->variable + "[…]): the log density of " + this->variable + "[" +
                   std::to_string(row + 1) + (x.n_cols > 1 ? ", " + std::to_string(column + 1) : std::string("")) +
                   "] given the rest is not that of a " + family + " distribution (fitted parameters " +
                   std::to_string(first) + ", " + std::to_string(second) + ").");
      x(row, column) = old_value;
      double proposed;
      if (beta)
      {
        double g1 = rgamma(rng, first, 1.0), g2 = rgamma(rng, second, 1.0);
        proposed = g1/(g1 + g2);
      }
      else if (inverse)
        proposed = 1.0/rgamma(rng, first, second);
      else
        proposed = rgamma(rng, first, second);
      if (record != NULL)
        proposed = follow_by_mode(rng, *coupled, *record,
                                  beta ? CoupledElementDraws::beta : (inverse ? CoupledElementDraws::invgamma : CoupledElementDraws::gamma),
                                  first, second, proposed);
      x(row, column) = proposed;
      set_new_outputs(new_outputs_index, false);
      AcceptUniforms uniforms = (record != NULL) ? AcceptUniforms(rng, &record->uniforms) : AcceptUniforms(rng);
      double threshold = draw_threshold(this->acceptance, uniforms);
      for (auto &r : replaced)
        if (std::find(move_index->begin(), move_index->end(), r.first) != move_index->end())
          factor_variables->get_output(r.first)->evaluate(particle.parameters);
      double numerator = particle.get_cached_likelihoods(move_index);
      // independent proposal q(v) proportional to exp(a phi1(v) + b phi2(v))
      // (the density's own log-Jacobian is inside a phi1)
      double q_old = -arma::datum::inf, q_new, p1, p2;
      if (inside)
      {
        phi(old_value, p1, p2);
        q_old = a*p1 + b*p2;
      }
      phi(proposed, p1, p2);
      q_new = a*p1 + b*p2;
      // (from a current value outside the support, e.g. a starting value, the
      // draw is accepted: the target there is 0)
      bool accept = (numerator != -arma::datum::inf) && std::isfinite(q_new) &&
                    ((denominator == -arma::datum::inf) || AcceptanceTest::passes(threshold, numerator - denominator + q_old - q_new));
      if (accept)
      {
        for (LikelihoodEstimatorOutput* plate : changed_plates)
          plate->commit_in_place();
        replaced.clear();
        particle.target_evaluated = numerator;
        this->refresh_cut_factors(particle);
        this->check_carried_over_factors(particle, move_index);
        any_accepted = true;
      }
      else
      {
        x(row, column) = old_value;
        restore();
      }
      continue;
    }

    ElementRandomWalkProposalKernel* kernel = adapt ? this->element_kernel(e) : NULL;
    if (kernel != NULL)
      kernel->prepare_mcmc_adaptation();
    double scale = this->step_scale(e);
    // a particle's own multiplier of the steps (esjd in SMC, C226)
    if (tuned_row != NULL)
      scale = scale*tuned_row->values[0];
    double proposed = (this->step_kind == ElementStep::normal) ? rnorm(rng, old_value, scale)
                    : (this->step_kind == ElementStep::uniform) ? runif(rng, old_value - scale, old_value + scale)
                    : 1.0 - old_value;
    if ((record != NULL) && (this->step_kind != ElementStep::flip))
      proposed = follow_by_mode(rng, *coupled, *record,
                                (this->step_kind == ElementStep::normal) ? CoupledElementDraws::normal : CoupledElementDraws::uniform,
                                old_value, scale, proposed);
    x(row, column) = proposed;
    set_new_outputs(new_outputs_index, false);
    AcceptUniforms uniforms = (record != NULL) ? AcceptUniforms(rng, &record->uniforms) : AcceptUniforms(rng);
    const AcceptanceTest &test = this->acceptance;
    double threshold = draw_threshold(test, uniforms);

    // the numerator: the new outputs in the move's index evaluated (the
    // plates already hold their new values)
    for (auto &r : replaced)
      if (std::find(move_index->begin(), move_index->end(), r.first) != move_index->end())
        factor_variables->get_output(r.first)->evaluate(particle.parameters);
    double numerator = particle.get_cached_likelihoods(move_index);

    bool accept = leaves_zero_target(numerator, denominator) || // (C364)
                  ((numerator != -arma::datum::inf) && (denominator != -arma::datum::inf) &&
                   AcceptanceTest::passes(threshold, numerator - denominator));
    if (tuned_row != NULL)
    {
      // the expected squared jump of this step, alpha (y - x)^2 M_kk
      double alpha = leaves_zero_target(numerator, denominator) ? 1.0 : 0.0;
      if ((numerator != -arma::datum::inf) && (denominator != -arma::datum::inf))
      {
        alpha = test.probability(numerator - denominator);
      }
      double delta = proposed - old_value;
      double jump = alpha*delta*delta*tuned_row->adaptor->metric_at(row + column*x.n_rows);
      tuned_row->jumps = tuned_row->jumps + (std::isfinite(jump) ? jump : 0.0);
      tuned_row->iterations = tuned_row->iterations + 1;
    }
    if (kernel != NULL)
    {
      // the adaptation step (as MetropolisMCMC::adaptive_move_in_place):
      // alpha = min(1, ratio), 0 when either density is 0; the element
      // adaptors read only alpha
      double acceptance_probability = 0.0;
      if ((numerator != -arma::datum::inf) && (denominator != -arma::datum::inf))
      {
        acceptance_probability = test.probability(numerator - denominator);
      }
      AdaptationStep step;
      step.previous = &particle;
      step.proposed = &particle;
      step.current = &particle;
      step.acceptance_probability = acceptance_probability;
      kernel->mcmc_adapt(step);
    }
    if (accept)
    {
      for (LikelihoodEstimatorOutput* plate : changed_plates)
        plate->commit_in_place();
      replaced.clear();
      particle.target_evaluated = numerator;
      this->refresh_cut_factors(particle);
      this->check_carried_over_factors(particle, move_index);
      any_accepted = true;
    }
    else
    {
      x(row, column) = old_value;
      restore();
    }
  }

  // what the particle keeps for proposals (transformed parameters, gradients)
  // was for its old parameters: made again, as for a proposed particle
  if (any_accepted)
    particle.simulate_proposal_variables(particle.proposals_to_transform_for_pointer,
                                         particle.proposals_to_find_gradient_for_pointer);
  return true;
}


void InPlaceElementScanMCMC::move_in_place_reversed(RandomNumberGenerator &rng, Particle &particle) const
{
  bool done = this->scan_in_place(rng, particle, false, NULL, true);
  if (!done)
  {
    if (this->is_gibbs())
      ilike::stop("gibbs moves need the model's factors held as a list of outputs (not available here).");
    this->scan_moves(rng, particle, NULL, false, true);
  }
}

bool InPlaceElementScanMCMC::active(size_t e, const Parameters &parameters) const
{
  if (this->active_indicator.empty())
    return true;
  const arma::mat* k = parameters.find_vector(this->active_indicator);
  if (k == NULL)
    return true;
  const size_t position = (this->active_dimension == 0) ? this->rows[e] : this->columns[e];
  return double(position) < (*k)(0);
}

// (as DeterministicScanMCMC's moves in turn; element e's move is moves[e])
void InPlaceElementScanMCMC::scan_moves(RandomNumberGenerator &rng, Particle &particle, Particle *scratch, bool adapt, bool reversed) const
{
  const size_t n = this->order.size();
  for (size_t j = 0; j < n; ++j)
  {
    const size_t e = this->order[reversed ? n - 1 - j : j];
    if ((e < this->rows.size()) && !this->active(e, particle.parameters))
      continue;
    MCMC* move = this->moves[e].get();
    if (reversed)
      move->move_in_place_reversed(rng, particle);
    else if (adapt && move->adapts())
      move->adaptive_move_in_place(rng, particle, *scratch);
    else if (scratch != NULL)
      move->move_in_place(rng, particle, *scratch);
    else
      move->move_in_place(rng, particle);
  }
}

}

namespace ilike
{

// (unbiased MCMC, dev/algorithms/unbiased-mcmc.md UM-8.5)

bool InPlaceElementScanMCMC::can_couple(std::string &why) const
{
  if (typeid(*this) != typeid(InPlaceElementScanMCMC))
    return MCMC::can_couple(why);
  if (this->free_labels)
  {
    why = "gibbs moves with free labels cannot be coupled yet";
    return false;
  }
  if (this->step_kind == ElementStep::locally_balanced)
  {
    why = "locally balanced moves cannot be coupled yet";
    return false;
  }
  if (!this->active_indicator.empty())
  {
    why = "moves on elements limited by a model indicator cannot be coupled yet";
    return false;
  }
  if (this->adapts())
  {
    why = "the moves on elements adapt as the chain runs; the kernel of a coupled pair must stay the same";
    return false;
  }
  // (UM-27.3) the couplings of element draws; reflection and maximal (as
  // before) give the maximal coupling of each element's two draws
  const CouplingKind kind = this->coupling.kind;
  if ((kind != CouplingKind::automatic) && (kind != CouplingKind::reflection) && (kind != CouplingKind::maximal) &&
      (kind != CouplingKind::common) && (kind != CouplingKind::maximal_then_common))
  {
    why = "moves on elements take coupling = maximal (the default), common or maximal_then_common, not " + coupling_name(kind);
    return false;
  }
  return true;
}

// (UM-27.3) common random numbers alone bring the chains' elements together
// only when their laws agree; a draw over states, or a normal, gamma, inverse
// gamma or beta conditional, whose law depends only on the other variables,
// then gives equal values, so the scan can still make the chains meet, as
// Biswas et al.'s common-random-numbers couplings do once the variables it
// depends on have met. A random-walk step depends on the element's own value:
// common numbers alone cannot make two different values equal.
bool InPlaceElementScanMCMC::can_meet() const
{
  if (this->coupling.kind != CouplingKind::common)
    return true;
  return this->is_gibbs() || (this->step_kind == ElementStep::normal_conditional) ||
         (this->step_kind == ElementStep::gamma_conditional) || (this->step_kind == ElementStep::invgamma_conditional) ||
         (this->step_kind == ElementStep::beta_conditional);
}

void InPlaceElementScanMCMC::coupled_move_in_place(RandomNumberGenerator &rng,
                                                   Particle &x,
                                                   Particle &y,
                                                   Particle &scratch_x,
                                                   Particle &scratch_y) const
{
  CoupledElementDraws draws;
  draws.mode = (this->coupling.kind == CouplingKind::common) ? CoupledElementDraws::common
             : (this->coupling.kind == CouplingKind::maximal_then_common) ? CoupledElementDraws::maximal_then_common
             : CoupledElementDraws::maximal;
  if (this->scan_in_place(rng, x, false, &draws))
  {
    draws.following = true;
    if (!this->scan_in_place(rng, y, false, &draws))
      ilike::stop("unbiased MCMC: the moves on elements ran in place for one chain of a pair but not the other.");
    return;
  }
  // the in-place path does not apply: a random-walk scan's element moves,
  // each coupled (no gibbs scan has them)
  if (this->is_gibbs())
    ilike::stop("unbiased MCMC: gibbs moves on elements need factors that can be changed in place.");
  DeterministicScanMCMC::coupled_move_in_place(rng, x, y, scratch_x, scratch_y);
}

}

