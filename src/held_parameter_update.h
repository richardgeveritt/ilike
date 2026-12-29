#ifndef HELDPARAMETERUPDATE_H
#define HELDPARAMETERUPDATE_H

#include "linear_algebra.h"
#include <memory>
#include <functional>
#include <string>
#include <vector>
#include "conjugate_fit.h"
#include "stochastic_approximation.h"
#include "parameters.h"

namespace ilike
{

class Index;
class Particles;
class Transform;
class CustomDistributionFactor;

// (ML, dev/algorithms/optimisation.md) marginal maximum likelihood in
// latent-variable models: parameters theta held by an SMC with MCMC moves,
// updated from the population after each generation's moves. theta is held
// in the sequencer's schedule parameters, whose matrices every particle
// shares, so the particles' factors read it and the moves (on the latent
// variables) are invariant for p_theta(x | y). The kinds differ only in the
// direction of the update: SAEM (ML2: the mode of stochastically averaged
// conjugate coefficients) and the score (ML1: particle gradient descent and
// its preconditioned and noisy versions). The generations are not
// reweighted (the SMC zeroes the incremental weights).
class HeldParameterUpdate
{
public:

  struct Element
  {
    std::string variable;
    arma::uword row = 0;
    arma::uword column = 0;
    ConjugateFamily family = ConjugateFamily::normal; // (SAEM's)
    std::string label; // e.g. "mu[2]", for messages and the output
  };

  HeldParameterUpdate(const std::vector<Element> &elements_in, Index* index_in);

  // (ML3) after the steps, theta held at the average for this many
  // generations, each giving a Louis estimate of the observed information
  // (0: none, and the run ends after the steps); and the stopping test
  // converged(score = z, window = m) (z <= 0: none)
  void set_information_generations(size_t generations_in) { this->information_generations = generations_in; }
  // (ML3b) information = averaged: Louis' two terms averaged through the steps
  // (no generations held after them)
  void set_averaged_information() { this->averaged_information = true; this->information_generations = 0; }
  bool information_is_averaged() const { return this->averaged_information; }
  // (ML3c) the Monte Carlo standard deviations of I's elements and of the
  // standard errors (empty if not estimated)
  const arma::mat& information_monte_carlo_error() const { return this->information_error; }
  const arma::colvec& standard_errors_monte_carlo_error() const { return this->standard_error_error; }
  void set_score_stop(double z_in, size_t window_in) { this->stop_z = z_in; this->stop_window = window_in; }
  void set_maximum_steps(size_t steps_in) { this->maximum_steps = steps_in; }
  // (ML4) weights = ratio(cess = c): the generations are reweighted by
  // p_theta'(x, y)/p_theta(x, y) (not zeroed), and each step is shortened so
  // that the conditional ESS of the whole increment (the annealing's and
  // theta's) stays at least c (a fraction of the particles). The update is
  // then made after the next target's power is chosen (SMCMCMCMove)
  void set_ratio_weights(double cess_in) { this->ratio = true; this->ratio_cess = cess_in; }
  bool reweights() const { return this->ratio; }
  // (ML4) the SMC's weights leave out factors that cancel along its sequence
  // (the prior, when it is the first proposal); those of the update's
  // factors that read theta are given here: their change with theta is
  // added to the weights (unweighted_change, after each step)
  void set_weighting_index(const Index* weighting);
  const arma::colvec& unweighted_change() const { return this->left_out_change; }
  // (ML4) each generation's running log normalising-constant estimate and
  // schedule value (with ratio weights: at the theta of that generation)
  void record_generation(double log_evidence, double schedule_value)
  {
    this->log_evidence_values.push_back(log_evidence);
    this->schedule_values.push_back(schedule_value);
  }
  const std::vector<double>& log_evidences() const { return this->log_evidence_values; }
  // (ML4c) each step's fraction t of the proposed step taken (ratio weights)
  const std::vector<double>& fractions() const { return this->fraction_values; }
  // (ML4b) log p(theta_0) (NaN: not known, or the first particles were not
  // drawn at theta_0), the running estimate's constant
  void set_start_log_prior(double value) { this->start_prior = value; }
  // (C896) objective = likelihood: the held variables' own prior (a function
  // of theta alone, generated from their statements; shared by the copies),
  // subtracted from the joint: from SAEM's fitted mean log joint, from each
  // particle's score and Hessian (so pgd's step, Louis' information and the
  // stopping test are the likelihood's), and, with ratio weights, from the
  // weights' change with theta (so the path's log evidence is log p(y | theta))
  void set_removed_prior(CustomDistributionFactor* prior_in);
  bool removes_prior() const { return this->removed_prior != NULL; }
  // (C915) pgd(…, mirror = …): the step taken on the dual coordinate u =
  // grad h(theta) of a mirror map h, per element: a log barrier on the
  // element's bounds, h(t) = -log(t - a) - log(b - t) (either bound may be
  // infinite), or, for a probability vector, the entropic map (u = log p,
  // theta = exp(u) normalised). theta' = (grad h)^-1(u + du).
  struct Mirror
  {
    int kind = 0; // 0: none, 1: log barrier, 2: entropic
    double lower = -arma::datum::inf;
    double upper = arma::datum::inf;
  };
  void set_mirror(const std::vector<Mirror> &mirror_in) { this->mirror = mirror_in; }
  bool has_mirror() const { return !this->mirror.empty(); }
  double start_log_prior() const { return this->start_prior; }
  const std::vector<double>& schedule_points() const { return this->schedule_values; }
  virtual ~HeldParameterUpdate();
  HeldParameterUpdate(const HeldParameterUpdate &another);
  HeldParameterUpdate& operator=(const HeldParameterUpdate &another) = delete;
  virtual HeldParameterUpdate* duplicate() const=0;

  // theta's starting values put into the schedule parameters (before the
  // first generation is simulated, so the particles share them)
  void start(Parameters &schedule_parameters, const Parameters &start_values);

  // one step from the generation (after its moves): theta changed in place in
  // the schedule parameters
  void update(RandomNumberGenerator &rng, Particles &generation, Parameters &schedule_parameters);

  // (ML3) true once the steps and the held generations are done: the SMC stops
  bool finished() const { return this->done; }
  bool stopped_by_score() const { return this->score_stop_hit; }
  // the Polyak average: the mean of the path's rows after burnin + (steps - burnin)/2
  arma::rowvec average() const;
  // (ML1b) the score step on a transformed scale (transform = [log(s)], …):
  // owned
  void set_transform(Transform* transform_in);
  // (ML1c) the update's per-particle evaluations in parallel chunks (only
  // when the SMC's factors may be evaluated by several threads at once)
  void set_parallel(bool parallel_in, size_t threads_in) { this->parallel_population = parallel_in; this->threads = threads_in; }
  // the mean Louis estimate (empty if none) and the number of generations in it
  const arma::mat& information() const { return this->information_sum; }
  size_t information_count() const { return this->information_estimates; }
  // why there is no estimate (e.g. a factor without second derivatives in theta)
  const std::string& information_problem() const { return this->information_message; }
  // (ML2b) a basis of the directions theta can move in, d x r: the identity,
  // except for a probability vector (SAEM's Dirichlet block), whose K
  // elements move in the K - 1 directions summing to 0 (columns e_k - e_K).
  // The covariance of the estimate is J (J^T I J)^-1 J^T: I's restriction to
  // those directions, inverted
  arma::mat constraint_basis() const;

  // the path: one row per state of theta (the start, then after each step)
  const std::vector<arma::rowvec>& path() const { return this->path_rows; }
  const std::vector<double>& gains() const { return this->gain_values; }
  std::vector<std::string> labels() const;
  const std::vector<std::string>& variables() const { return this->variable_names; }

protected:

  virtual double gain(size_t k) const=0;
  // theta's new elements, from the generation (weights: its normalised
  // weights); the particles' cached targets are put back by update
  virtual arma::rowvec propose(RandomNumberGenerator &rng, Particles &generation, Parameters &schedule_parameters,
                               const arma::colvec &weights, double gamma)=0;
  virtual void check_start(const Element &e, double value) const {}
  // (ML4c) whether the gain scales the step (the score step) or the
  // averaging of the statistics (SAEM)
  virtual bool gain_is_step() const { return true; }

  arma::rowvec current(const Parameters &schedule_parameters) const;

  // (ML3) each particle's gradient (scores: n x d, row i particle i) and,
  // with hessians, the weighted mean Hessian (d x d) of the log of the
  // update's factors in theta's elements
  void population_derivatives(Particles &generation, Parameters &schedule_parameters, const arma::colvec &weights,
                              bool hessians, arma::mat &scores, arma::colvec &mean_score, arma::mat &mean_hessian,
                              const std::string &who, bool with_gradients = true) const;
  std::vector<arma::uword> element_positions(Parameters &schedule_parameters, arma::uword &total) const;
  void set_theta(Parameters &schedule_parameters, const arma::rowvec &theta) const;
  // update's work (with ratio weights, update adds the left-out factors' change)
  void update_theta(RandomNumberGenerator &rng, Particles &generation, Parameters &schedule_parameters);
  // (ML3) the step's mean score and its squared standard error, added to the
  // window; true when the window is full and every element's mean over it is
  // within z of its standard error
  bool score_test(const arma::mat &scores, const arma::colvec &weights);
  // (ML4) the fraction t in [0, 1] of the step from theta to proposed that
  // keeps the conditional ESS of the whole increment at least ratio_cess
  double step_fraction(Particles &generation, Parameters &schedule_parameters, const arma::rowvec &from,
                       const arma::rowvec &proposed);

  std::vector<Element> elements;
  std::vector<std::string> variable_names;
  std::unique_ptr<Index> index;
  size_t step = 0;
  std::vector<arma::rowvec> path_rows;
  std::vector<double> gain_values;
  size_t burnin_steps = 0; // (for the average: SAEM's burn-in)
  // (ML3)
  size_t maximum_steps = 0; // 0: no cap here (the sequencer's end)
  size_t information_generations = 0;
  double stop_z = 0.0;
  size_t stop_window = 10;
  std::vector<arma::colvec> window_means;
  std::vector<arma::colvec> window_variances;
  bool holding = false;
  bool done = false;
  bool score_stop_hit = false;
  arma::rowvec held_value;
  arma::mat information_sum;
  size_t information_estimates = 0;
  size_t held_calls = 0;
  std::string information_message;
  // (ML4)
  bool ratio = false;
  double ratio_cess = 0.5;
  std::vector<double> log_evidence_values;
  std::vector<double> schedule_values;
  std::vector<double> fraction_values;
  // (ML3b)
  bool averaged_information = false;
  std::vector<arma::mat> louis_second;
  std::vector<arma::colvec> louis_first;
  std::vector<size_t> louis_rows;
  void finish_averaged_information();
  // (ML3c) the Monte Carlo error of I and of the standard errors
  std::vector<arma::mat> information_terms; // (the held pass's per-generation estimates)
  arma::mat information_error;
  arma::colvec standard_error_error;
  void monte_carlo_error(const std::vector<arma::mat> &deviations, const arma::colvec &weights);
  // (ML1c)
  bool parallel_population = false;
  size_t threads = 1;
  void for_particles(size_t n, const std::function<void(size_t)> &body) const;
  // (ML1b)
  std::unique_ptr<Transform> transform;
  std::string stacked_name;
  std::vector<std::pair<arma::uword, arma::uword>> shapes;
  // (C916) the variables' shapes on the transformed scale, which may differ
  // from the model's (a simplex of K elements has K - 1 coordinates)
  std::vector<std::pair<arma::uword, arma::uword>> transformed_shapes;
  Parameters as_parameters(const arma::rowvec &theta) const;
  Parameters as_parameters_shaped(const arma::rowvec &theta, const std::vector<std::pair<arma::uword, arma::uword>> &shapes_in) const;
  arma::rowvec as_row(const Parameters &parameters) const;
  arma::rowvec to_transformed(const arma::rowvec &theta) const;
  arma::rowvec from_transformed(const arma::rowvec &z) const;
  arma::rowvec point_along(const arma::rowvec &from, const arma::rowvec &to, double t) const;
  std::unique_ptr<Index> left_out; // (the update's factors not in the SMC's weights; NULL: none)
  arma::colvec left_out_change;
  double start_prior = arma::datum::nan;
  // (C896)
  std::shared_ptr<const CustomDistributionFactor> removed_prior;
  // (C915)
  std::vector<Mirror> mirror;
  arma::rowvec to_dual(const arma::rowvec &theta) const;
  arma::rowvec from_dual(const arma::rowvec &u) const;
  // d u / d theta on the diagonal (h''(theta); 1/p for the entropic map)
  arma::rowvec dual_scale(const arma::rowvec &theta) const;
  double removed_log_prior(const Parameters &at) const;
  void removed_derivatives(const Parameters &at, const std::vector<arma::uword> &position, arma::uword total, bool hessian,
                           arma::colvec &gradient, arma::mat &second) const;
};

// (ML2) SAEM (Delyon, Lavielle & Moulines 1999; with MCMC draws, Kuhn &
// Lavielle 2004; here a population of N chains). For element j, in its family
// (conjugate_fit.h), the population's mean log joint as a function of theta_j
// alone is a phi1 + b phi2 + c, whose (a, b) are the particles' mean
// coefficients; s_j <- s_j + gamma_k ((a, b) - s_j), and theta_j <- the mode
// of exp(s_j1 phi1 + s_j2 phi2). gamma_k = 1 for the first burnin
// generations, then (k - burnin + 1)^-decay. All elements are updated from
// the same population (with elements no factor couples, exactly SAEM of the
// sufficient statistics; otherwise a coordinatewise, ECM-like SAEM).
// (ML2b) Two blocks are fitted jointly, as the gibbs block moves fit them: a
// Dirichlet-distributed probability vector p (sum_k c_k log p_k; mode c/sum c)
// and a normal-inverse-gamma pair (mu, v) (alpha log v + (beta + gamma mu +
// delta mu^2)/v; the joint mode). Their coefficients are linear in the
// complete data's sufficient statistics too.
class SAEMUpdate : public HeldParameterUpdate
{
public:
  SAEMUpdate(const std::vector<Element> &elements_in, Index* index_in, size_t burnin_in, double decay_in);
  HeldParameterUpdate* duplicate() const { return new SAEMUpdate(*this); }
protected:
  double gain(size_t k) const;
  arma::rowvec propose(RandomNumberGenerator &rng, Particles &generation, Parameters &schedule_parameters,
                       const arma::colvec &weights, double gamma);
  void check_start(const Element &e, double value) const;
  bool gain_is_step() const { return false; }
  size_t burnin;
  double decay;
  // the averaged coefficients, per element: (a, b) for a scalar family; for a
  // block (ML2b), at its first element: c (K, Dirichlet) or (alpha, beta,
  // gamma, delta) (normal-inverse-gamma)
  std::vector<arma::colvec> averages;
};

// (ML1) the score direction: the population's mean gradient of the log joint
// in theta (Fisher's identity: an estimate of grad log p(y | theta)),
// d = sum_i W_i grad_theta log p_theta(X_i, y), and
//   theta <- theta + a_k M d [+ sqrt(2 a_k / N) M^(1/2) xi],
// a_k = rate (k + 1 + offset)^-decay (the SA core's Gain). M = I gives particle
// gradient descent (Kuntz, Lim & Johansen 2023), with the noise the
// interacting particle Langevin algorithm (Akyildiz et al.). M = the inverse
// of the population's mean complete-data information, Ibar = -sum_i W_i
// grad^2_theta log p_theta(X_i, y) (fisher; through the SA core's
// curvature_step, shifted to be positive definite), makes rate = 1 an
// EM-sized step (for a normal mean, exactly EM's).
class ScoreUpdate : public HeldParameterUpdate
{
public:
  ScoreUpdate(const std::vector<Element> &elements_in, Index* index_in, const Gain &gain_in, bool fisher_in, bool noise_in);
  // (ML1d) subsample = m: the score from minibatches of m terms of each likelihood plate
  void set_subsample(size_t m) { this->subsample = m; }
  HeldParameterUpdate* duplicate() const { return new ScoreUpdate(*this); }
protected:
  double gain(size_t k) const;
  arma::rowvec propose(RandomNumberGenerator &rng, Particles &generation, Parameters &schedule_parameters,
                       const arma::colvec &weights, double gamma);
  Gain the_gain;
  bool fisher;
  bool noise;
  size_t subsample = 0;
};

}

#endif
