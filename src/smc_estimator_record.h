#ifndef SMCESTIMATORRECORD_H
#define SMCESTIMATORRECORD_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include <string>
#include <map>
#include "particles.h"
#include "parameters.h"

namespace ilike
{

// (NS-H, dev/algorithms/smc.md V4) an extra estimator kept beside an SMC with
// MCMC moves: it sees each generation after its reweighting (before the
// weights are normalised) and the final generation, and keeps its own running
// estimate. Held by SMCMCMCMove through a pointer (none: nothing is paid).
class SMCEstimatorRecord
{
public:
  virtual ~SMCEstimatorRecord() {}
  virtual SMCEstimatorRecord* duplicate() const = 0;
  virtual void reset() = 0;
  // generation: reweighted to the new target (previous_normalised_log_weights
  // and incremental_log_weights set); previous_log_normalising_constant: the
  // run's log normalising constant before this step; previous_schedule and
  // schedule: the previous target and the new one
  virtual void after_weighting(const Particles &generation, double previous_log_normalising_constant,
                               const Parameters &previous_schedule, const Parameters &schedule) = 0;
  // the final generation; moved: it was moved after its reweighting (its
  // weights are then previous_normalised_log_weights); log_normalising_constant:
  // the run's at the end
  virtual void at_end(const Particles &generation, bool moved, double log_normalising_constant) = 0;
  virtual double log_evidence() const = 0;
  // a termination's score (remaining(eps)): NaN when the record gives none
  virtual double termination_score() const { return arma::datum::nan; }
};

// (NS, arXiv-1805.03924, Salomone, South, Drovandi, Kroese & Johansen) nested
// sampling as SMC on the likelihood's level sets under the prior: at each
// step the particles that fall below the new level are kept with the
// posterior weight P_{t-1} W L (P the prior mass above the previous level,
// the run's normalising constant; W their normalised weight), and the final
// generation with P_T W L; the evidence is the sum of these weights (the
// paper's Z = sum_t Z_t), and the weighted particles approximate the posterior
class NestedSamplingRecord : public SMCEstimatorRecord
{
public:
  SMCEstimatorRecord* duplicate() const { return new NestedSamplingRecord(*this); }
  void reset();
  void after_weighting(const Particles &generation, double previous_log_normalising_constant,
                       const Parameters &previous_schedule, const Parameters &schedule);
  void at_end(const Particles &generation, bool moved, double log_normalising_constant);
  double log_evidence() const { return this->log_z; }
  // R_t/(R_t + Z so far): the paper's remaining share of the evidence
  double termination_score() const { return this->remaining_share; }

  // the weighted sample: each point's variables, its log weight, its log
  // likelihood and the step it was kept at (the final generation: the last
  // step + 1)
  std::map<std::string, std::vector<arma::rowvec>> points;
  std::vector<double> log_weights;
  std::vector<double> log_likelihoods;
  std::vector<int> steps;
  std::vector<double> levels;
  std::vector<double> log_prior_masses;
  std::string level_variable;

private:
  void keep(const Parameters &parameters, double log_weight, double log_likelihood);
  double log_z = -arma::datum::inf;
  double remaining_share = arma::datum::nan;
  int step = 0;
};

// (NS-P, arXiv-1303.3123, Zhou, Johansen & Aston; Gelman & Meng 1998) path
// sampling for an annealed SMC: log gamma_beta = sum_f p_f(beta) l_f + (terms
// free of beta), over the annealed factors f (each with its power function
// p_f and log value l_f at power 1), so log Z = sum_f int E_beta[l_f] dp_f;
// each step adds, for every annealed factor, the trapezoid
// (p_f(new) - p_f(old)) (E_old[l_f] + E_new[l_f])/2, both expectations from
// the step's generation (its weights before and after the reweighting).
// corrected: minus (dp)^2/12 (Var_new[l] - Var_old[l]), the trapezoid's error
// term (d E[l]/dp = Var[l]), for annealed factors that share one power.
// The first generation is drawn from the proposal q, which need not be the
// target gamma_0 at the schedule's first value (a likelihood factor that is
// not annealed, a proposal with factors = [...], from = [...], a schedule
// that starts above 0). Then the first E_old weights the draws by gamma_0/q,
// and log Z starts at the estimate of gamma_0's normalising constant, the log
// mean of gamma_0/q (log_evidence_start: path_sampling's estimate, of the
// ratio of the path's two ends, leaves it out).
class PathSamplingRecord : public SMCEstimatorRecord
{
public:
  PathSamplingRecord(bool corrected_in) : corrected(corrected_in) {}
  SMCEstimatorRecord* duplicate() const { return new PathSamplingRecord(*this); }
  void reset() { this->log_z = 0.0; this->log_z_start = 0.0; this->first_step = true; }
  void after_weighting(const Particles &generation, double previous_log_normalising_constant,
                       const Parameters &previous_schedule, const Parameters &schedule);
  void at_end(const Particles &generation, bool moved, double log_normalising_constant) {}
  double log_evidence() const { return this->log_z; }
  double log_evidence_start() const { return this->log_z_start; }
private:
  bool corrected = false;
  double log_z_start = 0.0;
  bool first_step = true;
  double log_z = 0.0;
};

// the log likelihood l of a particle's level-set factor (its objective's
// factors' sum); NaN when the particle has no level-set factor
double level_set_objective_of(const Particle &particle);

}

#endif
