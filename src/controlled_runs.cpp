#include "controlled_runs.h"
#include "hooks.h"
#include "quadratic_policy.h"
#include "smc_output.h"
#include "chunk_parallel.h"

namespace ilike
{

double smallest_relative_ess(const SMCOutput &run)
{
  double smallest = 1.0;
  for (size_t g = 0; g < run.number_of_stored_generations(); ++g)
  {
    const arma::colvec &w = run.stored_log_weights(g);
    if (w.n_elem == 0)
      continue;
    double top = w.max();
    if (!std::isfinite(top))
      return 0.0;
    arma::colvec e = arma::exp(w - top);
    double ess = std::pow(arma::sum(e), 2)/arma::sum(e % e)/double(w.n_elem);
    smallest = std::min(smallest, ess);
  }
  return smallest;
}

namespace
{
// sd/mean of the estimates exp(z), on the natural scale
double relative_sd(const std::vector<double> &z)
{
  double top = *std::max_element(z.begin(), z.end());
  arma::colvec e(z.size());
  for (size_t i = 0; i < z.size(); ++i)
    e(i) = std::exp(z[i] - top);
  double mean = arma::mean(e);
  return (mean > 0.0) ? arma::stddev(e)/mean : arma::datum::inf;
}
}

// (TW4) backwards over the records k = K - 1, ..., 0 (Heng et al. Alg. 2,
// with the policy a function of the step's points):
//   incremental: xi_k = log G^psi_k + log K^psi_{k+1}(phi_{k+1})(x_k);
//                -log phi_k fitted to -xi_k; psi_k <- psi_k phi_k;
//   direct:      xi_k = log G_k + log K_{k+1}(psi'_{k+1})(x_k);
//                -log psi'_k fitted to -xi_k; psi <- psi'.
// A fit whose twisted precision is not positive definite with the record's
// check covariance (or that fails) is replaced by phi_k = 1 (psi'_k = 1): no
// change (no twist) at that step, as P5's implementation does.
void ControlledRuns::fit(QuadraticPolicy &policy, const std::vector<ControlledStep> &records)
{
  this->fit(policy, records, this->settings.direct);
}

void ControlledRuns::fit(QuadraticPolicy &policy, const std::vector<ControlledStep> &records, bool direct)
{
  const size_t steps = policy.number_of_steps();
  const size_t d = policy.dimension();
  if (records.size() != steps)
    ilike::stop("twisting: the run gave " + std::to_string(records.size()) + " steps for a policy of " + std::to_string(steps) +
               " (internal error).");
  std::vector<arma::mat> A(steps, arma::mat(d, d, arma::fill::zeros));
  std::vector<arma::colvec> b(steps, arma::colvec(d, arma::fill::zeros));
  std::vector<double> c(steps, 0.0);
  // (C616) steps whose fit has fewer points than coefficients
  this->too_few_steps = 0;
  this->too_few_points = 0;
  this->too_few_coefficients = 0;
  this->too_few_variables = 0;
  arma::colvec mt;
  arma::mat St;
  for (size_t kk = steps; kk > 0; --kk)
  {
    const size_t k = kk - 1;
    const ControlledStep &record = records[k];
    const size_t N = record.X.n_rows;
    arma::colvec v(N);
    arma::uvec keep(N, arma::fill::zeros);
    for (size_t i = 0; i < N; ++i)
    {
      double xi = record.log_potential(i);
      if (k + 1 < steps)
      {
        double integral = 0.0;
        bool ok;
        if (!record.next_fixed.is_empty())
        {
          // (SD3b) the next step fixes some elements at the data: the new
          // coefficients restricted to the others
          arma::mat Ar;
          arma::colvec br;
          double cr;
          QuadraticPolicy::restrict(A[k + 1], b[k + 1], c[k + 1], record.next_fixed, record.next_free, record.next_values, Ar, br, cr);
          if (direct)
            ok = QuadraticPolicy::log_gaussian_integral(record.next_mean[i], record.next_covariance[i], Ar, br, cr, integral);
          else
          {
            policy.twisted_moments_given(k + 1, record.next_fixed, record.next_free, record.next_values,
                                         record.next_mean[i], record.next_covariance[i], mt, St);
            ok = QuadraticPolicy::log_gaussian_integral(mt, St, Ar, br, cr, integral);
          }
        }
        else if (direct)
          ok = QuadraticPolicy::log_gaussian_integral(record.next_mean[i], record.next_covariance[i], A[k + 1], b[k + 1], c[k + 1], integral);
        else
        {
          policy.twisted_moments(k + 1, record.next_mean[i], record.next_covariance[i], mt, St);
          ok = QuadraticPolicy::log_gaussian_integral(mt, St, A[k + 1], b[k + 1], c[k + 1], integral);
        }
        if (!ok)
          integral = -arma::datum::inf; // (the point is dropped below)
        xi = xi + integral;
      }
      if (std::isfinite(xi))
      {
        v(i) = -xi;
        keep(i) = 1;
      }
    }
    arma::uvec rows = arma::find(keep);
    arma::mat Ak;
    arma::colvec bk;
    double ck;
    // (SD3b) elements fixed at this step (the same at every particle) are
    // left out of the fit, their coefficients zero
    const bool some_fixed = !record.fixed.is_empty();
    const arma::uvec free = some_fixed ? record.free : arma::regspace<arma::uvec>(0, d - 1);
    {
      const size_t df = free.n_elem;
      const size_t q = this->settings.diagonal ? 2*df + 1 : df*(df + 1)/2 + df + 1;
      if (rows.n_elem < q)
      {
        if ((this->too_few_steps == 0) || (rows.n_elem < this->too_few_points))
          this->too_few_points = rows.n_elem;
        if (q > this->too_few_coefficients)
        {
          this->too_few_coefficients = q;
          this->too_few_variables = df;
        }
        this->too_few_steps = this->too_few_steps + 1;
      }
    }
    bool fitted;
    if (some_fixed)
    {
      arma::mat Af;
      arma::colvec bf;
      fitted = QuadraticPolicy::fit_quadratic(record.X.submat(rows, free), v.elem(rows), Af, bf, ck, this->settings.diagonal);
      if (fitted)
      {
        Ak = arma::mat(d, d, arma::fill::zeros);
        bk = arma::colvec(d, arma::fill::zeros);
        Ak.submat(free, free) = Af;
        bk.elem(free) = bf;
      }
    }
    else
      fitted = QuadraticPolicy::fit_quadratic(record.X.rows(rows), v.elem(rows), Ak, bk, ck, this->settings.diagonal);
    if (fitted)
    {
      // the twisted precision S^{-1} + 2 A_total must be positive definite
      // (on the free elements)
      arma::mat total_full = direct ? Ak : arma::mat(policy.get_A(k) + Ak);
      arma::mat total = total_full.submat(free, free);
      arma::mat S_inv, chol_P;
      fitted = arma::inv_sympd(S_inv, record.check_covariance) &&
        arma::chol(chol_P, arma::mat(0.5*((S_inv + 2.0*total) + (S_inv + 2.0*total).t())));
    }
    if (fitted)
    {
      A[k] = Ak;
      b[k] = bk;
      c[k] = ck;
    }
    else
      this->rejected_fits = this->rejected_fits + 1;
  }
  for (size_t k = 0; k < steps; ++k)
  {
    if (direct)
      policy.set_step(k, A[k], b[k], c[k]);
    else
      policy.add_to_step(k, A[k], b[k], c[k]);
  }
}

void ControlledRuns::iterate(ControlledTarget* target, QuadraticPolicy &policy, const Parameters* conditioned_on_parameters)
{
  const ControlledSettings &settings = this->settings;
  // (WS) warm starts: fixed keeps the first run's policy (no pilot runs);
  // previous starts from the last policy instead of psi = 1
  if ((settings.warm_start == ControlledSettings::WarmStart::fixed) && this->fitted_once)
  {
    target->controlled_after_iterations();
    return;
  }
  const bool from_scratch = !((settings.warm_start == ControlledSettings::WarmStart::previous) && this->fitted_once);
  if (from_scratch)
    policy.reset();
  target->controlled_set_number_of_particles(this->particles);
  // (FN2) a start other than psi = 1
  if (from_scratch && (settings.start == ControlledSettings::Start::coarse))
    target->controlled_start(policy, conditioned_on_parameters);
  this->pilot_log_estimates.clear();
  this->rejected_fits = 0;
  std::vector<size_t> sizes;
  double previous_ess = -1.0;
  const size_t most = settings.iterations;
  for (size_t l = 0; l < ((settings.rule == ControlledSettings::Rule::iterations) ? most : most + 1); ++l)
  {
    check_interrupt();
    std::unique_ptr<SMCOutput> run(target->controlled_pilot_run(conditioned_on_parameters));
    this->pilot_log_estimates.push_back(run->log_likelihood);
    sizes.push_back(target->controlled_number_of_particles());
    if (settings.rule == ControlledSettings::Rule::iapf)
    {
      const size_t k = settings.k;
      if (l > k)
      {
        std::vector<double> last(this->pilot_log_estimates.end() - (k + 1), this->pilot_log_estimates.end());
        if (relative_sd(last) < settings.tau)
          break;
      }
      if (l == most)
        break;
    }
    else if (settings.rule == ControlledSettings::Rule::ess)
    {
      double ess = smallest_relative_ess(*run);
      if ((ess >= settings.ess) || ((previous_ess >= 0.0) && (ess <= previous_ess)) || (l == most))
        break;
      previous_ess = ess;
    }
    this->fit(policy, target->controlled_records(*run, settings.direct));
    if (settings.rule == ControlledSettings::Rule::iapf)
    {
      // double the particles if the last k + 1 estimates, made with the same
      // number, are not increasing
      const size_t k = settings.k;
      if (l >= k)
      {
        bool same = (sizes[l - k] == sizes[l]);
        bool increasing = true;
        for (size_t j = l - k; j < l; ++j)
          if (this->pilot_log_estimates[j + 1] < this->pilot_log_estimates[j])
            increasing = false;
        if (same && !increasing)
          target->controlled_set_number_of_particles(2*target->controlled_number_of_particles());
      }
    }
  }
  // (C616) the final policy left steps untwisted for want of points
  if ((this->too_few_steps > 0) && !this->warned_too_few)
  {
    this->warn_too_few(policy.number_of_steps());
    this->warned_too_few = true;
  }
  this->fitted_once = true;
  target->controlled_after_iterations();
}

void ControlledRuns::warn_too_few(size_t steps) const
{
  const size_t dv = this->too_few_variables;
  std::string message = "twisting: at " + std::to_string(this->too_few_steps) + " of the " + std::to_string(steps) +
    " steps the policy was not fitted, because the fit had fewer points (as few as " + std::to_string(this->too_few_points) +
    ") than coefficients, so those steps were not twisted. ";
  if (this->settings.diagonal)
    message = message + "With diagonal = true, a policy in " + std::to_string(dv) + " variables has 2d + 1 = " +
      std::to_string(this->too_few_coefficients) + " coefficients: use at least that many particles.";
  else
    message = message + "A log-quadratic policy in " + std::to_string(dv) + " variables has d(d + 1)/2 + d + 1 = " +
      std::to_string(this->too_few_coefficients) + " coefficients: use at least that many particles, or controlled(..., diagonal = true), "
      "whose policy has 2d + 1 = " + std::to_string(2*dv + 1) + ".";
  ilike::warning(message);
}

}
