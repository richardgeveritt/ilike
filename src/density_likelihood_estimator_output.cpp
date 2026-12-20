#include "density_likelihood_estimator_output.h"
#include "gaussian_density_estimator.h"
#include "density_likelihood_estimator.h"
#include "density_estimator.h"
#include "density_likelihood_estimator_worker.h"
#include "filesystem.h"
#include "independent_proposal_kernel.h"
#include "density_estimator_output.h"
#include "scoring_rule_density_estimator_output.h"
#include "scoring_rule_density_estimator.h"
#include "ilike_hdf5_utils.h"
#include "utils.h"

namespace ilike
{
DensityLikelihoodEstimatorOutput::DensityLikelihoodEstimatorOutput()
:LikelihoodEstimatorOutput()
{
  this->log_likelihood_smcfixed_part = 0.0;
  this->subsample_log_likelihood_smcfixed_part = 0.0;
  
  this->start_time = std::chrono::high_resolution_clock::now();
}

DensityLikelihoodEstimatorOutput::DensityLikelihoodEstimatorOutput(DensityLikelihoodEstimator* estimator_in,
                                                                   
                                                                   DensityEstimator* density_estimator_in,
                                                                   DensityEstimator* subsample_density_estimator_in,
                                                                   bool store_output_in)
:LikelihoodEstimatorOutput()
{
  this->estimator = estimator_in;
  
  if (density_estimator_in!=NULL)
    this->density_estimator_output.reset(density_estimator_in->initialise());
  else
    this->density_estimator_output.reset();
  
  if (subsample_density_estimator_in!=NULL)
    this->subsample_density_estimator_output.reset(subsample_density_estimator_in->initialise());
  else
    this->subsample_density_estimator_output.reset();
  
  this->log_likelihood_smcfixed_part = 0.0;
  this->subsample_log_likelihood_smcfixed_part = 0.0;
  
  this->start_time = std::chrono::high_resolution_clock::now();
  
  this->store_output = store_output_in;
}

DensityLikelihoodEstimatorOutput::~DensityLikelihoodEstimatorOutput()
{
}

//Copy constructor for the DensityLikelihoodEstimatorOutput class.
DensityLikelihoodEstimatorOutput::DensityLikelihoodEstimatorOutput(const DensityLikelihoodEstimatorOutput &another)
:LikelihoodEstimatorOutput(another)
{
  this->make_copy(another);
}

void DensityLikelihoodEstimatorOutput::operator=(const DensityLikelihoodEstimatorOutput &another)
{
  if(this == &another){ //if a==a
    return;
  }

  LikelihoodEstimatorOutput::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimatorOutput* DensityLikelihoodEstimatorOutput::duplicate() const
{
  return( new DensityLikelihoodEstimatorOutput(*this));
}

void DensityLikelihoodEstimatorOutput::make_copy(const DensityLikelihoodEstimatorOutput &another)
{
  if (another.density_estimator_output!=NULL)
    this->density_estimator_output.reset(another.density_estimator_output->duplicate());
  else
    this->density_estimator_output.reset();
  
  if (another.subsample_density_estimator_output!=NULL)
    this->subsample_density_estimator_output.reset(another.subsample_density_estimator_output->duplicate());
  else
    this->subsample_density_estimator_output.reset();
  
  this->estimator = another.estimator;
  this->log_likelihood_smcfixed_part = another.log_likelihood_smcfixed_part;
  this->subsample_log_likelihood_smcfixed_part = another.subsample_log_likelihood_smcfixed_part;
  this->points = another.points;
  this->stored_simulations = another.stored_simulations; // (GB-16)
  this->stored_noise = another.stored_noise;
  
  this->time = another.time;
  this->start_time = another.start_time;
  
  this->store_output = another.store_output;
  this->block_seeds = another.block_seeds;
  this->refresh_one_block = another.refresh_one_block;
  this->block_pending = another.block_pending;
  this->block_value = another.block_value;
  this->block_sign = another.block_sign;
}

void DensityLikelihoodEstimatorOutput::simulate()
{
  if (this->estimator->block_poisson)
    Rcpp::stop("debias = block_poisson(…): the estimate is made at given parameters.");
  this->begin_draw(this->estimator->get_seed_pointer()); // (C2)
  this->estimator->the_worker->simulate(this);
  this->end_draw(this->estimator->get_seed_pointer());
}

void DensityLikelihoodEstimatorOutput::simulate(const Parameters &conditioned_on_parameters)
{
  // (GB6) a debiased estimate: made at the first evaluation, from fresh seeds
  // (or the current particle's, if carried over after this)
  if (this->estimator->block_poisson)
  {
    this->block_seeds.clear();
    this->refresh_one_block = false;
    this->block_pending = true;
    return;
  }
  this->begin_draw(this->estimator->get_seed_pointer()); // (C2)
  this->estimator->the_worker->simulate(this,
                                        conditioned_on_parameters);
  this->end_draw(this->estimator->get_seed_pointer());
}

void DensityLikelihoodEstimatorOutput::evaluate_smcfixed_part(const Parameters &parameters)
{
  if (this->estimator->block_poisson)
  {
    if (this->block_pending)
    {
      this->block_value = this->estimator->block_poisson_log_estimate(parameters, this->block_seeds, this->refresh_one_block,
                                                                       this->block_sign);
      this->block_pending = false;
    }
    this->log_likelihood_smcfixed_part = this->block_value;
    this->sign = this->block_sign;
    return;
  }
  if (this->estimator->smcfixed_flag)
    this->log_likelihood_smcfixed_part = this->density_estimator_output->evaluate(*this->estimator->data);
}

// (GB4) a scoring rule under data tempering: its active terms (GB11: or
// observations) at the target of these parameters
void DensityLikelihoodEstimatorOutput::set_active_terms(const Parameters &parameters)
{
  if (this->estimator->is_data_tempered())
    if (ScoringRuleDensityEstimatorOutput* rule = dynamic_cast<ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get()))
    {
      const ScoringRuleDensityEstimator* estimator =
          dynamic_cast<const ScoringRuleDensityEstimator*>(this->estimator->density_estimator.get());
      long k;
      double r;
      this->estimator->tempering_point(parameters, estimator->number_of_terms(*this->estimator->data), k, r);
      rule->active_terms = k;
      rule->active_share = r;
    }
}

void DensityLikelihoodEstimatorOutput::evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  this->set_active_terms(parameters);
  if (this->estimator->smcfixed_flag)
    this->log_likelihood = this->log_likelihood_smcfixed_part;
  else
    this->log_likelihood = this->density_estimator_output->evaluate(*this->estimator->data);
  
  std::chrono::high_resolution_clock::time_point end_time = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> elapsed_time = end_time - this->start_time;
  this->time = elapsed_time.count();
  
  if (!store_output)
  {
    this->points = std::vector<Parameters>();
  }
}

void DensityLikelihoodEstimatorOutput::subsample_simulate(const Parameters &conditioned_on_parameters)
{
  this->estimator->the_worker->subsample_simulate(this,
                                                  conditioned_on_parameters);
  this->subsample_density_estimator_output->fit(this->points);
}

void DensityLikelihoodEstimatorOutput::subsample_evaluate_smcfixed_part(const Parameters &parameters)
{
  if (this->estimator->smcfixed_flag)
    this->subsample_log_likelihood_smcfixed_part = this->subsample_density_estimator_output->evaluate(*this->estimator->data);
}

void DensityLikelihoodEstimatorOutput::subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  if (this->estimator->smcfixed_flag)
    this->subsample_log_likelihood = this->subsample_log_likelihood_smcfixed_part;
  else
    this->subsample_log_likelihood = this->subsample_density_estimator_output->evaluate(*this->estimator->data);
  
  if (!store_output)
  {
    this->points = std::vector<Parameters>();
  }
}

LikelihoodEstimator* DensityLikelihoodEstimatorOutput::get_likelihood_estimator() const
{
  return this->estimator;
}

arma::mat DensityLikelihoodEstimatorOutput::get_gradient_of_log(const std::string &variable,
                                                                const Parameters &x)
{
  // (GB3) a scoring rule whose simulator is a generator x = h(theta, u): the
  // exact gradient of its estimate, by the chain rule through h (the
  // simulations and their noise are this output's, made at x)
  if (this->estimator->block_poisson)
    Rcpp::stop("debias = block_poisson(…): gradients of the debiased estimate are not available.");
  this->set_active_terms(x); // (GB11: the gradient of the tempered loss)
  if (const ScoringRuleDensityEstimatorOutput* rule =
        dynamic_cast<const ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get()))
    return rule->gradient_of_log(variable, x, *this->estimator->data);
  // (generalised-bayes.md GB-19 S2) a synthetic likelihood through a generator:
  // log N(y; mu, S) with mu and S the simulations' sample mean and covariance
  // (divisor m - 1), so d/d s_j = P r / m + 2/(m - 1) A (s_j - mu), with
  // r = y - mu, P = S^-1, A = (P r r' P - P)/2; then through each
  // simulation's Jacobian (the summaries' and the generator's)
  if (const GaussianDensityEstimator* gaussian = dynamic_cast<const GaussianDensityEstimator*>(this->estimator->density_estimator.get()))
  {
    if (gaussian->get_generator_jacobian() == NULL)
      Rcpp::stop("the gradient of a synthetic likelihood needs its simulator written as a generator with a Jacobian (sbi(sl(…), "
                 "generator = h, noise = …), with h a template or gradient = J(variable, parameters, u)).");
    if (gaussian->get_unbiased())
      Rcpp::stop("the gradient of the unbiased synthetic likelihood (sl(…, unbiased = TRUE)) is not available.");
    const arma::mat &s = this->stored_simulations;
    const arma::mat &u = this->stored_noise;
    if ((s.n_rows < 2) || (u.n_rows != s.n_rows))
      Rcpp::stop("the gradient of a synthetic likelihood: the simulations or their noise were not kept.");
    const double m = double(s.n_rows);
    const arma::colvec y = this->estimator->data->get_colvec(gaussian->get_variables());
    const arma::colvec mu = arma::mean(s, 0).t();
    arma::mat covariance = arma::cov(s);
    if (!covariance.is_sympd())
      covariance = covariance + 0.0000000000001*arma::eye(arma::size(covariance)); // (as the estimate does)
    const arma::mat precision = arma::inv_sympd(covariance);
    const arma::colvec a = precision*(y - mu);
    const arma::mat A = 0.5*(a*a.t() - precision);
    const arma::mat &value = x[variable];
    arma::rowvec total(value.n_elem, arma::fill::zeros);
    for (arma::uword j = 0; j < s.n_rows; ++j)
    {
      const arma::colvec v = a/m + (2.0/(m - 1.0))*A*(s.row(j).t() - mu);
      const arma::mat jacobian = gaussian->simulation_jacobian_at(variable, x, arma::colvec(u.row(j).t()));
      if ((jacobian.n_rows != v.n_elem) || (jacobian.n_cols != value.n_elem))
        Rcpp::stop("the gradient of a synthetic likelihood: a simulation's Jacobian has the wrong size.");
      total += v.t()*jacobian;
    }
    arma::mat gradient = total;
    gradient.reshape(value.n_rows, value.n_cols);
    return gradient;
  }
  Rcpp::stop("the gradient of a simulation-based likelihood is available for a scoring rule whose simulator is a "
             "generator (sbi(energy_score(…), generator = cpp::h, noise = cpp::draw_u, …)); for the others, use "
             "gradient = zeroth_order(…) on the move.");
}

arma::mat DensityLikelihoodEstimatorOutput::subsample_get_gradient_of_log(const std::string &variable,
                                                                          const Parameters &x)
{
  // need to use chain rule
  // need differential of llhd wrt parameters (easy) and differential of parameters wrt to theta (not easy)
  Rcpp::stop("DensityLikelihoodEstimatorOutput::subsample_get_gradient_of_log - not yet implemented.");
}

void DensityLikelihoodEstimatorOutput::fit(const std::vector<Parameters> &points)
{
  if (this->density_estimator_output!=NULL)
    this->density_estimator_output->fit(points);
  // (generalised-bayes.md GB-16) store_output = TRUE: the simulations kept
  // with the estimate (one per row, the variables in order), and a
  // generator's noise, for the final generation's record (continue_SMC)
  // (GB-19 S2) and whenever the estimator has a generator's Jacobian: its gradient reads them
  if ((this->estimator->store_output || this->estimator->density_estimator->has_generator_jacobian()) && !points.empty())
  {
    // (the variables the estimate reads: the data variables or their summaries, not the noise, kept apart)
    const std::vector<std::string> read = this->estimator->density_estimator->get_variables();
    this->stored_simulations = vector_of_parameters_to_mat(read, points);
    if (points[0].find_vector("ilike_noise") != NULL)
      this->stored_noise = vector_of_parameters_to_mat(std::string("ilike_noise"), points);
    else
      this->stored_noise.reset();
    if (this->estimator->simulation_variable_sizes.empty())
      for (const std::string &variable : read)
        this->estimator->simulation_variable_sizes.push_back(points[0][variable].n_elem);
    this->estimator->simulation_rows = this->stored_simulations.n_rows;
    this->estimator->simulation_columns = this->stored_simulations.n_cols;
    this->estimator->noise_columns = this->stored_noise.n_cols;
  }
}

// (generalised-bayes.md GB-16) continue_SMC: the stored run's simulations put
// back as the worker puts its own (a point per simulation, fitted), so that
// the estimate is the stored run's; then its fixed part, as after a simulation
void DensityLikelihoodEstimatorOutput::restore_simulations(const arma::mat &simulations, const arma::mat &noise,
                                                           const std::vector<arma::uword> &stored_sizes,
                                                           const Parameters &parameters)
{
  if (this->estimator->block_poisson)
    Rcpp::stop("continue_SMC: a debiased simulation-based likelihood (debias = block_poisson(...)) cannot be continued.");
  // (the continuation's outputs drew no simulations: the layout is the stored file's)
  if (this->estimator->simulation_variable_sizes.empty())
    this->estimator->simulation_variable_sizes = stored_sizes;
  const std::vector<arma::uword> &sizes = this->estimator->simulation_variable_sizes;
  arma::uword columns = 0;
  for (arma::uword size : sizes)
    columns += size;
  const std::vector<std::string> read = this->estimator->density_estimator->get_variables();
  if ((sizes.size() != read.size()) || (simulations.n_cols != columns) ||
      ((noise.n_elem > 0) && (noise.n_rows != simulations.n_rows)))
    Rcpp::stop("continue_SMC: the stored simulations have " + std::to_string(simulations.n_cols) + " numbers each, and the "
               "factor's simulations have " + std::to_string(columns) + ".");
  std::vector<Parameters> points(simulations.n_rows);
  for (arma::uword i = 0; i < simulations.n_rows; ++i)
  {
    arma::uword at = 0;
    for (size_t v = 0; v < sizes.size(); ++v)
    {
      points[i][read[v]] = arma::mat(simulations.row(i).subvec(at, at + sizes[v] - 1).t());
      at += sizes[v];
    }
    if (noise.n_elem > 0)
      points[i]["ilike_noise"] = arma::mat(noise.row(i).t());
  }
  this->fit(points);
  this->evaluate_smcfixed_part(parameters);
}

double DensityLikelihoodEstimatorOutput::restored_value_shift() const
{
  const ScoringRuleDensityEstimator* rule = dynamic_cast<const ScoringRuleDensityEstimator*>(this->estimator->density_estimator.get());
  const ScoringRuleDensityEstimatorOutput* output = dynamic_cast<const ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get());
  if ((rule == NULL) || (output == NULL))
    return 0.0;
  const arma::uword n = rule->number_of_terms(*this->estimator->data);
  const arma::uword k = (output->active_terms < 0) ? n : arma::uword(output->active_terms);
  return rule->observation_term_shift(*this->estimator->data, k);
}

void DensityLikelihoodEstimatorOutput::subsample_fit(const std::vector<Parameters> &points)
{
  if (this->subsample_density_estimator_output!=NULL)
    this->subsample_density_estimator_output->fit(points);
}

void DensityLikelihoodEstimatorOutput::print(std::ostream &os) const
{
  
}

void DensityLikelihoodEstimatorOutput::write_to_file(const std::string &dir_name,
                                                     const std::string &index)
{
  std::vector<double> values(this->compact_size());
  this->compact_values(values.data());
  this->write_compact_values(dir_name, index, values.data());
}

// (RL2) a continuation's particle: its first rows' term losses are the stored
// run's (the rest are computed from its forecasts when they enter); false if
// this is not a prequential rule
bool DensityLikelihoodEstimatorOutput::set_stored_terms(const arma::rowvec &stored)
{
  const ScoringRuleDensityEstimator* rule = dynamic_cast<const ScoringRuleDensityEstimator*>(this->estimator->density_estimator.get());
  ScoringRuleDensityEstimatorOutput* output = dynamic_cast<ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get());
  if ((rule == NULL) || (output == NULL) || !rule->is_prequential())
    return false;
  const size_t T = rule->number_of_terms(*this->estimator->data);
  if (stored.n_elem > T)
    Rcpp::stop("continue_SMC: the stored run has more prequential terms than the data now.");
  arma::colvec terms(T, arma::fill::value(arma::datum::nan));
  for (arma::uword t = 0; t < stored.n_elem; ++t)
    terms(t) = stored(t);
  output->set_term_losses(terms);
  return true;
}

// (RL2) a prequential rule's number of terms (0 for any other estimator),
// whose rated losses follow the points in the compact values, for continue_SMC
size_t DensityLikelihoodEstimatorOutput::prequential_terms() const
{
  const ScoringRuleDensityEstimator* rule = dynamic_cast<const ScoringRuleDensityEstimator*>(this->estimator->density_estimator.get());
  if ((rule == NULL) || !rule->is_prequential())
    return 0;
  return rule->number_of_terms(*this->estimator->data);
}

// the simulations and noise in a compact record (store_output = TRUE; the
// same for every output of an estimator)
static size_t stored_simulation_size(const DensityLikelihoodEstimator* estimator)
{
  if (!estimator->get_store_output())
    return 0;
  return estimator->simulation_rows*(estimator->simulation_columns + estimator->noise_columns);
}

size_t DensityLikelihoodEstimatorOutput::compact_size() const
{
  // log-likelihood, time, (GB-16) with store_output = TRUE the simulations
  // and a generator's noise, and (RL2) a prequential rule's terms
  return 2 + stored_simulation_size(this->estimator) + this->prequential_terms();
}

void DensityLikelihoodEstimatorOutput::compact_values(double *values) const
{
  values[0] = this->log_likelihood;
  values[1] = this->time;
  size_t offset = 2;
  // (GB-16) the simulations, one after another, then the noise
  const size_t simulation_size = stored_simulation_size(this->estimator);
  if (simulation_size > 0)
  {
    const size_t rows = this->estimator->simulation_rows;
    const size_t columns = this->estimator->simulation_columns, noise_columns = this->estimator->noise_columns;
    const bool complete = (this->stored_simulations.n_rows == rows) && (this->stored_simulations.n_cols == columns) &&
                          ((noise_columns == 0) || ((this->stored_noise.n_rows == rows) && (this->stored_noise.n_cols == noise_columns)));
    for (size_t i = 0; i < rows; ++i)
      for (size_t k = 0; k < columns; ++k)
        values[offset++] = complete ? this->stored_simulations(i, k) : arma::datum::nan;
    for (size_t i = 0; i < rows; ++i)
      for (size_t k = 0; k < noise_columns; ++k)
        values[offset++] = complete ? this->stored_noise(i, k) : arma::datum::nan;
  }
  // (RL2) a prequential rule's term losses (NaN for those not computed)
  const size_t terms = this->prequential_terms();
  if (terms > 0)
  {
    const ScoringRuleDensityEstimatorOutput* output = dynamic_cast<const ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get());
    const arma::colvec empty;
    const arma::colvec &losses = (output != NULL) ? output->get_term_losses() : empty;
    for (size_t t = 0; t < terms; ++t)
      values[offset++] = (losses.n_elem == terms) ? losses(t) : arma::datum::nan;
  }
}

void DensityLikelihoodEstimatorOutput::write_compact_values(const std::string &dir_name,
                                                           const std::string &index,
                                                           const double *values)
{
  // Buffered: one write per generation in close_ofstreams (this used to
  // extend the HDF5 datasets once per value and once per simulated point).
  if (this->estimator->h5_file_path.empty())
  {
    std::string directory_name = dir_name + "_density";
    if (!directory_exists(directory_name))
      make_directory(directory_name);
    this->estimator->h5_file_path = directory_name + "/output.h5";
  }
  this->estimator->pending_log_likelihoods.push_back(values[0]);
  this->estimator->pending_times.push_back(values[1]);
  size_t n = this->compact_size();
  const size_t terms = this->prequential_terms(); // (RL2: the last values)
  // (GB-16) the simulations and noise: written only for the final generation
  const size_t simulation_size = stored_simulation_size(this->estimator);
  if ((simulation_size > 0) && this->estimator->writing_final_generation)
  {
    const size_t s = this->estimator->simulation_rows*this->estimator->simulation_columns;
    this->estimator->pending_simulations.insert(this->estimator->pending_simulations.end(), values + 2, values + 2 + s);
    this->estimator->pending_noise.insert(this->estimator->pending_noise.end(), values + 2 + s, values + 2 + simulation_size);
  }
  (void)n;
  if (terms > 0)
  {
    this->estimator->term_columns = terms;
    this->estimator->pending_terms.insert(this->estimator->pending_terms.end(), values + n - terms, values + n);
  }
}

void DensityLikelihoodEstimatorOutput::forget_you_were_already_written_to_file()
{
}

void DensityLikelihoodEstimatorOutput::close_ofstreams()
{
  if (!this->estimator->pending_log_likelihoods.empty() &&
      !this->estimator->h5_file_path.empty())
  {
    std::shared_ptr<HighFive::File> file = h5_open_or_create(this->estimator->h5_file_path);
    h5_append_doubles(*file, "log_likelihood", this->estimator->pending_log_likelihoods);
    h5_append_doubles(*file, "time", this->estimator->pending_times);
    // (GB-16) the final generation's simulations: one row per record
    if (!this->estimator->pending_simulations.empty())
    {
      h5_append_rows(*file, "simulations", this->estimator->pending_simulations,
                     this->estimator->simulation_rows*this->estimator->simulation_columns);
      HighFive::Group root = file->getGroup("/");
      h5_set_sizet_attr(root, "simulation_rows", {this->estimator->simulation_rows});
      h5_set_sizet_attr(root, "simulation_variable_sizes",
                        std::vector<size_t>(this->estimator->simulation_variable_sizes.begin(), this->estimator->simulation_variable_sizes.end()));
      if (!this->estimator->pending_noise.empty())
        h5_append_rows(*file, "noise", this->estimator->pending_noise,
                       this->estimator->simulation_rows*this->estimator->noise_columns);
    }
    this->estimator->pending_simulations.clear();
    this->estimator->pending_noise.clear();
    if (!this->estimator->pending_terms.empty())
      h5_append_rows(*file, "term_losses", this->estimator->pending_terms, this->estimator->term_columns);
    this->estimator->pending_terms.clear();
    this->estimator->pending_log_likelihoods.clear();
    this->estimator->pending_times.clear();
    this->estimator->pending_points.clear();
  }
  this->estimator->h5_file.reset();
  this->estimator->h5_file_path.clear();
}

// Adaptive summary (dev/plan.md 2.6a): only when smcfixed (the cached value).
int DensityLikelihoodEstimatorOutput::adaptive_summary_size() const
{
  // (GB6: a debiased estimate's sign is not in the summary)
  if (this->estimator->block_poisson)
    return -1;
  return this->estimator->smcfixed_flag ? 1 : -1;
}

void DensityLikelihoodEstimatorOutput::adaptive_summary(double *values) const
{
  values[0] = this->log_likelihood_smcfixed_part;
}

double DensityLikelihoodEstimatorOutput::smcadaptive_from_summary(const double *values,
                                                                  const Parameters &parameters) const
{
  return values[0];
}

bool DensityLikelihoodEstimatorOutput::carries_over() const
{
  return this->estimator->carries_seeds();
}

void DensityLikelihoodEstimatorOutput::carry_over_from(const LikelihoodEstimatorOutput &previous,
                                                       const Parameters &previous_parameters,
                                                       const Parameters &new_parameters,
                                                       const std::vector<std::string>* changed)
{
  if (!this->carries_over())
    return;
  const DensityLikelihoodEstimatorOutput* source = dynamic_cast<const DensityLikelihoodEstimatorOutput*>(&previous);
  if ((source == NULL) || (source->block_seeds.size() != this->estimator->block_poisson_blocks + 1))
    return;
  this->block_seeds = source->block_seeds;
  this->refresh_one_block = true;
  this->block_pending = true;
}

}
