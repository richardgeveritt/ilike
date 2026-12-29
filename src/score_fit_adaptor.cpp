#include "score_fit_adaptor.h"
#include "hooks.h"
#include "covariance_tools.h"
#include "move_output.h"
#include "particles.h"
#include "smc_output.h"
#include "hmc_proposal_kernel.h"

namespace ilike
{

ScoreFitAdaptor::ScoreFitAdaptor()
:MCMCAdaptor()
{
}

ScoreFitAdaptor::ScoreFitAdaptor(GaussianMCMCAdaptor* step_in, bool upper_in, bool centre_in, bool clip_in,
                                 double quantile_in, double n0_in, double rate_in, double step_floor_in)
:MCMCAdaptor(), step_adaptor(step_in), upper(upper_in), centre(centre_in), clip(clip_in), quantile(quantile_in), n0(n0_in), rate(rate_in),
 step_floor(step_floor_in)
{
}

ScoreFitAdaptor::~ScoreFitAdaptor()
{
}

ScoreFitAdaptor::ScoreFitAdaptor(const ScoreFitAdaptor &another)
:MCMCAdaptor(another)
{
  this->make_copy(another);
}

void ScoreFitAdaptor::operator=(const ScoreFitAdaptor &another)
{
  if (this == &another)
    return;
  MCMCAdaptor::operator=(another);
  this->make_copy(another);
}

MCMCAdaptor* ScoreFitAdaptor::duplicate() const
{
  return new ScoreFitAdaptor(*this);
}

void ScoreFitAdaptor::make_copy(const ScoreFitAdaptor &another)
{
  if (another.step_adaptor != NULL)
    this->step_adaptor.reset(static_cast<GaussianMCMCAdaptor*>(another.step_adaptor->duplicate()));
  else
    this->step_adaptor.reset();
  this->upper = another.upper;
  this->centre = another.centre;
  this->clip = another.clip;
  this->quantile = another.quantile;
  this->n0 = another.n0;
  this->rate = another.rate;
  this->step_floor = another.step_floor;
  this->first_scale = another.first_scale;
  this->precondition = another.precondition;
  this->feature_moments = another.feature_moments;
  this->kesten = another.kesten;
  this->kesten_target = another.kesten_target;
  this->log_step = another.log_step;
  this->log_step_hat = another.log_step_hat;
  this->n_eff = another.n_eff;
  this->last_sign = another.last_sign;
  this->step_k = another.step_k;
  this->k = another.k;
  this->mean_score = another.mean_score;
  this->threshold = another.threshold;
}

HierarchicalMetricKernel* ScoreFitAdaptor::kernel() const
{
  // ((C590) any kernel holding the metric: hmc, nuts, langevin)
  HierarchicalMetricKernel* kernel = dynamic_cast<HierarchicalMetricKernel*>(this->proposal);
  if ((kernel == NULL) || !kernel->get_hierarchical())
    ilike::stop("score_fit learns the metric of hmc, nuts or langevin with metric = hierarchical(...).");
  return kernel;
}

void ScoreFitAdaptor::set_proposal(ProposalKernel* proposal_in)
{
  MCMCAdaptor::set_proposal(proposal_in);
  // (the kind of kernel is checked at the first adaptation: the recipe gives
  // the kernel its metric after attaching the adaptor)
  if (this->step_adaptor != NULL)
    this->step_adaptor->set_proposal(proposal_in);
}

void ScoreFitAdaptor::prepare_for_move()
{
  if (this->step_adaptor != NULL)
    this->step_adaptor->prepare_for_move();
}

void ScoreFitAdaptor::adapt(const AdaptationStep &step)
{
  HierarchicalMetricKernel* kernel = this->kernel();
  if (this->kesten)
  {
    GaussianProposalInfo* info = this->proposal->get_gaussian_proposal_info(kernel->metric_block());
    if (this->first_scale < 0.0)
    {
      this->first_scale = info->get_double_scale();
      this->log_step = 0.5*std::log(this->first_scale);
      this->log_step_hat = this->log_step;
    }
    // (no tree was built when the start was not finite: no step update)
    const double h = step.last_subtree_acceptance;
    const double eta0 = std::pow(this->n0 + double(this->step_k), -this->rate);
    const double eta1 = std::pow(this->n0 + this->n_eff, -this->rate);
    if (!std::isnan(h))
    {
    const double difference = this->kesten_target - h;
    this->log_step_hat = this->log_step_hat - eta1*difference;
    this->log_step = (1.0 - eta0)*this->log_step + eta0*this->log_step_hat;
    const double sign = (difference > 0.0) ? 1.0 : ((difference < 0.0) ? -1.0 : 0.0);
    if (sign*this->last_sign < 0.0)
      this->n_eff = this->n_eff + 1.0;
    this->last_sign = sign;
    this->step_k = this->step_k + 1;
    // (the same floor as the scale recursion's)
    if (this->step_floor > 0.0)
    {
      const double floor = 0.5*std::log(this->first_scale) + std::log(this->step_floor);
      this->log_step = std::max(this->log_step, floor);
      this->log_step_hat = std::max(this->log_step_hat, floor);
    }
    info->get_double_scale() = std::exp(2.0*this->log_step);
    }
  }
  else if (this->step_adaptor != NULL)
  {
    // the step's scale is eps^2; its floor is (step_floor eps_first)^2
    // (set in the scale recursion itself, whose log scale is its own state)
    if (this->first_scale < 0.0)
    {
      this->first_scale = this->proposal->get_gaussian_proposal_info(kernel->metric_block())->get_double_scale();
      if (this->step_floor > 0.0)
        this->step_adaptor->set_log_scale_floor(std::log(this->first_scale) + 2.0*std::log(this->step_floor));
    }
    this->step_adaptor->adapt(step);
  }
  if (step.current == NULL)
    return;
  // the score at the chain's state, on the kernel's scale (from the gradient
  // cache when it holds that point: the end of an accepted trajectory, C496)
  const Particle &current = *step.current;
  const Parameters &base = current.get_transformed_parameters(this->proposal);
  arma::colvec x = base.get_colvec(kernel->metric_block());
  arma::colvec g = kernel->metric_score(current, base, x);
  if (!g.is_finite())
    return;
  HierarchicalMetric &metric = kernel->adapted_hierarchical_metric();
  HierarchicalMetric layout = kernel->hierarchical_layout(base);
  const size_t K = metric.blocks.size();
  // (one phi per element from now on)
  for (size_t b = 0; b < K; ++b)
    for (HierarchicalTerm &term : metric.blocks[b].terms)
      if (term.phi.n_rows == 1)
        term.phi = arma::repmat(term.phi, layout.positions[b].n_elem, 1);
  for (size_t b = 0; b < K; ++b)
    for (size_t t = 0; t < metric.blocks[b].terms.size(); ++t)
      layout.blocks[b].terms[t].phi = metric.blocks[b].terms[t].phi;

  this->k = this->k + 1;
  const double eta = std::pow(double(this->k) + this->n0, -this->rate);
  // the score centred by its running mean (off by default), and clipped at
  // the running quantile-`quantile` of its norm (C <- C exp(eta (clipped -
  // (1 - quantile))): C grows while more than 1 - quantile of the scores are clipped)
  if (this->centre)
  {
    if (this->mean_score.n_elem != g.n_elem)
      this->mean_score = arma::colvec(g.n_elem, arma::fill::zeros);
    this->mean_score = (1.0 - eta)*this->mean_score + eta*g;
    g = g - this->mean_score;
  }
  if (this->clip)
  {
    const double norm = arma::norm(g);
    if (this->threshold < 0.0)
      this->threshold = norm;
    const bool clipped = norm > this->threshold;
    if (clipped && (norm > 0.0))
      g = (this->threshold/norm)*g;
    this->threshold = this->threshold*std::exp(eta*((clipped ? 1.0 : 0.0) - (1.0 - this->quantile)));
  }
  // each block's masses: phi_bti -= eta S_bt^-1 (1 - g_i^2 / M_bi) w_bti x_bti
  // (C514: the same update for every block; a block of constant masses,
  // features [1], is updated only with upper = true)
  if (this->feature_moments.size() != K)
    this->feature_moments.assign(K, std::vector<arma::mat>());
  for (size_t b = 0; b < K; ++b)
  {
    if (metric.blocks[b].constant() && !this->upper)
      continue;
    const arma::uvec &positions = layout.positions[b];
    const arma::uword nb = positions.n_elem;
    const size_t T = metric.blocks[b].terms.size();
    std::vector<arma::mat> inverse_moments(T);
    if (this->precondition)
    {
      std::vector<arma::mat> &moments = this->feature_moments[b];
      if (moments.size() != T)
      {
        moments.clear();
        for (size_t t = 0; t < T; ++t)
          moments.push_back(arma::eye(metric.blocks[b].terms[t].phi.n_cols, metric.blocks[b].terms[t].phi.n_cols));
      }
      for (size_t t = 0; t < T; ++t)
      {
        const arma::uword F = metric.blocks[b].terms[t].phi.n_cols;
        arma::mat moment(F, F, arma::fill::zeros);
        for (arma::uword i = 0; i < nb; ++i)
        {
          arma::colvec features(F);
          for (arma::uword f = 0; f < F; ++f)
            features(f) = layout.feature_at(b, t, i, f, x);
          moment += features*features.t();
        }
        moments[t] = (1.0 - eta)*moments[t] + eta*moment/double(std::max<arma::uword>(nb, 1));
        if (!arma::inv_sympd(inverse_moments[t], arma::symmatu(moments[t])))
          inverse_moments[t] = arma::eye(F, F);
      }
    }
    const arma::mat etas = layout.etas(b, x);
    for (arma::uword i = 0; i < nb; ++i)
    {
      const double top = etas.row(i).max();
      arma::rowvec w = arma::exp(etas.row(i) - top);
      const double total = arma::accu(w);
      w /= total;
      const double log_m = top + std::log(total);
      const double gi = g(positions(i));
      const double factor = 1.0 - gi*gi*std::exp(-log_m);
      for (size_t t = 0; t < T; ++t)
      {
        const arma::uword F = metric.blocks[b].terms[t].phi.n_cols;
        arma::rowvec direction(F);
        for (arma::uword f = 0; f < F; ++f)
          direction(f) = factor*w(t)*layout.feature_at(b, t, i, f, x);
        if (this->precondition)
          direction = direction*inverse_moments[t]; // (S symmetric)
        metric.blocks[b].terms[t].phi.row(i) -= eta*direction;
      }
    }
  }
}

void ScoreFitAdaptor::append_state(std::vector<std::string> *names,
                                   std::vector<double> *values,
                                   bool final,
                                   const std::string &prefix) const
{
  if (this->step_adaptor != NULL)
    this->step_adaptor->append_state(names, values, final, prefix);
  HierarchicalMetricKernel* kernel = dynamic_cast<HierarchicalMetricKernel*>(this->proposal);
  if ((kernel == NULL) || !kernel->get_hierarchical())
    return;
  // (step_rule = kesten: the step, under the name and on the scale of the scale recursion's, eps^2)
  if (this->kesten && (this->first_scale >= 0.0))
  {
    if (names != NULL)
      names->push_back(prefix + kernel->metric_block() + ".scale");
    if (values != NULL)
      values->push_back(std::exp(2.0*this->log_step));
  }
  HierarchicalMetric &metric = kernel->adapted_hierarchical_metric();
  // block b's phi (blocks numbered as written; upper/lower are blocks 1 and 2):
  // the trace, phi[b,t,f] averaged over the block's elements; at the end,
  // phi[b,t,i,f] for every element
  for (size_t b = 0; b < metric.blocks.size(); ++b)
    for (size_t t = 0; t < metric.blocks[b].terms.size(); ++t)
    {
      const arma::mat &phi = metric.blocks[b].terms[t].phi;
      const std::string bt = std::to_string(b + 1) + "," + std::to_string(t + 1) + ",";
      for (arma::uword f = 0; f < phi.n_cols; ++f)
      {
        if (!final)
        {
          if (names != NULL)
            names->push_back(prefix + "phi[" + bt + std::to_string(f + 1) + "]");
          if (values != NULL)
            values->push_back(arma::mean(phi.col(f)));
          continue;
        }
        for (arma::uword i = 0; i < phi.n_rows; ++i)
        {
          if (names != NULL)
            names->push_back(prefix + "phi[" + bt + std::to_string(i + 1) + "," + std::to_string(f + 1) + "]");
          if (values != NULL)
            values->push_back(phi(i, f));
        }
      }
    }
}


// (C542, mcmc-kernels.md L5) score_fit in SMC
void ScoreFitSMCAdaptor::set_proposal(ProposalKernel* proposal_in)
{
  SMCAdaptor::set_proposal(proposal_in);
  if (this->fit != NULL)
    this->fit->set_proposal(proposal_in);
}

void ScoreFitSMCAdaptor::smc_adapt(SMCOutput* current_state)
{
  Particles &generation = current_state->back();
  if (generation.is_flat())
    ilike::stop("smc_adapt = score_fit(…): the generation is kept compactly (as numbers), and the fit needs its particles' scores; "
               "it is not available with waste-free chains or compact generations yet.");
  const size_t n = generation.particles.size();
  if (n == 0)
    return;
  arma::colvec weights;
  if (!population_weights(generation, n, weights))
    return;
  // each particle in proportion to its weight: systematic, offset 1/2
  std::vector<size_t> order;
  order.reserve(n);
  double cumulative = 0.0;
  size_t j = 0;
  for (size_t i = 0; i < n; ++i)
  {
    const double position = (double(i) + 0.5)/double(n);
    while ((j + 1 < n) && (cumulative + weights(j) < position))
    {
      cumulative += weights(j);
      ++j;
    }
    order.push_back(j);
  }
  this->fit->restart();
  for (size_t pass = 0; pass < this->passes; ++pass)
    for (size_t i : order)
    {
      const Particle &particle = generation.particles[i]->back();
      AdaptationStep step{&particle, &particle, &particle, 0.0};
      this->fit->adapt(step);
    }
}

void ScoreFitSMCAdaptor::ensemble_adapt(EnsembleKalmanOutput* current_state)
{
  ilike::stop("smc_adapt = score_fit(…) is for SMC samplers, not ensemble Kalman methods.");
}
}
