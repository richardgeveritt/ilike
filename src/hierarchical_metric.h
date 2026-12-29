#ifndef HIERARCHICALMETRIC_H
#define HIERARCHICALMETRIC_H

#include "linear_algebra.h"
#include "hooks.h"
#include <string>
#include <vector>
#include <map>
#include <algorithm>
#include "parameters.h"
#include "distributions.h"

namespace ilike
{

// (dev/algorithms/hmc.md V2: HR1 C508, HR4 C514; Kailas, Vihola & Wallin,
// arXiv:2604.09832) The hierarchical metric of RMHMC. The block x (on the
// kernel's scale) is split into blocks x_1, …, x_K, each with diagonal masses
// that depend only on the other blocks:
//   M_bi(x_-b) = sum over terms t of exp(eta_bti),  eta_bti = phi_bt(i)' features_bti(x_-b),
// one term (form exp) or two (form sum_exp). A feature is a number, an element
// of a variable of another block, or element i of such a variable for element
// i of the block. A block whose features are all numbers has constant masses
// (features [1]: log M_bi = phi_bi), as the upper block of upper/lower. As in
// the paper these are masses: the momentum is p_bi ~ N(0, M_bi), the velocity
// p_bi / M_bi, and with H_0 = -log pi + log|M| / 2 and H_b = p_b' M_b^-1 p_b / 2,
//   H(x, p) = H_0(x) + sum_b H_b(x, p).
// One step (the paper's Algorithm 5) is the palindrome of exact flows
//   H_0 for eps/2, H_pi1 … H_pi(K-1) for eps/2, H_piK for eps, back again,
// with the blocks in reverse of the order written (pi = (K, …, 1)); for two
// blocks (upper, lower) this is the paper's Algorithm 3. The flow of H_b moves
// x_b by h M_b^-1 p_b and every other block's momentum by
//   (h/2) sum_i (p_bi^2 / M_bi) grad log M_bi
// (M_b is constant along it, since it does not read x_b). The map is
// symmetric and symplectic for any order (their Theorem 3).
// (C542, mcmc-kernels.md L5) a feature written as an expression: its value at
// the parameters (the other blocks' variables, on the kernel's scale) for
// element i (1-based) of the block, and its gradient in each of `variables`
typedef double (*MetricFeaturePtr)(const Parameters &parameters, int i, const std::vector<std::string> &variables,
                                   std::vector<arma::mat> &gradients);

struct HierarchicalFeature
{
  int kind = 0; // 0: a number; 1: element `element` of `variable`; 2: element i of `variable`; 3: `variable`, which has one element;
                // 4 (C542): an expression, `function` of the variables `reads`
  double value = 1.0;
  std::string variable;
  arma::uword element = 0;
  MetricFeaturePtr function = NULL;
  std::vector<std::string> reads;
};

struct HierarchicalTerm
{
  std::vector<HierarchicalFeature> features;
  arma::mat phi; // one column per feature; one row shared by the block's elements, or one row each (learned by score_fit)
};

struct HierarchicalBlock
{
  std::vector<std::string> variables;
  std::vector<HierarchicalTerm> terms;
  // its masses are constant: every feature a number
  bool constant() const
  {
    for (const HierarchicalTerm &term : this->terms)
      for (const HierarchicalFeature &f : term.features)
        if (f.kind != 0)
          return false;
    return true;
  }
};

class HierarchicalMetric
{
public:

  std::vector<HierarchicalBlock> blocks;

  // the layout for a kernel's block: each block's positions in the stacked
  // vector, and for each block, term, element and feature the position read
  // (-1 for a number, whose value is in `values`)
  std::vector<arma::uvec> positions;
  std::vector<std::vector<arma::Mat<long long>>> position; // [block][term]: |block| x features
  std::vector<std::vector<arma::mat>> values;              // [block][term]: |block| x features
  std::string layout_block;
  arma::uword layout_n = 0;
  // (C542) each moved variable's place in the stacked vector and its shape,
  // for the features written as expressions
  std::map<std::string, std::pair<arma::uword, arma::uword>> offsets; // name -> (offset, size)
  std::map<std::string, std::pair<arma::uword, arma::uword>> shapes;  // name -> (rows, columns)
  // (C1771) the entries beyond a model indicator (for one trajectory): their
  // momentum, velocity and kicks 0, and their kinetic energy and log mass left
  // out of H, so the dynamics are RMHMC on the other entries (whose masses
  // still read only the other blocks); empty when all are active
  arma::uvec inactive;
  arma::uvec inactive_flag; // 1 at the inactive entries of the stacked vector
  void set_inactive(arma::uword n, const arma::uvec &inactive_in)
  {
    this->inactive = inactive_in;
    this->inactive_flag.reset();
    if (inactive_in.n_elem > 0)
    {
      this->inactive_flag.zeros(n);
      this->inactive_flag.elem(inactive_in).ones();
    }
  }
  // 1 at block b's active elements, 0 at its inactive ones
  arma::colvec active_weights(size_t b) const
  {
    arma::colvec w(this->positions[b].n_elem, arma::fill::ones);
    if (this->inactive.n_elem > 0)
      for (arma::uword i = 0; i < w.n_elem; ++i)
        if (this->inactive_flag(this->positions[b](i)))
          w(i) = 0.0;
    return w;
  }

  // the layout of `block` (variables stacked in their order in the name) at `base`
  void setup(const std::string &block, const std::vector<std::string> &names, const Parameters &base)
  {
    if ((block == this->layout_block) && (this->layout_n > 0))
      return;
    std::map<std::string, std::pair<arma::uword, arma::uword>> where; // name -> (offset, size)
    std::map<std::string, size_t> owner;
    for (size_t b = 0; b < this->blocks.size(); ++b)
      for (const std::string &name : this->blocks[b].variables)
      {
        if (owner.count(name))
          ilike::stop("metric = hierarchical: " + name + " is in two blocks.");
        owner[name] = b;
      }
    std::vector<std::vector<arma::uword>> in(this->blocks.size());
    arma::uword offset = 0;
    for (const std::string &name : names)
    {
      const arma::uword size = base[name].n_elem;
      if (!owner.count(name))
        ilike::stop("metric = hierarchical: " + name + " is moved, so it is in one of the metric's blocks.");
      for (arma::uword k = 0; k < size; ++k)
        in[owner[name]].push_back(offset + k);
      where[name] = std::make_pair(offset, size);
      this->shapes[name] = std::make_pair(base[name].n_rows, base[name].n_cols);
      offset += size;
    }
    for (const auto &o : owner)
      if (!where.count(o.first))
        ilike::stop("metric = hierarchical: a block names " + o.first + ", which the move does not move.");
    this->positions.clear();
    this->position.clear();
    this->values.clear();
    for (size_t b = 0; b < this->blocks.size(); ++b)
    {
      const arma::uvec block_positions(in[b]);
      this->positions.push_back(block_positions);
      const arma::uword nb = block_positions.n_elem;
      std::vector<arma::Mat<long long>> block_position;
      std::vector<arma::mat> block_values;
      for (const HierarchicalTerm &term : this->blocks[b].terms)
      {
        arma::Mat<long long> pos(nb, term.features.size(), arma::fill::value(-1));
        arma::mat val(nb, term.features.size(), arma::fill::zeros);
        for (size_t k = 0; k < term.features.size(); ++k)
        {
          const HierarchicalFeature &f = term.features[k];
          if (f.kind == 0)
          {
            val.col(k).fill(f.value);
            continue;
          }
          if (f.kind == 4)
          {
            // (C542) an expression: evaluated at each point (position -1, no value)
            for (const std::string &read : f.reads)
              if (!owner.count(read) || (owner[read] == b))
                ilike::stop("metric = hierarchical: a block's features read the variables of other blocks (" + read + " is not one).");
            continue;
          }
          if (!owner.count(f.variable) || (owner[f.variable] == b))
            ilike::stop("metric = hierarchical: a block's features read the variables of other blocks (" + f.variable + " is not one).");
          const std::pair<arma::uword, arma::uword> &w = where[f.variable];
          if ((f.kind == 3) && (w.second != 1))
            ilike::stop("metric = hierarchical: the feature " + f.variable + " has " + std::to_string(w.second) +
                       " elements; write " + f.variable + "[k], or " + f.variable + "[i] for element i of the block.");
          for (arma::uword i = 0; i < nb; ++i)
          {
            const arma::uword e = (f.kind == 2) ? i : ((f.kind == 1) ? f.element : 0);
            if (e >= w.second)
              ilike::stop("metric = hierarchical: a feature reads element " + std::to_string(e + 1) + " of " + f.variable + ", which has " +
                         std::to_string(w.second) + (f.kind == 2 ? " (with [i], it has one element for each element of the block)." : "."));
            pos(i, k) = (long long)(w.first + e);
          }
        }
        if ((term.phi.n_cols != term.features.size()) || ((term.phi.n_rows != 1) && (term.phi.n_rows != nb)))
          ilike::stop("metric = hierarchical: phi has " + std::to_string(term.phi.n_cols) + " value(s) for " +
                     std::to_string(term.features.size()) + " feature(s).");
        block_position.push_back(pos);
        block_values.push_back(val);
      }
      this->position.push_back(block_position);
      this->values.push_back(block_values);
    }
    this->layout_block = block;
    this->layout_n = offset;
    this->offsets = where;
  }

  // (C542) the moved variables at x, for a feature written as an expression
  Parameters point_at(const arma::colvec &x) const
  {
    Parameters point;
    for (const auto &o : this->offsets)
    {
      const std::pair<arma::uword, arma::uword> &shape = this->shapes.at(o.first);
      point[o.first] = arma::reshape(x.subvec(o.second.first, o.second.first + o.second.second - 1), shape.first, shape.second);
    }
    return point;
  }
  // the value of an expression feature for element i at x, and (if asked) its
  // gradient added, times c, into a vector of x's size
  double expression_feature(const HierarchicalFeature &f, arma::uword i, const arma::colvec &x, arma::colvec *gradient = NULL, double c = 1.0) const
  {
    std::vector<arma::mat> gradients;
    const double value = f.function(this->point_at(x), int(i) + 1, f.reads, gradients);
    if (gradient != NULL)
      for (size_t r = 0; (r < f.reads.size()) && (r < gradients.size()); ++r)
      {
        const std::pair<arma::uword, arma::uword> &o = this->offsets.at(f.reads[r]);
        gradient->subvec(o.first, o.first + o.second - 1) += c*arma::vectorise(gradients[r]);
      }
    return value;
  }

  // phi for element i of block b, row of term t
  double phi_at(size_t b, size_t t, arma::uword i, arma::uword k) const
  {
    const arma::mat &phi = this->blocks[b].terms[t].phi;
    return phi((phi.n_rows == 1) ? 0 : i, k);
  }
  // the value of feature k of term t for element i of block b at x
  double feature_at(size_t b, size_t t, arma::uword i, arma::uword k, const arma::colvec &x) const
  {
    const long long p = this->position[b][t](i, k);
    if ((p < 0) && (this->blocks[b].terms[t].features[k].kind == 4))
      return this->expression_feature(this->blocks[b].terms[t].features[k], i, x); // (C542)
    return (p < 0) ? this->values[b][t](i, k) : x((arma::uword)p);
  }

  // eta_bti for every term (columns) and element (rows) of block b
  arma::mat etas(size_t b, const arma::colvec &x) const
  {
    const arma::uword nb = this->positions[b].n_elem;
    const std::vector<HierarchicalTerm> &terms = this->blocks[b].terms;
    arma::mat eta(nb, terms.size(), arma::fill::zeros);
    for (size_t t = 0; t < terms.size(); ++t)
      for (arma::uword i = 0; i < nb; ++i)
        for (arma::uword k = 0; k < terms[t].phi.n_cols; ++k)
          eta(i, t) += this->phi_at(b, t, i, k)*this->feature_at(b, t, i, k, x);
    return eta;
  }

  // log M_bi (a log-sum-exp over the terms)
  arma::colvec log_masses(size_t b, const arma::colvec &x) const
  {
    arma::mat eta = this->etas(b, x);
    arma::colvec out(eta.n_rows);
    for (arma::uword i = 0; i < eta.n_rows; ++i)
    {
      const double top = eta.row(i).max();
      out(i) = top + std::log(arma::accu(arma::exp(eta.row(i) - top)));
    }
    return out;
  }

  // sum_i c_i grad log M_bi, over the whole vector (zero on block b itself);
  // grad log M_bi = sum_t w_bti grad eta_bti, w_bti = exp(eta_bti) / M_bi
  arma::colvec weighted_gradient(size_t b, const arma::colvec &x, const arma::colvec &c) const
  {
    arma::colvec out(x.n_elem, arma::fill::zeros);
    if (this->blocks[b].constant())
      return out;
    arma::mat eta = this->etas(b, x);
    for (arma::uword i = 0; i < eta.n_rows; ++i)
    {
      const double top = eta.row(i).max();
      arma::rowvec w = arma::exp(eta.row(i) - top);
      w /= arma::accu(w);
      for (size_t t = 0; t < this->blocks[b].terms.size(); ++t)
        for (arma::uword k = 0; k < this->blocks[b].terms[t].phi.n_cols; ++k)
        {
          const long long q = this->position[b][t](i, k);
          if (q >= 0)
            out((arma::uword)q) += c(i)*w(t)*this->phi_at(b, t, i, k);
          else if (this->blocks[b].terms[t].features[k].kind == 4) // (C542) the expression's gradient
            this->expression_feature(this->blocks[b].terms[t].features[k], i, x, &out, c(i)*w(t)*this->phi_at(b, t, i, k));
        }
    }
    return out;
  }

  // -grad H_0 = g - sum_b sum_i grad log M_bi / 2, g = grad log pi
  arma::colvec force(const arma::colvec &x, const arma::colvec &g) const
  {
    arma::colvec out = g;
    // ((C1771) the log masses of the active elements only)
    for (size_t b = 0; b < this->blocks.size(); ++b)
      out -= 0.5*this->weighted_gradient(b, x, this->active_weights(b));
    if (this->inactive.n_elem > 0)
      out.elem(this->inactive).zeros();
    return out;
  }

  // the exact flow of H_b for time h: x_b += h M_b^-1 p_b, and the other
  // blocks' momenta += (h/2) sum_i (p_bi^2 / M_bi) grad log M_bi
  void flow(size_t b, double h, arma::colvec &x, arma::colvec &p) const
  {
    const arma::uvec &positions = this->positions[b];
    const arma::colvec inverse = arma::exp(-this->log_masses(b, x));
    const arma::colvec pb = arma::colvec(p.elem(positions)) % this->active_weights(b); // ((C1771) 0 at inactive elements)
    x.elem(positions) += h*(inverse%pb);
    p += (0.5*h)*this->weighted_gradient(b, x, pb%pb%inverse);
    if (this->inactive.n_elem > 0)
      p.elem(this->inactive).zeros();
  }

  // the order of the flows: the blocks in reverse of the order written
  std::vector<size_t> order() const
  {
    std::vector<size_t> out;
    for (size_t b = this->blocks.size(); b > 0; --b)
      out.push_back(b - 1);
    return out;
  }

  // the flows of one step, between its two half kicks by H_0
  void flows(double eps, arma::colvec &x, arma::colvec &p) const
  {
    const std::vector<size_t> pi = this->order();
    const size_t K = pi.size();
    for (size_t r = 0; r + 1 < K; ++r)
      this->flow(pi[r], 0.5*eps, x, p);
    if (K > 0)
      this->flow(pi[K - 1], eps, x, p);
    for (size_t r = K - 1; r > 0; --r)
      this->flow(pi[r - 1], 0.5*eps, x, p);
  }

  // p ~ N(0, M(x))
  arma::colvec draw_momentum(RandomNumberGenerator &rng, const arma::colvec &x) const
  {
    arma::colvec p = arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(x.n_elem, 1)));
    for (size_t b = 0; b < this->blocks.size(); ++b)
      p.elem(this->positions[b]) %= arma::exp(0.5*this->log_masses(b, x));
    if (this->inactive.n_elem > 0)
      p.elem(this->inactive).zeros(); // (C1771)
    return p;
  }

  // dx/dt = M(x)^-1 p
  arma::colvec velocity(const arma::colvec &x, const arma::colvec &p) const
  {
    arma::colvec v = p;
    for (size_t b = 0; b < this->blocks.size(); ++b)
      v.elem(this->positions[b]) %= arma::exp(-this->log_masses(b, x));
    if (this->inactive.n_elem > 0)
      v.elem(this->inactive).zeros(); // (C1771)
    return v;
  }

  // p' M(x)^-1 p / 2 + log|M(x)| / 2
  double kinetic(const arma::colvec &x, const arma::colvec &p) const
  {
    double out = 0.0;
    for (size_t b = 0; b < this->blocks.size(); ++b)
    {
      const arma::colvec log_m = this->log_masses(b, x);
      const arma::colvec pb = p.elem(this->positions[b]);
      out += 0.5*arma::accu((pb%pb%arma::exp(-log_m) + log_m) % this->active_weights(b)); // ((C1771) the active elements)
    }
    return out;
  }
};

class Particle;

// (C590, RL in dev/algorithms/mcmc-kernels.md) what score_fit needs of a kernel
// that holds a hierarchical metric (hmc and nuts; langevin, as Riemannian
// MALA and SGLD): the metric to adapt and its layout, the block's name, and
// the score at the chain's state on the kernel's scale
class HierarchicalMetricKernel
{
public:
  virtual ~HierarchicalMetricKernel() {}
  virtual bool get_hierarchical() const=0;
  virtual HierarchicalMetric &adapted_hierarchical_metric()=0;
  virtual HierarchicalMetric hierarchical_layout(const Parameters &base) const=0;
  virtual const std::string &metric_block() const=0;
  virtual arma::colvec metric_score(const Particle &current, const Parameters &base, const arma::colvec &x) const=0;
};

}

#endif
