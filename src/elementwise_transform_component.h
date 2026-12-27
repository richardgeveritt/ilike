#ifndef ELEMENTWISETRANSFORMCOMPONENT_H
#define ELEMENTWISETRANSFORMCOMPONENT_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <string>
#include <vector>

#include "transform_component.h"

namespace ilike
{

// Limits that are not numbers (dev/engine.md TL): functions generated from the
// variable's prior, or from the transform as written. The first gives each
// element's limits at a point of the model (-Inf or Inf where it has none), in
// two matrices of the variable's size. The second gives, for each variable
// asked for, the sum over the elements of d_lower dlower/du + d_upper dupper/du
typedef void (*TransformLimitsPtr)(const Parameters &parameters, arma::mat &lower, arma::mat &upper);
typedef void (*TransformLimitsGradientPtr)(const std::vector<std::string> &variables, std::vector<arma::mat> &gradients,
                                           const Parameters &parameters, const arma::mat &d_lower, const arma::mat &d_upper);

struct MovingLimits
{
  TransformLimitsPtr values = NULL;
  TransformLimitsGradientPtr gradient = NULL; // (NULL: not available)
  std::vector<std::string> reads;             // the parameters the limits read (empty: they are data)
};

// The built-in constraining transforms (dev/plan.md 3.18 H2, C209), applied
// element by element to named variables (the others are unchanged):
// - log:          z = log(x)                    x > 0
// - lower(a):     z = log(x - a)                x > a
// - upper(b):     z = log(b - x)                x < b
// - logit(a, b):  z = logit((x - a)/(b - a))    a < x < b
// The Jacobian is diagonal, so a gradient on the model's scale gives the
// gradient on the transformed scale exactly (gradient_to_transformed).
// And three applied to a whole variable (C232), as Stan's:
// - simplex:  K probabilities summing to 1 <- K - 1 values by stick-breaking,
//             y_k = logit^-1(z_k - log(K - k)), x_k = y_k (1 - sum_{j<k} x_j)
// - cov:      a p x p positive definite matrix <- p(p + 1)/2 values: its
//             Cholesky factor L, log on the diagonal (column by column)
// - corr:     a p x p correlation matrix <- p(p - 1)/2 values: canonical
//             partial correlations tanh(z) (column by column), turned into a
//             Cholesky factor (Stan's read_corr_L)
// - simplex_rows: (C3160) an R x K matrix, each row K probabilities <- R x (K - 1)
//             values, each row as simplex; K is in `lower`. Its gradient's chain
//             rule is in closed form.
// - ordered(a, b): (C2790) K increasing values <- K values, z_1 = x_1 (log(x_1 - a)
//             with a lower limit a), z_k = log(x_k - x_{k-1}); with an upper
//             limit b, the same for y = -log(b - x) or logit((x - a)/(b - a)).
//             Its gradient's chain rule is in closed form.
// Their log |dx/dz| are Stan's (with respect to the free elements: the first
// K - 1 probabilities; the lower triangle; the strict lower triangle). Their
// gradient's chain rule uses dx/dz and the gradient of log |dx/dz| by
// central differences (which affects only the efficiency of gradient-based
// moves: their exactness rests on the density, not on the gradient).
// With moving limits (TL) an element is on the logit, lower, upper or identity
// scale of its own limits at the point. The variables are then taken in an order
// in which each comes after those its limits read, so the Jacobian is triangular
// and its determinant is still the product of the elements' dx/dz. A gradient
// in several variables at once is taken back through the limits too
// (gradients_to_transformed).
// jacobian()/inverse_jacobian() are the diagonal matrices over the transformed
// variables' elements, in the order of the specification.
class ElementwiseTransformComponent : public TransformComponent
{
public:

  enum class Kind { log, lower, upper, logit, simplex, cov, corr, ordered, simplex_rows };

  struct Spec
  {
    std::string variable;
    Kind kind;
    double lower;
    double upper;
    std::shared_ptr<const MovingLimits> moving = NULL; // (NULL: lower and upper are the limits)
  };

  ElementwiseTransformComponent();
  ElementwiseTransformComponent(const std::vector<Spec> &specs_in);
  virtual ~ElementwiseTransformComponent();

  ElementwiseTransformComponent(const ElementwiseTransformComponent &another);
  TransformComponent* duplicate() const;

  Parameters transform(const Parameters &input) const;
  Parameters inverse_transform(const Parameters &input) const;
  arma::mat jacobian(const Parameters &input) const;
  arma::mat inverse_jacobian(const Parameters &input) const;
  // log |dz/dx| at x (input on the model's scale)
  double log_abs_jacobian_determinant(const Parameters &input) const;
  // log |dx/dz| at z (parameters on the transformed scale)
  double log_abs_inverse_jacobian_determinant(const Parameters &parameters) const;

  int find_child_index(const std::vector<TransformComponent*> &components) const;
  int find_parent_index(const std::vector<TransformComponent*> &components) const;
  void set_child(TransformComponent* new_child);
  void set_parent(TransformComponent* new_parent);

  // the gradient of log pi(x(z)) + log |dx/dz| with respect to `variable` on
  // the transformed scale, from the gradient of log pi with respect to x
  // (`gradient`, replaced), at the transformed point `transformed`
  void gradient_to_transformed(const std::string &variable,
                               const Parameters &transformed,
                               arma::mat &gradient) const;

  // whether the limits of some variable here read one of names
  bool limits_read(const std::vector<std::string> &names) const;
  // the same as gradient_to_transformed for several variables together (their
  // parts on the model's scale, each replaced), when the limits of one read
  // another: what the target loses or gains by a limit moving is added to the
  // gradient of the variable it reads
  void gradients_to_transformed(const std::vector<std::string> &names, const Parameters &transformed,
                                std::vector<arma::mat> &gradients) const;
  bool needs_whole_point() const { return this->any_moving; }
  // the limits of variable's element k at a point on the model's scale
  std::pair<double, double> limits_at(const std::string &variable, const Parameters &model, arma::uword k) const;

  // the scale of variable's element k at a point on the model's scale, given by
  // its limits: log(x - lower), log(upper - x), logit, or x itself when neither
  // is finite. False for the kinds of a whole variable (simplex, cov, ...)
  bool scale_at(const std::string &variable, const Parameters &model, arma::uword k, double &lower, double &upper) const;

  // (C504) per element of `variable` at the transformed point z: dx/dz, d^2x/dz^2
  // and d^2/dz^2 log |dx/dz| (identity elements: 1, 0, 0); false for the
  // whole-variable kinds (simplex, cov, corr), whose second order is not written
  bool second_order(const std::string &variable, const Parameters &transformed, arma::colvec &dx, arma::colvec &d2x,
                    arma::colvec &d2_log) const;

  const std::vector<Spec> &get_specs() const { return this->specs; }
  // the number of elements of `variable` on the model's scale, from its
  // number on the transformed scale (they differ for simplex, cov, corr)
  arma::uword model_size(const std::string &variable, arma::uword transformed_size) const;

private:

  const Spec* find(const std::string &variable) const;
  static double forward(const Spec &spec, double x);
  static double backward(const Spec &spec, double z);
  static double log_dx_dz(const Spec &spec, double z);       // log |dx/dz|
  static double dx_dz(const Spec &spec, double z);
  static double d_log_dx_dz(const Spec &spec, double z);     // d/dz log |dx/dz|
  static double d2x_dz2(const Spec &spec, double z);         // (C504)
  static double d2_log_dx_dz(const Spec &spec, double z);    // (C504) d^2/dz^2 log |dx/dz|
  static bool whole(Kind kind) { return (kind == Kind::simplex) || (kind == Kind::cov) || (kind == Kind::corr) || (kind == Kind::ordered) || (kind == Kind::simplex_rows); }
  static arma::colvec whole_forward(const Spec &spec, const arma::mat &x);
  static arma::mat whole_backward(const Spec &spec, const arma::colvec &z);
  static double whole_log_dx_dz(const Spec &spec, const arma::colvec &z);
  static arma::colvec simplex_rows_gradient(const Spec &spec, const arma::colvec &z, const arma::colvec &gradient); // (C3160)
  static Spec one_simplex_row(const Spec &spec, arma::uword K);
  static arma::colvec ordered_gradient(const Spec &spec, const arma::colvec &z, const arma::colvec &gradient); // (C2790)

  // (TL) a variable's limits at a point of the model, and its element k's own
  // scale from them; false if the limits have crossed (the density is 0 there)
  struct Limits { arma::mat lower, upper; };
  static Limits limits_of(const Spec &spec, const Parameters &model, const arma::mat &shape);
  static bool element_scale(const Limits &limits, arma::uword k, Spec &one, bool &identity);

  std::vector<Spec> specs;
  bool any_moving = false;
};

}

#endif
