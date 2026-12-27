#ifndef TRANSFORM_H
#define TRANSFORM_H

#include <vector>
#include <boost/unordered_map.hpp>
#include "ilike_header.h"

namespace ilike
{

class TransformComponent;

class Transform
{
public:
  
  Transform();
  
  Transform(TransformPtr transform_in);
  Transform(TransformPtr transform_in,
            TransformPtr inverse_transform_in);
  // from one component (takes ownership): the built-in elementwise transforms (C209)
  Transform(TransformComponent* component_in);
  virtual ~Transform();
  
  Transform(const Transform &another);
  Transform* duplicate() const;
  void make_copy(const Transform &another);
  void operator=(const Transform &another);
  
  Parameters transform(const Parameters &input) const;
  Parameters inverse_transform(const Parameters &input) const;
  arma::mat jacobian(const Parameters &input) const;
  arma::mat inverse_jacobian(const Parameters &input) const;
  double log_abs_jacobian_determinant(const Parameters &input) const;
  double log_abs_inverse_jacobian_determinant(const Parameters &parameters) const;

  // For the built-in elementwise transforms (C209): the gradient of
  // log pi(x(z)) + log|dx/dz| with respect to `variable` (or a stacked name)
  // on the transformed scale, from the gradient on the model's scale
  // (replaced), at the transformed point. FALSE for other transforms.
  bool gradient_to_transformed(const std::string &variable,
                               const Parameters &transformed,
                               arma::mat &gradient) const;
  // (C504) the Hessian of log pi(x(z)) + log|dx/dz| with respect to
  // `variable` (or a stacked name) on the transformed scale, from the
  // gradient and Hessian on the model's scale (stacked; replaced), at the
  // transformed point: H_z = D H_x D + diag(g_x d^2x/dz^2 + d^2/dz^2 log|dx/dz|),
  // D = diag(dx/dz). FALSE unless every part is an elementwise transform of
  // one element at a time (log, lower, upper, logit) or untransformed.
  bool hessian_to_transformed(const std::string &variable,
                              const Parameters &transformed,
                              const arma::colvec &gradient,
                              arma::mat &hessian) const;
  // whether this is a built-in elementwise transform
  bool is_elementwise() const;
  // (R2a) changes when the map does (a subspace's basis)
  size_t version() const;
  bool needs_whole_point() const;
  // (dev/engine.md TL) whether the limits of a variable of this transform read
  // variable (or one of a stacked name's), which couples their elements
  bool limits_read(const std::string &variable) const;
  // the limits of element k of variable at a point on the model's scale, for messages
  std::pair<double, double> limits_at(const std::string &variable, const Parameters &model, size_t k) const;
  // the scale of element k of variable (ElementwiseTransformComponent::scale_at);
  // false when it is not a function of the element alone
  bool scale_at(const std::string &variable, const Parameters &model, size_t k, double &lower, double &upper) const;
  // (R2a) a variable made on the proposal's scale: the model variable it
  // comes from
  bool model_variable_of(const std::string &variable, std::string &model_variable) const;
  
protected: // Things that can be accessed in this class and subclasses.
  
  // stored here
  std::vector<std::unique_ptr<TransformComponent>> components;
  
  // points to one of the components
  TransformComponent* root = nullptr;
  
  // points to one of the components
  TransformComponent* leaf = nullptr;
  
};
}

#endif
