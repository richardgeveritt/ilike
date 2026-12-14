#ifndef TRANSFORMCOMPONENT_H
#define TRANSFORMCOMPONENT_H

#include <vector>
#include <boost/unordered_map.hpp>
#include "ilike_header.h"

namespace ilike
{

class TransformComponent
{
public:
  
  TransformComponent();
  virtual ~TransformComponent();
  
  TransformComponent(const TransformComponent &another);
  virtual TransformComponent* duplicate() const=0;
  void make_copy(const TransformComponent &another);
  void operator=(const TransformComponent &another);
  
  virtual Parameters transform(const Parameters &input) const=0;
  virtual Parameters inverse_transform(const Parameters &input) const=0;
  virtual arma::mat jacobian(const Parameters &input) const=0;
  virtual arma::mat inverse_jacobian(const Parameters &input) const=0;
  virtual double log_abs_jacobian_determinant(const Parameters &input) const=0;
  virtual double log_abs_inverse_jacobian_determinant(const Parameters &parameters) const=0;
  
  virtual int find_child_index(const std::vector<TransformComponent*> &components) const=0;
  virtual int find_parent_index(const std::vector<TransformComponent*> &components) const=0;
  virtual void set_child(TransformComponent* new_child)=0;
  virtual void set_parent(TransformComponent* new_parent)=0;

  // (dev/algorithms/active-subspaces.md R2a) a component whose map can
  // change (a subspace's basis): a number that changes with it, so that a
  // point cached on its scale is recomputed. Default: never changes.
  virtual size_t version() const { return 0; }
  // whether the inverse needs the whole point on the proposal's scale (a
  // subspace's two blocks), not only the variables a proposal moved
  virtual bool needs_whole_point() const { return false; }
  // a variable that exists only on the proposal's scale: the model variable
  // it is made from (false if variable is a model variable)
  virtual bool model_variable_of(const std::string &variable, std::string &model_variable) const { return false; }
  // the gradient for variable on the proposal's scale from the gradient of
  // its model variable, for a linear component (false: not such a component)
  virtual bool gradient_to_transformed(const std::string &variable, arma::mat &gradient) const { return false; }
  
protected: // Things that can be accessed in this class and subclasses.
  
};
}

#endif
