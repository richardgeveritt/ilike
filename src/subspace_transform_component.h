#ifndef SUBSPACETRANSFORMCOMPONENT_H
#define SUBSPACETRANSFORMCOMPONENT_H

#include <memory>
#include <string>
#include "transform_component.h"
#include "subspace_basis.h"

namespace ilike
{

// (dev/algorithms/active-subspaces.md R2a, route V) The scale of a move on a
// block of an active subspace: theta is replaced by its coordinates in the
// shared basis, s_active = A'(theta - c) and s_inactive = B'(theta - c), two
// variables that exist only on the proposal's scale; the inverse is
// theta = c + A s_active + B s_inactive. The map is linear and orthonormal
// (Jacobian 1). A proposal moves one of the two variables as it moves any
// variable; gradients are taken for theta and mapped (A' or B' times the
// gradient). The basis may change between SMC steps (version()).
class SubspaceTransformComponent : public TransformComponent
{
public:

  // block "active" (AS8): theta kept on the proposal's scale beside
  // s_active alone, and a move of s_active from a to a' shifts theta by
  // A (a' - a), O(dk); otherwise both blocks' coordinates (O(d^2))
  SubspaceTransformComponent(std::shared_ptr<SubspaceBasis> basis_in, const std::string &block_in = "");
  virtual ~SubspaceTransformComponent();
  SubspaceTransformComponent(const SubspaceTransformComponent &another);
  TransformComponent* duplicate() const;

  Parameters transform(const Parameters &input) const;
  Parameters inverse_transform(const Parameters &input) const;
  arma::mat jacobian(const Parameters &input) const;
  arma::mat inverse_jacobian(const Parameters &input) const;
  double log_abs_jacobian_determinant(const Parameters &input) const;
  double log_abs_inverse_jacobian_determinant(const Parameters &parameters) const;
  int find_child_index(const std::vector<TransformComponent*> &components) const;
  int find_parent_index(const std::vector<TransformComponent*> &components) const;
  void set_child(TransformComponent* new_child);
  void set_parent(TransformComponent* new_parent);

  size_t version() const;
  bool needs_whole_point() const { return true; }
  bool model_variable_of(const std::string &variable, std::string &model_variable) const;
  bool gradient_to_transformed(const std::string &variable, arma::mat &gradient) const;

  const SubspaceBasis* get_basis() const { return this->basis.get(); }

private:

  std::shared_ptr<SubspaceBasis> basis;
  bool active_only = false;
};

}

#endif
