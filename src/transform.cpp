// Include the class definition.
#include "transform.h"
#include "hooks.h"
#include "elementwise_transform_component.h"
#include "transform_component.h"
#include "custom_transform_component.h"
#include "custom_leafroot_transform_component.h"

namespace ilike
{
// Include other class definitions that are needed.

// Public functions //

// Default constructor and destructor.

// Comment about function.
Transform::Transform()
{
  // Set all the pointers owned by this class to be something (possibly NULL).
}

Transform::Transform(TransformPtr transform_in)
{
  this->components.emplace_back(new CustomLeafRootTransformComponent(transform_in));
  this->root = this->components.begin()->get();
  this->leaf = this->components.begin()->get();
}

Transform::Transform(TransformPtr transform_in,
                     TransformPtr inverse_transform_in)
{
  this->components.emplace_back(new CustomLeafRootTransformComponent(transform_in,
                                                                  inverse_transform_in));
  this->root = this->components.begin()->get();
  this->leaf = this->components.begin()->get();
}

Transform::Transform(TransformComponent* component_in)
{
  this->components.emplace_back(component_in);
  this->root = this->components.begin()->get();
  this->leaf = this->components.begin()->get();
}

bool Transform::is_elementwise() const
{
  return (this->components.size() == 1) &&
         (dynamic_cast<const ElementwiseTransformComponent*>(this->root) != NULL);
}

bool Transform::needs_whole_point() const
{
  return (this->root != NULL) && this->root->needs_whole_point();
}

bool Transform::limits_read(const std::string &variable) const
{
  const ElementwiseTransformComponent* elementwise = this->is_elementwise() ? dynamic_cast<const ElementwiseTransformComponent*>(this->root) : NULL;
  return (elementwise != NULL) && elementwise->needs_whole_point() && elementwise->limits_read(split_stacked_name(variable));
}

std::pair<double, double> Transform::limits_at(const std::string &variable, const Parameters &model, size_t k) const
{
  if (!this->is_elementwise())
    ilike::stop("The limits of " + variable + " are not known.");
  return dynamic_cast<const ElementwiseTransformComponent*>(this->root)->limits_at(variable, model, k);
}

bool Transform::scale_at(const std::string &variable, const Parameters &model, size_t k, double &lower, double &upper) const
{
  return this->is_elementwise() && dynamic_cast<const ElementwiseTransformComponent*>(this->root)->scale_at(variable, model, k, lower, upper);
}

size_t Transform::version() const
{
  return (this->root != NULL) ? this->root->version() : 0;
}

bool Transform::model_variable_of(const std::string &variable, std::string &model_variable) const
{
  return (this->root != NULL) && this->root->model_variable_of(variable, model_variable);
}

bool Transform::gradient_to_transformed(const std::string &variable,
                                        const Parameters &transformed,
                                        arma::mat &gradient) const
{
  // (R2a) a linear component (a subspace's coordinates)
  if ((this->components.size() == 1) && (this->root != NULL) && this->root->gradient_to_transformed(variable, gradient))
    return true;
  if (!this->is_elementwise())
    return false;
  const ElementwiseTransformComponent* elementwise = dynamic_cast<const ElementwiseTransformComponent*>(this->root);
  if (!is_stacked_name(variable))
  {
    // (TL) in the same transform, so moved by the same kernel
    if (this->limits_read(variable))
      ilike::stop("transform: the limits of another variable of this move read " + variable + ", so its gradient needs both together: "
                 "move them as one, e.g. nuts([a, b]) or langevin([a, b], ...).");
    elementwise->gradient_to_transformed(variable, transformed, gradient);
    return true;
  }
  // a stacked name: each variable's part of the stacked gradient (on the
  // model's scale; a part's size on the transformed scale may differ, C232)
  arma::colvec stacked = arma::vectorise(gradient);
  std::vector<double> output;
  const bool coupled = this->limits_read(variable); // (TL)
  std::vector<arma::mat> parts;
  arma::uword offset = 0;
  for (const std::string &name : split_stacked_name(variable))
  {
    const arma::mat* z = transformed.find_vector(name);
    if (z == NULL)
      ilike::stop("The transform of " + stacked_display_name(variable) + " does not match its gradient.");
    arma::uword size = elementwise->model_size(name, z->n_elem);
    if (offset + size > stacked.n_elem)
      ilike::stop("The transform of " + stacked_display_name(variable) + " does not match its gradient.");
    if (size > 0)
    {
      arma::mat part = stacked.subvec(offset, offset + size - 1);
      if (!coupled)
      {
        elementwise->gradient_to_transformed(name, transformed, part);
        output.insert(output.end(), part.begin(), part.end());
      }
      else
        parts.push_back(part);
    }
    else if (coupled)
      parts.push_back(arma::mat());
    offset += size;
  }
  if (coupled)
  {
    elementwise->gradients_to_transformed(split_stacked_name(variable), transformed, parts);
    for (const arma::mat &part : parts)
      output.insert(output.end(), part.begin(), part.end());
  }
  gradient = arma::colvec(output);
  return true;
}

bool Transform::hessian_to_transformed(const std::string &variable,
                                       const Parameters &transformed,
                                       const arma::colvec &gradient,
                                       arma::mat &hessian) const
{
  if (!this->is_elementwise())
    return false;
  if (this->limits_read(variable)) // (TL: dx/dz is then not diagonal)
    return false;
  const ElementwiseTransformComponent* elementwise = dynamic_cast<const ElementwiseTransformComponent*>(this->root);
  std::vector<double> dx, c;
  for (const std::string &name : split_stacked_name(variable))
  {
    arma::colvec a, d2x, d2_log;
    if (!elementwise->second_order(name, transformed, a, d2x, d2_log))
      return false;
    for (arma::uword k = 0; k < a.n_elem; ++k)
    {
      dx.push_back(a[k]);
      c.push_back(gradient[dx.size() - 1]*d2x[k] + d2_log[k]);
    }
  }
  if ((dx.size() != hessian.n_rows) || (dx.size() != gradient.n_elem))
    ilike::stop("The transform of " + stacked_display_name(variable) + " does not match its Hessian.");
  arma::colvec D(dx);
  hessian = arma::diagmat(D)*hessian*arma::diagmat(D) + arma::diagmat(arma::colvec(c));
  return true;
}

// Comment about function.
Transform::~Transform()
{
  // Delete all the pointers owned by this class.
  
  for (auto i=this->components.begin();
       i!=this->components.end();
       ++i)
  {
    if (*i!=NULL)
      (*i).reset();
  }
  
}

// Other constuctors.

// Everything you need to copy the class.

// The copy constructor.
Transform::Transform(const Transform &another)
{
  this->make_copy(another);
}

// Returns a pointer to a base class of type Transform.
Transform* Transform::duplicate() const
{
  return new Transform(*this);
}

// Copy all the members of the class.
void Transform::make_copy(const Transform &another)
{
  // Copy all members, duplicating the memory where appropriate.
  
  this->components.resize(0);
  this->components.reserve(another.components.size());
  
  std::vector<int> child_indices;
  child_indices.reserve(another.components.size());
  
  std::vector<int> parent_indices;
  parent_indices.reserve(another.components.size());

  // the components' own lookup functions take plain (non-owning) pointers
  std::vector<TransformComponent*> another_components;
  another_components.reserve(another.components.size());
  for (const auto &component : another.components)
    another_components.push_back(component.get());
  
  for (size_t i=0;
       i<another.components.size();
       ++i)
  {
    if (another.components[i]!=NULL)
      this->components.emplace_back(another.components[i]->duplicate());
    else
      this->components.emplace_back();
    
    child_indices.push_back(another.components[i]->find_child_index(another_components));
    parent_indices.push_back(another.components[i]->find_parent_index(another_components));
    
    if (another.components[i].get()==another.root)
      this->root = this->components.back().get();
    
    if (another.components[i].get()==another.leaf)
      this->leaf = this->components.back().get();
  }
  
  for (size_t i=0;
       i<another.components.size();
       ++i)
  {
    if (child_indices[i]>=0)
      this->components[i]->set_child(this->components[child_indices[i]].get());
    
    if (parent_indices[i]>=0)
      this->components[i]->set_parent(this->components[parent_indices[i]].get());
  }
}

// The = operator.
void Transform::operator=(const Transform &another)
{
  if(this==&another)//a==a
    return;
  
  for (auto i=this->components.begin();
       i!=this->components.end();
       ++i)
  {
    if (*i!=NULL)
      (*i).reset();
  }
  this->components.clear();
  
  this->make_copy(another);
}

Parameters Transform::transform(const Parameters &input) const
{
  return this->root->transform(input);
}

Parameters Transform::inverse_transform(const Parameters &input) const
{
  return this->leaf->inverse_transform(input);
}

arma::mat Transform::jacobian(const Parameters &input) const
{
  return this->root->jacobian(input);
}

arma::mat Transform::inverse_jacobian(const Parameters &input) const
{
  return this->leaf->jacobian(input);
}

double Transform::log_abs_jacobian_determinant(const Parameters &input) const
{
  return this->root->log_abs_jacobian_determinant(input);
}

double Transform::log_abs_inverse_jacobian_determinant(const Parameters &input) const
{
  return this->leaf->log_abs_inverse_jacobian_determinant(input);
}
}
