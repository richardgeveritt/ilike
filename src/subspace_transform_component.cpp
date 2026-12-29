#include "subspace_transform_component.h"
#include "hooks.h"

namespace ilike
{

SubspaceTransformComponent::SubspaceTransformComponent(std::shared_ptr<SubspaceBasis> basis_in, const std::string &block_in)
  : basis(basis_in), active_only(block_in == "active")
{
}

SubspaceTransformComponent::~SubspaceTransformComponent()
{
}

// (copies share the basis: one estimate for every copy of the move)
SubspaceTransformComponent::SubspaceTransformComponent(const SubspaceTransformComponent &another)
  : TransformComponent(another), basis(another.basis), active_only(another.active_only)
{
}

TransformComponent* SubspaceTransformComponent::duplicate() const
{
  return new SubspaceTransformComponent(*this);
}

static void check_estimated(const SubspaceBasis &basis)
{
  if (!basis.is_estimated())
    ilike::stop("subspace " + basis.get_name() + ": a move on the subspace ran before the subspace was estimated "
               "(moves on a subspace are for the moves of an SMC algorithm, or of MCMC with estimate = prior).");
}

Parameters SubspaceTransformComponent::transform(const Parameters &input) const
{
  check_estimated(*this->basis);
  const std::string &theta = this->basis->get_variable();
  const arma::mat* value = input.find_vector(theta);
  if (value == NULL)
    ilike::stop("subspace " + this->basis->get_name() + ": no " + theta + " in the parameters.");
  Parameters output = input;
  // (AS8) the active block alone: theta stays, beside a = A'(theta - c)
  // (for a points variable, of the first row: the rows share it)
  if (this->active_only)
  {
    arma::colvec x = (this->basis->points() > 0) ? arma::colvec(value->row(0).t()) : arma::vectorise(*value);
    output.overwrite_variable(this->basis->block_variable("active"), arma::mat(this->basis->block_matrix("active").t()*(x - this->basis->get_centre())));
    return output;
  }
  output.erase_variable(theta);
  // (AS7) a points variable T: a = A'(T_1 - c), common to the rows; P_n =
  // B'(T_n - c), one row per point
  if (this->basis->points() > 0)
  {
    const arma::mat centred = value->each_row() - this->basis->get_centre().t();
    output.overwrite_variable(this->basis->block_variable("active"), arma::mat(this->basis->block_matrix("active").t()*centred.row(0).t()));
    output.overwrite_variable(this->basis->block_variable("inactive"), arma::mat(centred*this->basis->block_matrix("inactive")));
    return output;
  }
  arma::colvec x = arma::vectorise(*value) - this->basis->get_centre();
  output.overwrite_variable(this->basis->block_variable("active"), arma::mat(this->basis->block_matrix("active").t()*x));
  output.overwrite_variable(this->basis->block_variable("inactive"), arma::mat(this->basis->block_matrix("inactive").t()*x));
  return output;
}

Parameters SubspaceTransformComponent::inverse_transform(const Parameters &input) const
{
  check_estimated(*this->basis);
  const std::string active = this->basis->block_variable("active");
  const std::string inactive = this->basis->block_variable("inactive");
  const arma::mat* a = input.find_vector(active);
  const arma::mat* i = input.find_vector(inactive);
  // (AS8) the active block alone: theta + A (a' - a), a theta's own
  // coordinates (every row of a points variable shifted alike)
  if (this->active_only)
  {
    const arma::mat* theta = input.find_vector(this->basis->get_variable());
    if ((a == NULL) || (theta == NULL))
      return input;
    const arma::mat &A = this->basis->block_matrix("active");
    arma::colvec x = (this->basis->points() > 0) ? arma::colvec(theta->row(0).t()) : arma::vectorise(*theta);
    arma::colvec shift = A*(arma::vectorise(*a) - A.t()*(x - this->basis->get_centre()));
    arma::mat moved = *theta;
    if (this->basis->points() > 0)
      moved.each_row() += shift.t();
    else
      moved += arma::reshape(arma::mat(shift), moved.n_rows, moved.n_cols);
    Parameters output = input;
    output.erase_variable(active);
    // (a new matrix: the input's theta may be shared with a particle)
    output.erase_variable(this->basis->get_variable());
    output.overwrite_variable(this->basis->get_variable(), moved);
    return output;
  }
  if ((a == NULL) || (i == NULL))
    return input;
  if (this->basis->points() > 0)
  {
    // T_n = c + A a + B P_n
    arma::rowvec common = (this->basis->get_centre() + this->basis->block_matrix("active")*arma::vectorise(*a)).t();
    arma::mat T = (*i)*this->basis->block_matrix("inactive").t();
    T.each_row() += common;
    Parameters output = input;
    output.erase_variable(active);
    output.erase_variable(inactive);
    output.erase_variable(this->basis->get_variable());
    output.overwrite_variable(this->basis->get_variable(), T);
    return output;
  }
  arma::colvec x = this->basis->get_centre() + this->basis->block_matrix("active")*arma::vectorise(*a) +
                   this->basis->block_matrix("inactive")*arma::vectorise(*i);
  Parameters output = input;
  output.erase_variable(active);
  output.erase_variable(inactive);
  // (a new matrix: the input's theta, if any, may be shared with a particle)
  output.erase_variable(this->basis->get_variable());
  output.overwrite_variable(this->basis->get_variable(), arma::reshape(arma::mat(x), this->basis->theta_rows(), this->basis->theta_cols()));
  return output;
}

arma::mat SubspaceTransformComponent::jacobian(const Parameters &input) const
{
  // theta's derivative in its coordinates [A, B]: orthonormal
  return arma::join_rows(this->basis->block_matrix("active"), this->basis->block_matrix("inactive"));
}

arma::mat SubspaceTransformComponent::inverse_jacobian(const Parameters &input) const
{
  return this->jacobian(input).t();
}

double SubspaceTransformComponent::log_abs_jacobian_determinant(const Parameters &input) const
{
  return 0.0;
}

double SubspaceTransformComponent::log_abs_inverse_jacobian_determinant(const Parameters &parameters) const
{
  return 0.0;
}

int SubspaceTransformComponent::find_child_index(const std::vector<TransformComponent*> &components) const
{
  return -1;
}

int SubspaceTransformComponent::find_parent_index(const std::vector<TransformComponent*> &components) const
{
  return -1;
}

void SubspaceTransformComponent::set_child(TransformComponent* new_child)
{
}

void SubspaceTransformComponent::set_parent(TransformComponent* new_parent)
{
}

size_t SubspaceTransformComponent::version() const
{
  return this->basis->get_version();
}

bool SubspaceTransformComponent::model_variable_of(const std::string &variable, std::string &model_variable) const
{
  if ((variable == this->basis->block_variable("active")) || (variable == this->basis->block_variable("inactive")))
  {
    model_variable = this->basis->get_variable();
    return true;
  }
  return false;
}

// the gradient in theta (on the model's scale) to the gradient in the block's
// coordinates: Q' times it (the log Jacobian is 0)
bool SubspaceTransformComponent::gradient_to_transformed(const std::string &variable, arma::mat &gradient) const
{
  const std::string block = (variable == this->basis->block_variable("active")) ? "active"
                          : (variable == this->basis->block_variable("inactive")) ? "inactive" : "";
  if (block.empty())
    return false;
  if (this->basis->points() > 0)
  {
    // the gradient in T (N x d): for a, A' times the sum of the rows'; for P,
    // each row's times B (a stacked gradient, as HMC gives it, reshaped)
    const arma::uword N = this->basis->points(), d = this->basis->block_matrix("active").n_rows;
    if ((gradient.n_cols == 1) && (gradient.n_elem == N*d))
      gradient = arma::reshape(gradient, N, d);
    if (block == "active")
      gradient = this->basis->block_matrix("active").t()*arma::sum(gradient, 0).t();
    else
      gradient = gradient*this->basis->block_matrix("inactive");
    return true;
  }
  gradient = this->basis->block_matrix(block).t()*arma::vectorise(gradient);
  return true;
}

}
