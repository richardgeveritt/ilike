#include "stacked_kalman_predictor.h"
#include "hooks.h"
#include "utils.h"

namespace ilike
{

static bool same_stacked_matrix(const arma::mat &a, const arma::mat &b)
{
  return (a.n_rows == b.n_rows) && (a.n_cols == b.n_cols) &&
    std::equal(a.memptr(), a.memptr() + a.n_elem, b.memptr());
}

StackedKalmanPredictor::StackedKalmanPredictor()
:ExactKalmanPredictor()
{
}

StackedKalmanPredictor::StackedKalmanPredictor(const std::vector<StackedTransitionPart> &parts_in, size_t dimension_in)
:ExactKalmanPredictor()
{
  this->parts = parts_in;
  this->dimension = dimension_in;
  this->set_using_parameters = false;
  for (const StackedTransitionPart &part : this->parts)
    if ((part.matrix_function != NULL) || (part.covariance_function != NULL))
      this->set_using_parameters = true;
  // (numbers only: A and Q once)
  if (!this->set_using_parameters)
    this->assemble(NULL, this->transition_matrix, this->process_noise);
}

StackedKalmanPredictor::~StackedKalmanPredictor()
{
}

StackedKalmanPredictor::StackedKalmanPredictor(const StackedKalmanPredictor &another)
:ExactKalmanPredictor(another)
{
  this->make_copy(another);
}

void StackedKalmanPredictor::operator=(const StackedKalmanPredictor &another)
{
  if (this == &another)
    return;
  ExactKalmanPredictor::operator=(another);
  this->make_copy(another);
}

KalmanPredictor* StackedKalmanPredictor::duplicate() const
{
  return new StackedKalmanPredictor(*this);
}

void StackedKalmanPredictor::make_copy(const StackedKalmanPredictor &another)
{
  this->parts = another.parts;
  this->dimension = another.dimension;
}

void StackedKalmanPredictor::assemble(const Parameters* at, arma::mat &A, arma::mat &Q) const
{
  const size_t n = this->dimension;
  arma::mat M(n, n, arma::fill::zeros), L(n, n, arma::fill::zeros), D(n, n, arma::fill::zeros);
  for (const StackedTransitionPart &part : this->parts)
  {
    const arma::mat matrix = (part.matrix_function != NULL) ? part.matrix_function(*at) : part.matrix;
    const arma::mat covariance = (part.covariance_function != NULL) ? part.covariance_function(*at) : part.covariance;
    size_t columns = 0;
    for (size_t size : part.column_sizes)
      columns += size;
    if ((matrix.n_rows != part.rows) || (matrix.n_cols != columns))
      ilike::stop("kf: transition " + part.variable + ": its matrix is " + std::to_string(matrix.n_rows) + " x " +
                 std::to_string(matrix.n_cols) + "; it should be " + std::to_string(part.rows) + " x " + std::to_string(columns) +
                 " (the size of " + part.variable + " by the size of the variables in its state = [...]).");
    if ((covariance.n_rows != part.rows) || (covariance.n_cols != part.rows))
      ilike::stop("kf: transition " + part.variable + ": its covariance should be " + std::to_string(part.rows) + " x " +
                 std::to_string(part.rows) + ".");
    size_t column = 0;
    for (size_t k = 0; k < part.column_starts.size(); ++k)
    {
      arma::mat &target = part.column_new[k] ? L : M;
      target.submat(part.row_start, part.column_starts[k], part.row_start + part.rows - 1, part.column_starts[k] + part.column_sizes[k] - 1) +=
        matrix.cols(column, column + part.column_sizes[k] - 1);
      column += part.column_sizes[k];
    }
    D.submat(part.row_start, part.row_start, part.row_start + part.rows - 1, part.row_start + part.rows - 1) = covariance;
  }
  // (I - L) is unit lower triangular in the statements' order
  arma::mat B = arma::eye(n, n) - L;
  A = arma::solve(arma::trimatl(B), M);
  arma::mat X = arma::solve(arma::trimatl(B), D);
  Q = arma::solve(arma::trimatl(B), X.t()).t();
  Q = 0.5*(Q + Q.t());
}

void StackedKalmanPredictor::set_parameters(const Parameters &conditioned_on_parameters_in)
{
  if (!this->set_using_parameters)
    return;
  arma::mat A, Q;
  this->assemble(&conditioned_on_parameters_in, A, Q);
  if (this->tracks_matrix_changes)
    this->changed_at_last_set = !same_stacked_matrix(A, this->transition_matrix) || !same_stacked_matrix(Q, this->process_noise);
  this->transition_matrix = std::move(A);
  this->process_noise = std::move(Q);
}

}
