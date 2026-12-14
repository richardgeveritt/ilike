#ifndef STACKEDKALMANPREDICTOR_H
#define STACKEDKALMANPREDICTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include "exact_kalman_predictor.h"

namespace ilike
{

// (dev/algorithms/state-space.md ST1) one transition statement of a state
// drawn by several: the rows of the stacked state it draws, the blocks of the
// stacked state its matrix multiplies (in the order of its state = [...]),
// whether each is the new value (given = [...]) or the previous one, and its
// matrix and covariance (numbers, or functions of the parameters)
struct StackedTransitionPart
{
  std::string variable;
  size_t row_start = 0, rows = 0;
  std::vector<size_t> column_starts, column_sizes;
  std::vector<bool> column_new;
  arma::mat matrix, covariance;
  GetMatrixPtr matrix_function = NULL, covariance_function = NULL;
};

// The Kalman filter's prediction for a state drawn by several linear-Gaussian
// statements. Statement j draws s^j_t = M_j s_{t-1} + L_j s_t + e_j,
// e_j ~ N(0, D_j), where L_j holds the columns of the variables it is given
// (drawn before it: L is strictly lower triangular in the statements' order).
// Stacked: s_t = M s_{t-1} + L s_t + e, so s_t = (I - L)^{-1} M s_{t-1} +
// (I - L)^{-1} e: one linear-Gaussian transition with A = (I - L)^{-1} M and
// Q = (I - L)^{-1} D (I - L)^{-T}, which ExactKalmanPredictor then uses.
class StackedKalmanPredictor : public ExactKalmanPredictor
{
public:

  StackedKalmanPredictor();
  StackedKalmanPredictor(const std::vector<StackedTransitionPart> &parts_in, size_t dimension_in);
  virtual ~StackedKalmanPredictor();
  StackedKalmanPredictor(const StackedKalmanPredictor &another);
  void operator=(const StackedKalmanPredictor &another);
  KalmanPredictor* duplicate() const;

  void set_parameters(const Parameters &conditioned_on_parameters_in);

protected:

  void make_copy(const StackedKalmanPredictor &another);
  // A and Q from the parts (at the parameters, when a part is a function)
  void assemble(const Parameters* at, arma::mat &A, arma::mat &Q) const;

  std::vector<StackedTransitionPart> parts;
  size_t dimension = 0;
};

}

#endif
