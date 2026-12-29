#ifndef PARAMETERESTIMATOR_H
#define PARAMETERESTIMATOR_H

#include "linear_algebra.h"

#include <vector>

namespace ilike
{

class ParameterEstimator
{
  
public:
  
  ParameterEstimator();
  virtual ~ParameterEstimator();
  
  ParameterEstimator(const ParameterEstimator &another);
  
  void operator=(const ParameterEstimator &another);
  
protected:
  
  void make_copy(const ParameterEstimator &another);
  
};
}

#endif
