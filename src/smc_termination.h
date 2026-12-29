#ifndef SMCTERMINATION_H
#define SMCTERMINATION_H

#include "linear_algebra.h"

#include <vector>
#include "particles.h"

namespace ilike
{

class SMCTermination
{
  
public:
  
  SMCTermination();
  virtual ~SMCTermination();
  
  SMCTermination(const SMCTermination &another);
  
  void operator=(const SMCTermination &another);
  virtual SMCTermination* duplicate() const=0;
  
  virtual bool terminate(double score)=0;
  
protected:
  
  void make_copy(const SMCTermination &another);
  
};

}

#endif
