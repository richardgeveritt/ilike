//
//  packing_instructions.h
//  ilike_cpp
//
//  Created by Richard Everitt on 21/02/2023.
//

#ifndef packing_instructions_h
#define packing_instructions_h

#include "parameters.h"

namespace ilike
{

class PackingInstructions
{
public:
  
  PackingInstructions();
  virtual ~PackingInstructions();
  
  PackingInstructions(const PackingInstructions &another);
  PackingInstructions& operator=(const PackingInstructions &another);
  void make_copy(const PackingInstructions &another);
  
  void set_info(const Parameters &parameters,
                const std::vector<std::string> &variables);
  
  std::vector<std::string> states_names;
  std::vector<std::pair<size_t,size_t>> states_start_and_end;
  // (C2560) each variable's rows and columns: a variable read back from the
  // packed values has the shape it was packed with (a model may read
  // x[i, j]); before, every variable came back as a column
  std::vector<std::pair<size_t,size_t>> states_shapes;
  // the j-th variable, from the packed values of all of them
  arma::mat state(size_t j, const arma::colvec &packed) const;
};
}

#endif /* packing_instructions_h */
