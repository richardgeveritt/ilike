#ifndef AUGMENTEDMEASUREMENTTRANSFORMCOMPONENT_H
#define AUGMENTEDMEASUREMENTTRANSFORMCOMPONENT_H

#include <string>
#include <vector>
#include "custom_leafroot_transform_component.h"

namespace ilike
{
// (dev/algorithms/kalman.md MK) The measurement function of MFDS with known
// noise: from the ensemble's point u, the data's mean G(T(u)) (T the map to the
// model's parameters; NULL: u itself) together with u's own variables, which
// the prior mean observes. It has no inverse.
class AugmentedMeasurementTransformComponent : public CustomLeafRootTransformComponent
{
public:
  AugmentedMeasurementTransformComponent(TransformPtr mean_in,
                                         TransformPtr to_model_in,
                                         const std::vector<std::string> &state_variables_in);
  AugmentedMeasurementTransformComponent* duplicate() const;
  Parameters transform(const Parameters &input) const;

protected:
  TransformPtr to_model;
  std::vector<std::string> state_variables;
};
}

#endif
