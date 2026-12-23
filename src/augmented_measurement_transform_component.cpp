#include "augmented_measurement_transform_component.h"

namespace ilike
{
AugmentedMeasurementTransformComponent::AugmentedMeasurementTransformComponent(TransformPtr mean_in,
                                                                               TransformPtr to_model_in,
                                                                               const std::vector<std::string> &state_variables_in)
:CustomLeafRootTransformComponent(mean_in, NULL), to_model(to_model_in), state_variables(state_variables_in)
{
}

AugmentedMeasurementTransformComponent* AugmentedMeasurementTransformComponent::duplicate() const
{
  return new AugmentedMeasurementTransformComponent(*this);
}

Parameters AugmentedMeasurementTransformComponent::transform(const Parameters &input) const
{
  Parameters output = this->transform_function((this->to_model == NULL) ? input : this->to_model(input));
  for (const std::string &name : this->state_variables)
    output[name] = input[name];
  return output;
}
}
