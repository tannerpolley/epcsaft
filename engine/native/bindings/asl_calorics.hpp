#pragma once

#include "properties/helmholtz_model.hpp"

#include <array>
#include <utility>

namespace epcsaft::bindings {

// Independent selector space for epcsaft_pressure_caloric, in pressure-action order.
inline constexpr std::array caloric_rows{
    std::pair{"molar_entropy", PropertyObservable::TotalEntropy},
    std::pair{"isobaric_heat_capacity", PropertyObservable::TotalIsobaricHeatCapacity},
    std::pair{"isochoric_heat_capacity", PropertyObservable::TotalIsochoricHeatCapacity},
    std::pair{"molar_gibbs", PropertyObservable::TotalGibbs},
};

}  // namespace epcsaft::bindings
