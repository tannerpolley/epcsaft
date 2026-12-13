#pragma once
#include "equilibrium/continuation.hpp"

namespace epcsaft::equilibrium {

using CurvePair = std::array<double, 2>;
struct CharacteristicRequest final {
    CharacteristicCurve curve;
    std::vector<double> composition;
    CurvePair scales, lower, upper, start, end; // (K, mol/m³). start == end declares a seed.
    CurvePair direction;                        // orientation in scaled coordinates
    ContinuationOptions options;
    double tolerance = policy::EQUILIBRIUM_ROW_RESIDUAL.value;
};

struct CharacteristicPoint final {
    double temperature, molar_density;
    CharacteristicLevel level;
    double projected_error;
};

enum class CharacteristicCause {
    Bound,
    MechanicalLimit,
    Unstable,
    Singular,
    NonIsolated,
    NoBracket,
    Transversality,
    Domain,
    Evaluation,
    Resolution,
    StepBudget
};
using CurveBracket = std::array<CharacteristicPoint, 2>;
struct CharacteristicTrace final {
    CharacteristicRequest request;
    ContinuationStop stop = ContinuationStop::initial_failure;
    CharacteristicCause cause = CharacteristicCause::NoBracket;
    std::string message;
    std::vector<CharacteristicPoint> points, rejected;
    std::optional<CharacteristicPoint> last_finite;
    std::vector<CurvePair> invalid_trials;
    std::optional<core::Convergence> first_numerical_failure;
    std::vector<CurveBracket> brackets;
    std::optional<CurveBracket> mechanical_bracket;
    std::optional<CharacteristicCause> first_failure;
    std::string first_message;
    std::size_t attempts = 0, accepted_steps = 0, retries = 0, evaluations = 0;
};

EPC_API CharacteristicTrace trace_characteristic(const HelmholtzModel &, const CharacteristicRequest &);

namespace continuation_detail {
CharacteristicTrace trace_level(const CharacteristicRequest &,
                                const std::function<CharacteristicLevel(double, double)> &, const Parameters * = nullptr);
}
} // namespace epcsaft::equilibrium
