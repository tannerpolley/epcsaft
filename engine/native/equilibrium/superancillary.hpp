#pragma once

#include "core/export.hpp"
#include "properties/chebyshev.hpp"

#include <array>
#include <optional>
#include <string>
#include <vector>

namespace epcsaft {
class HelmholtzModel;
namespace equilibrium {

struct EquilibriumResult;
struct CompiledSystem;

enum class SuperancillaryStop {
    RequestedLimit, CriticalLimit, DriverRefusal, UnresolvedReference, UnresolvedInterval
};

enum class SuperancillaryQueryCause { Available, OutsideCertifiedDomain };

struct SaturationValues final {
    double rho_L, rho_V, P_sat;
};

template<class Value>
struct SuperancillaryQuery final {
    std::optional<Value> value;
    SuperancillaryQueryCause cause = SuperancillaryQueryCause::OutsideCertifiedDomain;
};

struct SuperancillaryErrors final {
    // Observable order: liquid density, vapor density, pressure, inverse temperature.
    std::array<double, 4> discrepancy{}, reference_uncertainty{}, combined{};
};

struct SuperancillaryStats final {
    std::size_t driver_solves = 0, intervals = 0, validation_points = 0;
    std::size_t minimum_precision_bits = 0, maximum_precision_bits = 0;
    double build_seconds = 0.0;
};

struct SuperancillaryDomain final {
    double T_min, T_max, P_min, P_max;
    double T_critical, P_critical, rho_critical;
};

class Superancillary final {
public:
    const auto& domain() const { return domain_; }
    const auto& observed_errors() const { return errors_; }
    const auto& build_stats() const { return stats_; }
    auto stop() const { return stop_; }
    const auto& stop_reason() const { return stop_reason_; }

    EPC_API SuperancillaryQuery<SaturationValues> at_temperature(double temperature) const;
    EPC_API SuperancillaryQuery<double> temperature_at_pressure(double pressure) const;

private:
    friend struct SuperancillaryBuilder;
    friend EPC_API Superancillary build_superancillary(const HelmholtzModel&, double, std::optional<double>, std::optional<double>);
    struct Interval final {
        double lower_t, upper_t, lower_p, upper_p;
        double lower_log_p, upper_log_p;
        properties::chebyshev::Series rho_L, log_rho_V, pressure_remainder, pressure_slope;

        double log_pressure(double x) const;
        SaturationValues values(double x) const;
        double inverse(double pressure) const;
    };

    std::optional<SuperancillaryDomain> domain_;
    SuperancillaryErrors errors_;
    SuperancillaryStats stats_;
    SuperancillaryStop stop_ = SuperancillaryStop::UnresolvedInterval;
    std::string stop_reason_;
    std::vector<Interval> intervals_;
};

// All solves use the supplied model. The returned interpolant owns its data.
EPC_API Superancillary build_superancillary(const HelmholtzModel& model, double T_min,
    std::optional<double> T_max = {}, std::optional<double> tolerance = {});

struct SuperancillaryReference final {
    // Relative uncertainty estimates in the same order as SuperancillaryErrors.
    std::optional<std::array<double, 4>> uncertainty;
    std::string cause;
};

SuperancillaryReference saturation_reference_uncertainty(const CompiledSystem&, const EquilibriumResult&);

} // namespace equilibrium
} // namespace epcsaft
