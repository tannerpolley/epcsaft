#pragma once
#include "core/export.hpp"

#include "properties/helmholtz_model.hpp"

#include <cstddef>
#include <array>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace epcsaft::regression {

struct Observation;
using CalibrationLaws = std::map<std::string, ReactionLogPolynomial>;
enum class ReactionCoefficient { A, B, C, D, EnthalpyShift, LogShift };
struct ReactionCoordinate final {
    std::string name;
    ReactionCoefficient coefficient = ReactionCoefficient::A;
    double pivot_temperature = 0.0;  // K, required for EnthalpyShift
    std::map<std::string, double> log_shifts{};
    bool shift() const { return coefficient == ReactionCoefficient::EnthalpyShift || coefficient == ReactionCoefficient::LogShift; }
    double multiplier(const std::string& reaction) const {
        if (coefficient != ReactionCoefficient::LogShift) return double(reaction == name);
        const auto found = log_shifts.find(reaction);
        return found == log_shifts.end() ? 0.0 : found->second;
    }
};
EPC_API std::array<double, 4> reaction_direction(const ReactionCoordinate& coordinate);
// -log10 K = A/T + B + C*T; refuses a nonzero logarithmic coefficient.
EPC_API std::array<double, 3> reaction_log10_reciprocal(const ReactionLogPolynomial& law);

struct CoordinateTarget final {
    ParameterFamily family;
    std::vector<std::size_t> indices;
    double coefficient = 1.0;
};

// Base value q = origin + scale * v, with inclusive bounds on q.
// EOS targets are coefficient*q; reaction coordinates have no EOS targets.
// Both fitted parameters and Gaussian input corrections use this affine map.
struct AffineScale {
    double origin, scale;
    double encode(double value) const { return (value - origin) / scale; }
    double decode(double coordinate) const { return origin + scale * coordinate; }
};
struct Coordinate final {
    std::vector<CoordinateTarget> targets;
    double origin = 0.0;
    double scale = 1.0;
    double lower = -std::numeric_limits<double>::infinity();
    double upper = std::numeric_limits<double>::infinity();
    std::optional<ReactionCoordinate> reaction;
    AffineScale affine() const { return {origin, scale}; }
};

// Columns are the targetless, non-reaction coordinates in declaration order.
// Physical EOS rows follow the sparse targets, before holds and reactions.
struct DenseAffineBlock final {
    std::vector<CoordinateTarget> targets;
    std::vector<double> offset, matrix;  // a = offset + matrix * b, row major
};

EPC_API DenseAffineBlock chebyshev_reciprocal_map(const Parameters& parameters, std::vector<CoordinateTarget> targets,
    double center, double half_width, double reference, const std::vector<std::size_t>& terms);

struct CoordinateSet final {
    std::vector<Coordinate> coordinates;

    std::optional<DenseAffineBlock> dense{};
    EPC_API std::size_t physical_count() const;
    // Physical rows: sparse then dense EOS slots, then reaction coordinates in order.
    // active_parameters() contains only the EOS rows; tie() is defined only for sparse charts.
    EPC_API std::vector<ActiveParameter> active_parameters() const;
    EPC_API std::vector<std::size_t> tie() const;
    // Optimizer values of the parameters' current physical values; tied slots must agree.
    EPC_API std::vector<double> start(const Parameters& parameters, const std::vector<Observation>& observations = {},
                              const std::optional<ThermochemistryRecord>& thermochemistry = {}, const CalibrationLaws& calibration_laws = {}) const;
    // Mapped target value per physical row from v.
    EPC_API std::vector<double> physical(const std::vector<double>& optimizer) const;
    EPC_API bool within_bounds(const std::vector<double>& optimizer) const;
    // Optimizer-space bounds (lower, upper): (bound - origin) / scale.
    EPC_API std::pair<std::vector<double>, std::vector<double>> optimizer_bounds() const;
    // A copy of `parameters` with every slot (both mirrored entries of a pair) rewritten.
    EPC_API Parameters apply(Parameters parameters, const std::vector<double>& optimizer) const;
    EPC_API std::map<std::string, ReactionLogPolynomial> apply(std::vector<Observation>& observations, const std::vector<double>& optimizer, bool shifts = true, CalibrationLaws* calibration_laws = nullptr) const;
};

// Reject invalid charts, conflicting named reaction declarations and constants fixed by other inputs.
EPC_API void validate(const CoordinateSet& set, const Parameters& parameters, const std::vector<Observation>& observations = {},
              const std::optional<ThermochemistryRecord>& thermochemistry = {}, const CalibrationLaws& calibration_laws = {});
std::vector<Observation> prediction_reaction_basis(const CoordinateSet&, const std::vector<Observation>& admitted);
double admit_reaction_law(const ReactionCoordinate& target, std::size_t components,
    const std::vector<Observation>& observations, const std::optional<ThermochemistryRecord>& thermochemistry, const CalibrationLaws& calibration_laws);
void validate_calibration_laws(const CalibrationLaws&, const std::vector<Observation>&);

}  // namespace epcsaft::regression
