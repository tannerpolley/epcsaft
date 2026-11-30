// Per-request counter rows for issue #360 B.
#pragma once

#include <cstdio>
#include <cstdlib>

namespace epcsaft::detail {

inline FILE* phase_hessian_rows() {
    static FILE* rows = []() -> FILE* {
        const auto* name = std::getenv("EPCSAFT_PHASE_HESSIAN_ROWS");
        if (!name) return nullptr;
        auto* file = std::fopen(name, "a");
        if (!file) throw std::runtime_error("cannot open phase Hessian request record");
        std::setvbuf(file, nullptr, _IOLBF, 0);
        return file;
    }();
    return rows;
}

inline void phase_hessian_row(FILE* file, DerivativeOrder order, const char* kind, bool declared,
    std::size_t width, std::size_t sites, const char* path, const char* zero, bool traced,
    bool recording, double temperature, double volume, const double* amounts, std::size_t count) {
    std::fprintf(file, "%d\t%s\t%d\t%zu\t%zu\t%s\t%s\t%d\t%d\t%a\t%a",
        int(order), kind, int(declared), width, sites, path, zero, int(traced), int(recording),
        temperature, volume);
    for (std::size_t i = 0; i < count; ++i) std::fprintf(file, "\t%a", amounts[i]);
    std::fputc('\n', file);
}

enum class PhaseHessianArm { Incumbent, Euler, Forward, Polarization, FixedJet, DynamicJet };

inline PhaseHessianArm phase_hessian_arm(std::size_t width) {
    static const PhaseHessianArm choice = [] {
        const auto* option = std::getenv("EPCSAFT_PHASE_HESSIAN_ARM");
        const std::string_view name = option ? option : "";
        if (name == "euler") return PhaseHessianArm::Euler;
        if (name == "forward") return PhaseHessianArm::Forward;
        if (name == "wide") return PhaseHessianArm::Polarization;
        if (name == "jet-fixed") return PhaseHessianArm::FixedJet;
        if (name == "jet-dynamic") return PhaseHessianArm::DynamicJet;
        if (!name.empty()) throw std::invalid_argument("unknown phase Hessian probe arm");
        return PhaseHessianArm::Incumbent;
    }();
    static const char* widths = std::getenv("EPCSAFT_PHASE_HESSIAN_WIDTHS");
    if (widths) {
        const auto needle = "," + std::to_string(width) + ",";
        if (!std::strstr(widths, needle.c_str())) return PhaseHessianArm::Incumbent;
    }
    return choice;
}

inline void phase_hessian_forward(HelmholtzTape& tape, HelmholtzDerivatives& out, bool defer,
    const std::vector<std::size_t>& coordinates, const std::vector<double>& point,
    const std::vector<double>& weights, const Eigen::MatrixXd& site_sensitivity, SweepCounters& counters) {
    const auto width = coordinates.size(), directions = width * (width + 1) / 2;
    const auto sites = out.site_fractions.size(), regular = point.size() - sites;
    const auto size = out.gradient.size();
    std::vector<double> work(point.size() * directions, 0.0);
    const auto seed = [&](std::size_t direction, std::size_t column) {
        const auto coord = coordinates[column];
        const double scale = coord == 1 ? point[1] : 1.0;
        work[coord * directions + direction] = scale;
        for (std::size_t s = 0; s < sites; ++s)
            work[(regular + s) * directions + direction] += site_sensitivity(s, column) * scale;
    };
    for (std::size_t i = 0; i < width; ++i) seed(i, i);
    std::size_t direction = width;
    for (std::size_t i = 0; i < width; ++i) for (std::size_t j = 0; j < i; ++j) {
        seed(direction, i);
        seed(direction, j);
        ++direction;
    }
    const auto first = tape.function.Forward(1, directions, work);
    ++counters.forward;
    std::fill(work.begin(), work.end(), 0.0);
    const auto second = tape.function.Forward(2, directions, work);
    ++counters.forward;
    const auto coefficient = [&](std::size_t k) {
        double result = second[k];
        for (std::size_t s = 0; s < sites; ++s)
            result += weights[1 + s] * second[(1 + s) * directions + k];
        return result;
    };
    std::vector<double> diagonal(width);
    for (std::size_t i = 0; i < width; ++i) {
        const auto coord = coordinates[i];
        const double scale = coord == 1 ? point[1] : 1.0;
        if (!defer && !sites) out.gradient[coord] = first[i] / scale;
        diagonal[i] = coefficient(i);
        out.hessian[coord * size + coord] = 2.0 * diagonal[i] / (scale * scale);
    }
    direction = width;
    for (std::size_t i = 0; i < width; ++i) for (std::size_t j = 0; j < i; ++j) {
        const auto row = coordinates[i], col = coordinates[j];
        const auto scale = col == 1 ? point[1] : 1.0;
        out.hessian[row * size + col] = out.hessian[col * size + row] =
            (coefficient(direction++) - diagonal[i] - diagonal[j]) / scale;
    }
}

inline void phase_hessian_euler(HelmholtzDerivatives& out, const std::vector<std::size_t>& coordinates,
                                const std::vector<double>& point) {
    const auto size = out.gradient.size();
    for (const auto row : coordinates) {
        double contraction = 0.0;
        for (std::size_t k = 1; k < coordinates.size(); ++k) {
            const auto column = coordinates[k];
            contraction += out.hessian[row * size + column] * point[column];
        }
        out.hessian[row * size + 1] = -contraction / point[1];
    }
}

inline void project_occupied_hessian(std::vector<double>& hessian, const std::vector<double>& point, std::size_t components) {
    const auto size = components + 2;
    for (std::size_t i = 2; i < size; ++i) if (point[i] == 0.0)
        for (std::size_t j = 0; j < size; ++j) hessian[i * size + j] = hessian[j * size + i] = 0.0;
}

} // namespace epcsaft::detail
