// Issue #360 B. This binding is local to the experimental branch.
#pragma once

#include "core/bitwise_equal.hpp"
#include "properties/helmholtz_model.hpp"

#include <nanobind/nanobind.h>
#include <nanobind/stl/vector.h>

#include <chrono>
#include <linux/perf_event.h>
#include <sys/ioctl.h>
#include <sys/syscall.h>
#include <system_error>
#include <unistd.h>

namespace epcsaft::bindings {

inline auto phase_hessian_bits(const HelmholtzModel& model, double t, double v,
                              const std::vector<double>& n) {
    namespace nb = nanobind;
    using Order = DerivativeOrder;
    const auto same = [](const auto& a, const auto& b) {
        return std::memcmp(&a, &b, sizeof(a)) == 0;
    };
    const auto record = [](const HelmholtzDerivatives& d) {
        nb::dict out;
        out["value"] = d.value;
        out["gradient"] = nb::cast(d.gradient);
        out["sites"] = nb::cast(d.site_fractions);
        out["floor"] = d.gradient_floor;
        out["hessian"] = nb::cast(d.hessian);
        return out;
    };
    nb::list rows;
    for (const bool declared : {false, true}) {
        auto completed = model.evaluate(t, v, n, Order::IsothermalPhaseGradient, declared);
        const auto before = completed;
        const auto complete = completed.complete_hessian;
        complete(model, completed);
        const auto direct = model.evaluate(t, v, n, Order::IsothermalPhaseHessian, declared);
        nb::dict row;
        row["declared"] = declared;
        row["completion_preserves_bits"] =
            same(before.value, completed.value) && same(before.gradient_floor, completed.gradient_floor)
            && core::bitwise_equal(before.gradient, completed.gradient)
            && core::bitwise_equal(before.site_fractions, completed.site_fractions);
        row["direct_value_bits"] = same(before.value, direct.value);
        row["direct_gradient_bits"] = core::bitwise_equal(before.gradient, direct.gradient);
        row["direct_hessian_bits"] = core::bitwise_equal(completed.hessian, direct.hessian);
        row["gradient"] = record(before);
        row["completion"] = record(completed);
        row["direct"] = record(direct);
        rows.append(row);
    }
    return rows;
}

inline auto phase_hessian_verify(const HelmholtzModel& model, double t, double v,
    const std::vector<double>& n, double value, const std::vector<double>& gradient,
    const std::vector<double>& completion_hessian, const std::vector<double>& direct_hessian) {
    namespace nb = nanobind;
    using Order = DerivativeOrder;
    auto completed = model.evaluate(t, v, n, Order::IsothermalPhaseGradient, true);
    const auto before = completed;
    const auto complete = completed.complete_hessian;
    complete(model, completed);
    const auto direct = model.evaluate(t, v, n, Order::IsothermalPhaseHessian, true);
    const auto rank = model.evaluate(t, v, n, Order::IsothermalPhaseHessian, true, false, true);
    const auto size = gradient.size();
    const auto allowed = [](double a, double b) {
        return std::max(1e-12, 1e-10 * std::max(std::abs(a), std::abs(b)));
    };
    const auto agreement = [&](const auto& a, const auto& b) {
        nb::dict row;
        double worst = 0.0, absolute = 0.0;
        nb::list misses;
        for (std::size_t k = 0; k < a.size(); ++k) {
            const auto error = std::abs(a[k] - b[k]);
            const auto limit = allowed(a[k], b[k]);
            if (error > limit || !std::isfinite(error)) misses.append(nb::make_tuple(k, a[k], b[k], limit));
            worst = std::max(worst, error / limit);
            absolute = std::max(absolute, error);
        }
        row["peak_allowance_fraction"] = worst;
        row["peak_absolute_error"] = absolute;
        row["misses"] = misses;
        return row;
    };
    const auto euler = [&](const auto& hessian) {
        const auto coordinate = [&](std::size_t i) { return i == 1 ? v : n[i - 2]; };
        nb::list rows;
        double peak = 0.0;
        for (std::size_t i = 1; i < size; ++i) {
            if (coordinate(i) == 0.0) continue;
            WiderScalar balance = 0, scale = 0;
            for (std::size_t j = 1; j < size; ++j) {
                const auto term = WiderScalar(hessian[i * size + j]) * WiderScalar(coordinate(j));
                balance += term;
                scale += wide_math::abs(term);
            }
            const auto limit = std::max(1e-12, 1e-10 * double(scale));
            peak = std::max(peak, std::abs(double(balance)) / limit);
            rows.append(nb::make_tuple(i, double(balance), double(scale), limit));
        }
        nb::dict check;
        check["rows"] = rows;
        check["peak_allowance_fraction"] = peak;
        return check;
    };
    nb::dict out;
    out["value"] = before.value;
    out["gradient"] = nb::cast(before.gradient);
    out["sites"] = nb::cast(before.site_fractions);
    out["floor"] = before.gradient_floor;
    out["completion_hessian"] = nb::cast(completed.hessian);
    out["direct_hessian"] = nb::cast(direct.hessian);
    out["rank_hessian"] = nb::cast(rank.hessian);
    out["direct_value"] = direct.value;
    out["direct_gradient"] = nb::cast(direct.gradient);
    out["completion_preserves_bits"] =
        core::bitwise_equal(before.value, completed.value) && core::bitwise_equal(before.gradient_floor, completed.gradient_floor)
        && core::bitwise_equal(before.gradient, completed.gradient)
        && core::bitwise_equal(before.site_fractions, completed.site_fractions);
    out["direct_value_bits"] = core::bitwise_equal(before.value, direct.value);
    out["direct_gradient_bits"] = core::bitwise_equal(before.gradient, direct.gradient);
    out["direct_hessian_bits"] = core::bitwise_equal(completed.hessian, direct.hessian);
    out["value_check"] = agreement(std::array{before.value, direct.value, rank.value}, std::array{value, value, value});
    out["gradient_check"] = agreement(before.gradient, gradient);
    out["direct_gradient_check"] = agreement(direct.gradient, gradient);
    out["rank_gradient_check"] = agreement(std::array{rank.gradient[1]}, std::array{gradient[1]});
    const auto completion = agreement(completed.hessian, completion_hessian);
    const auto direct_check = agreement(direct.hessian, direct_hessian);
    const auto rank_check = agreement(rank.hessian, direct_hessian);
    out["completion_check"] = completion;
    out["direct_check"] = direct_check;
    out["rank_check"] = rank_check;
    out["euler_incumbent"] = euler(completion_hessian);
    out["euler_completion"] = euler(completed.hessian);
    out["euler_direct"] = euler(direct.hessian);
    out["euler_rank"] = euler(rank.hessian);

    if (nb::cast<nb::list>(completion["misses"]).size() || nb::cast<nb::list>(direct_check["misses"]).size() || nb::cast<nb::list>(rank_check["misses"]).size()) {
        try {
            const auto wide = model.isothermal(WiderScalar(t), WiderScalar(v), std::vector<WiderScalar>(n.begin(), n.end()));
            auto mapped = std::vector<double>(wide.hessian.begin(), wide.hessian.end());
            for (std::size_t i = 2; i < size; ++i) if (n[i - 2] == 0.0)
                for (std::size_t j = 0; j < size; ++j) mapped[i * size + j] = mapped[j * size + i] = 0.0;
            out["wider_hessian"] = nb::cast(mapped);
            out["completion_vs_wider"] = agreement(completed.hessian, mapped);
            out["direct_vs_wider"] = agreement(direct.hessian, mapped);
            out["incumbent_vs_wider"] = agreement(completion_hessian, mapped);
        } catch (const std::exception& error) {
            out["wider_error"] = error.what();
        }
    }
    return out;
}

class Instructions {
public:
    Instructions() {
        perf_event_attr attr{};
        attr.type = PERF_TYPE_HARDWARE;
        attr.size = sizeof(attr);
        attr.config = PERF_COUNT_HW_INSTRUCTIONS;
        attr.disabled = 1;
        attr.exclude_kernel = 1;
        attr.exclude_hv = 1;
        fd_ = static_cast<int>(syscall(SYS_perf_event_open, &attr, 0, -1, -1, 0));
        if (fd_ < 0) throw std::system_error(errno, std::generic_category(), "perf_event_open instructions:u");
    }
    Instructions(const Instructions&) = delete;
    ~Instructions() { close(fd_); }
    void start() { control(PERF_EVENT_IOC_ENABLE); }
    void stop() { control(PERF_EVENT_IOC_DISABLE); }
    std::uint64_t total() const {
        std::uint64_t result = 0;
        if (read(fd_, &result, sizeof(result)) != sizeof(result))
            throw std::system_error(errno, std::generic_category(), "read instructions:u");
        return result;
    }

private:
    int fd_;
    void control(unsigned long command) const {
        if (ioctl(fd_, command, 0) < 0)
            throw std::system_error(errno, std::generic_category(), "control instructions:u");
    }
};

inline auto phase_hessian_price(const HelmholtzModel& model, double t, double v,
                               const std::vector<double>& n) {
    namespace nb = nanobind;
    using Order = DerivativeOrder;
    using Clock = std::chrono::steady_clock;
    constexpr int calls = 256;
    nb::list rows;
    for (const bool declared : {false, true})
        for (const std::string_view request : {"gradient", "direct", "completion", "rank"})
            for (const bool hit : {true, false}) {
                Instructions instructions, overhead;
                std::int64_t elapsed = 0;
                std::size_t recordings = 0, forward = 0, reverse = 0, hessians = 0;
                const auto gradient = [&] { return model.evaluate(t, v, n, Order::IsothermalPhaseGradient, declared); };
                for (int i = 0; i <= calls; ++i) {
                    HelmholtzDerivatives completed;
                    decltype(completed.complete_hessian) complete;
                    if (request == "completion") {
                        completed = gradient();
                        complete = std::move(completed.complete_hessian);
                    }
                    if (request != "completion" || !hit)
                        model.evaluate(t, hit ? v : v * 1.00001, n, Order::Value);
                    const auto before = model.counters();
                    if (i) overhead.start();
                    const auto blank_start = Clock::now();
                    const auto blank_stop = Clock::now();
                    if (i) overhead.stop();
                    if (i) instructions.start();
                    const auto start = Clock::now();
                    {
                        if (request == "completion") complete(model, completed);
                        else if (request == "gradient") completed = gradient();
                        else completed = model.evaluate(t, v, n, Order::IsothermalPhaseHessian, declared,
                            false, request == "rank");
                    }
                    const auto stop = Clock::now();
                    if (i) instructions.stop();
                    if (!i) continue;
                    elapsed += std::chrono::duration_cast<std::chrono::nanoseconds>(
                        (stop - start) - (blank_stop - blank_start)).count();
                    const auto after = model.counters();
                    recordings += after.recordings - before.recordings;
                    forward += after.forward - before.forward;
                    reverse += after.reverse - before.reverse;
                    hessians += after.hessian_calls - before.hessian_calls;
                }
                nb::dict row;
                row["kind"] = nb::str(request.data(), request.size());
                row["declared"] = declared;
                row["hit"] = hit;
                row["calls"] = calls;
                row["raw_instructions"] = instructions.total();
                row["overhead_instructions"] = overhead.total();
                row["wall_ns"] = elapsed;
                row["recordings"] = recordings;
                row["forward"] = forward;
                row["reverse"] = reverse;
                row["hessians"] = hessians;
                rows.append(row);
            }
    return rows;
}

} // namespace epcsaft::bindings
