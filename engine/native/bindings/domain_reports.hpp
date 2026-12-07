#pragma once

#include "surface/parameter_builder.hpp"
#include "properties/helmholtz_model.hpp"

#include <nanobind/nanobind.h>
#include <nanobind/stl/vector.h>

#include <algorithm>
#include <utility>

namespace epcsaft::bindings {

template<class Result, class Check>
nanobind::object domain_result(Result&& result, const HelmholtzModel* model, Check check) {
    if (!model || !model->domains) return nanobind::cast(std::move(result));
    std::vector<OutsideDomain> violations;
    check(violations, result);
    auto value = nanobind::cast(std::move(result));
    if (!violations.empty()) {
        auto rows = nanobind::cast(std::move(violations));
        if (nanobind::isinstance<nanobind::list>(value)) {
            for (auto item : nanobind::borrow<nanobind::list>(value)) item.attr("_domain_violations") = rows;
        } else {
            value.attr("_domain_violations") = rows;
        }
        nanobind::module_::import_("epcsaft.parameters").attr("_warn_domains")(rows);
    }
    return value;
}

template<class Result>
auto domain_point(Result&& result, const HelmholtzModel& model, const std::vector<double>& x,
                  double t, std::optional<double> p = std::nullopt, std::optional<double> rho = std::nullopt) {
    return domain_result(std::move(result), &model, [&](auto& rows, const Result&) {
        if (rho && model.domains->pressure) p = model.state_pressure(t, *rho, x);
        outside_domains(rows, model.parameters(), model.domains.get(), x, t, p);
    });
}

template <class Result, class Available>
auto domain_point_if(Result&& result, const HelmholtzModel& model, const std::vector<double>& x, double t,
                     std::optional<double> p, std::optional<double> rho, Available available) {
    if (model.domains && available(result)) return domain_point(std::move(result), model, x, t, p, rho);
    return nanobind::cast(std::move(result));
}

template <auto Member> inline constexpr auto available = [](const auto& row) { return bool(row.*Member); };

template <auto Member> inline constexpr auto any_available = [](const auto& rows) {
    return std::any_of(rows.begin(), rows.end(), available<Member>);
};

}  // namespace epcsaft::bindings

#define EPCSAFT_DOMAIN_VIOLATIONS .def_prop_ro("domain_violations", [](nanobind::handle result) { \
    return nanobind::getattr(result, "_domain_violations", nanobind::none()); })

#define EPCSAFT_DOMAIN_CLASS(module, T) nanobind::class_<T>(module, #T, nanobind::dynamic_attr()) EPCSAFT_DOMAIN_VIOLATIONS
