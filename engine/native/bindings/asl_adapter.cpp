#include "equilibrium_record.hpp"
#include "asl_calorics.hpp"
#include "equilibrium/one_component_two_density.hpp"

#include <charconv>
#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <list>
#include <memory>
#include <sstream>
#include <mutex>
#include <numeric>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>

// Use the process stderr for retained diagnostics, including direct Pyomo calls without AE stdio hooks.
#define NO_STDIO1
#define No_AE_redefs
#include "../../build/subprojects/packagefiles/asl/funcadd.h"

namespace {

#include "asl_common.hpp"
#include "asl_equilibrium.hpp"

struct PropertyContext;
struct SaturationContext;
struct IonicReferenceContext;

// Keep one registry with a separate lock for each callback family.
struct PreparedRecords {
    Prepared<EquilibriumContext> equilibrium;
    Prepared<PropertyContext> property;
    Prepared<SaturationContext> saturation;
    Prepared<IonicReferenceContext> ionic_reference;
} prepared_records;
auto& equilibrium_contexts = prepared_records.equilibrium;

#include "asl_pressure.hpp"
#include "asl_saturation.hpp"

constexpr int property_kind = 3, caloric_kind = 4;

double dispatch(arglist* arguments, int kind, EquilibriumOrder maximum) {
    const bool property = kind == property_kind || kind == caloric_kind;
    const bool value_only = maximum == EquilibriumOrder::Value;
    auto& records = prepared_records;
    std::lock_guard<std::mutex> lock(property ? records.property.mutex : records.equilibrium.mutex);
    if (arguments) arguments->Errmsg = nullptr;
    if (!value_only) Derivatives{arguments}.invalidate();
    std::string observable = "request";
    try {
        if (property) return property_value(arguments, maximum, records.property, kind == caloric_kind);
        return equilibrium_value(arguments, kind, maximum, observable, records.equilibrium);
    } catch (const EquilibriumFailure& error) {
        callback_error = error.what();
    } catch (const std::exception& error) {
        const std::string what = error.what();
        if (property) {
            if (dynamic_cast<const std::invalid_argument*>(&error))
                callback_error = "epcsaft_property:invalid_input:" + what;
            else callback_error = what.rfind("epcsaft_property:", 0) == 0 ? what : "epcsaft_property:native_failure:" + what;
        } else {
            std::fprintf(stderr, "epcsaft_equilibrium diagnostic: %s\n", error.what());
            callback_error = "epcsaft_equilibrium:untyped:" + observable + ": " + what;
        }
    } catch (...) {
        if (property) throw;
        else callback_error = "epcsaft_equilibrium:untyped:" + observable;
    }
    const auto prefix = property ? "epcsaft_property" : "epcsaft_equilibrium";
    return report_failure(arguments, prefix, value_only);
}

template <int Kind, EquilibriumOrder Maximum> double callback(arglist* arguments) {
    return dispatch(arguments, Kind, Maximum);
}

[[maybe_unused]] double equilibrium_observable(arglist* arguments, int kind, EquilibriumOrder maximum) {
    return dispatch(arguments, kind, maximum);
}

}  // namespace

// A `_first_order` name computes no Hessian pair, for a solver that reads no Hessian; it shares the exact name's solved states.
extern "C" void funcadd_ASL(AmplExports* exports) {
    if (exports == nullptr || exports->Addfunc == nullptr) return;
    using Order = EquilibriumOrder;
    const std::tuple<const char*, rfunc, int> functions[] = {
        {"epcsaft_equilibrium_phase_component_amount", callback<0, Order::Exact>, -5},
        {"epcsaft_equilibrium_system_enthalpy", callback<1, Order::Exact>, -3},
        {"epcsaft_equilibrium_solid_amount", callback<2, Order::Exact>, -4},
        {"epcsaft_equilibrium_phase_enthalpy", callback<5, Order::Exact>, -4},
        {"epcsaft_equilibrium_solid_enthalpy", callback<6, Order::Exact>, -4},
        {"epcsaft_equilibrium_solid_saturation_index", callback<7, Order::Exact>, -4},
        {"epcsaft_equilibrium_phase_component_amount_first_order", callback<0, Order::First>, -5},
        {"epcsaft_equilibrium_system_enthalpy_first_order", callback<1, Order::First>, -3},
        {"epcsaft_equilibrium_solid_amount_first_order", callback<2, Order::First>, -4},
        {"epcsaft_equilibrium_phase_enthalpy_first_order", callback<5, Order::First>, -4},
        {"epcsaft_equilibrium_solid_enthalpy_first_order", callback<6, Order::First>, -4},
        {"epcsaft_equilibrium_solid_saturation_index_first_order", callback<7, Order::First>, -4},
        {"epcsaft_equilibrium_phase_component_amount_value", callback<0, Order::Value>, -5},
        {"epcsaft_equilibrium_system_enthalpy_value", callback<1, Order::Value>, -3},
        {"epcsaft_equilibrium_solid_amount_value", callback<2, Order::Value>, -4},
        {"epcsaft_equilibrium_phase_enthalpy_value", callback<5, Order::Value>, -4},
        {"epcsaft_equilibrium_solid_enthalpy_value", callback<6, Order::Value>, -4},
        {"epcsaft_equilibrium_solid_saturation_index_value", callback<7, Order::Value>, -4},
        {"epcsaft_pressure_property", callback<property_kind, Order::Exact>, -7},
        {"epcsaft_pressure_property_first_order", callback<property_kind, Order::First>, -7},
        {"epcsaft_pressure_caloric", callback<caloric_kind, Order::Exact>, -7},
        {"epcsaft_pressure_caloric_first_order", callback<caloric_kind, Order::First>, -7},
        {"epcsaft_pure_saturation", saturation_value<Order::Exact>, -3},
        {"epcsaft_pure_saturation_first_order", saturation_value<Order::First>, -3},
        {"epcsaft_ionic_reference", ionic_reference_value, 4}};
    for (const auto& [name, function, count] : functions)
        exports->Addfunc(name, function, FUNCADD_REAL_VALUED | FUNCADD_STRING_ARGS, count, nullptr, exports);
}
