#include "core/convergence.hpp"
#include "core/numerical_policy.hpp"
#include "core/trace.hpp"

#include "fields.hpp"
#include "solver_options.hpp"

#include <nanobind/nanobind.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <optional>

namespace nb = nanobind;
using namespace nb::literals;
namespace {

struct CaptureWrapper final {
    std::optional<epcsaft::core::Capture> capture;
    std::optional<epcsaft::core::Trace> captured;
    bool diagnostics = false;
    std::string ipopt_log;
    int ipopt_print_level;
    CaptureWrapper(bool detail, std::string destination, int level) : diagnostics(detail), ipopt_log(std::move(destination)), ipopt_print_level(level) {}

    template <auto Member> decltype(auto) trace_field() const {
        if (!captured) throw std::runtime_error("trace is not available until the capture closes");
        return (*captured).*Member;
    }
};

}  // namespace

void register_diagnostics(nb::module_& module) {
    using namespace epcsaft;
    bindings::named_enum(module, "Stop", core::Stop::converged, core::Stop::ill_conditioned, core::stop_name);
    EPCSAFT_ENUM_AS(module, core::WorkLimit, "WorkLimit", none, deadline, iterations, attempt_iterations, evaluations, hessian_calls, attempts, recovery_path);
    EPCSAFT_ENUM_AS(module, policy::Category, "Category", ThermodynamicConstraint, AlgorithmTolerance);
    EPCSAFT_RESULT_AS(module, policy::Tolerance, "Tolerance", name, value, category, source, factor)
        .def_prop_ro("upstream", [](const policy::Tolerance& tolerance) -> nb::object {
            return tolerance.upstream ? nb::cast(tolerance.upstream, nb::rv_policy::reference) : nb::none();
        });
    module.def("tolerances", [] {
        nb::list entries;
        for (const auto* entry : policy::ENTRIES) entries.append(nb::cast(entry, nb::rv_policy::reference));
        return entries;
    }, "Immutable source defaults for every numerical policy; result.solver_options reports effective stopping settings.");
    nb::class_<core::Convergence>(module, "Convergence")
        .def_prop_ro("criterion", [](const core::Convergence& record) -> nb::object {
            if (record.criterion == nullptr) return nb::none();
            // A value copy outlives the record that may own a caller-valued criterion.
            return nb::cast(*record.criterion);
        })
        EPCSAFT_READONLY(core::Convergence, residual, floor, amplification, contraction, iterations, evaluations, stop, cause, rank, backward_error, limit)
        .def_prop_ro("residual_over_criterion", [](const core::Convergence& record) -> nb::object {
            if (record.criterion == nullptr) return nb::none();
            return nb::float_(record.residual / record.criterion->value);
        })
        .def_prop_ro("residual_over_floor", [](const core::Convergence& record) -> nb::object {
            if (!record.floor.has_value()) return nb::none();
            return nb::float_(record.residual / *record.floor);
        })
        .def("__repr__", [](const core::Convergence& record) {
            return core::describe(record);
        });
    EPCSAFT_RESULT_AS(module, core::Event, "Event", name, span, iteration, values, reason);
    EPCSAFT_RESULT_AS(module, core::DifferenceCheck, "DifferenceCheck", label, status, cause, exact, difference, step, roundoff, ratio);
    EPCSAFT_RESULT_AS(module, core::Span, "Span", name, parent, convergence, wall_us);
    EPCSAFT_RESULT_AS(module, core::Trace, "Trace", spans, events, current, incomplete)
        .def_prop_ro("ipopt_log_error", [](const core::Trace& t) { return t.ipopt_log ? t.ipopt_log->error : std::string{}; });
    nb::class_<CaptureWrapper>(module, "Capture")
        .def(nb::init<bool, std::string, int>(),
             "diagnostics"_a = false, "ipopt_log"_a = "", "ipopt_print_level"_a = 12)
        .def("__enter__", [](CaptureWrapper& wrapper) -> CaptureWrapper& {
            if (wrapper.capture) throw std::runtime_error("capture is already active");
            wrapper.capture.emplace(wrapper.diagnostics, wrapper.ipopt_log, wrapper.ipopt_print_level);
            wrapper.captured.reset();
            return wrapper;
        }, nb::rv_policy::reference_internal)
        .def("__exit__", [](CaptureWrapper& wrapper, nb::object, nb::object, nb::object) {
            if (!wrapper.capture) throw std::runtime_error("capture is not active");
            wrapper.captured.emplace(wrapper.capture->take());
            wrapper.capture.reset();
            return false;
        }, "exc_type"_a.none(), "exc_value"_a.none(), "traceback"_a.none())
        .def_prop_ro("trace", [](const CaptureWrapper& wrapper) -> nb::object {
            if (!wrapper.captured.has_value()) return nb::none();
            return nb::cast(&*wrapper.captured, nb::rv_policy::reference_internal, nb::find(&wrapper));
        })
        .def_prop_ro("spans", &CaptureWrapper::trace_field<&core::Trace::spans>, nb::rv_policy::reference_internal)
        .def_prop_ro("events", &CaptureWrapper::trace_field<&core::Trace::events>, nb::rv_policy::reference_internal);
}
