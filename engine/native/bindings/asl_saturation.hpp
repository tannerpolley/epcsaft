#pragma once

struct SaturationContext final {
    std::shared_ptr<const HelmholtzModel> model;
    struct State final {
        bool boiling;
        std::vector<double> q;
        std::shared_ptr<const HelmholtzModel> model;
        eq::PureSaturationState center;
    };
    std::list<State> states;

    eq::PureSaturationState& select(bool boiling, const std::vector<double>& q) {
        const auto found = std::find_if(states.begin(), states.end(), [&](const State& s) {
            return s.boiling == boiling && bitwise_equal(s.q, q);
        });
        if (found != states.end()) states.splice(states.begin(), states, found);
        else {
            const std::vector<double> theta(q.begin() + 1, q.end());
            auto current = model;
            if (!bitwise_equal(theta, model->active_parameter_values())) current = model_at(*model, theta);
            remember_state(states, State{boiling, q, current, {*current, q.front(), boiling}}, 8);
        }
        return states.front().center;
    }
};

// T or P, active pure coordinates, the unchanged property record, then mode as a string.
template<EquilibriumOrder Maximum> double saturation_value(arglist* arguments) {
    auto& records = prepared_records.saturation;
    std::lock_guard<std::mutex> lock(records.mutex);
    if (arguments) arguments->Errmsg = nullptr;
    const Derivatives derivatives{arguments};
    derivatives.invalidate();
    constexpr auto saturation_callback_name = "epcsaft_pure_saturation";
    try {
        const int n = argument_count(arguments, 2, "expected a fixed intensive, parameters, record and mode");
        const auto record = record_text(string_argument(arguments, n));
        const auto mode = selector(arguments, n + 1, 3);
        auto& context = records.find(record, "pure_saturation", [&] {
            auto result = std::make_unique<SaturationContext>();
            result->model = prepare_property(record)->model;
            return result;
        });
        if (std::size_t(n) != 1 + context.model->active_parameters().size()) reject("argument count differs");
        const std::vector<double> q(arguments->ra, arguments->ra + n);
        if (!std::all_of(q.begin(), q.end(), [](double x) { return std::isfinite(x); })) reject("nonfinite input");
        const bool slope = mode == 1;
        auto& state = context.select(mode == 2, q);
        const auto require = [](ActionStatus status, const std::string& detail) {
            if (status != ActionStatus::Available)
                throw std::runtime_error(std::string(eq::solved_state_status_name(status)) + ":" + detail);
        };
        require(state.result.status, state.result.message);
        const auto partial = [&](int i, std::optional<std::size_t> j = {}) {
            const auto& item = state.action(i, j);
            require(item.status, item.diagnostic_message.value_or(""));
            return *item.action;
        };
        // Even the first-order name must diagnose a live request for a third derivative.
        const auto requested = derivatives.order(slope ? EquilibriumOrder::Exact : Maximum);
        derivatives.write(requested, [&](int degree, int i, int j, std::size_t) {
            if (slope && degree == 2) throw std::runtime_error("unavailable_derivative:third order required for slope Hessian");
            if (slope) return partial(0, i);
            return degree == 1 ? partial(i) : partial(i, j);
        });
        if (slope) return partial(0);
        return mode == 2 ? state.result.temperature_k : state.result.pressure_pa;
    } catch (const std::invalid_argument& error) {
        callback_error = std::string(saturation_callback_name) + ":invalid_input:" + error.what();
    } catch (const std::exception& error) {
        callback_error = std::string(saturation_callback_name) + ":" + error.what();
    } catch (...) {
        callback_error = std::string(saturation_callback_name) + ":native_failure";
    }
    return report_failure(arguments, saturation_callback_name);
}
