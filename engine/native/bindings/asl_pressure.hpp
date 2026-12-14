#pragma once

// Pressure-chart property callback (#73): q = (T, P, w_1..w_C, theta_1..theta_m), u = Pw with P = I - zz'/z'z the charge-null projector
// (identity for a neutral record; IEEE summation roundoff at electroneutral points is removed on active ions so exact zeros stay zero),
// s = sum(u), x = u/s. Native pressure actions along the O(1), sum- and charge-free
// directions b_j = Pe_j - x sigma_j, sigma_j = 1'Pe_j, supply the value and actions; only dx/dw_j = b_j/s and the exact
// chain d2x/dw_j dw_k = -(sigma_k dx/dw_j + sigma_j dx/dw_k)/s are applied here. A theta column is one native
// parameter direction at fixed (T, P, x), independently of the output rows in AslPropertyRows.
struct PropertyContext final {
    bool require_phase_identity = false;
    std::shared_ptr<const HelmholtzModel> model;
    struct Branch final {
        std::vector<double> q, values;
        std::vector<std::vector<double>> gradients, hessians;
        std::vector<std::pair<int, std::string>> failures;  // per row: lowest failing order (3: none) and cause
        int order = -1;
        std::vector<bool> live;  // per q column: whether its derivatives are read

        Branch() = default;
        Branch(const std::vector<double>& point, std::size_t rows, const std::vector<bool>& mask)
            : q(point), values(rows), failures(rows, {3, ""}), live(mask) {}

        void allocate(int requested) {
            const auto n = q.size();
            if (requested >= 1 && gradients.empty()) gradients.assign(values.size(), std::vector<double>(n));
            if (requested == 2 && hessians.empty())
                hessians.assign(values.size(), std::vector<double>(n * (n + 1) / 2));
        }
    } solid_rows;  // solid rows need no density root
    // Masks and row groups own separate derivative results but share the same physical point.
    struct Point final {
        std::shared_ptr<const HelmholtzModel> model;  // the root and chart require the producing model's identity
        epcsaft::PressureRootSlot cold_root;
        std::unique_ptr<epcsaft::OsmoticPressureChart> chart;
    };
    struct State final {
        std::size_t phase, first;
        Branch rows;
        std::shared_ptr<Point> point;
        int exact_order = -1;  // the common-pressure rows may already be at higher order
    };
    std::list<State> states;
    std::vector<eq::SolidSpec> solids;
    std::optional<epcsaft::NeutralReferenceDeclaration> reference;
    std::optional<std::size_t> solvent_index;

    std::shared_ptr<const HelmholtzModel> model_for(const std::vector<double>& q, std::size_t first) {
        const std::vector<double> theta(q.begin() + first, q.end());
        if (bitwise_equal(theta, model->active_parameter_values())) return model;
        for (const auto& state : states)
            if (bitwise_equal(theta.data(), theta.size(), state.rows.q.data() + first, state.rows.q.size() - first))
                return state.point->model;
        model = model_at(*model, theta);
        return model;
    }
};

std::unique_ptr<PropertyContext> prepare_property(std::string_view record) {
    RecordReader reader(record);
    eq::AslModelRecord model;
    epcsaft::policy::SolverOptions solver_options;
    auto context = std::make_unique<PropertyContext>();
    std::optional<std::string> solvent;
    eq::visit(reader, model, context->require_phase_identity, solver_options, context->solids, context->reference, solvent);
    reader.finish();
    context->model = model.make_model(solver_options);
    context->solvent_index = eq::asl_solvent_index(model.document, context->model->parameters(), solvent);
    eq::admit_solid_declarations(*context->model, context->reference, context->solids);
    return context;
}

const PropertyContext::Branch& evaluate_property(PropertyContext& context, std::size_t phase, const std::vector<double>& q,
    const std::vector<bool>& live, int order, std::size_t first = eq::AslPropertyRows::density, bool exact = false) {
    using Status = epcsaft::PropertyActionStatus;
    using Observable = epcsaft::PropertyObservable;
    const std::size_t c = context.model->parameters().component_count(), first_parameter = 2 + c, n = q.size();
    const eq::AslPropertyRows layout(c, context.solids.size());
    const bool osmotic = first == layout.osmotic_pressure;
    const bool responses = first == layout.compressibility_factor;
    const bool caloric = first == layout.joule_thomson_coefficient + 1;
    const auto rows = caloric ? epcsaft::bindings::caloric_rows.size() : osmotic ? layout.compressibility_factor - first
        : responses ? layout.joule_thomson_coefficient + 1 - first : layout.first_solid;
    auto& states = context.states;
    std::shared_ptr<PropertyContext::Point> point;
    const auto found = std::find_if(states.begin(), states.end(), [&](const auto& state) {
        if (state.phase != phase || !bitwise_equal(state.rows.q, q)) return false;
        point = state.point;
        return state.first == first && state.rows.live == live;
    });
    if (found != states.end() && (exact ? found->exact_order : found->rows.order) >= order) {
        states.splice(states.begin(), states, found);
        return states.front().rows;
    }
    if (!point) {
        point = std::make_shared<PropertyContext::Point>();
        point->model = context.model_for(q, first_parameter);
    }
    const auto& model = *point->model;
    auto state = found == states.end() ? PropertyContext::State{phase, first, {q, rows, live}, point} : *found;
    auto& branch = state.rows;
    const auto& z = model.parameters().charge_number;
    const double zz = std::inner_product(z.begin(), z.end(), z.begin(), 0.0);
    std::vector<double> u(q.begin() + 2, q.begin() + 2 + c), x(c), sigma(c, 1.0);
    if (zz > 0.0) {  // admit within the native tolerance, then apply P = I - zz'/z'z (removing pure IEEE roundoff on active ions)
        const double total = std::accumulate(u.begin(), u.end(), 0.0);
        for (std::size_t i = 0; i < c; ++i) x[i] = u[i] / total;
        model.validate_electroneutrality(x);
        const double zw = std::inner_product(z.begin(), z.end(), u.begin(), 0.0), z1 = std::accumulate(z.begin(), z.end(), 0.0);
        double z_abs = 0.0, weighted_charge = 0.0;
        for (std::size_t i = 0; i < c; ++i) {
            z_abs += std::abs(z[i]) * u[i];
            weighted_charge += u[i] * z[i] * z[i];
            sigma[i] = 1.0 - z[i] * z1 / zz;
        }
        if (std::abs(zw) <= static_cast<double>(c) * std::numeric_limits<double>::epsilon() * z_abs && weighted_charge > 0.0)
            for (std::size_t i = 0; i < c; ++i) u[i] -= u[i] * z[i] * zw / weighted_charge;
        else
            for (std::size_t i = 0; i < c; ++i) u[i] -= z[i] * zw / zz;
    }
    const double sum = std::accumulate(u.begin(), u.end(), 0.0);
    for (std::size_t i = 0; i < c; ++i) x[i] = u[i] / sum;
    std::vector<epcsaft::PressureActionDirection> basis(first_parameter, {0.0, 0.0, std::vector<double>(c, 0.0), {}});
    basis[0].temperature = 1.0;
    basis[1].pressure = 1.0;
    for (std::size_t j = 0; j < c; ++j)
        for (std::size_t i = 0; i < c; ++i)
            basis[2 + j].composition[i] = (i == j ? 1.0 : 0.0) - (zz > 0.0 ? z[i] * z[j] / zz : 0.0) - x[i] * sigma[j];
    for (const auto& a : model.active_parameters()) basis.push_back({0.0, 0.0, std::vector<double>(c, 0.0), {{a.family, a.indices, 1.0}}});
    const auto cause = [](Status status, std::string fallback) {
        if (status == Status::PressureSingular) return std::string("nonmechanical_root");
        return status == Status::SupportChange || status == Status::IonicInsertion ? "support_insertion" : fallback;
    };
    const auto fail = [&](std::size_t row, int k, Status status, const epcsaft::PropertyActionDiagnostics* diagnostics = nullptr) {
        if (k >= branch.failures[row].first) return;
        const auto reason = status == Status::MissingThermochemistry ? "MissingThermochemistry"
            : status == Status::OutsideInterval ? "OutsideInterval" : status == Status::MissingMolarMass ? "MissingMolarMass"
            : status == Status::EnergyOrderUnavailable ? "EnergyOrderUnavailable" : "unavailable_derivative";
        auto message = "epcsaft_property:" + cause(status, reason) + ":" + std::to_string(static_cast<int>(status))
            + ":" + (caloric ? epcsaft::bindings::caloric_rows[row].first
                : first + row == layout.density ? "density" : std::to_string(first + row));
        if (status == Status::ThermalBoundary || status == Status::OutsideInterval)
            message += ": thermochemistry interval at T=" + epcsaft::core::optional_number(q[0]) + " K";
        if (diagnostics && status != Status::OutsideInterval && status != Status::MissingThermochemistry)
            message += "; site rank " + std::to_string(diagnostics->site_rank)
                + "; pivot ratio " + epcsaft::core::optional_number(diagnostics->site_pivot_ratio)
                + "; association residual " + epcsaft::core::optional_number(diagnostics->association_residual);
        if (diagnostics && diagnostics->first_numerical_failure)
            message += "; " + epcsaft::core::describe(*diagnostics->first_numerical_failure);
        branch.failures[row] = {k, std::move(message)};
    };
    branch.allocate(order);
    const auto weight = [&](std::size_t i) { return i >= 2 && i < first_parameter; };
    const auto project = [&](bool gradient, const auto& compute) {
        visit_partials(n, gradient, order == 2, [&](int i) { return live[i]; },
            [&](int degree, std::size_t i, std::size_t j, std::size_t packed) {
                const auto denominator = std::pow(sum, weight(i) + (degree == 2 && weight(j)));
                auto& derivatives = degree == 1 ? branch.gradients : branch.hessians;
                compute(degree, i, j, [&](std::size_t row, double action) {
                    derivatives[row][packed] = action / denominator
                        - (degree == 2 && weight(i) && weight(j)
                            ? (sigma[j - 2] * branch.gradients[row][i] + sigma[i - 2] * branch.gradients[row][j]) / sum
                            : 0.0);
                });
            });
    };
    const auto requested = phase == 0 ? epcsaft::DensityBranch::Liquid : epcsaft::DensityBranch::Vapor;
    const auto check_branch = [&](auto returned, auto count) {
        if ((context.require_phase_identity && returned == epcsaft::DensityBranch::Unspecified)
            || (returned != epcsaft::DensityBranch::Unspecified && returned != requested))
            throw std::runtime_error("epcsaft_property:branch_mismatch:requested=" + std::to_string(static_cast<int>(requested))
                + ":returned=" + std::to_string(static_cast<int>(returned)) + ":T=" + epcsaft::core::optional_number(q[0])
                + ":P=" + epcsaft::core::optional_number(q[1]) + ":stable_root_count="
                + (count ? std::to_string(*count) : "absent"));
    };
    if (osmotic) {
        using Request = epcsaft::OsmoticRequest;
        using Outcome = epcsaft::OsmoticPressureStatus;
        if (!point->chart) point->chart = std::make_unique<epcsaft::OsmoticPressureChart>();
        const auto& closure = point->chart->prepare(model, q[0], q[1], x, *context.solvent_index,
            exact ? Request::Exact : Request::ConstantVolume);
        if (closure.ln_solvent_activity)
            check_branch(closure.solution->returned_density_branch(), closure.solution->stable_root_count);
        const std::array values{closure.value(), closure.osmotic_pressure_constant_volume, closure.ln_solvent_activity};
        for (std::size_t row = exact ? 0 : 1; row < rows; ++row) {
            if (values[row]) branch.values[row] = *values[row];
            else {
                const auto status = closure.status == Outcome::PressureLimit ? "PressureLimit"
                    : closure.status == Outcome::NoCrossing ? "NoCrossing" : "Unresolved";
                branch.failures[row] = {0, std::string("epcsaft_property:") + status + ":" + std::to_string(first + row)
                    + ": " + closure.cause};
            }
        }
        if (exact) state.exact_order = order;
        // A refused shifted equality still supplies common-pressure values. Defer their actions to their own request.
        if (exact && !closure.value()) order = 0;
        if (order && closure.ln_solvent_activity) {
            std::vector<epcsaft::PressureActionDirection> axes;
            std::vector<std::size_t> index(n);
            for (std::size_t i = 0; i < n; ++i) if (live[i]) {
                index[i] = axes.size();
                axes.push_back(std::move(basis[i]));
            }
            if (!axes.empty()) {
                const auto derivatives = point->chart->derivatives(model, axes, order == 2);
                project(true, [&](int degree, std::size_t i, std::size_t j, const auto& store) {
                    const auto& actions = degree == 1 ? derivatives.first[index[i]] : derivatives.second[index[i]][index[j]];
                    for (std::size_t row = exact ? 0 : 1; row < rows; ++row) {
                        const auto& item = actions[row];
                        if (item.action && item.status == Status::Available) store(row, *item.action);
                        else fail(row, degree, item.status);
                    }
                });
            }
        }
    } else {
        auto observables = caloric ? std::vector<Observable>{} : responses
            ? std::vector{Observable::CompressibilityFactor, Observable::SpeedOfSound, Observable::IsothermalCompressibility,
                          Observable::IsobaricExpansivity, Observable::JouleThomsonCoefficient}
            : std::vector{Observable::TotalEnthalpy, Observable::LogFugacityCoefficient};
        if (caloric)
            for (const auto& row : epcsaft::bindings::caloric_rows) observables.push_back(row.second);
        const bool density_row = first == layout.density;
        bool initial = branch.order < 0;
        const auto evaluate_rows = [&](const HelmholtzModel::PressureAction& evaluate) {
            const auto run = [&](const std::vector<epcsaft::PressureActionDirection>& directions) {
                const auto batch = evaluate(directions);
                if (batch.density_status == Status::DensityUnavailable || !batch.molar_density) {
                    const auto& m = batch.density_message;
                    std::string root = batch.density_convergence ? "inner_iteration_failure" : "unavailable_derivative";
                    if (m.find("ambiguous") != std::string::npos) root = "ambiguous_branch";
                    if (m.find("no stable density root") != std::string::npos || m.find("density domain is empty") != std::string::npos)
                        root = "no_density_root";
                    throw std::runtime_error("epcsaft_property:" + cause(batch.density_status, root) + ":"
                        + std::to_string(static_cast<int>(batch.density_status)) + ":density:"
                        + (batch.diagnostics.first_numerical_failure ? epcsaft::core::describe(*batch.diagnostics.first_numerical_failure)
                            : batch.density_convergence ? epcsaft::core::describe(*batch.density_convergence) : "") + "; " + m);
                }
                check_branch(batch.diagnostics.returned_branch, batch.diagnostics.stable_root_count);
                std::vector<double> actions(rows);
                if (initial && density_row) branch.values[layout.density] = *batch.molar_density;
                const int degree = static_cast<int>(directions.size());
                if (degree && density_row) {
                    const auto density = degree == 1 && !batch.density_action.empty()
                        ? std::optional{batch.density_action.front()} : batch.density_mixed_action;
                    if (batch.density_status == Status::Available && density) actions[layout.density] = *density;
                    else fail(layout.density, degree, batch.density_status, &batch.diagnostics);
                }
                const auto start = density_row ? layout.molar_enthalpy : 0;
                for (std::size_t row = start; row < rows; ++row) {
                    const auto& item = batch.results[row - start];
                    if (initial && item.value) branch.values[row] = *item.value;
                    if (initial && !item.value) fail(row, 0, item.status, &batch.diagnostics);
                    actions[row] = item.action.value_or(0.0);
                    if (degree && (item.status != Status::Available || !item.action))
                        fail(row, degree, item.status, &batch.diagnostics);
                }
                initial = false;
                return actions;
            };
            if (initial && (order == 0 || !live[0])) run({});
            project(branch.order < 1 && order >= 1, [&](int degree, std::size_t i, std::size_t j, const auto& store) {
                const auto actions = degree == 1 ? run({basis[i]}) : run({basis[i], basis[j]});
                for (std::size_t row = 0; row < rows; ++row) store(row, actions[row]);
            });
        };
        model.pressure_actions(q[0], q[1], x, requested, observables, std::nullopt, &point->cold_root, evaluate_rows);
    }
    branch.order = std::max(branch.order, order);
    if (found != states.end()) states.erase(found);
    remember_state(states, std::move(state), 128);
    return states.front().rows;
}

// EqID solid_standard_gibbs on the record basis: l_s = ln K^rho_s(T, P0) + V_s (P - P0)/RT - dnu ln(P/(RT rho0)), rho0 =
// 1 mol/m^3, so sum_i nu_i (ln x_i + ln phi_i) = l_s at saturation. It depends on (T, P, theta) only.
void evaluate_solids(PropertyContext& context, const std::vector<double>& q, const std::vector<bool>& live, int order) {
    auto& rows = context.solid_rows;
    if (bitwise_equal(rows.q, q) && rows.live == live && rows.order >= order) return;
    const std::size_t S = context.solids.size(), n = q.size(), first = n - context.model->active_parameters().size();
    const auto model = context.model_for(q, first);
    std::vector<std::size_t> parameters;  // the live parameters: their first-order jets, and pairs at order 2
    for (std::size_t k = first; order >= 1 && k < n; ++k) if (live[k]) parameters.push_back(k - first);
    rows = {q, S, live};
    rows.allocate(order);
    rows.order = order;
    const double T = q[0], P = q[1], RT = epcsaft::GAS_CONSTANT_J_PER_MOL_K * T;
    eq::ReferenceJets jets;
    jets.temperature_order = live[0] ? std::max(order, 0) : 0;
    jets.parameters = parameters;
    if (order >= 2) jets.pairs = parameters;
    for (std::size_t s = 0; s < S; ++s) {
        const auto& solid = context.solids[s];
        const auto row = std::to_string(first + s) + ": solid " + solid.name + ": ";
        const auto fail = [&](int k, const char* cause, const std::string& detail) {
            if (k < rows.failures[s].first) rows.failures[s] = {k, "epcsaft_property:" + (cause + (":" + row)) + detail};
        };
        const double P0 = *solid.reference->reference_pressure_pa;
        eq::SolidLogK law;
        try {
            // Bounded laws check the system pressure. Their reference is still evaluated at P0.
            const double pressure = solid.pressure_min_pa || solid.pressure_max_pa ? P : P0;
            law = eq::solid_log_k(*model, T, pressure, context.reference, {solid}, jets)[0];
        } catch (const std::exception& error) {
            const bool outside = solid.outside_pressure_interval(P)
                || T < solid.correlation->temperature_min || T > solid.correlation->temperature_max;
            fail(0, outside ? "OutsideInterval" : "unavailable_derivative", error.what());
            continue;
        }
        const auto& C = law.reference;
        const double V = solid.molar_volume_m3_per_mol, dnu = std::accumulate(solid.stoichiometry.begin(), solid.stoichiometry.end(), 0.0);
        rows.values[s] = law.ln_k + law.scale + *C.partial() + V * (P - P0) / RT - dnu * std::log(P / RT);
        // A requested column the reference owner did not admit fails the row at its order.
        const auto column = [&](int k, std::size_t a, std::optional<std::size_t> i = {}, std::optional<std::size_t> j = {}) {
            const auto v = C.column(a, 0, i, j);
            if (v.state == epcsaft::ReferenceColumnState::Available) return v.value;
            fail(k, "unavailable_derivative", "reference column d^" + std::to_string(a) + "/dT; " + C.message);
            return 0.0;
        };
        if (!order) continue;
        auto& g = rows.gradients[s];
        if (live[0]) g[0] = *law.slope + column(1, 1) - V * (P - P0) / (RT * T) + dnu / T;
        if (live[1]) g[1] = V / RT - dnu / P;
        for (std::size_t k = first; k < n; ++k) if (live[k]) g[k] = column(1, 0, k - first);
        if (order < 2) continue;
        const auto h = [&](std::size_t i, std::size_t j) -> double& { return rows.hessians[s][packed_index(i, j)]; };
        if (live[0]) h(0, 0) = *law.curvature + column(2, 2) + 2.0 * V * (P - P0) / (RT * T * T) - dnu / (T * T);
        if (live[0] && live[1]) h(0, 1) = -V / (RT * T);
        if (live[1]) h(1, 1) = dnu / (P * P);
        for (std::size_t k = first; k < n; ++k) {
            if (live[0] && live[k]) h(0, k) = column(2, 1, k - first);
            for (std::size_t l = first; l <= k; ++l) if (live[l] && live[k]) h(l, k) = column(2, 0, l - first, k - first);
        }
    }
}

double property_value(arglist* arguments, EquilibriumOrder maximum, Prepared<PropertyContext>& prepared, bool caloric) {
    const int n = argument_count(arguments, 3, "property callback requires real arguments and three strings");
    const auto record = record_text(string_argument(arguments, n));
    auto& context = prepared.find(record, "property", [&] { return prepare_property(record); });
    const std::size_t c = context.model->parameters().component_count();
    if (std::size_t(n) != 2 + c + context.model->active_parameters().size()) reject("argument count differs");
    const eq::AslPropertyRows layout(c, context.solids.size());
    // Only the internal cache key extends past the last legacy selector.
    const auto end = layout.joule_thomson_coefficient + 1;
    const auto row = selector(arguments, n + 1, caloric ? epcsaft::bindings::caloric_rows.size() : end)
        + (caloric ? end : 0);
    const auto phase = selector(arguments, n + 2, 2);
    const std::vector<double> q(arguments->ra, arguments->ra + n);
    // Zero weights enter at their exact infinite-dilution limit.
    for (std::size_t i = 0; i < q.size(); ++i)
        if (!std::isfinite(q[i]) || (i < 2 + c && q[i] < 0.0) || (i < 2 && q[i] == 0.0))
            reject("T and P must be finite and positive, weights finite and nonnegative, parameters finite");
    if (!(std::accumulate(q.begin() + 2, q.begin() + 2 + c, 0.0) > 0.0)) reject("weights must have a positive sum");
    const Derivatives derivatives{arguments};
    const int order = derivatives.order(maximum);
    std::vector<bool> used(n);
    for (int i = 0; i < n; ++i) used[i] = derivatives.live(i);
    const auto first = caloric ? end : row >= layout.compressibility_factor ? layout.compressibility_factor
        : row >= layout.osmotic_pressure ? layout.osmotic_pressure : row >= layout.first_solid ? layout.first_solid : layout.density;
    const bool solid = row >= layout.first_solid && row < layout.osmotic_pressure;
    if (solid) evaluate_solids(context, q, used, order);
    else if (first == layout.osmotic_pressure && (!context.solvent_index || phase != 0))
        reject("osmotic properties require an explicit neutral solvent and liquid phase");
    const auto& branch = solid ? context.solid_rows
        : evaluate_property(context, phase, q, used, order, first, row == layout.osmotic_pressure);
    const auto r = row - first;
    if (branch.failures[r].first <= order) throw std::runtime_error(branch.failures[r].second);
    derivatives.write(order, [&](int degree, int, int, std::size_t entry) {
        return (degree == 1 ? branch.gradients : branch.hessians)[r][entry];
    });
    return branch.values[r];
}

struct IonicReferenceContext {
    IonicReferenceContext(std::unique_ptr<HelmholtzModel> snapshot, eq::AslIonicReference declaration)
        : model(std::move(snapshot)), reference(std::move(declaration)) {}

    const std::unique_ptr<const HelmholtzModel> model;
    const eq::AslIonicReference reference;
    std::array<double, 2> coordinates{};
    std::unique_ptr<epcsaft::IonicReferencePoint> center;
};

std::unique_ptr<IonicReferenceContext> prepare_ionic_reference(std::string_view record) {
    RecordReader reader(record);
    eq::AslModelRecord snapshot;
    epcsaft::policy::SolverOptions options;
    eq::AslIonicReference reference;
    eq::visit(reader, snapshot, options, reference);
    reader.finish();
    auto model = snapshot.make_model(options);
    epcsaft::validate_ionic_reference(model->parameters(), reference.solvent_fractions, reference.ions,
                                      reference.stoichiometry);
    return std::make_unique<IonicReferenceContext>(std::move(model), std::move(reference));
}

double ionic_reference_value(arglist* arguments) {
    if (arguments) arguments->Errmsg = nullptr;
    try {
        const int n = argument_count(arguments, 2, "ionic reference callback requires T, P, record and ion selector");
        if (!arguments || !arguments->ra || n != 2) reject("ionic reference requires exactly two real arguments");
        const std::array q{arguments->ra[0], arguments->ra[1]};
        for (double coordinate : q)
            if (!(coordinate > 0) || !std::isfinite(coordinate)) reject("T and P must be finite and positive");
        const auto record = record_text(string_argument(arguments, n));
        const auto ion = selector(arguments, n + 1, 2);
        auto& prepared = prepared_records.ionic_reference;
        const std::lock_guard lock(prepared.mutex);
        auto& context = prepared.find(record, "ionic_reference", [&] { return prepare_ionic_reference(record); });
        if (!context.center || context.coordinates != q) {
            context.center = std::make_unique<epcsaft::IonicReferencePoint>(
                *context.model, q[0], q[1], context.reference.solvent_fractions);
            context.coordinates = q;
        }
        const auto component = context.reference.ions[ion];
        const double value = context.center->log_fugacity(component, 0, 0);
        const Derivatives derivatives{arguments};
        derivatives.write(derivatives.order(EquilibriumOrder::Exact), [&](int degree, int i, int j, std::size_t) {
            const int nt = (i == 0) + (degree == 2 && j == 0);
            return context.center->log_fugacity(component, nt, degree - nt);
        });
        return value;
    } catch (const std::exception& error) {
        callback_error = std::string("epcsaft_ionic_reference:") + error.what();
    }
    return report_failure(arguments, "epcsaft_ionic_reference");
}
