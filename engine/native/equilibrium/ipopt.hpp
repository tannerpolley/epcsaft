#pragma once
#include "core/convergence.hpp"
#include "equilibrium/problem.hpp"
#include "equilibrium/sparse_ipopt_lock.hpp"
#include "core/trace.hpp"
#include <IpIpoptApplication.hpp>
#include <algorithm>
#include <cmath>
#include <map>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <optional>
#include "core/numerical_policy.hpp"
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

namespace epcsaft::equilibrium {
inline const char* solver_status_name(Ipopt::SolverReturn status) noexcept {
    switch (status) {
    case Ipopt::SUCCESS: return "SUCCESS";
    case Ipopt::MAXITER_EXCEEDED: return "MAXITER_EXCEEDED";
    case Ipopt::CPUTIME_EXCEEDED: return "CPUTIME_EXCEEDED";
    case Ipopt::WALLTIME_EXCEEDED: return "WALLTIME_EXCEEDED";
    case Ipopt::STOP_AT_TINY_STEP: return "STOP_AT_TINY_STEP";
    case Ipopt::STOP_AT_ACCEPTABLE_POINT: return "STOP_AT_ACCEPTABLE_POINT";
    case Ipopt::LOCAL_INFEASIBILITY: return "LOCAL_INFEASIBILITY";
    case Ipopt::USER_REQUESTED_STOP: return "USER_REQUESTED_STOP";
    case Ipopt::FEASIBLE_POINT_FOUND: return "FEASIBLE_POINT_FOUND";
    case Ipopt::DIVERGING_ITERATES: return "DIVERGING_ITERATES";
    case Ipopt::RESTORATION_FAILURE: return "RESTORATION_FAILURE";
    case Ipopt::ERROR_IN_STEP_COMPUTATION: return "ERROR_IN_STEP_COMPUTATION";
    case Ipopt::INVALID_NUMBER_DETECTED: return "INVALID_NUMBER_DETECTED";
    case Ipopt::TOO_FEW_DEGREES_OF_FREEDOM: return "TOO_FEW_DEGREES_OF_FREEDOM";
    case Ipopt::INVALID_OPTION: return "INVALID_OPTION";
    case Ipopt::OUT_OF_MEMORY: return "OUT_OF_MEMORY";
    case Ipopt::INTERNAL_ERROR: return "INTERNAL_ERROR";
    case Ipopt::UNASSIGNED: return "UNASSIGNED";
    }
    return "UNKNOWN";
}

// The fatal Ipopt application returns (IpReturnCodes_inc.h) by name; any other code by value.
inline std::string application_return_name(Ipopt::ApplicationReturnStatus code) {
    switch (code) {
    case Ipopt::Solve_Succeeded: return "Solve_Succeeded";
    case Ipopt::Solved_To_Acceptable_Level: return "Solved_To_Acceptable_Level";
    case Ipopt::Infeasible_Problem_Detected: return "Infeasible_Problem_Detected";
    case Ipopt::Search_Direction_Becomes_Too_Small: return "Search_Direction_Becomes_Too_Small";
    case Ipopt::Diverging_Iterates: return "Diverging_Iterates";
    case Ipopt::User_Requested_Stop: return "User_Requested_Stop";
    case Ipopt::Feasible_Point_Found: return "Feasible_Point_Found";
    case Ipopt::Maximum_Iterations_Exceeded: return "Maximum_Iterations_Exceeded";
    case Ipopt::Restoration_Failed: return "Restoration_Failed";
    case Ipopt::Error_In_Step_Computation: return "Error_In_Step_Computation";
    case Ipopt::Maximum_CpuTime_Exceeded: return "Maximum_CpuTime_Exceeded";
    case Ipopt::Not_Enough_Degrees_Of_Freedom: return "Not_Enough_Degrees_Of_Freedom";
    case Ipopt::Invalid_Number_Detected: return "Invalid_Number_Detected";
    case Ipopt::Invalid_Problem_Definition: return "Invalid_Problem_Definition";
    case Ipopt::Invalid_Option: return "Invalid_Option";
    case Ipopt::Unrecoverable_Exception: return "Unrecoverable_Exception";
    case Ipopt::NonIpopt_Exception_Thrown: return "NonIpopt_Exception_Thrown";
    case Ipopt::Insufficient_Memory: return "Insufficient_Memory";
    case Ipopt::Internal_Error: return "Internal_Error";
    default: return std::to_string(static_cast<int>(code));
    }
}

std::string select_ipopt_linear_solver(Ipopt::OptionsList* options,
    std::optional<std::size_t> augmented_bound = {});

Ipopt::ApplicationReturnStatus optimize_dense_kkt(Ipopt::IpoptApplication& app,
    const Ipopt::SmartPtr<Ipopt::TNLP>& nlp, core::Scope& scope);

inline void observe_ipopt(IpoptDiagnostics& d, core::Scope* scope, const IpoptIteration& iteration) {
    ++d.callbacks;
    if (iteration.mode == int(Ipopt::RestorationPhaseMode) && (!d.last || d.last->mode != iteration.mode)) {
        ++d.restoration_entries;
        if (!d.first_restoration_iteration) d.first_restoration_iteration = iteration.iteration;
    }
    d.last = iteration;
    if (auto* log = ipopt_iteration_log())
        log->push_back({(log->empty() ? 0 : log->back().run) + (iteration.iteration == 0), iteration});
    if (scope) scope->probe("ipopt_iteration",
        {double(iteration.mode), iteration.objective, iteration.inf_pr, iteration.inf_du, iteration.mu, iteration.step_norm, iteration.regularization,
         iteration.alpha_pr, iteration.alpha_du, double(iteration.line_search_trials)}, iteration.iteration);
}

// One checked option/lifecycle owner for exact curvature and estimation's BFGS.
inline std::pair<Ipopt::ApplicationReturnStatus, Ipopt::ApplicationReturnStatus> run_ipopt(
    const Ipopt::SmartPtr<Ipopt::TNLP>& nlp, double tolerance, int iterations,
    double seconds, bool exact, double objective_factor, std::map<std::string, double>* consumed = nullptr,
    double requested_row = 0.0, const std::function<bool(double)>& warm = {}, std::string* solver = nullptr, bool amount_limited = false, bool feasibility = false, bool free_pressure = false, bool nonreacting_multiphase = false, bool positive_liquid_restart = false) {
    const double dual_tolerance = tolerance * std::max(1.0, 1.0 / objective_factor);
    if (!(tolerance > 0.0) || !std::isfinite(tolerance) || !(dual_tolerance > 0.0) || !std::isfinite(dual_tolerance))
        throw std::invalid_argument("EQUILIBRIUM_ROW_RESIDUAL=" + core::optional_number(requested_row)
            + " objective_factor=" + core::optional_number(objective_factor) + " produces invalid inner target="
            + core::optional_number(tolerance) + " or dual_inf_tol=" + core::optional_number(dual_tolerance));
    core::Scope lifecycle("ipopt_application");
    const char* options_file = std::getenv("EPCSAFT_IPOPT_OPTIONS_FILE");
    const bool from_file = options_file && *options_file;
    // Keep the guard alive through application and journal teardown.
    struct SparseAttempt {
        bool held = false;
        ~SparseAttempt() { if (held) epcsaft_sparse_ipopt_unlock(); }
    } sparse_attempt;
    // Clones share this thread's option registry and journalist (#646); an options file's output_file must not.
    thread_local const Ipopt::SmartPtr<Ipopt::IpoptApplication> base = ::IpoptApplicationFactory();
    Ipopt::SmartPtr<Ipopt::IpoptApplication> logged;
    Ipopt::SmartPtr<Ipopt::IpoptApplication> app;
    // Stage options before cloning so backend selection cannot open the trace journal.
    Ipopt::OptionsList pending(base->RegOptions(), base->Jnlst());
    auto* options = &pending;
    if (from_file) {
        app = ::IpoptApplicationFactory();
        options = Ipopt::GetRawPtr(app->Options());
    }
    const auto admit = [](bool ok, const char* name) {
        if (!ok) throw std::invalid_argument(std::string("Ipopt option rejected: ") + name);
    };
    const auto set = [&](const char* name, auto value, bool preserve_file_value = false) {
        using Value = decltype(value);
        if constexpr (std::is_integral_v<Value>)
            admit(preserve_file_value ? options->SetIntegerValueIfUnset(name, value) : options->SetIntegerValue(name, value), name);
        else if constexpr (std::is_floating_point_v<Value>)
            admit(preserve_file_value ? options->SetNumericValueIfUnset(name, value) : options->SetNumericValue(name, value), name);
        else admit(preserve_file_value ? options->SetStringValueIfUnset(name, value) : options->SetStringValue(name, value), name);
    };
    set("print_level", 0);
    set("sb", "yes");  // no banner on stdout
    set("nlp_scaling_method", "none");
    set("obj_scaling_factor", objective_factor);
    set("hessian_approximation", exact ? "exact" : "limited-memory");
    for (const auto* name : {"tol", "acceptable_tol", "constr_viol_tol"})
        set(name, tolerance);
    // ALG-EQUILIBRIUM: the absolute dual stop follows the extensive objective basis.
    set("dual_inf_tol", dual_tolerance);
    set("acceptable_iter", 0);
    set("max_iter", iterations);
    if (seconds > 0.0) set("max_wall_time", seconds);
    if (!exact) {
        set("limited_memory_update_type", "bfgs");
        set("compl_inf_tol", tolerance);
    }
    // Lock both triggers before parsing a diagnostic file: rollback invalidates the saved amount base.
    if (amount_limited) for (const auto* name : {"watchdog_shortened_iter_trigger", "resto.watchdog_shortened_iter_trigger"})
        admit(options->SetIntegerValue(name, 0, false), name);
    if (from_file) {
        std::error_code error;
        std::ifstream input;
        if (std::filesystem::is_regular_file(options_file, error)) input.open(options_file);
        if (!input.is_open() || !input.good())
            throw IpoptOptionsFileError(std::string("EPCSAFT_IPOPT_OPTIONS_FILE must name a readable regular file: ") + options_file);
        try {
            // Use Ipopt's own parser before Initialize opens the diagnostic output file.
            options->ReadFromStream(*app->Jnlst(), input);
        } catch (const Ipopt::OPTION_INVALID& error) {
            error.ReportException(*app->Jnlst(), Ipopt::J_ERROR);
            return {Ipopt::Invalid_Option, Ipopt::Invalid_Option};
        }
    }
    std::string ma57_option;
    if (from_file) {
        for (const auto& [name, setting] : app->RegOptions()->RegisteredOptionsList()) {
            if (name.compare(0, 5, "ma57_") != 0) continue;
            for (const std::string& prefix : {std::string{}, std::string{"resto."}}) {
                Ipopt::Index integer;
                Ipopt::Number number;
                std::string value;
                const bool specified = setting->Type() == Ipopt::OT_Integer ? options->GetIntegerValue(name, integer, prefix)
                    : setting->Type() == Ipopt::OT_Number ? options->GetNumericValue(name, number, prefix)
                    : options->GetStringValue(name, value, prefix);
                if (specified) {
                    ma57_option = prefix + name;
                    break;
                }
            }
            if (!ma57_option.empty()) break;
        }
    }
    bool dense_bound_applies = exact && ma57_option.empty();
    if (from_file && dense_bound_applies) {
        // Exact Gibbs has equality rows only. These Ipopt settings can add rows
        // or require a different linear system implementation.
        std::string hessian_mode, fixed_variables, scaling;
        bool replace_bounds = false, inexact_algorithm = false;
        options->GetStringValue("hessian_approximation", hessian_mode, "");
        options->GetStringValue("fixed_variable_treatment", fixed_variables, "");
        options->GetBoolValue("replace_bounds", replace_bounds, "");
        if (from_file && app->RegOptions()->RegisteredOptionsList().count("inexact_algorithm"))
            options->GetBoolValue("inexact_algorithm", inexact_algorithm, "");
        const bool external_scaling = options->GetStringValue("linear_system_scaling", scaling, "") && scaling != "none";
        const bool restoration_scaling = options->GetStringValue("linear_system_scaling", scaling, "resto.") && scaling != "none";
        dense_bound_applies = hessian_mode == "exact" && fixed_variables != "make_constraint" && !replace_bounds
            && !inexact_algorithm && !external_scaling && !restoration_scaling;
    }
    std::optional<std::size_t> augmented_bound;
    if (dense_bound_applies) {
        Ipopt::Index variables = 0, equalities = 0, jacobian = 0, hessian = 0;
        Ipopt::TNLP::IndexStyleEnum style;
        if (nlp->get_nlp_info(variables, equalities, jacobian, hessian, style))
            augmented_bound = static_cast<std::size_t>(variables) + static_cast<std::size_t>(equalities);
    }
    const std::string backend = select_ipopt_linear_solver(options, augmented_bound);
    const bool dense = backend == "dense";
    if (!dense || from_file) {
        epcsaft_sparse_ipopt_lock();
        sparse_attempt.held = true;
    }
    if (!from_file) {
        if (auto* trace = core::current_trace(); trace && trace->ipopt_log) {
            auto& request = *trace->ipopt_log;
            using Application = Ipopt::SmartPtr<Ipopt::IpoptApplication>;
            if (!request.attempted) {
                request.attempted = true;
                auto holder = std::make_shared<Application>(::IpoptApplicationFactory());
                if ((*holder)->OpenOutputFile(request.destination, Ipopt::EJournalLevel(request.print_level))) {
                    (*holder)->Jnlst()->GetJournal("OutputFile:" + request.destination)->SetPrintLevel(Ipopt::J_MAIN,
                        Ipopt::EJournalLevel(std::min(request.print_level, int(Ipopt::J_ITERSUMMARY))));
                    request.application = std::move(holder);
                } else {
                    request.error = "Ipopt log could not be opened";
                    trace->incomplete = true;
                }
            }
            if (request.application) logged = *std::static_pointer_cast<Application>(request.application);
        }
        app = Ipopt::IsValid(logged) ? logged->clone() : base->clone();
        options = Ipopt::GetRawPtr(app->Options());
        *options = pending;
        options->SetRegisteredOptions(app->RegOptions());
        options->SetJournalist(app->Jnlst());
    }
    const auto initialized = app->Initialize("");
    if (initialized != Ipopt::Solve_Succeeded) return {initialized, initialized};
    if (!ma57_option.empty() && backend != "ma57")
        throw IpoptOptionsFileError("Ipopt option " + ma57_option + " requires MA57");
    if (dense) {
        std::string scaling;
        for (const auto* prefix : {"", "resto."})
            if (options->GetStringValue("linear_system_scaling", scaling, prefix) && scaling != "none")
                throw IpoptOptionsFileError("dense KKT solver requires linear_system_scaling=none");
        // A registered sparse dispatch value keeps Ipopt's standard augmented-system builder.
        set("linear_solver", "mumps");
    } else {
        set("linear_solver", backend, from_file);
    }
    if (backend == "ma57") {
        set("ma57_pivot_order", 2, from_file);          // AMD, as measured in #509
        set("ma57_automatic_scaling", "yes", from_file); // unscaled, a trace moiety row reads as dependent
    }
    const bool scaled_pivoting = uses_scaled_pivoting(backend);
    // ALG-EQUILIBRIUM: a relaxed zero amount lets a vanished phase lower the objective.
    const bool relax = amount_limited && (feasibility ? !(free_pressure && scaled_pivoting) : !nonreacting_multiphase);
    set("bound_relax_factor", relax ? (feasibility ? 1e-8 : 1e-12) : 0.0, from_file);
    if (feasibility && !scaled_pivoting) set("recalc_y", "yes", from_file);
    if (positive_liquid_restart || (feasibility && scaled_pivoting))
        set("mu_strategy", positive_liquid_restart || free_pressure ? "adaptive" : "monotone", from_file);
    if (consumed) for (const auto* name : {"tol", "acceptable_tol", "constr_viol_tol", "dual_inf_tol"}) {
        admit(options->GetNumericValue(name, (*consumed)[name], ""), name);
    }
    Ipopt::Index cap = iterations;
    if (consumed && options->GetIntegerValue("max_iter", cap, "")) (*consumed)["max_iter"] = cap;
    if (consumed) options->GetNumericValue("bound_push", (*consumed)["bound_push"], "");  // populated when unset; false then
    if (warm) {
        double cap = 0.0;
        if (!from_file) options->GetNumericValue("warm_start_mult_init_max", cap, "");
        if (warm(cap)) {
            set("warm_start_init_point", "yes");
            for (const auto* name : {"warm_start_bound_push", "warm_start_bound_frac", "warm_start_mult_bound_push",
                                    "warm_start_slack_bound_push", "warm_start_slack_bound_frac"})
                set(name, policy::EQUILIBRIUM_WARM_PUSH.value);
            set("mu_strategy", "monotone");
            set("mu_init", policy::EQUILIBRIUM_WARM_MU.value);
        }
    }
    if (lifecycle.diagnostics_on()) {
        double bound_relaxation;
        bool recalc_y;
        std::string strategy;
        options->GetNumericValue("bound_relax_factor", bound_relaxation, "");
        options->GetBoolValue("recalc_y", recalc_y, "");
        options->GetStringValue("mu_strategy", strategy, "");
        lifecycle.probe("ipopt_backend_options", {bound_relaxation, double(recalc_y), double(strategy == "adaptive")}, 0, backend.c_str());
    }
    core::Scope optimize("ipopt_optimize");
    if (solver) *solver = backend;
    return {initialized, dense ? optimize_dense_kkt(*app, nlp, optimize) : app->OptimizeTNLP(nlp)};
}
}  // namespace epcsaft::equilibrium
