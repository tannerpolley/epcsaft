#pragma once
#include "core/export.hpp"

#include "core/physical_constants.hpp"

#include <limits>
#include <array>
#include <cmath>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>

namespace epcsaft::policy {

enum class Category {
    ThermodynamicConstraint = 2,
    AlgorithmTolerance = 3,
};

struct Tolerance final {
    const char* name;
    double value;
    Category category;
    const char* source;
    const Tolerance* upstream = nullptr;
    double factor = 1.0;
};

constexpr Tolerance derived(const Tolerance& upstream, double factor,
                            const char* name, const char* why) {
    if (!(factor >= 1.0)) throw "derived tolerance tighter than its input";
    return {name, upstream.value * factor, Category::AlgorithmTolerance, why,
            &upstream, factor};
}

// Registry order is part of the diagnostics catalog.
#define EPC_TOLERANCES(A, C, D, E) \
    A(CHARGE_FORM_FACTOR_SERIES_SWITCH, 0.5, "charge_form_factor_recurrence: sinc and variance through degree 20") \
    A(EQUILIBRIUM_WARM_PUSH, 1.0e-6, "Ipopt 3.11.9 manual, Warm-Starting Capabilities via AMPL; #505") \
    A(EQUILIBRIUM_WARM_MU, 1.0e-6, "Ipopt 3.11.9 manual, monotone initial barrier for similar active sets; #505") \
    C(CLOSE_PACKING_FRACTION, PI / (3.0 * 1.4142135623730951), "equal-sphere face-centred-cubic admission bound; eta >= value is a domain failure") \
    C(SITE_FRACTION_FLOOR, 0.0, "X_a is the unbonded fraction of site a, so 0 < X_a <= 1") \
    C(SITE_FRACTION_CEILING, 1.0, "X_a is the unbonded fraction of site a, so 0 < X_a <= 1") \
    A(ASSOCIATION_RESIDUAL, 2.0e-13, "Newton reaches it in 3-8 steps from a warm start") \
    A(ASSOCIATION_ACTION_RESIDUAL, 1.0e-10, "approved P4 normalized mass-action coefficient residual; exceeding it makes the action unavailable") \
    A(ASSOCIATION_MAX_ITERATIONS, 50.0, "budget; measured 3-8 Newton steps") \
    A(ASSOCIATION_BOUNDARY_FRACTION, 0.9, "fraction-to-boundary: a damped Newton step keeps X_a >= 0.1 X_a") \
    A(ASSOCIATION_JACOBIAN_CONDITION, 1.0e-13, "relative pivot floor in the dense solve") \
    A(ASSOCIATION_JACOBIAN_RANK, std::numeric_limits<double>::epsilon(), "FullPivLU relative rank base; multiply by the site count") \
    D(DENSITY_ROOT_RESIDUAL, ASSOCIATION_RESIDUAL, 5.0, "bracketed Newton on the reduced pressure residual; the tolerance is on " \
        "the reduced residual; publish the bracket endpoint with smaller |P_calc-P_target|; " \
        "relative pressure error is |r|/Z_target, with Z_target=P_target/(rho R T)") \
    A(DENSITY_PRESSURE_RELATIVE_RESIDUAL, 1e-7, "#471 Gross cold-liquid pressure closure") \
    A(DENSITY_MAX_ITERATIONS, 60.0, "budget for each root refinement, spinodal bisection and slope-minimum search") \
    A(DENSITY_DIAGNOSTIC_ABSOLUTE_WIDTH, 1e-9, "default bracket width in mol/m3; refinement continues until this and the log width are met") \
    A(DENSITY_DIAGNOSTIC_LOG_WIDTH, 1e-14, "default log-density bracket width; refinement continues until this and the absolute width are met") \
    A(DENSITY_DIAGNOSTIC_MAX_EVALUATIONS, 100000, "default work budget; exhaustion leaves a partial diagnostic") \
    A(DENSITY_DIAGNOSTIC_MAX_SECONDS, 60.0, "default elapsed-time budget in seconds; exhaustion leaves a partial diagnostic") \
    A(DENSITY_DIAGNOSTIC_NODES, 513, "default geometric scan resolution; crossings between nodes may be missed") \
    A(DENSITY_DIAGNOSTIC_LOWER, 1e-3, "default scan lower density in mol/m3; crossings below it are not scanned") \
    A(DENSITY_BRACKET_INTERVALS, 40.0, "coarse log-density scan; slope zeros separate stable brackets before safeguarded Newton") \
    A(DENSITY_LOWER_FRACTION, 1.0e-8, "fraction of the ideal-gas density P/RT where the log scan starts; a root lies above it unless Z > 1e8") \
    A(DENSITY_UPPER_FRACTION, 0.999, "fraction of the model's close-packing molar density where the log scan stops") \
    A(DENSITY_BISECTION_FRACTION, 0.5, "bracket midpoint of the safeguarded Newton and the fold bisection") \
    A(DENSITY_ANCHOR_LOG_WINDOW, 0.009950330853168083, "approved P2 local density envelope log1p(0.01)") \
    A(DENSITY_ANCHOR_SCAN_INTERVALS, 5.0, "approved P2 centered local anchor uniqueness scan") \
    A(DENSITY_ANCHOR_REGULARITY, DENSITY_ANCHOR_LOG_WINDOW.value / 100.0, "admitted relative density error of an anchored root, one hundredth of DENSITY_ANCHOR_LOG_WINDOW") \
    A(DENSITY_SLOPE_SEPARATION, 1.0e-6, "relative density separation above which two samples' P_rho order is inspected; not a rounding bound") \
    A(DENSITY_STRUCTURE_ROUNDOFF, 16.0 * std::numeric_limits<double>::epsilon() / (1.0 - 16.0 * std::numeric_limits<double>::epsilon()), "ALG-DENSITY local derivative assembly and comparison gamma_16") \
    A(COMPOSITION_SUM_TOLERANCE, 1.0e-12, "absolute defect of a unit sum or charge balance of O(1) terms, about 4500 ulp at 1") \
    A(REFERENCE_LOG_FLOOR, 1.0e-12, "#469 and CODING_STANDARDS: normalized arithmetic floor for Henry log fugacity endpoints") \
    A(OSMOTIC_MOLALITY_FLOOR, 1.0e-8, "owner decision #214: common-pressure scalar cancellation reporting floor, mol/kg") \
    A(EQUILIBRIUM_COMPOSITION_BOX, 1.0e-8, "Pereira 2012 inner-problem composition bound; a regularising barrier, not a solution domain or accuracy bound") \
    A(EQUILIBRIUM_BOX_INVENTORY_FRACTION, 1.0e-2, "largest fraction of a species' attainable inventory held by the composition box; not an accuracy bound") \
    A(EQUILIBRIUM_BOX_FLOOR, 1.0e-20, "dimensionless lower bound of the all-free optimizer log-composition box; not a solution domain or accuracy bound") \
    A(EQUILIBRIUM_HELD_FRACTION, 0x1p-511, "nominal mole fraction for a classified trace species") \
    A(PHASE_DISAPPEARANCE_AMOUNT, 1.0e-8, "dimensionless n_phase/feed_total; provisional free-phase disappearance topology cutoff and interior guard of the " "split seed; not a stability result or accuracy bound") \
    A(EQUILIBRIUM_AMOUNT_STEP_RETENTION, 0.1, "dimensionless kappa_N: an optimizer trial point keeps at least kappa_N of each free phase amount's distance to " "its relaxed lower bound at the search base (ALG-EQUILIBRIUM); provisional numerical choice, not an amount floor, " "stability result or accuracy bound") \
    A(FIT_FUNCTION_TOLERANCE, 1.0e-12, "relative cost decrease below which the trust-region iteration stops") \
    A(FIT_GRADIENT_TOLERANCE, 1.0e-12, "infinity norm of the projected optimizer-coordinate gradient at which the fit stops") \
    A(FIT_PARAMETER_TOLERANCE, 1.0e-10, "relative optimizer-coordinate step below which the fit stops") \
    A(FIT_ACTIVE_BOUND_DISTANCE, 1.0e-4, "optimizer-coordinate distance to a bound below which the coordinate is on the bound") \
    A(LOG_RATIO_NEAR_UNITY, 0.5, "relative half-band around unity inside which ln(y / y_obs) is evaluated by log1p") \
    A(FIT_RANK_RECIPROCAL_CONDITION, 1.0e-14, "reciprocal condition number separating an identifiable direction from a null direction") \
    A(FIT_DENSITY_PARAMETER_FRACTION, 0.10, "abs(new-old)/max(1,abs(new),abs(old)); includes held diameters") \
    A(ADDITION_MATERIAL_BALANCE, 1.0e-12, "#210: component feed balance divided by max(1 mol, endpoint feed amounts); " "admission of two declared endpoints and of stability inventory conservation, independent of equilibrium stopping error") \
    E(EQUILIBRIUM_ROW_RESIDUAL, 1.0e-10, AlgorithmTolerance, "dimensionless equilibrium-row infinity norm; two decades above the " "association residual entering the assembly floor") \
    A(RANK_PROBE_PERMITTIVITY_DENOMINATOR, 0.5, "Owner decision 2026-11-17: below this denominator, scale charged rank-probe " "weights to reach the margin. The generic composition is not a non-ideal solve start.") \
    A(EQUILIBRIUM_TRIAL_LOG_STEP, 4.61512051684126, "largest log mole fraction or log packing change per optimized-trial polish proposal; " "an empirical retention policy, not an accuracy bound") \
    A(EQUILIBRIUM_ACTION_BACKWARD_ERROR, 1.0e-10, "normwise backward error of each implicit Taylor solve; catches a stale " "Jacobian or jet mismatch") \
    A(EQUILIBRIUM_ACTION_FORWARD_ERROR, 1.0e-6, "first-order relative forward-error bound 2 cond_inf(J) eta of each Taylor " "coefficient; owner decision 2026-09-23 (#87)") \
    A(EQUILIBRIUM_HEAT_CAPACITY_ADJOINT_ERROR_FACTOR, 32.0, "#232 stage 2: power-of-two ceiling of max mixed forward backward error / max(thermal, directional, adjoint backward errors, 2^-53), measured 28.21927720936506") \
    A(EQUILIBRIUM_INNER_TOLERANCE_FACTOR, 0.1, "provisional decade below the caller row criterion for the Ipopt tol, acceptable_tol, " "constr_viol_tol and the objective-normalized dual stop; the caller criterion classifies rows") \
    A(COUNTERCURRENT_LINK_TOLERANCE, 0.0, "caller supplies the maximum admitted inlet and outlet discrepancy in mol; no default") \
    A(EQUILIBRIUM_POLISH_STEPS, 3.0, "raw-contracting Newton steps at positive compositions, more while raw rows exceed the caller " "criterion; return the last iterate meeting the criterion, or the lowest classified residual if none does") \
    A(SUPERANCILLARY_RELATIVE_ERROR, 1e-12, "#477 approved reference-inclusive relative error budget") \
    A(SUPERANCILLARY_CRITICAL_RATIO, 0.999, "#477 default upper limit as T/Tc; an explicit limit can request a closer approach") \
    A(SUPERANCILLARY_SEED_STEP, 0.02, "#477 second saturation node for critical seeding, relative to the first temperature") \
    A(SUPERANCILLARY_MAX_SPLITS, 16.0, "#477 maximum consecutive dyadic halvings before refusing an unresolved interval") \
    A(TWO_DENSITY_FORWARD_ERROR, 1e-10, "#854 owner-approved log-density error target; exceeding it engages wider evaluation") \
    A(MIXTURE_FORWARD_ERROR, 1e-7, "#864 physical relative pressure/log-density, absolute mole-fraction and feed-scaled amount error target; exceeding it engages wider evaluation") \
    A(EQUILIBRIUM_POLISH_CORRECTION, 1.0e-12, "#272 scaled undamped Newton correction and forward-error estimate; local termination, not a state-error certificate") \
    A(EQUILIBRIUM_TRACE_MOIETY_FRACTION, 1.0e-6, "largest moiety size, per mol of feed, whose balance row is judged relative to that size; not an accuracy bound") \
    A(EQUILIBRIUM_START_SPECIATION_STEP, 1.0e-6, "largest log-amount Newton step at which the ideal start speciation stops; a start, not an accuracy bound") \
    A(EQUILIBRIUM_START_PRESSURE_STEP, 1.0e-3, "boundary start step; not an accuracy bound") \
    A(EQUILIBRIUM_START_PRESSURE_PASSES, 8.0, "boundary start passes; not an accuracy bound") \
    A(EQUILIBRIUM_MAX_ITERATIONS, 200.0, "budget; analytic equilibrium Jacobian with Ipopt") \
    A(TANGENT_PLANE_SUBSTITUTIONS, 5.0, "count; Michelsen 1982 eq. 19 steps before eqs. 25-27, as in FeOs stability_analysis") \
    A(EQUILIBRIUM_CALORIC_SEED_ITERATIONS, 20.0, "budget of the discardable PH/PS fixed-T seed; converged seeds took 4-14 (#579)") \
    A(COOLING_RATIO, 0.95, "T_(j+1)/T_j of #565 recovery sources and #610 PH/PS starts") \
    A(EQUILIBRIUM_RECOVERY_SOURCES, 8.0, "#565 lead-approved finite source schedule, ten retries per continuation step") \
    A(EQUILIBRIUM_RECOVERY_WORK, 512.0, "#565 lead-approved added iterations and continuation attempts") \
    A(EQUILIBRIUM_RECOVERY_EVALUATIONS, 2048.0, "#565 objective/polish evaluations of one recovery allowance, 4x its work") \
    A(EQUILIBRIUM_RECOVERY_HESSIAN_CALLS, 1024.0, "#565 Hessian callbacks of one recovery allowance, 2x its work") \
    A(PHASE_COINCIDENCE_DISTANCE, 1.0e-6, "phase amount columns become numerically dependent below this composition " "or log-packing distance") \
    A(PACKING_FRACTION_CEILING, 0.74, "fluid-coordinate ceiling below close packing") \
    A(PACKING_FRACTION_FLOOR, std::numeric_limits<double>::min(), "smallest positive normal double, the packing-fraction coordinate floor; evaluability is " "decided by the calculation's own finite-value checks") \
    A(PACKING_FRACTION_BOX_FLOOR, 1.0e-12, "lower ln eta bound of multi-phase and feasibility-cell optimizer boxes; its barrier is the " "#314 trust region") \
    A(ION_MIXING_JOIN_LOW, 0.5, "#467 R3 lower end of the logarithmic series and Chebyshev overlap") \
    A(ION_MIXING_JOIN_HIGH, 2.0, "#467 R3 upper end of the degree-40 logarithmic series bound through order three") \
    A(EBELING_MAX_B, 30.0, "#467 R1 certified upper bound of the ion-pair strength domain") \
    A(EBELING_LAST_M, 44.0, "#467 Addendum 1 geometric tail below binary64 unit roundoff through Helmholtz order five at b=30") \
    A(SCREENING_SERIES_SWITCH, 0.2, "crossover of closed-form cancellation and the 24-term series truncation in chi and its derivatives") \
    A(FLOOR_MARGIN, 10.0, "provisional guessed decade of slack across first-order bound norm inequalities; " "predicate: residual <= FLOOR_MARGIN * floor; failure meaning: classified " "converged_to_floor; numerical adequacy/calibration remains open, not an accuracy bound") \
    A(STALL_WINDOW, 5.0, "provisional guessed window below Ipopt acceptable_iter default 15; predicate: " "residual history has STALL_WINDOW entries without contraction; failure meaning: " "classified stalled; numerical adequacy/calibration remains open, not an accuracy bound")

#define EPC_POLICY_CONSTANT(name, ...) inline constexpr auto name = __VA_ARGS__;
#define EPC_POLICY_VALUE(name, value, category, source) \
    EPC_POLICY_CONSTANT(name, Tolerance{#name, value, Category::category, source})
#define EPC_POLICY_DERIVED(name, upstream, factor, source) \
    EPC_POLICY_CONSTANT(name, derived(upstream, factor, #name, source))
#define EPC_POLICY_ALGORITHM(name, value, source) EPC_POLICY_VALUE(name, value, AlgorithmTolerance, source)
#define EPC_POLICY_CONSTRAINT(name, value, source) EPC_POLICY_VALUE(name, value, ThermodynamicConstraint, source)
#if defined(_WIN32) && !defined(EPC_DEFINE_POLICY)
#define EPC_POLICY_EXPORTED(name, value, category, source) extern EPC_API const Tolerance name;
#elif defined(_WIN32)
#define EPC_POLICY_EXPORTED(name, value, category, source) \
    EPC_API extern const Tolerance name{#name, value, Category::category, source};
#else
#define EPC_POLICY_EXPORTED EPC_POLICY_VALUE
#endif
EPC_TOLERANCES(EPC_POLICY_ALGORITHM, EPC_POLICY_CONSTRAINT, EPC_POLICY_DERIVED, EPC_POLICY_EXPORTED)

#undef EPC_POLICY_ALGORITHM
#undef EPC_POLICY_CONSTRAINT
#undef EPC_POLICY_CONSTANT
#undef EPC_POLICY_VALUE
#undef EPC_POLICY_DERIVED
#undef EPC_POLICY_EXPORTED

#if defined(_WIN32)
#define EPC_POLICY_TABLE(...) inline __VA_ARGS__ const
#else
#define EPC_POLICY_TABLE(...) inline constexpr __VA_ARGS__
#endif
#define EPC_POLICY_ENTRY(name, ...) &name,
EPC_POLICY_TABLE(const Tolerance*) ENTRIES[] = {EPC_TOLERANCES(EPC_POLICY_ENTRY, EPC_POLICY_ENTRY, EPC_POLICY_ENTRY, EPC_POLICY_ENTRY)};
#undef EPC_POLICY_ENTRY
#undef EPC_TOLERANCES

// #477, ALG-EQUILIBRIUM: last measured augmented dimension where dense beat both sparse backends.
inline constexpr std::size_t EQUILIBRIUM_DENSE_KKT_MAX_DIMENSION = 131;

// Six stopping controls; defaults remain the policies above. Presence survives inheritance.
enum SolverOption : std::size_t { association, density, row, function, gradient, parameter };
EPC_POLICY_TABLE(std::array<const Tolerance*, 6>) SOLVER_POLICIES = {&ASSOCIATION_RESIDUAL,
    &DENSITY_ROOT_RESIDUAL, &EQUILIBRIUM_ROW_RESIDUAL, &FIT_FUNCTION_TOLERANCE,
    &FIT_GRADIENT_TOLERANCE, &FIT_PARAMETER_TOLERANCE};
#undef EPC_POLICY_TABLE
inline constexpr std::array<const char*, 6> SOLVER_UNITS = {"1 (mass action)", "1 (reduced pressure)",
    "1 (classified rows)", "1 (relative cost)", "scaled objective / optimizer coordinate", "1 (relative step)"};

struct SolverOptions final {
    bool nested_solve = false; // Internal result context; never a caller stopping-tolerance option.
    std::array<std::optional<double>, 6> values{};
    std::array<std::shared_ptr<const Tolerance>, 6> owners{};

    double value(std::size_t i) const { return values.at(i).value_or(SOLVER_POLICIES.at(i)->value); }
    const Tolerance* criterion(std::size_t i) const { return owners.at(i) ? owners[i].get() : SOLVER_POLICIES.at(i); }
    static void validate(std::size_t i, double v) {
        if (!std::isfinite(v) || !(v > 0.0))
            throw std::invalid_argument(std::string(SOLVER_POLICIES.at(i)->name) + "=" + std::to_string(v)
                + " [" + SOLVER_UNITS.at(i) + "] requires 0 < value <= double max, finite");
    }
    void set(std::size_t i, double v) {
        validate(i, v);
        if (values.at(i)) throw std::invalid_argument(std::string("duplicate ") + SOLVER_POLICIES[i]->name);
        values[i] = v;
    }
    void set(std::string_view name, double v, unsigned scope = 63) {
        for (std::size_t i = 0; i < values.size(); ++i) if (name == SOLVER_POLICIES[i]->name) {
            if (!(scope & (1u << i))) throw std::invalid_argument(std::string(name) + " outside owner scope");
            set(i, v); return;
        }
        throw std::invalid_argument(std::string(name) + " is unknown or fixed");
    }
    SolverOptions resolved(const SolverOptions& inherited) const {
        SolverOptions result = inherited;
        result.nested_solve = nested_solve || inherited.nested_solve;
        for (std::size_t i = 0; i < values.size(); ++i) {
            if (values[i]) result.values[i] = values[i];
            const double v = result.value(i);
            validate(i, v);
            if (v == SOLVER_POLICIES[i]->value) result.owners[i].reset();
            else if (!result.owners[i] || result.owners[i]->value != v) {
                result.owners[i] = std::make_shared<const Tolerance>(Tolerance{
                    SOLVER_POLICIES[i]->name, v, SOLVER_POLICIES[i]->category, "caller-supplied stopping tolerance"});
            }
        }
        return result;
    }
    bool operator==(const SolverOptions& other) const {
        for (std::size_t i = 0; i < values.size(); ++i) if (value(i) != other.value(i)) return false;
        return true;
    }
};

}  // namespace epcsaft::policy
