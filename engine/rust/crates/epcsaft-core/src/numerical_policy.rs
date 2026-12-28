use crate::{Failure, physical_constants::PI};
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Category {
    ThermodynamicConstraint = 2,
    AlgorithmTolerance = 3,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tolerance {
    pub name: &'static str,
    pub value: f64,
    pub category: Category,
    pub source: &'static str,
    pub upstream: Option<&'static str>,
    pub factor: f64,
}
const fn root(
    name: &'static str,
    value: f64,
    category: Category,
    source: &'static str,
) -> Tolerance {
    Tolerance {
        name,
        value,
        category,
        source,
        upstream: None,
        factor: 1.0,
    }
}
pub const fn derived(
    upstream: Tolerance,
    factor: f64,
    name: &'static str,
    source: &'static str,
) -> Tolerance {
    assert!(factor >= 1.0);
    Tolerance {
        upstream: Some(upstream.name),
        factor,
        ..root(
            name,
            upstream.value * factor,
            Category::AlgorithmTolerance,
            source,
        )
    }
}
macro_rules! registry {
($( $id:ident = $entry:expr; )*) => {
$(pub const $id:Tolerance=$entry;)*
pub static ENTRIES:[Tolerance;92]=[$($id),*];
};
}
registry! {
    CHARGE_FORM_FACTOR_SERIES_SWITCH = root("CHARGE_FORM_FACTOR_SERIES_SWITCH", 0.5, Category::AlgorithmTolerance, "charge_form_factor_recurrence: sinc and variance through degree 20");
    EQUILIBRIUM_WARM_PUSH = root("EQUILIBRIUM_WARM_PUSH", 1.0e-6, Category::AlgorithmTolerance, "Ipopt 3.11.9 manual, Warm-Starting Capabilities via AMPL; #505");
    EQUILIBRIUM_WARM_MU = root("EQUILIBRIUM_WARM_MU", 1.0e-6, Category::AlgorithmTolerance, "Ipopt 3.11.9 manual, monotone initial barrier for similar active sets; #505");
    CLOSE_PACKING_FRACTION = root("CLOSE_PACKING_FRACTION", PI / (3.0 * core::f64::consts::SQRT_2), Category::ThermodynamicConstraint, "equal-sphere face-centred-cubic admission bound; eta >= value is a domain failure");
    SITE_FRACTION_FLOOR = root("SITE_FRACTION_FLOOR", 0.0, Category::ThermodynamicConstraint, "X_a is the unbonded fraction of site a, so 0 < X_a <= 1");
    SITE_FRACTION_CEILING = root("SITE_FRACTION_CEILING", 1.0, Category::ThermodynamicConstraint, "X_a is the unbonded fraction of site a, so 0 < X_a <= 1");
    ASSOCIATION_RESIDUAL = root("ASSOCIATION_RESIDUAL", 2.0e-13, Category::AlgorithmTolerance, "Newton reaches it in 3-8 steps from a warm start");
    ASSOCIATION_ACTION_RESIDUAL = root("ASSOCIATION_ACTION_RESIDUAL", 1.0e-10, Category::AlgorithmTolerance, "approved P4 normalized mass-action coefficient residual; exceeding it makes the action unavailable");
    ASSOCIATION_MAX_ITERATIONS = root("ASSOCIATION_MAX_ITERATIONS", 50.0, Category::AlgorithmTolerance, "budget; measured 3-8 Newton steps");
    ASSOCIATION_BOUNDARY_FRACTION = root("ASSOCIATION_BOUNDARY_FRACTION", 0.9, Category::AlgorithmTolerance, "fraction-to-boundary: a damped Newton step keeps X_a >= 0.1 X_a");
    ASSOCIATION_JACOBIAN_CONDITION = root("ASSOCIATION_JACOBIAN_CONDITION", 1.0e-13, Category::AlgorithmTolerance, "relative pivot floor in the dense solve");
    ASSOCIATION_JACOBIAN_RANK = root("ASSOCIATION_JACOBIAN_RANK", f64::EPSILON, Category::AlgorithmTolerance, "FullPivLU relative rank base; multiply by the site count");
    DENSITY_ROOT_RESIDUAL = derived(ASSOCIATION_RESIDUAL, 5.0, "DENSITY_ROOT_RESIDUAL", "bracketed Newton on the reduced pressure residual; the tolerance is on the reduced residual; publish the bracket endpoint with smaller |P_calc-P_target|; relative pressure error is |r|/Z_target, with Z_target=P_target/(rho R T)");
    DENSITY_PRESSURE_RELATIVE_RESIDUAL = root("DENSITY_PRESSURE_RELATIVE_RESIDUAL", 1e-7, Category::AlgorithmTolerance, "#471 Gross cold-liquid pressure closure");
    DENSITY_MAX_ITERATIONS = root("DENSITY_MAX_ITERATIONS", 60.0, Category::AlgorithmTolerance, "budget for each root refinement, spinodal bisection and slope-minimum search");
    DENSITY_DIAGNOSTIC_ABSOLUTE_WIDTH = root("DENSITY_DIAGNOSTIC_ABSOLUTE_WIDTH", 1e-9, Category::AlgorithmTolerance, "default bracket width in mol/m3; refinement continues until this and the log width are met");
    DENSITY_DIAGNOSTIC_LOG_WIDTH = root("DENSITY_DIAGNOSTIC_LOG_WIDTH", 1e-14, Category::AlgorithmTolerance, "default log-density bracket width; refinement continues until this and the absolute width are met");
    DENSITY_DIAGNOSTIC_MAX_EVALUATIONS = root("DENSITY_DIAGNOSTIC_MAX_EVALUATIONS", 100000.0, Category::AlgorithmTolerance, "default work budget; exhaustion leaves a partial diagnostic");
    DENSITY_DIAGNOSTIC_MAX_SECONDS = root("DENSITY_DIAGNOSTIC_MAX_SECONDS", 60.0, Category::AlgorithmTolerance, "default elapsed-time budget in seconds; exhaustion leaves a partial diagnostic");
    DENSITY_DIAGNOSTIC_NODES = root("DENSITY_DIAGNOSTIC_NODES", 513.0, Category::AlgorithmTolerance, "default geometric scan resolution; crossings between nodes may be missed");
    DENSITY_DIAGNOSTIC_LOWER = root("DENSITY_DIAGNOSTIC_LOWER", 1e-3, Category::AlgorithmTolerance, "default scan lower density in mol/m3; crossings below it are not scanned");
    DENSITY_BRACKET_INTERVALS = root("DENSITY_BRACKET_INTERVALS", 40.0, Category::AlgorithmTolerance, "coarse log-density scan; slope zeros separate stable brackets before safeguarded Newton");
    DENSITY_LOWER_FRACTION = root("DENSITY_LOWER_FRACTION", 1.0e-8, Category::AlgorithmTolerance, "fraction of the ideal-gas density P/RT where the log scan starts; a root lies above it unless Z > 1e8");
    DENSITY_UPPER_FRACTION = root("DENSITY_UPPER_FRACTION", 0.999, Category::AlgorithmTolerance, "fraction of the model's close-packing molar density where the log scan stops");
    DENSITY_BISECTION_FRACTION = root("DENSITY_BISECTION_FRACTION", 0.5, Category::AlgorithmTolerance, "bracket midpoint of the safeguarded Newton and the fold bisection");
    DENSITY_ANCHOR_LOG_WINDOW = root("DENSITY_ANCHOR_LOG_WINDOW", 0.009950330853168083, Category::AlgorithmTolerance, "approved P2 local density envelope log1p(0.01)");
    DENSITY_ANCHOR_SCAN_INTERVALS = root("DENSITY_ANCHOR_SCAN_INTERVALS", 5.0, Category::AlgorithmTolerance, "approved P2 centered local anchor uniqueness scan");
    DENSITY_ANCHOR_REGULARITY = root("DENSITY_ANCHOR_REGULARITY", DENSITY_ANCHOR_LOG_WINDOW.value / 100.0, Category::AlgorithmTolerance, "admitted relative density error of an anchored root, one hundredth of DENSITY_ANCHOR_LOG_WINDOW");
    DENSITY_SLOPE_SEPARATION = root("DENSITY_SLOPE_SEPARATION", 1.0e-6, Category::AlgorithmTolerance, "relative density separation above which two samples' P_rho order is inspected; not a rounding bound");
    DENSITY_STRUCTURE_ROUNDOFF = root("DENSITY_STRUCTURE_ROUNDOFF", 16.0 * f64::EPSILON / (1.0 - 16.0 * f64::EPSILON), Category::AlgorithmTolerance, "ALG-DENSITY local derivative assembly and comparison gamma_16");
    COMPOSITION_SUM_TOLERANCE = root("COMPOSITION_SUM_TOLERANCE", 1.0e-12, Category::AlgorithmTolerance, "absolute defect of a unit sum or charge balance of O(1) terms, about 4500 ulp at 1");
    REFERENCE_LOG_FLOOR = root("REFERENCE_LOG_FLOOR", 1.0e-12, Category::AlgorithmTolerance, "#469 and CODING_STANDARDS: normalized arithmetic floor for Henry log fugacity endpoints");
    OSMOTIC_MOLALITY_FLOOR = root("OSMOTIC_MOLALITY_FLOOR", 1.0e-8, Category::AlgorithmTolerance, "owner decision #214: common-pressure scalar cancellation reporting floor, mol/kg");
    EQUILIBRIUM_COMPOSITION_BOX = root("EQUILIBRIUM_COMPOSITION_BOX", 1.0e-8, Category::AlgorithmTolerance, "Pereira 2012 inner-problem composition bound; a regularising barrier, not a solution domain or accuracy bound");
    EQUILIBRIUM_BOX_INVENTORY_FRACTION = root("EQUILIBRIUM_BOX_INVENTORY_FRACTION", 1.0e-2, Category::AlgorithmTolerance, "largest fraction of a species' attainable inventory held by the composition box; not an accuracy bound");
    EQUILIBRIUM_BOX_FLOOR = root("EQUILIBRIUM_BOX_FLOOR", 1.0e-20, Category::AlgorithmTolerance, "dimensionless lower bound of the all-free optimizer log-composition box; not a solution domain or accuracy bound");
    EQUILIBRIUM_TRACE_FRACTION = root("EQUILIBRIUM_HELD_FRACTION", f64::from_bits((1023 - 511) << 52), Category::AlgorithmTolerance, "nominal mole fraction for a classified trace species");
    PHASE_DISAPPEARANCE_AMOUNT = root("PHASE_DISAPPEARANCE_AMOUNT", 1.0e-8, Category::AlgorithmTolerance, "dimensionless n_phase/feed_total; provisional free-phase disappearance topology cutoff and interior guard of the split seed; not a stability result or accuracy bound");
    EQUILIBRIUM_AMOUNT_STEP_RETENTION = root("EQUILIBRIUM_AMOUNT_STEP_RETENTION", 0.1, Category::AlgorithmTolerance, "dimensionless kappa_N: an optimizer trial point keeps at least kappa_N of each free phase amount's distance to its relaxed lower bound at the search base (ALG-EQUILIBRIUM); provisional numerical choice, not an amount floor, stability result or accuracy bound");
    FIT_FUNCTION_TOLERANCE = root("FIT_FUNCTION_TOLERANCE", 1.0e-12, Category::AlgorithmTolerance, "relative cost decrease below which the trust-region iteration stops");
    FIT_GRADIENT_TOLERANCE = root("FIT_GRADIENT_TOLERANCE", 1.0e-12, Category::AlgorithmTolerance, "infinity norm of the projected optimizer-coordinate gradient at which the fit stops");
    FIT_PARAMETER_TOLERANCE = root("FIT_PARAMETER_TOLERANCE", 1.0e-10, Category::AlgorithmTolerance, "relative optimizer-coordinate step below which the fit stops");
    FIT_ACTIVE_BOUND_DISTANCE = root("FIT_ACTIVE_BOUND_DISTANCE", 1.0e-4, Category::AlgorithmTolerance, "optimizer-coordinate distance to a bound below which the coordinate is on the bound");
    LOG_RATIO_NEAR_UNITY = root("LOG_RATIO_NEAR_UNITY", 0.5, Category::AlgorithmTolerance, "relative half-band around unity inside which ln(y / y_obs) is evaluated by log1p");
    FIT_RANK_RECIPROCAL_CONDITION = root("FIT_RANK_RECIPROCAL_CONDITION", 1.0e-14, Category::AlgorithmTolerance, "reciprocal condition number separating an identifiable direction from a null direction");
    FIT_DENSITY_PARAMETER_FRACTION = root("FIT_DENSITY_PARAMETER_FRACTION", 0.10, Category::AlgorithmTolerance, "abs(new-old)/max(1,abs(new),abs(old)); includes held diameters");
    ADDITION_MATERIAL_BALANCE = root("ADDITION_MATERIAL_BALANCE", 1.0e-12, Category::AlgorithmTolerance, "#210: component feed balance divided by max(1 mol, endpoint feed amounts); admission of two declared endpoints and of stability inventory conservation, independent of equilibrium stopping error");
    EQUILIBRIUM_ROW_RESIDUAL = root("EQUILIBRIUM_ROW_RESIDUAL", 1.0e-10, Category::AlgorithmTolerance, "dimensionless equilibrium-row infinity norm; two decades above the association residual entering the assembly floor");
    RANK_PROBE_PERMITTIVITY_DENOMINATOR = root("RANK_PROBE_PERMITTIVITY_DENOMINATOR", 0.5, Category::AlgorithmTolerance, "Owner decision 2026-11-17: below this denominator, scale charged rank-probe weights to reach the margin. The generic composition is not a non-ideal solve start.");
    EQUILIBRIUM_TRIAL_LOG_STEP = root("EQUILIBRIUM_TRIAL_LOG_STEP", 4.61512051684126, Category::AlgorithmTolerance, "largest log mole fraction or log packing change per optimized-trial polish proposal; an empirical retention policy, not an accuracy bound");
    EQUILIBRIUM_ACTION_BACKWARD_ERROR = root("EQUILIBRIUM_ACTION_BACKWARD_ERROR", 1.0e-10, Category::AlgorithmTolerance, "normwise backward error of each implicit Taylor solve; catches a stale Jacobian or jet mismatch");
    EQUILIBRIUM_ACTION_FORWARD_ERROR = root("EQUILIBRIUM_ACTION_FORWARD_ERROR", 1.0e-6, Category::AlgorithmTolerance, "first-order relative forward-error bound 2 cond_inf(J) eta of each Taylor coefficient; owner decision 2026-09-23 (#87)");
    EQUILIBRIUM_HEAT_CAPACITY_ADJOINT_ERROR_FACTOR = root("EQUILIBRIUM_HEAT_CAPACITY_ADJOINT_ERROR_FACTOR", 32.0, Category::AlgorithmTolerance, "#232 stage 2: power-of-two ceiling of max mixed forward backward error / max(thermal, directional, adjoint backward errors, 2^-53), measured 28.21927720936506");
    EQUILIBRIUM_INNER_TOLERANCE_FACTOR = root("EQUILIBRIUM_INNER_TOLERANCE_FACTOR", 0.1, Category::AlgorithmTolerance, "provisional decade below the caller row criterion for the Ipopt tol, acceptable_tol, constr_viol_tol and the objective-normalized dual stop; the caller criterion classifies rows");
    COUNTERCURRENT_LINK_TOLERANCE = root("COUNTERCURRENT_LINK_TOLERANCE", 0.0, Category::AlgorithmTolerance, "caller supplies the maximum admitted inlet and outlet discrepancy in mol; no default");
    EQUILIBRIUM_POLISH_STEPS = root("EQUILIBRIUM_POLISH_STEPS", 3.0, Category::AlgorithmTolerance, "raw-contracting Newton steps at positive compositions, more while raw rows exceed the caller criterion; return the last iterate meeting the criterion, or the lowest classified residual if none does");
    SUPERANCILLARY_RELATIVE_ERROR = root("SUPERANCILLARY_RELATIVE_ERROR", 1e-12, Category::AlgorithmTolerance, "#477 approved reference-inclusive relative error budget");
    SUPERANCILLARY_CRITICAL_RATIO = root("SUPERANCILLARY_CRITICAL_RATIO", 0.999, Category::AlgorithmTolerance, "#477 default upper limit as T/Tc; an explicit limit can request a closer approach");
    SUPERANCILLARY_SEED_STEP = root("SUPERANCILLARY_SEED_STEP", 0.02, Category::AlgorithmTolerance, "#477 second saturation node for critical seeding, relative to the first temperature");
    SUPERANCILLARY_MAX_SPLITS = root("SUPERANCILLARY_MAX_SPLITS", 16.0, Category::AlgorithmTolerance, "#477 maximum consecutive dyadic halvings before refusing an unresolved interval");
    TWO_DENSITY_FORWARD_ERROR = root("TWO_DENSITY_FORWARD_ERROR", 1e-10, Category::AlgorithmTolerance, "#854 owner-approved log-density error target; exceeding it engages wider evaluation");
    MIXTURE_FORWARD_ERROR = root("MIXTURE_FORWARD_ERROR", 1e-7, Category::AlgorithmTolerance, "#864 physical relative pressure/log-density, absolute mole-fraction and feed-scaled amount error target; exceeding it engages wider evaluation");
    EQUILIBRIUM_POLISH_CORRECTION = root("EQUILIBRIUM_POLISH_CORRECTION", 1.0e-12, Category::AlgorithmTolerance, "#272 scaled undamped Newton correction and forward-error estimate; local termination, not a state-error certificate");
    EQUILIBRIUM_TRACE_MOIETY_FRACTION = root("EQUILIBRIUM_TRACE_MOIETY_FRACTION", 1.0e-6, Category::AlgorithmTolerance, "largest moiety size, per mol of feed, whose balance row is judged relative to that size; not an accuracy bound");
    EQUILIBRIUM_START_SPECIATION_STEP = root("EQUILIBRIUM_START_SPECIATION_STEP", 1.0e-6, Category::AlgorithmTolerance, "largest log-amount Newton step at which the ideal start speciation stops; a start, not an accuracy bound");
    EQUILIBRIUM_START_PRESSURE_STEP = root("EQUILIBRIUM_START_PRESSURE_STEP", 1.0e-3, Category::AlgorithmTolerance, "boundary start step; not an accuracy bound");
    EQUILIBRIUM_START_PRESSURE_PASSES = root("EQUILIBRIUM_START_PRESSURE_PASSES", 8.0, Category::AlgorithmTolerance, "boundary start passes; not an accuracy bound");
    EQUILIBRIUM_MAX_ITERATIONS = root("EQUILIBRIUM_MAX_ITERATIONS", 200.0, Category::AlgorithmTolerance, "budget; analytic equilibrium Jacobian with Ipopt");
    TANGENT_PLANE_SUBSTITUTIONS = root("TANGENT_PLANE_SUBSTITUTIONS", 5.0, Category::AlgorithmTolerance, "count; Michelsen 1982 eq. 19 steps before eqs. 25-27, as in FeOs stability_analysis");
    EQUILIBRIUM_CALORIC_SEED_ITERATIONS = root("EQUILIBRIUM_CALORIC_SEED_ITERATIONS", 20.0, Category::AlgorithmTolerance, "budget of the discardable PH/PS fixed-T seed; converged seeds took 4-14 (#579)");
    COOLING_RATIO = root("COOLING_RATIO", 0.95, Category::AlgorithmTolerance, "T_(j+1)/T_j of #565 recovery sources and #610 PH/PS starts");
    EQUILIBRIUM_RECOVERY_SOURCES = root("EQUILIBRIUM_RECOVERY_SOURCES", 8.0, Category::AlgorithmTolerance, "#565 lead-approved finite source schedule, ten retries per continuation step");
    EQUILIBRIUM_RECOVERY_WORK = root("EQUILIBRIUM_RECOVERY_WORK", 512.0, Category::AlgorithmTolerance, "#565 lead-approved added iterations and continuation attempts");
    EQUILIBRIUM_RECOVERY_EVALUATIONS = root("EQUILIBRIUM_RECOVERY_EVALUATIONS", 2048.0, Category::AlgorithmTolerance, "#565 objective/polish evaluations of one recovery allowance, 4x its work");
    EQUILIBRIUM_RECOVERY_HESSIAN_CALLS = root("EQUILIBRIUM_RECOVERY_HESSIAN_CALLS", 1024.0, Category::AlgorithmTolerance, "#565 Hessian callbacks of one recovery allowance, 2x its work");
    PHASE_COINCIDENCE_DISTANCE = root("PHASE_COINCIDENCE_DISTANCE", 1.0e-6, Category::AlgorithmTolerance, "phase amount columns become numerically dependent below this composition or log-packing distance");
    PACKING_FRACTION_CEILING = root("PACKING_FRACTION_CEILING", 0.74, Category::AlgorithmTolerance, "fluid-coordinate ceiling below close packing");
    PACKING_FRACTION_FLOOR = root("PACKING_FRACTION_FLOOR", f64::MIN_POSITIVE, Category::AlgorithmTolerance, "smallest positive normal double, the packing-fraction coordinate floor; evaluability is decided by the calculation's own finite-value checks");
    PACKING_FRACTION_BOX_FLOOR = root("PACKING_FRACTION_BOX_FLOOR", 1.0e-12, Category::AlgorithmTolerance, "lower ln eta bound of multi-phase and feasibility-cell optimizer boxes; its barrier is the #314 trust region");
    ION_MIXING_JOIN_LOW = root("ION_MIXING_JOIN_LOW", 0.5, Category::AlgorithmTolerance, "#467 R3 lower end of the logarithmic series and Chebyshev overlap");
    ION_MIXING_JOIN_HIGH = root("ION_MIXING_JOIN_HIGH", 2.0, Category::AlgorithmTolerance, "#467 R3 upper end of the degree-40 logarithmic series bound through order three");
    PAIRING_SERIES_MAX_B = root("EBELING_MAX_B", 30.0, Category::AlgorithmTolerance, "#467 R1 certified upper bound of the ion-pair strength domain");
    PAIRING_SERIES_LAST_M = root("EBELING_LAST_M", 44.0, Category::AlgorithmTolerance, "#467 Addendum 1 geometric tail below binary64 unit roundoff through Helmholtz order five at b=30");
    SCREENING_SERIES_SWITCH = root("SCREENING_SERIES_SWITCH", 0.2, Category::AlgorithmTolerance, "crossover of closed-form cancellation and the 24-term series truncation in chi and its derivatives");
    FLOOR_MARGIN = root("FLOOR_MARGIN", 10.0, Category::AlgorithmTolerance, "provisional guessed decade of slack across first-order bound norm inequalities; predicate: residual <= FLOOR_MARGIN * floor; failure meaning: classified converged_to_floor; numerical adequacy/calibration remains open, not an accuracy bound");
    STALL_WINDOW = root("STALL_WINDOW", 5.0, Category::AlgorithmTolerance, "provisional guessed window below Ipopt acceptable_iter default 15; predicate: residual history has STALL_WINDOW entries without contraction; failure meaning: classified stalled; numerical adequacy/calibration remains open, not an accuracy bound");
    DIFFUSION_ROUNDOFF = root("DIFFUSION_ROUNDOFF", 64.0 * f64::EPSILON, Category::AlgorithmTolerance, "ALG-TRANSPORT scaled critical rank, dilute entropy and local collision value resolution");
    DIFFUSION_RESIDUAL = derived(DIFFUSION_ROUNDOFF, 2.0, "DIFFUSION_RESIDUAL", "ALG-TRANSPORT two-sided cancellation in scaled critical residuals and relative collision gradient");
    DIFFUSION_LOCATION = root("DIFFUSION_LOCATION", 1.0e-12, Category::AlgorithmTolerance, "ALG-TRANSPORT maximum remaining Newton correction in log temperature at a stationary minimum");
    DIFFUSION_DESCENT = root("DIFFUSION_DESCENT", 1.0e-4, Category::AlgorithmTolerance, "ALG-TRANSPORT sufficient decrease as a fraction of predicted local collision descent");
    DIFFUSION_EXP_SWITCH = root("DIFFUSION_EXP_SWITCH", 0.5, Category::AlgorithmTolerance, "ALG-TRANSPORT evaluate the small logarithmic correction with expm1 near unity");
    TANGENT_PLANE_STEP_HALVINGS = root("TANGENT_PLANE_STEP_HALVINGS", 15.0, Category::AlgorithmTolerance, "count; ALG-STABILITY path trial work limit from the #758 halving probe");
}
pub const EQUILIBRIUM_DENSE_KKT_MAX_DIMENSION: usize = 131;
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(usize)]
pub enum SolverOption {
    Association,
    Density,
    Row,
    Function,
    Gradient,
    Parameter,
}
use SolverOption::*;
const OPTIONS: [SolverOption; 6] = [Association, Density, Row, Function, Gradient, Parameter];
pub const SOLVER_POLICIES: [Tolerance; 6] = [
    ASSOCIATION_RESIDUAL,
    DENSITY_ROOT_RESIDUAL,
    EQUILIBRIUM_ROW_RESIDUAL,
    FIT_FUNCTION_TOLERANCE,
    FIT_GRADIENT_TOLERANCE,
    FIT_PARAMETER_TOLERANCE,
];
pub const SOLVER_UNITS: [&str; 6] = [
    "1 (mass action)",
    "1 (reduced pressure)",
    "1 (classified rows)",
    "1 (relative cost)",
    "scaled objective / optimizer coordinate",
    "1 (relative step)",
];
#[derive(Clone, Default, Debug)]
pub struct SolverOptions {
    pub nested_solve: bool,
    values: [Option<f64>; 6],
    owners: [Option<Tolerance>; 6],
}
impl SolverOptions {
    pub fn value(&self, i: SolverOption) -> f64 {
        self.values[i as usize].unwrap_or(SOLVER_POLICIES[i as usize].value)
    }
    pub fn criterion(&self, i: SolverOption) -> Tolerance {
        self.owners[i as usize].unwrap_or(SOLVER_POLICIES[i as usize])
    }
    fn validate(i: usize, v: f64) -> Result<(), Failure> {
        if !v.is_finite() || v <= 0.0 {
            return Err(Failure::Declaration(
                format!(
                    "{}={v} [{}] requires 0 < value <= double max, finite",
                    SOLVER_POLICIES[i].name, SOLVER_UNITS[i]
                ),
                None,
            ));
        }
        Ok(())
    }
    pub fn set(&mut self, i: SolverOption, v: f64) -> Result<(), Failure> {
        let i = i as usize;
        Self::validate(i, v)?;
        if self.values[i].is_some() {
            return Err(Failure::Declaration(
                format!("duplicate {}", SOLVER_POLICIES[i].name),
                None,
            ));
        }
        self.values[i] = Some(v);
        Ok(())
    }
    pub fn set_named(&mut self, name: &str, v: f64, scope: u8) -> Result<(), Failure> {
        let i = SOLVER_POLICIES
            .iter()
            .position(|p| p.name == name)
            .ok_or_else(|| Failure::Declaration(format!("{name} is unknown or fixed"), None))?;
        if scope & (1 << i) == 0 {
            return Err(Failure::Declaration(
                format!("{name} outside owner scope"),
                None,
            ));
        }
        self.set(OPTIONS[i], v)
    }
    pub fn resolved(&self, inherited: &Self) -> Result<Self, Failure> {
        let mut result = inherited.clone();
        result.nested_solve |= self.nested_solve;
        for (i, option) in OPTIONS.into_iter().enumerate() {
            result.values[i] = self.values[i].or(inherited.values[i]);
            let v = result.value(option);
            Self::validate(i, v)?;
            let policy = SOLVER_POLICIES[i];
            result.owners[i] = (v != policy.value).then(|| {
                root(
                    policy.name,
                    v,
                    policy.category,
                    "caller-supplied stopping tolerance",
                )
            });
        }
        Ok(result)
    }
}
impl PartialEq for SolverOptions {
    fn eq(&self, other: &Self) -> bool {
        OPTIONS.into_iter().all(|i| self.value(i) == other.value(i))
    }
}
