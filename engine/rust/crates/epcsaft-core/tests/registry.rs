use epcsaft_core::{numerical_policy::*, physical_constants::*};
#[test]
fn unit_bridges_match_native_rounding() {
    // Binary64 words evaluated by physical_constants.hpp.
    assert_eq!(
        [
            MOLAR_CHARGE_C_PER_MOL,
            GAS_CONSTANT_J_PER_MOL_K,
            DIPOLE_UNIT_C_M,
            DIPOLE_UNIT_SQUARED_J_ANGSTROM3,
            NUMBER_DENSITY_PER_ANGSTROM3
        ]
        .map(f64::to_bits),
        [
            0x40f78e555060882c,
            0x4020a1013e8990be,
            0x39d0e9e8d595ad00,
            0x3bfd83c94ffbd612,
            0x3ea434fac208aaf3
        ]
    )
}
#[test]
fn policy_order_and_derivation() {
    assert_eq!(ENTRIES[12], DENSITY_ROOT_RESIDUAL);
    assert_eq!(ENTRIES[12].upstream, Some("ASSOCIATION_RESIDUAL"));
    assert_eq!(ENTRIES[12].value, 5.0 * ASSOCIATION_RESIDUAL.value);
    assert_eq!(
        ENTRIES[12].source,
        "bracketed Newton on the reduced pressure residual; the tolerance is on the reduced residual; publish the bracket endpoint with smaller |P_calc-P_target|; relative pressure error is |r|/Z_target, with Z_target=P_target/(rho R T)"
    );
    assert_eq!(ENTRIES[81].name, "EBELING_MAX_B");
    assert_eq!(ENTRIES[82].name, "EBELING_LAST_M");
    assert_eq!(EQUILIBRIUM_TRACE_FRACTION.value.to_bits(), 512 << 52);
    for (i, p) in ENTRIES.iter().enumerate() {
        assert!(!ENTRIES[..i].iter().any(|other| other.name == p.name));
        if p.upstream.is_none() {
            assert_eq!(p.factor, 1.0)
        }
    }
}
#[test]
fn solver_inheritance_and_rejections() {
    let i = SolverOption::Density;
    let mut base = SolverOptions::default();
    base.nested_solve = true;
    let name = DENSITY_ROOT_RESIDUAL.name;
    for v in [0.0, -1.0, f64::INFINITY, f64::NAN] {
        assert!(base.set(i, v).is_err())
    }
    assert!(base.set_named(name, 1.0, 1).is_err());
    assert!(base.set_named("unknown", 1.0, 63).is_err());
    base.set_named(name, 1.0, 2).unwrap();
    assert!(base.set(i, 1.0).is_err());
    let inherited = SolverOptions::default().resolved(&base).unwrap();
    assert_eq!(
        inherited.criterion(i).source,
        "caller-supplied stopping tolerance"
    );
    assert_eq!(inherited.criterion(i).upstream, None);
    let mut explicit = SolverOptions::default();
    explicit.set(i, DENSITY_ROOT_RESIDUAL.value).unwrap();
    let reset = explicit.resolved(&inherited).unwrap();
    assert!(reset.nested_solve);
    assert_eq!(reset.criterion(i), DENSITY_ROOT_RESIDUAL);
    assert_eq!(reset, SolverOptions::default())
}
