//! Driving forces are defined on measured phases, including absent species.
use epcsaft_core::numerical_policy::COMPOSITION_SUM_TOLERANCE;
use epcsaft_eq::{
    activities::{DrivingForceStatus as Status, PhaseSnapshot, snapshot_affinity},
    compile::CompiledModel,
    problem::{PhaseKind, ReactionLaw, ReactionSpec, Species},
};

#[test]
fn snapshot_refusals_preserve_the_physical_cause() {
    let mut species = ["A", "B"].map(|id| Species {
        id: id.into(),
        charge: 0,
        molar_mass_kg_per_mol: None,
    });
    let phase = PhaseSnapshot {
        kind: PhaseKind::Liquid,
        temperature: 300.,
        pressure: 1e5,
        mole_fractions: &[0.5, 0.5],
        amount_mol: None,
        molar_density: None,
        standard_state_id: None,
    };
    let law = ReactionSpec {
        name: "isomerization".into(),
        stoichiometry: vec![-1., 1.],
        law: ReactionLaw::EquilibriumConstant(2.),
        reference: None,
    };
    let read = |s: &[Species], p: &PhaseSnapshot<'_>, r: &ReactionSpec| {
        snapshot_affinity(
            &CompiledModel::IdealMoleFraction,
            s,
            COMPOSITION_SUM_TOLERANCE.value,
            p,
            r,
            None,
        )
        .unwrap()
    };
    let available = read(&species, &phase, &law);
    assert_eq!(available.status, Status::Available);
    assert_eq!(available.reduced, Some(2_f64.ln()));
    let absent = PhaseSnapshot {
        mole_fractions: &[1., 0.],
        ..phase
    };
    assert_eq!(
        read(&species, &absent, &law).status,
        Status::SpeciesUnavailable
    );
    let wrong = ReactionSpec {
        law: ReactionLaw::AffinityJPerMol(0.),
        ..law.clone()
    };
    assert_eq!(
        read(&species, &phase, &wrong).status,
        Status::StandardUnavailable
    );
    species[0].charge = 1;
    species[1].charge = -1;
    assert_eq!(read(&species, &phase, &law).status, Status::GaugeDependent);
}
