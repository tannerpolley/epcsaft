//! Reference evaluation cache bound to model identity and evaluation context.

use epcsaft_core::{
    Failure,
    identity::bitwise_equal,
    numerical_policy::{DENSITY_ANCHOR_LOG_WINDOW, DENSITY_LOWER_FRACTION, DENSITY_UPPER_FRACTION},
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_props::{
    HelmholtzModel, IdealPropertiesEvaluation, ReactionLogPolynomial, ReactionProperties, State,
    actions::{PressureActionDirection, PropertyActionBatch, PropertyObservable},
    density::{DensityBranch, DensityError, DensityRequest, DensityRoot, reported_density_branch},
    evaluate_ideal_properties, evaluate_reaction_properties,
    reference::{ActivityRequest, ElectrolyteActivity, Formula, InfiniteDilutionReference},
};
use std::rc::Rc;

#[derive(Clone, Copy)]
pub(crate) struct PressurePoint<'a> {
    pub(crate) temperature: f64,
    pub(crate) pressure: f64,
    pub(crate) composition: &'a [f64],
    pub(crate) branch: DensityBranch,
}

#[derive(PartialEq)]
struct Key(u64, u64, Vec<u64>, DensityBranch);
impl PressurePoint<'_> {
    fn key(self) -> Key {
        Key(
            self.temperature.to_bits(),
            self.pressure.to_bits(),
            bits(self.composition),
            self.branch,
        )
    }
}
fn bits(x: &[f64]) -> Vec<u64> {
    x.iter().map(|v| v.to_bits()).collect()
}

// Keep the model alive so the address of its immutable parameter record
// identifies the allocation across model clones and cannot be recycled.
pub(crate) struct DensityCenter {
    model: HelmholtzModel,
    key: Key,
    root: DensityRoot,
}
impl DensityCenter {
    pub(crate) fn root(&self) -> &DensityRoot {
        &self.root
    }
}

type Entries<K, V> = Vec<(K, Rc<V>)>;
fn cached<K: PartialEq, V, E>(
    entries: &mut Entries<K, V>,
    key: K,
    compute: impl FnOnce() -> Result<V, E>,
) -> Result<Rc<V>, E> {
    if let Some((_, v)) = entries.iter().find(|(k, _)| *k == key) {
        return Ok(v.clone());
    }
    let result = Rc::new(compute()?);
    entries.push((key, result.clone()));
    Ok(result)
}

struct Columns {
    point: Key,
    observables: Vec<PropertyObservable>,
    directions: Vec<PressureActionDirection>,
}
impl PartialEq for Columns {
    fn eq(&self, other: &Self) -> bool {
        self.point == other.point
            && self.observables == other.observables
            && self
                .directions
                .iter()
                .map(DirectionKey)
                .eq(other.directions.iter().map(DirectionKey))
    }
}
impl PartialEq for DirectionKey<'_> {
    fn eq(&self, other: &Self) -> bool {
        let (a, b) = (self.0, other.0);
        a.temperature.to_bits() == b.temperature.to_bits()
            && a.pressure.to_bits() == b.pressure.to_bits()
            && bitwise_equal(&a.composition, &b.composition)
            && a.parameter
                .iter()
                .map(|v| (&v.coordinate, v.value.to_bits()))
                .eq(b
                    .parameter
                    .iter()
                    .map(|v| (&v.coordinate, v.value.to_bits())))
    }
}
struct DirectionKey<'a>(&'a PressureActionDirection);

type FormulaKey = ([usize; 2], [i32; 2]);
type ActivityKey = (Key, FormulaKey, u64, Option<Vec<u64>>, ActivityRequest);
type LawKey = (String, [u64; 10]);

/// One immutable model and one evaluation per worker. Rc keeps centers local.
pub struct ReferenceCache<'a> {
    pub(super) model: &'a HelmholtzModel,
    pub(super) previous: Option<super::Prediction>,
    pub(super) heat: Vec<super::Prediction>,
    pub(super) initial_heat: Vec<(
        Option<std::sync::Arc<super::DeclaredResult>>,
        super::Prediction,
    )>,
    pub(super) pressures: Vec<super::Prediction>,
    pub(super) systems: Vec<std::sync::Arc<super::DeclaredSystem>>,
    roots: Entries<Key, DensityCenter>,
    states: Entries<(Key, bool, bool), State>,
    references: Entries<(Key, Option<FormulaKey>), InfiniteDilutionReference>,
    dilution: Entries<(Key, FormulaKey), InfiniteDilutionReference>,
    activities: Entries<ActivityKey, ElectrolyteActivity>,
    ideal: Entries<(u64, u64, Vec<u64>), IdealPropertiesEvaluation>,
    reactions: Entries<LawKey, ReactionProperties>,
    columns: Entries<Columns, Vec<PropertyActionBatch>>,
}

impl<'a> ReferenceCache<'a> {
    pub fn new(model: &'a HelmholtzModel) -> Self {
        Self {
            model,
            previous: None,
            heat: vec![],
            initial_heat: vec![],
            pressures: vec![],
            systems: vec![],
            roots: vec![],
            states: vec![],
            references: vec![],
            dilution: vec![],
            activities: vec![],
            ideal: vec![],
            reactions: vec![],
            columns: vec![],
        }
    }

    pub fn set_previous_initial(&mut self, previous: Option<&super::Prediction>) {
        self.previous = previous.cloned();
    }

    pub fn clear_pressures(&mut self) {
        self.pressures.clear();
    }

    pub(crate) fn regular_density(
        &mut self,
        point: PressurePoint<'_>,
    ) -> Result<Rc<DensityCenter>, DensityError> {
        let model = self.model;
        cached(&mut self.roots, point.key(), || {
            let root = model.density_root(
                point.temperature,
                point.pressure,
                point.composition,
                DensityRequest {
                    branch: point.branch,
                    ..Default::default()
                },
            )?;
            let returned = reported_density_branch(root.density_side());
            if !root.regular()
                || (point.branch != DensityBranch::Unspecified
                    && returned != DensityBranch::Unspecified
                    && returned != point.branch)
            {
                return Err(
                    Failure::Domain("irregular or mismatched reference density".into()).into(),
                );
            }
            Ok(DensityCenter {
                model: model.clone(),
                key: point.key(),
                root,
            })
        })
    }

    pub(crate) fn admit_anchor(
        &self,
        point: PressurePoint<'_>,
        center: &DensityCenter,
        density: f64,
    ) -> Result<f64, Failure> {
        if !std::ptr::eq(self.model.parameters(), center.model.parameters())
            || point.branch == DensityBranch::Unspecified
            || center.key != point.key()
        {
            return Err(Failure::Domain("density center provenance mismatch".into()));
        }
        let lower = point.pressure / (R * point.temperature) * DENSITY_LOWER_FRACTION.value;
        let upper = self
            .model
            .molar_density_upper_bound(point.temperature, point.composition)?
            * DENSITY_UPPER_FRACTION.value;
        let window = DENSITY_ANCHOR_LOG_WINDOW.value;
        let rho = center.root.molar_density;
        if !(density > lower
            && density < upper
            && (rho * (-window).exp()..=rho * window.exp()).contains(&density))
        {
            return Err(Failure::Domain(
                "density anchor outside admitted window".into(),
            ));
        }
        Ok(density)
    }

    pub(crate) fn close_density(
        &mut self,
        point: PressurePoint<'_>,
        derived: bool,
        fixed: bool,
        anchor: Option<&DensityCenter>,
    ) -> Result<Rc<State>, DensityError> {
        let seed = anchor
            .map(|c| self.admit_anchor(point, c, c.root.molar_density))
            .transpose()?;
        cached(&mut self.states, (point.key(), derived, fixed), || {
            let state = self.model.state_at_pressure(
                point.temperature,
                point.pressure,
                point.composition,
                point.branch,
                seed,
                derived,
                fixed,
                Default::default(),
            )?;
            if state.density_branch_mismatch() {
                return Err(Failure::Domain("density branch mismatch".into()).into());
            }
            Ok(state)
        })
    }

    /// Both solvent and ionic insertion references close on the liquid branch.
    pub(crate) fn solvent_reference(
        &mut self,
        t: f64,
        p: f64,
        x: &[f64],
        formula: Option<Formula>,
    ) -> Result<Rc<InfiniteDilutionReference>, Failure> {
        let point = PressurePoint {
            temperature: t,
            pressure: p,
            composition: x,
            branch: DensityBranch::Liquid,
        };
        cached(
            &mut self.references,
            (point.key(), formula.map(|f| (f.ions, f.stoichiometry))),
            || match formula {
                None => self.model.solvent_reference(t, p, x),
                Some(f) => self.model.infinite_dilution_reference(t, p, x, f),
            },
        )
    }

    pub(super) fn activity(
        &mut self,
        row: &super::Observation,
        formula: Formula,
        request: ActivityRequest,
    ) -> Result<(Rc<InfiniteDilutionReference>, Rc<ElectrolyteActivity>), Failure> {
        let point = PressurePoint {
            temperature: row.temperature,
            pressure: row.pressure,
            composition: &row.composition,
            branch: DensityBranch::Liquid,
        };
        let salt = (formula.ions, formula.stoichiometry);
        let pure = cached(&mut self.dilution, (point.key(), salt), || {
            self.model.infinite_dilution_center(
                point.temperature,
                point.pressure,
                point.composition,
                formula,
            )
        })?;
        let finite = row.finite_solute_molalities.as_deref();
        let key = (
            point.key(),
            salt,
            row.molality.to_bits(),
            finite.map(bits),
            request,
        );
        let activity = cached(&mut self.activities, key, || {
            self.model
                .electrolyte_center(&pure, row.molality, finite, request)
        })?;
        Ok((pure, activity))
    }

    pub(crate) fn ideal_properties(
        &mut self,
        t: f64,
        rho: f64,
        x: &[f64],
    ) -> Result<Rc<IdealPropertiesEvaluation>, Failure> {
        cached(
            &mut self.ideal,
            (t.to_bits(), rho.to_bits(), bits(x)),
            || {
                let record = self
                    .model
                    .thermochemistry()
                    .ok_or_else(|| Failure::Domain("missing thermochemistry".into()))?;
                evaluate_ideal_properties(record, t, rho, x)
            },
        )
    }

    /// Includes ln K and its first three temperature derivatives.
    pub(crate) fn reaction_properties(
        &mut self,
        law: &ReactionLogPolynomial,
        t: f64,
    ) -> Result<Rc<ReactionProperties>, Failure> {
        let key = (
            law.standard_state_id.clone(),
            [
                t,
                law.a,
                law.b,
                law.c,
                law.d,
                law.e,
                law.f,
                law.reference_temperature,
                law.temperature_min,
                law.temperature_max,
            ]
            .map(f64::to_bits),
        );
        cached(&mut self.reactions, key, || {
            evaluate_reaction_properties(law, t)
        })
    }

    pub(super) fn pressure_value(
        &mut self,
        point: PressurePoint<'_>,
        observables: &[PropertyObservable],
    ) -> Result<PropertyActionBatch, Failure> {
        let key = point.key();
        if let Some((_, center)) = self.roots.iter().find(|(id, _)| id == &key) {
            return self.model.pressure_actions_at_root(
                point.temperature,
                point.pressure,
                point.composition,
                observables,
                &[],
                center.root(),
            );
        }
        let result = self.model.pressure_actions(
            point.temperature,
            point.pressure,
            point.composition,
            point.branch,
            observables,
            &[],
        )?;
        if let Some(root) = result.root.as_ref().filter(|root| root.regular()) {
            self.roots.push((
                key,
                Rc::new(DensityCenter {
                    model: self.model.clone(),
                    key: point.key(),
                    root: root.clone(),
                }),
            ));
        }
        Ok(result)
    }
    pub(crate) fn pressure_columns(
        &mut self,
        point: PressurePoint<'_>,
        observables: &[PropertyObservable],
        directions: &[PressureActionDirection],
    ) -> Result<Rc<Vec<PropertyActionBatch>>, Failure> {
        let key = Columns {
            point: point.key(),
            observables: observables.to_vec(),
            directions: directions.to_vec(),
        };
        let center = self
            .roots
            .iter()
            .find(|(id, _)| id == &key.point)
            .map(|(_, center)| center);
        cached(&mut self.columns, key, || {
            if let Some(center) = center {
                return self.model.pressure_first_actions_at_root(
                    point.temperature,
                    point.pressure,
                    point.composition,
                    observables,
                    directions,
                    center.root(),
                );
            }
            self.model.pressure_first_actions(
                point.temperature,
                point.pressure,
                point.composition,
                point.branch,
                observables,
                directions,
            )
        })
    }
}

#[cfg(test)]
mod tests {
    use super::{PressurePoint, ReferenceCache};
    use epcsaft_core::{
        numerical_policy::{
            DENSITY_ANCHOR_LOG_WINDOW, DENSITY_LOWER_FRACTION, DENSITY_UPPER_FRACTION,
        },
        physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
    };
    use epcsaft_props::{
        HelmholtzModel, ReactionLogPolynomial, ThermochemistryRecord,
        actions::{PressureActionDirection, PropertyObservable::*},
        density::DensityBranch::*,
        reference::Formula,
        surface::{ParameterDocument, ParameterEntry, build_parameters},
    };
    use std::rc::Rc;
    // Same four-species solvent, salt and probe as the props reference tests.
    const T: f64 = 280.;
    const P: f64 = 5e6;
    const PURE: [f64; 4] = [1., 0., 0., 0.];
    const SALT: Formula = Formula {
        ions: [1, 2],
        stoichiometry: [1, 1],
    };
    fn mixture() -> HelmholtzModel {
        let mut d = ParameterDocument {
            component_ids: ["solvent", "cation", "anion", "probe"]
                .map(String::from)
                .to_vec(),
            base_choice: "pc-saft".into(),
            association_choice: "none".into(),
            polar_choice: "none".into(),
            electrolyte_choice: "fully-dissociated-debye-huckel".into(),
            ionic_dispersion_choice: "all-ion-pairs".into(),
            permittivity_choice: "ion-specific-suppression".into(),
            ..Default::default()
        };
        for (i, q) in [0, 1, -1, 0].into_iter().enumerate() {
            let mut add = |field: &str, magnitude: f64, unit: &str| {
                d.entries.push(ParameterEntry {
                    index: vec![i],
                    field: field.into(),
                    identity: format!("{field}{i}"),
                    magnitude,
                    unit: unit.into(),
                })
            };
            add("charge_number", q as f64, "elementary-charge");
            add("segment_count", 1.5, "dimensionless");
            add("sigma_constant", 3.1, "angstrom");
            add(
                "dispersion_energy_over_k",
                if i == 3 { 320. } else { 340. },
                "kelvin",
            );
            if q == 0 {
                add("molar_mass", 18., "gram / mole");
                add("relative_permittivity", 78., "dimensionless")
            } else {
                add("packing_diameter", 2.6, "angstrom");
                add("debye_huckel_diameter", 2.7, "angstrom");
                add("ion_suppression_coefficient", 1.7, "dimensionless")
            }
            for j in 0..i {
                d.entries.push(ParameterEntry {
                    field: "k_ij".into(),
                    index: vec![i, j],
                    identity: format!("k{i},{j}"),
                    magnitude: 0.,
                    unit: "dimensionless".into(),
                })
            }
        }
        use epcsaft_props::ideal::{Anchor, Correlation, Form, Interval};
        let interval = Interval {
            lower: 200.,
            upper: 500.,
            lower_inclusive: true,
            upper_inclusive: true,
            correlation: Correlation {
                source_pressure: 1e5,
                form: Form::Polynomial(
                    vec![35.],
                    Anchor {
                        t: T,
                        h: 1000.,
                        s: 40.,
                    },
                ),
            },
        };
        let thermal = ThermochemistryRecord {
            standard_pressure: 1e5,
            component_intervals: vec![vec![interval]; 4],
            ..Default::default()
        };
        HelmholtzModel::with_options(
            build_parameters(&d).unwrap(),
            vec![],
            Some(thermal),
            Default::default(),
        )
        .unwrap()
    }

    const POINT: PressurePoint<'static> = PressurePoint {
        temperature: T,
        pressure: P,
        composition: &PURE,
        branch: Liquid,
    };

    #[test]
    fn cold_density_recovery_retains_failed_anchor() {
        use super::super::{Observation, ObservationKind, ObservationStatus, direct};
        let model = mixture();
        let mut cache = ReferenceCache::new(&model);
        let row = Observation {
            kind: ObservationKind::Density,
            temperature: T,
            pressure: P,
            composition: PURE.to_vec(),
            branch: Liquid,
            ..Default::default()
        };
        let cold = direct::predict(&model, &row, &mut cache, None);
        let anchor = cold.value.unwrap() * (2. * DENSITY_ANCHOR_LOG_WINDOW.value).exp();
        let recovered = direct::predict(&model, &row, &mut cache, Some(anchor));
        assert_eq!(recovered.status, ObservationStatus::Available);
        assert_eq!(recovered.value, cold.value);
        let first = recovered.first_numerical_failure.unwrap();
        assert!(first.cause.contains("density anchor"));
        assert!(first.residual > first.criterion.unwrap().value);
    }

    #[test]
    fn only_matching_regular_centers_seed_pressure_closure() {
        let model = mixture();
        let mut cache = ReferenceCache::new(&model);
        let center = cache.regular_density(POINT).unwrap();
        assert!(Rc::ptr_eq(&center, &cache.regular_density(POINT).unwrap()));
        let rho = center.root().molar_density;
        let inside = rho * (DENSITY_ANCHOR_LOG_WINDOW.value / 2.).exp();
        assert_eq!(cache.admit_anchor(POINT, &center, inside).unwrap(), inside);
        for sign in [-1., 1.] {
            let edge = rho * (sign * DENSITY_ANCHOR_LOG_WINDOW.value).exp();
            assert_eq!(cache.admit_anchor(POINT, &center, edge).unwrap(), edge);
        }
        let lower = P / (R * T) * DENSITY_LOWER_FRACTION.value;
        let upper =
            model.molar_density_upper_bound(T, &PURE).unwrap() * DENSITY_UPPER_FRACTION.value;
        for bad in [
            lower / 2.,
            upper * 2.,
            rho * (2. * DENSITY_ANCHOR_LOG_WINDOW.value).exp(),
            f64::NAN,
        ] {
            assert!(cache.admit_anchor(POINT, &center, bad).is_err());
        }
        let state = cache
            .close_density(POINT, false, false, Some(&center))
            .unwrap();
        assert!(state.closed_at(&model, T, P, &PURE));
        assert!(Rc::ptr_eq(
            &state,
            &cache.close_density(POINT, false, false, None).unwrap()
        ));
        for point in [
            PressurePoint {
                temperature: T.next_up(),
                ..POINT
            },
            PressurePoint {
                pressure: P.next_up(),
                ..POINT
            },
            PressurePoint {
                branch: Vapor,
                ..POINT
            },
            PressurePoint {
                branch: Unspecified,
                ..POINT
            },
            PressurePoint {
                composition: &[0.5, 0., 0., 0.5],
                ..POINT
            },
            PressurePoint {
                composition: &[1., -0., 0., 0.],
                ..POINT
            },
        ] {
            assert!(
                cache
                    .close_density(point, false, false, Some(&center))
                    .is_err()
            );
        }
        let mut changed = model.parameters().clone();
        changed.sigma_constant[0] += 0.1;
        for other in [mixture(), HelmholtzModel::new(changed, vec![]).unwrap()] {
            let mut foreign = ReferenceCache::new(&other);
            foreign.close_density(POINT, false, false, None).unwrap();
            assert!(
                foreign
                    .close_density(POINT, false, false, Some(&center))
                    .is_err()
            );
        }
    }

    #[test]
    fn targeted_electrolyte_rows_share_centers_and_match_all_columns() {
        use super::super::{
            Observation,
            ObservationKind::*,
            direct::{self, Axis},
        };
        use epcsaft_props::{ActiveParameter, ParameterFamily::Kij};
        let model = HelmholtzModel::new(
            mixture().parameters().clone(),
            [[1, 4], [6, 9]]
                .map(|indices| ActiveParameter {
                    family: Kij,
                    indices: indices.to_vec(),
                })
                .to_vec(),
        )
        .unwrap();
        let reference = model
            .infinite_dilution_reference(T, P, &PURE, SALT)
            .unwrap();
        let full = model
            .electrolyte_activity(T, P, &PURE, 0.2, &reference)
            .unwrap();
        let solvent = full.solvent.as_ref().unwrap();
        let mut cache = ReferenceCache::new(&model);
        for (kind, value, columns) in [
            (
                MeanIonicActivityCoefficient,
                full.mean_ionic_molality_scale,
                &full.mean_ionic_parameter_derivative,
            ),
            (
                OsmoticCoefficient,
                solvent.osmotic_coefficient.unwrap(),
                &solvent.osmotic_parameter_derivative,
            ),
        ] {
            let mut row = Observation {
                kind,
                temperature: T,
                pressure: P,
                composition: PURE.to_vec(),
                ion_indices: SALT.ions,
                stoichiometry: SALT.stoichiometry,
                molality: 0.2,
                ..Default::default()
            };
            let actual = direct::evaluate(&model, &row, None, &mut cache).unwrap();
            assert!((actual - value).abs() <= 1e-12 * value.abs());
            let before = model.counters();
            assert_eq!(
                direct::evaluate(&model, &row, None, &mut cache).unwrap(),
                actual
            );
            assert_eq!(model.counters(), before);
            let center = cache.activities.last().unwrap().1.clone();
            assert_eq!(
                center.solvent.is_none(),
                kind == MeanIonicActivityCoefficient
            );
            assert!(center.mean_ionic_parameter_derivative.is_empty());
            for j in [1, 0] {
                let derivative =
                    direct::evaluate(&model, &row, Some(Axis::Parameter(j)), &mut cache).unwrap();
                let expected = columns[j].unwrap();
                assert!(
                    (derivative - expected).abs() <= 1e-12 * expected.abs(),
                    "{derivative} vs {expected}"
                );
                assert!(Rc::ptr_eq(&center, &cache.activities.last().unwrap().1));
            }
            row.molality = 0.4;
            assert_ne!(
                direct::evaluate(&model, &row, None, &mut cache).unwrap(),
                actual
            );
        }
    }

    #[test]
    fn reference_keys_include_formula_state_and_law() {
        let model = mixture();
        let mut cache = ReferenceCache::new(&model);
        let solvent = cache.solvent_reference(T, P, &PURE, None).unwrap();
        let salt = cache.solvent_reference(T, P, &PURE, Some(SALT)).unwrap();
        assert!(solvent.formula.is_none() && salt.log_fugacity.is_some());
        assert!(Rc::ptr_eq(
            &salt,
            &cache.solvent_reference(T, P, &PURE, Some(SALT)).unwrap()
        ));
        for formula in [
            Formula {
                ions: [0, 2],
                ..SALT
            },
            Formula {
                stoichiometry: [1, 2],
                ..SALT
            },
        ] {
            assert!(cache.solvent_reference(T, P, &PURE, Some(formula)).is_err());
        }
        let ideal = cache.ideal_properties(T, 1., &PURE).unwrap();
        assert_eq!(ideal.value.unwrap()[3], 35.);
        assert!(Rc::ptr_eq(
            &ideal,
            &cache.ideal_properties(T, 1., &PURE).unwrap()
        ));
        assert!(!Rc::ptr_eq(
            &ideal,
            &cache.ideal_properties(T, 2., &PURE).unwrap()
        ));
        let mut law = ReactionLogPolynomial {
            a: 2.,
            b: T,
            reference_temperature: T,
            temperature_min: 250.,
            temperature_max: 350.,
            standard_state_id: "aqueous".into(),
            ..Default::default()
        };
        let result = cache.reaction_properties(&law, T).unwrap();
        assert_eq!(result.ln_k, 3.);
        assert!(Rc::ptr_eq(
            &result,
            &cache.reaction_properties(&law, T).unwrap()
        ));
        law.a = 3.;
        assert_eq!(cache.reaction_properties(&law, T).unwrap().ln_k, 4.);
        law.temperature_min = T.next_up();
        assert!(cache.reaction_properties(&law, T).is_err());
    }

    #[test]
    fn pressure_columns_preserve_direction_and_observable_order() {
        let model = mixture();
        let mut cache = ReferenceCache::new(&model);
        let mut d = [PressureActionDirection {
            pressure: 1.,
            composition: vec![0.; 4],
            ..Default::default()
        }];
        let a = cache
            .pressure_columns(POINT, &[Pressure, CompressibilityFactor], &d)
            .unwrap();
        assert!(Rc::ptr_eq(
            &a,
            &cache
                .pressure_columns(POINT, &[Pressure, CompressibilityFactor], &d)
                .unwrap()
        ));
        let b = cache
            .pressure_columns(POINT, &[CompressibilityFactor, Pressure], &d)
            .unwrap();
        assert_eq!(b[0].results[0].observable, CompressibilityFactor);
        d[0].pressure = 2.;
        let c = cache
            .pressure_columns(POINT, &[Pressure, CompressibilityFactor], &d)
            .unwrap();
        assert_eq!(c[0].results[0].action, Some(2.));
    }
}
