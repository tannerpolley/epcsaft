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
    reference::{Formula, InfiniteDilutionReference},
};
use std::rc::Rc;

#[derive(Clone, Copy)]
pub struct PressurePoint<'a> {
    pub temperature: f64,
    pub pressure: f64,
    pub composition: &'a [f64],
    pub branch: DensityBranch,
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
pub struct DensityCenter {
    model: HelmholtzModel,
    key: Key,
    root: DensityRoot,
}
impl DensityCenter {
    pub fn root(&self) -> &DensityRoot {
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
type LawKey = (String, [u64; 10]);

/// One immutable model and one evaluation per worker. Rc keeps centers local.
pub struct ReferenceCache<'a> {
    model: &'a HelmholtzModel,
    roots: Entries<Key, DensityCenter>,
    states: Entries<(Key, bool, bool), State>,
    references: Entries<(Key, Option<FormulaKey>), InfiniteDilutionReference>,
    ideal: Entries<(u64, u64, Vec<u64>), IdealPropertiesEvaluation>,
    reactions: Entries<LawKey, ReactionProperties>,
    columns: Entries<Columns, Vec<PropertyActionBatch>>,
}

impl<'a> ReferenceCache<'a> {
    pub fn new(model: &'a HelmholtzModel) -> Self {
        Self {
            model,
            roots: vec![],
            states: vec![],
            references: vec![],
            ideal: vec![],
            reactions: vec![],
            columns: vec![],
        }
    }

    pub fn regular_density(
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

    pub fn admit_anchor(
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

    pub fn close_density(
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
    pub fn solvent_reference(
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

    pub fn ideal_properties(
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
    pub fn reaction_properties(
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

    pub fn pressure_columns(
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
        cached(&mut self.columns, key, || {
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
