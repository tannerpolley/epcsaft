#![forbid(unsafe_code)]
//! Pressure coordinates (T, P, weights, active values). Share the physical
//! center across row families and masks, caching only the requested orders.
use crate::{Request, Row, packed};
use epcsaft_core::{identity::bitwise_equal, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R};
use epcsaft_props::{
    HelmholtzModel, ReactionLogPolynomial,
    actions::{
        ParameterActionDirection, PressureActionDirection as Axis, PropertyActionBatch,
        PropertyActionStatus as Status, PropertyObservable as Observable,
    },
    density::{DensityBranch as Branch, DensityError, DensityRoot, reported_density_branch},
    evaluate_reaction_properties,
    reference::{
        NeutralReferenceDeclaration, OsmoticPressure, OsmoticRequest, ReactionReference,
        ReferenceSourceBasis, SpeciesReference,
    },
    surface::asl_record::{PropertyAslRecord, SolidRow, caloric_asl_rows, property_asl_rows},
};
use std::{
    collections::VecDeque,
    sync::{Arc, OnceLock},
};

pub(crate) struct Property {
    pub(crate) model: HelmholtzModel,
    single_rows: Vec<(Observable, usize)>,
    identity: bool,
    solvent: Option<usize>,
    solids: Vec<SolidRow>,
    declaration: Option<NeutralReferenceDeclaration>,
    states: VecDeque<State>,
}

struct Point {
    model: HelmholtzModel,
    q: Vec<f64>,
    branch: Branch,
    composition: OnceLock<Result<Composition, String>>,
    root: OnceLock<Result<DensityRoot, String>>,
    common: OnceLock<Result<OsmoticPressure, String>>,
    exact: OnceLock<Result<OsmoticPressure, String>>,
}

struct State {
    point: Arc<Point>,
    first: usize,
    live: Vec<bool>,
    rows: Vec<Row>,
    order: Option<usize>,
    exact_order: Option<usize>,
}

impl Property {
    pub fn prepare(record: &str) -> Result<Self, String> {
        let r = PropertyAslRecord::decode(record)?;
        let model = r.model.build_model().map_err(|e| e.to_string())?;
        let z = &model.parameters().fixed.charge_number;
        let solvent = r.solvent_index(z)?;
        for solid in &r.solids {
            let v = &solid.stoichiometry;
            if v.len() != z.len()
                || v.iter().all(|&a| a == 0.)
                || v.iter()
                    .zip(z)
                    .map(|(a, &b)| a * f64::from(b))
                    .sum::<f64>()
                    .abs()
                    > f64::EPSILON.sqrt()
                || solid
                    .reference
                    .as_ref()
                    .and_then(|s| s.reference_pressure_pa)
                    .is_none()
                || solid.molar_volume_m3_per_mol <= 0.
                || solid.pressure_min_pa.is_some_and(|v| v <= 0.)
                || solid.pressure_max_pa.is_some_and(|v| v <= 0.)
                || solid
                    .pressure_min_pa
                    .zip(solid.pressure_max_pa)
                    .is_some_and(|(a, b)| a > b)
            {
                return Err(format!("invalid solid declaration: {}", solid.name));
            }
        }
        let declaration = r
            .neutral_reference
            .map(|d| -> Result<_, String> {
                Ok(NeutralReferenceDeclaration {
                    solvent_index: d.solvent_index.ok_or("missing reference solvent")?,
                    solute_molality_ratios: d.solute_molality_ratios,
                    standard_molality_mol_per_kg: d.standard_molality_mol_per_kg,
                    species_reference: d
                        .species_reference
                        .into_iter()
                        .map(|s| match s {
                            0 => SpeciesReference::InfiniteDilution,
                            1 => SpeciesReference::PureLiquid,
                            _ => SpeciesReference::PureGas,
                        })
                        .collect(),
                })
            })
            .transpose()?;
        let available = epcsaft_props::surface::asl_record::transport_rows(&model);
        let mut single_rows = Vec::new();
        for key in &r.transport_rows {
            let &(_, observable) = available
                .iter()
                .find(|(name, _)| name == key)
                .ok_or("undeclared transport selector")?;
            if single_rows.contains(&observable) {
                return Err("duplicate transport selector".into());
            }
            single_rows.push(observable);
        }
        single_rows.push((Observable::BulkRelativePermittivity, 0));
        Ok(Self {
            single_rows,
            model,
            identity: r.require_phase_identity,
            solvent,
            solids: r.solids,
            declaration,
            states: VecDeque::new(),
        })
    }

    fn point(&self, q: &[f64], branch: Branch, start: usize) -> Result<Arc<Point>, String> {
        if let Some(s) = self
            .states
            .iter()
            .find(|s| s.point.branch == branch && bitwise_equal(&s.point.q, q))
        {
            return Ok(s.point.clone());
        }
        let theta = &q[start..];
        let model = if bitwise_equal(&self.model.active_parameter_values(), theta) {
            self.model.clone()
        } else if let Some(s) = self
            .states
            .iter()
            .find(|s| bitwise_equal(&s.point.q[start..], theta))
        {
            s.point.model.clone()
        } else {
            self.model
                .with_active_values(theta)
                .map_err(|e| e.to_string())?
        };
        Ok(Arc::new(Point {
            model,
            q: q.to_vec(),
            branch,
            composition: OnceLock::new(),
            root: OnceLock::new(),
            common: OnceLock::new(),
            exact: OnceLock::new(),
        }))
    }

    pub fn evaluate(&mut self, r: &Request<'_>, caloric: bool) -> Result<Row, String> {
        let c = self.model.parameters().component_count();
        let layout = property_asl_rows(c, self.solids.len());
        let (solid, osmotic, response, single_rows) =
            (layout[3].1, layout[4].1, layout[7].1, layout[11].1 + 1);
        let end = single_rows + self.single_rows.len();
        let q = r.q;
        if q.len() != solid + self.model.active_parameters().len() {
            return Err("argument count differs".into());
        }
        let row = if caloric {
            if r.selector >= caloric_asl_rows().len() {
                return Err("invalid observable selector".into());
            }
            end + r.selector
        } else {
            if r.selector >= end {
                return Err("invalid observable selector".into());
            }
            r.selector
        };
        if q.iter().any(|v| !v.is_finite())
            || q[..2].iter().any(|&v| v <= 0.)
            || q[2..solid].iter().any(|&w| w < 0.)
        {
            return Err("T and P must be finite and positive, weights finite and nonnegative, parameters finite".into());
        }
        if q[2..solid].iter().sum::<f64>() <= 0. {
            return Err("weights must have a positive sum".into());
        }
        let (first, count) = if caloric {
            (end, caloric_asl_rows().len())
        } else if row >= single_rows {
            (row, 1)
        } else if row >= response {
            (response, single_rows - response)
        } else if row >= osmotic {
            (osmotic, response - osmotic)
        } else if row >= solid {
            (solid, self.solids.len())
        } else {
            (0, solid)
        };
        if first == osmotic && (r.phase != 0 || self.solvent.is_none()) {
            return Err(
                "osmotic properties require an explicit neutral solvent and liquid phase".into(),
            );
        }
        let branch = if r.phase == 0 {
            Branch::Liquid
        } else {
            Branch::Vapor
        };
        let point = self.point(q, branch, solid)?;
        let mut state = if let Some(k) = self
            .states
            .iter()
            .position(|s| Arc::ptr_eq(&s.point, &point) && s.first == first && s.live == r.live)
        {
            self.states.remove(k).unwrap()
        } else {
            State {
                point: point.clone(),
                first,
                live: r.live.to_vec(),
                rows: vec![Row::default(); count],
                order: None,
                exact_order: None,
            }
        };
        let exact = row == osmotic;
        let cached = if exact {
            state.exact_order
        } else {
            state.order
        };
        if cached.is_none_or(|k| k < r.order) {
            for item in &mut state.rows {
                item.allocate(q.len(), r.order)
            }
            if first == solid && first < osmotic {
                for (i, law) in self.solids.iter().enumerate() {
                    solid_row(
                        &mut state.rows[i],
                        solid + i,
                        law,
                        self.declaration.as_ref().unwrap(),
                        &point.model,
                        r,
                    );
                }
                state.order = Some(r.order);
            } else {
                let composition = point
                    .composition
                    .get_or_init(|| Composition::new(&point.model, &q[2..solid]))
                    .as_ref()
                    .map_err(Clone::clone)?;
                let axes = composition.axes(&point.model, r);
                if first == osmotic {
                    state.osmotic(
                        composition,
                        &axes,
                        self.solvent.unwrap(),
                        self.identity,
                        exact,
                        r.order,
                    )?;
                } else {
                    let root = point
                        .root
                        .get_or_init(|| point.solve(&composition.x))
                        .as_ref()
                        .map_err(Clone::clone)?;
                    point.check_branch(root, self.identity)?;
                    use Observable::*;
                    let observables: &[_] = if caloric {
                        &[
                            TotalEntropy,
                            TotalIsobaricHeatCapacity,
                            TotalIsochoricHeatCapacity,
                            TotalGibbs,
                        ]
                    } else if first >= single_rows {
                        std::slice::from_ref(&self.single_rows[first - single_rows].0)
                    } else if first == response {
                        &[
                            CompressibilityFactor,
                            SpeedOfSound,
                            IsothermalCompressibility,
                            IsobaricExpansivity,
                            JouleThomsonCoefficient,
                        ]
                    } else {
                        &[TotalEnthalpy, LogFugacityCoefficient]
                    };
                    let offset = if first >= single_rows && !caloric {
                        self.single_rows[first - single_rows].1
                    } else {
                        0
                    };
                    state.actions(
                        composition,
                        &axes,
                        root,
                        (observables, offset),
                        caloric,
                        r.order,
                    )?;
                }
            }
        }
        let result = state.rows[row - first].read(r.order);
        self.states.push_front(state);
        self.states.truncate(128);
        result
    }
}

impl Point {
    fn solve(&self, x: &[f64]) -> Result<DensityRoot, String> {
        self.model
            .pressure_center(self.q[0], self.q[1], x, self.branch, None)
            .map_err(|e| {
                let message = e.to_string();
                let cause = if message.contains("ambiguous") {
                    "ambiguous_branch"
                } else if message.contains("no stable density root")
                    || message.contains("density domain is empty")
                {
                    "no_density_root"
                } else if matches!(e,DensityError::DensityUnavailable(epcsaft_core::Failure::Convergence(_))) || matches!(&e,DensityError::Structure(error) if error.first_numerical_failure.is_some()) {
                    "inner_iteration_failure"
                } else {
                    "unavailable_derivative"
                };
                format!("epcsaft_property:{cause}:9:density:{message}")
            })
            .and_then(|root| {
                if root.regular() { Ok(root) } else {
                    Err(format!("epcsaft_property:inner_iteration_failure:9:density:{}",epcsaft_core::convergence::describe(&root.convergence)))
                }
            })
    }
    fn check_branch(&self, root: &DensityRoot, require_identity: bool) -> Result<(), String> {
        let returned = reported_density_branch(root.density_side());
        if returned != self.branch && (require_identity || returned != Branch::Unspecified) {
            let id = |b| match b {
                Branch::Liquid => 2,
                Branch::Vapor => 1,
                Branch::Unspecified => 0,
            };
            return Err(format!(
                "epcsaft_property:branch_mismatch:requested={}:returned={}:T={}:P={}:stable_root_count={}",
                id(self.branch),
                id(returned),
                self.q[0],
                self.q[1],
                root.stable_root_count
                    .map_or("absent".into(), |n| n.to_string())
            ));
        }
        Ok(())
    }
}

// Project raw weights into the charge-null plane, then normalize. Keep the
// unscaled tangent axes so tiny amounts never enter the native action as 1/s.
pub(crate) struct Composition {
    pub(crate) x: Vec<f64>,
    sum: f64,
    z: Vec<f64>,
    zz: f64,
    sigma: Vec<f64>,
}
pub(crate) struct Axes {
    pub(crate) index: Vec<usize>,
    pub(crate) directions: Vec<Axis>,
}
impl Composition {
    pub(crate) fn new(model: &HelmholtzModel, w: &[f64]) -> Result<Self, String> {
        let z: Vec<_> = model
            .parameters()
            .fixed
            .charge_number
            .iter()
            .map(|&a| f64::from(a))
            .collect();
        let zz = z.iter().map(|v| v * v).sum::<f64>();
        let mut u = w.to_vec();
        let mut sigma = vec![1.; w.len()];
        if zz > 0. {
            let total = w.iter().sum::<f64>();
            let x: Vec<_> = w.iter().map(|v| v / total).collect();
            model.validate_electroneutrality(&x).map_err(|e| {
                use epcsaft_core::{
                    Failure, convergence::optional_number,
                    numerical_policy::COMPOSITION_SUM_TOLERANCE,
                };
                match e {
                    Failure::Declaration(msg, None) if msg == "non-electroneutral composition" => {
                        let charge = z.iter().zip(&x).map(|(a, b)| a * b).sum();
                        format!(
                            "{msg}: charge sum {}; expected 0 within {}",
                            optional_number(Some(charge)),
                            optional_number(Some(COMPOSITION_SUM_TOLERANCE.value))
                        )
                    }
                    Failure::Declaration(msg, None) => msg,
                    _ => e.to_string(),
                }
            })?;
            let zw = z.iter().zip(w).map(|(a, b)| a * b).sum::<f64>();
            let z1 = z.iter().sum::<f64>();
            let abs = z.iter().zip(w).map(|(a, b)| a.abs() * b).sum::<f64>();
            let weighted = z.iter().zip(w).map(|(a, b)| b * a * a).sum::<f64>();
            // Remove summation roundoff only on present ions, preserving exact zeros.
            let roundoff = zw.abs() <= w.len() as f64 * f64::EPSILON * abs && weighted > 0.;
            for i in 0..w.len() {
                sigma[i] = 1. - z[i] * z1 / zz;
                u[i] -= if roundoff {
                    w[i] * z[i] * zw / weighted
                } else {
                    z[i] * zw / zz
                };
            }
        }
        let sum = u.iter().sum::<f64>();
        let x = u.iter().map(|v| v / sum).collect();
        Ok(Self {
            x,
            sum,
            z,
            zz,
            sigma,
        })
    }
    pub(crate) fn axes(&self, model: &HelmholtzModel, r: &Request<'_>) -> Axes {
        let n = self.x.len();
        let mut axes = Axes {
            index: vec![],
            directions: vec![],
        };
        for (j, &live) in r.live.iter().enumerate() {
            if !live || r.order == 0 {
                continue;
            }
            let mut d = Axis {
                composition: vec![0.; n],
                ..Default::default()
            };
            match j {
                0 => d.temperature = 1.,
                1 => d.pressure = 1.,
                _ if j < n + 2 => {
                    let k = j - 2;
                    for (i, a) in d.composition.iter_mut().enumerate() {
                        *a = f64::from(i == k)
                            - if self.zz > 0. {
                                self.z[i] * self.z[k] / self.zz
                            } else {
                                0.
                            }
                            - self.x[i] * self.sigma[k];
                    }
                }
                _ => d.parameter.push(ParameterActionDirection {
                    coordinate: model.active_parameters()[j - 2 - n].clone(),
                    value: 1.,
                }),
            }
            axes.index.push(j);
            axes.directions.push(d);
        }
        axes
    }
    pub(crate) fn store(&self, row: &mut Row, i: usize, j: Option<usize>, action: f64) {
        let weight = |k| (2..2 + self.x.len()).contains(&k);
        let scale = |k| if weight(k) { self.sum } else { 1. };
        if let Some(j) = j {
            let curvature = if weight(i) && weight(j) {
                (self.sigma[j - 2] * row.gradient[i] + self.sigma[i - 2] * row.gradient[j])
                    / self.sum
            } else {
                0.
            };
            row.hessian[packed(i, j)] = action / (scale(i) * scale(j)) - curvature;
        } else {
            row.gradient[i] = action / scale(i);
        }
    }
}

fn failure(status: Status, name: &str, t: f64) -> String {
    use Status::*;
    let reason = match status {
        MissingThermochemistry | OutsideInterval | MissingMolarMass | EnergyOrderUnavailable => {
            format!("{status:?}")
        }
        PressureSingular => "nonmechanical_root".into(),
        SupportChange | IonicInsertion => "support_insertion".into(),
        _ => "unavailable_derivative".into(),
    };
    let mut message = format!("epcsaft_property:{reason}:{}:{name}", status as usize);
    if matches!(status, ThermalBoundary | OutsideInterval) {
        message.push_str(&format!(": thermochemistry interval at T={t} K"))
    }
    message
}

impl State {
    fn actions(
        &mut self,
        x: &Composition,
        axes: &Axes,
        root: &DensityRoot,
        (obs, offset): (&[Observable], usize),
        caloric: bool,
        order: usize,
    ) -> Result<(), String> {
        let point = &self.point;
        let (t, p) = (point.q[0], point.q[1]);
        let density = self.first == 0;
        let mut initial = self.order.is_none();
        let mut consume = |batch: PropertyActionBatch, indices: Option<(usize, Option<usize>)>| {
            let degree = indices.map_or(0, |(_, j)| 1 + usize::from(j.is_some()));
            for (k, row) in self.rows.iter_mut().enumerate() {
                let (value, action, status) = if density && k == 0 {
                    (
                        batch.molar_density,
                        if degree == 1 {
                            batch.density_action.first().copied()
                        } else {
                            batch.density_mixed_action
                        },
                        batch.density_status,
                    )
                } else {
                    let item = &batch.results[offset + k - usize::from(density)];
                    (item.value, item.action, item.status)
                };
                let error = || {
                    let name = if caloric {
                        caloric_asl_rows()[k].0.to_owned()
                    } else if density && k == 0 {
                        "density".into()
                    } else {
                        (self.first + k).to_string()
                    };
                    let mut message = failure(status, &name, t);
                    if !density && let Some(detail) = batch.results[offset + k].diagnostic {
                        message.push_str(&format!(": {detail}"));
                    }
                    message
                };
                if initial {
                    if let Some(v) = value {
                        row.value = v
                    } else {
                        row.fail(0, error())
                    }
                }
                if let Some((i, j)) = indices {
                    if let Some(a) = action.filter(|_| status == Status::Available) {
                        x.store(row, i, j, a)
                    } else {
                        row.fail(degree, error())
                    }
                }
            }
            initial = false;
        };
        let model = &point.model;
        if self.order.is_none() && axes.index.is_empty() {
            consume(
                model
                    .pressure_actions_at_root(t, p, &x.x, obs, &[], root)
                    .map_err(|e| e.to_string())?,
                None,
            );
        }
        if self.order.unwrap_or(0) < 1 && !axes.index.is_empty() {
            let first = model
                .pressure_first_actions_at_root(t, p, &x.x, obs, &axes.directions, root)
                .map_err(|e| e.to_string())?;
            for (&i, batch) in axes.index.iter().zip(first) {
                consume(batch, Some((i, None)))
            }
        }
        if order == 2 {
            for (b, &j) in axes.index.iter().enumerate() {
                for (a, &i) in axes.index[..=b].iter().enumerate() {
                    // visit_partials traverses the upper triangle in public coordinate order.
                    let pair = [axes.directions[a].clone(), axes.directions[b].clone()];
                    consume(
                        model
                            .pressure_actions_at_root(t, p, &x.x, obs, &pair, root)
                            .map_err(|e| e.to_string())?,
                        Some((i, Some(j))),
                    );
                }
            }
        }
        self.order = Some(order);
        Ok(())
    }

    fn osmotic(
        &mut self,
        x: &Composition,
        axes: &Axes,
        solvent: usize,
        identity: bool,
        exact: bool,
        order: usize,
    ) -> Result<(), String> {
        let point = &self.point;
        let (t, p) = (point.q[0], point.q[1]);
        let (slot, request) = if exact || point.exact.get().is_some() {
            (&point.exact, OsmoticRequest::Exact)
        } else {
            (&point.common, OsmoticRequest::ConstantVolume)
        };
        let closure = slot
            .get_or_init(|| {
                point
                    .model
                    .osmotic_pressure(t, p, &x.x, solvent, request)
                    .map_err(|e| e.to_string())
            })
            .as_ref()
            .map_err(Clone::clone)?;
        if let Some(solution) = &closure.solution {
            point.check_branch(&solution.root, identity)?
        }
        let start = usize::from(!exact);
        let values = [
            closure.value(),
            closure.osmotic_pressure_constant_volume,
            closure.ln_solvent_activity,
        ];
        for (k, row) in self.rows.iter_mut().enumerate().skip(start) {
            if let Some(v) = values[k] {
                row.value = v
            } else {
                row.fail(
                    0,
                    format!(
                        "epcsaft_property:{:?}:{}: {}",
                        closure.status,
                        self.first + k,
                        closure.cause
                    ),
                )
            }
        }
        if exact {
            self.exact_order = Some(order)
        }
        // A refused shifted equality leaves both common-pressure rows usable.
        let common_order = if exact && values[0].is_none() {
            0
        } else {
            order
        };
        if common_order > 0 && values[2].is_some() && !axes.index.is_empty() {
            let d = point
                .model
                .osmotic_derivatives(closure, &axes.directions, order == 2)
                .map_err(|e| e.to_string())?;
            let mut store = |i, j: Option<usize>, actions: [Result<f64, Status>; 3]| {
                for (k, row) in self.rows.iter_mut().enumerate().skip(start) {
                    match actions[k] {
                        Ok(a) => x.store(row, i, j, a),
                        Err(status) => row.fail(
                            1 + usize::from(j.is_some()),
                            failure(status, &(self.first + k).to_string(), t),
                        ),
                    }
                }
            };
            for (a, &i) in axes.index.iter().enumerate() {
                store(i, None, d.first[a])
            }
            if order == 2 {
                for (b, &j) in axes.index.iter().enumerate() {
                    for (a, &i) in axes.index[..=b].iter().enumerate() {
                        store(i, Some(j), d.second[b][a])
                    }
                }
            }
        }
        self.order = self.order.max(Some(common_order));
        Ok(())
    }
}

// solid_standard_gibbs: the source law and its reference are evaluated at
// fixed P0. Only the incompressible volume term and the density gauge move in P.
fn solid_row(
    row: &mut Row,
    index: usize,
    s: &SolidRow,
    d: &NeutralReferenceDeclaration,
    model: &HelmholtzModel,
    r: &Request<'_>,
) {
    let (t, p) = (r.q[0], r.q[1]);
    let message = |cause: &str, detail: &str| {
        format!(
            "epcsaft_property:{cause}:{index}: solid {}: {detail}",
            s.name
        )
    };
    if let Some(detail) = crate::solid_interval_error(
        t,
        p,
        s.temperature_min,
        s.temperature_max,
        s.pressure_min_pa,
        s.pressure_max_pa,
    ) {
        row.fail(0, message("OutsideInterval", &detail));
        return;
    }
    let [a, b, c, e1, e2, e3] = s.coefficients;
    let law = ReactionLogPolynomial {
        a,
        b,
        c,
        d: e1,
        e: e2,
        f: e3,
        reference_temperature: s.reference_temperature,
        temperature_min: s.temperature_min,
        temperature_max: s.temperature_max,
        standard_state_id: s.standard_state_id.clone(),
    };
    let reference = s.reference.as_ref().unwrap();
    let p0 = reference.reference_pressure_pa.unwrap();
    let reaction = ReactionReference {
        stoichiometry: s.stoichiometry.clone(),
        reference_pressure_pa: Some(p0),
        source_basis: if reference.source_basis == 0 {
            ReferenceSourceBasis::CommonMolalityInfiniteDilution
        } else {
            ReferenceSourceBasis::RawMoleFractionInfiniteDilution
        },
    };
    let first = 2 + s.stoichiometry.len();
    let params: Vec<_> = (first..r.q.len())
        .filter(|&i| r.order > 0 && r.live[i])
        .map(|i| i - first)
        .collect();
    let thermal = match evaluate_reaction_properties(&law, t) {
        Ok(v) => v,
        Err(e) => {
            row.fail(0, message("unavailable_derivative", &e.to_string()));
            return;
        }
    };
    let reactions =
        match model.reaction_references_with_parameters(t, p0, d, &[reaction], r.order, &params) {
            Ok(v) => v,
            Err(e) => {
                row.fail(0, message("unavailable_derivative", &e.to_string()));
                return;
            }
        };
    let diag = &reactions[0];
    let column = |row: &mut Row, nt: usize, theta: &[usize]| {
        diag.derivatives
            .iter()
            .find(|v| v.temperature_order == nt && v.pressure_order == 0 && v.parameters == theta)
            .and_then(|v| v.value)
            .unwrap_or_else(|| {
                row.fail(
                    nt + theta.len(),
                    message("unavailable_derivative", "reference column unavailable"),
                );
                0.
            })
    };
    let volume = s.molar_volume_m3_per_mol / (R * t);
    let nu = s.stoichiometry.iter().sum::<f64>();
    row.value = thermal.ln_k + diag.log_scale + column(row, 0, &[]) + volume * (p - p0)
        - nu * (p / (R * t)).ln();
    if r.order == 0 {
        return;
    }
    if r.live[0] {
        row.gradient[0] = thermal.derivative + column(row, 1, &[]) - volume * (p - p0) / t + nu / t
    }
    row.gradient[1] = volume - nu / p;
    for &i in &params {
        row.gradient[first + i] = column(row, 0, &[i])
    }
    if r.order < 2 {
        return;
    }
    if r.live[0] {
        row.hessian[0] =
            thermal.second_derivative + column(row, 2, &[]) + 2. * volume * (p - p0) / (t * t)
                - nu / (t * t)
    }
    row.hessian[1] = -volume / t;
    row.hessian[2] = nu / (p * p);
    for (k, &j) in params.iter().enumerate() {
        if r.live[0] {
            row.hessian[packed(0, first + j)] = column(row, 1, &[j])
        }
        for &i in &params[..=k] {
            row.hessian[packed(first + i, first + j)] = column(row, 0, &[i, j])
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const WIRE: &str = include_str!("../../../../tests/fixtures/asl/property.v5.txt");

    #[test]
    fn pressure_center_counts_and_signed_zero() {
        let mut context = Property::prepare(WIRE).unwrap();
        let mut r = Request {
            gradient: true,
            record: WIRE,
            q: &[300., 1e5, 1., 0., 0.],
            live: &[true, false, false, false, false],
            selector: 0,
            phase: 0,
            order: 0,
        };
        context.evaluate(&r, false).unwrap();
        let point = context.states[0].point.clone();
        assert!(point.root.get().is_some());
        assert!(
            context.states[0]
                .rows
                .iter()
                .all(|row| row.gradient.is_empty() && row.hessian.is_empty())
        );
        r.order = 2;
        r.selector = 2;
        context.evaluate(&r, false).unwrap();
        r.selector = 8;
        context.evaluate(&r, false).unwrap();
        r.selector = 0;
        context.evaluate(&r, true).unwrap();
        r.live = &[false, true, false, false, false];
        context.evaluate(&r, false).unwrap();
        assert_eq!(context.states.len(), 4);
        assert!(context.states.iter().all(|s| Arc::ptr_eq(&s.point, &point)));
        r.q = &[300., 1e5, 1., -0., 0.];
        context.evaluate(&r, false).unwrap();
        assert_eq!(context.states.len(), 5);
        assert!(!Arc::ptr_eq(&context.states[0].point, &point));
        assert!(context.states[0].point.q[3].is_sign_negative());
    }
}
